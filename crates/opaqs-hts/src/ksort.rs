//! `ksort.h` (htslib 1.25): `ks_mergesort`, `ks_heapadjust` / `ks_heapmake` /
//! `ks_heapsort`, `ks_introsort` with `ks_combsort` and the insertion sort, ported line for
//! line. The comparator is the C `__sort_lt(a, b)` ("a sorts before b"). The order of the
//! comparisons is the C order, so that a comparator that is not a strict weak order (a NaN
//! in a float tag, mixed tag types) gives the C result; nothing here is replaced by a library
//! sort. [`ks_mergesort_threads`] does the merges of `ks_mergesort` side by side.
use crate::tpool::for_each;

/// `ks_mergesort(n, array, temp)`: stable bottom-up merge sort. C allocates the second
/// buffer itself when `temp` is NULL (its only failure); here it is a `Vec`.
pub fn ks_mergesort<T: Copy>(array: &mut [T], mut lt: impl FnMut(&T, &T) -> bool) {
    let n = array.len();
    if n < 2 {
        // `for (shift = 0; (1ul << shift) < n; ...)` does not run: the array stays as it is
        return;
    }
    let mut a2: [Vec<T>; 2] = [array.to_vec(), array.to_vec()];
    let mut curr = 0usize;
    let mut shift = 0u32;
    while (1usize << shift) < n {
        let (lo, hi) = a2.split_at_mut(1);
        let (a, b) = if curr == 0 {
            (&lo[0], &mut hi[0])
        } else {
            (&hi[0], &mut lo[0])
        };
        if shift == 0 {
            let mut p = 0;
            let mut i = 0;
            while i < n {
                if i == n - 1 {
                    b[p] = a[i];
                    p += 1;
                } else if lt(&a[i + 1], &a[i]) {
                    b[p] = a[i + 1];
                    b[p + 1] = a[i];
                    p += 2;
                } else {
                    b[p] = a[i];
                    b[p + 1] = a[i + 1];
                    p += 2;
                }
                i += 2;
            }
        } else {
            let step = 1usize << shift;
            let mut i = 0;
            while i < n {
                let (ea, eb) = if n < i + step {
                    // `ea = a + n; eb = a;`
                    (n, 0)
                } else {
                    (i + step, n.min(i + (step << 1)))
                };
                let (mut j, mut k, mut p) = (i, i + step, i);
                while j < ea && k < eb {
                    if lt(&a[k], &a[j]) {
                        b[p] = a[k];
                        k += 1;
                    } else {
                        b[p] = a[j];
                        j += 1;
                    }
                    p += 1;
                }
                while j < ea {
                    b[p] = a[j];
                    p += 1;
                    j += 1;
                }
                while k < eb {
                    b[p] = a[k];
                    p += 1;
                    k += 1;
                }
                i += step << 1;
            }
        }
        curr = 1 - curr;
        shift += 1;
    }
    array.copy_from_slice(&a2[curr]);
}

/// The fewest elements a thread of [`ks_mergesort_threads`] sorts at a time.
const MIN_RUN: usize = 1 << 10;

/// [`ks_mergesort`] on up to `threads` threads, with the same result for any comparator.
///
/// A bottom-up merge sort is a fixed tree of merges: after `s` passes every aligned run of
/// `2^s` elements holds what the sort of these elements alone gives, and each later pass
/// merges the same pairs of runs whoever does it. So the runs are sorted side by side, and
/// then the pairs of each pass are merged side by side.
pub fn ks_mergesort_threads<T: Copy + Send + Sync>(
    array: &mut [T],
    threads: usize,
    lt: impl Fn(&T, &T) -> bool + Sync,
) {
    let n = array.len();
    let run = n.div_ceil(threads.max(1)).max(MIN_RUN).next_power_of_two();
    if threads < 2 || run >= n {
        ks_mergesort(array, lt);
        return;
    }
    // runs a little shorter than an equal share: their number is not a multiple of the
    // threads, and the last one may be nearly empty
    let mut step = (run / 2).max(MIN_RUN);
    for_each(threads, array.chunks_mut(step).collect(), |r| {
        ks_mergesort(r, &lt);
    });
    let mut other = array.to_vec();
    let mut in_array = true;
    while step < n {
        let (from, to): (&[T], &mut [T]) = if in_array {
            (array, &mut other)
        } else {
            (&other, array)
        };
        let pairs = from.chunks(2 * step).zip(to.chunks_mut(2 * step));
        for_each(threads, pairs.collect(), |(a, b)| {
            merge_pair(a, b, step.min(a.len()), &lt);
        });
        in_array = !in_array;
        step *= 2;
    }
    if !in_array {
        array.copy_from_slice(&other);
    }
}

/// One merge of `ks_mergesort`: the runs `a[..mid]` and `a[mid..]` into `b`.
fn merge_pair<T: Copy>(a: &[T], b: &mut [T], mid: usize, lt: &impl Fn(&T, &T) -> bool) {
    let (mut j, mut k, mut p) = (0, mid, 0);
    while j < mid && k < a.len() {
        if lt(&a[k], &a[j]) {
            b[p] = a[k];
            k += 1;
        } else {
            b[p] = a[j];
            j += 1;
        }
        p += 1;
    }
    // one of the two is empty
    let left = mid - j;
    b[p..p + left].copy_from_slice(&a[j..mid]);
    b[p + left..].copy_from_slice(&a[k..]);
}

/// `ks_heapadjust(i, n, l)`: sift `l[i]` down in the heap `l[..n]`. C keeps the moving
/// element in `tmp` and shifts the children up; here it travels by swaps, which makes the
/// same comparisons (`tmp` is always at the hole) and the same final layout.
pub fn ks_heapadjust<T>(i: usize, n: usize, l: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    let mut i = i;
    let mut k = i;
    loop {
        k = (k << 1) + 1;
        if k >= n {
            break;
        }
        if k != n - 1 && lt(&l[k], &l[k + 1]) {
            k += 1;
        }
        if lt(&l[k], &l[i]) {
            break;
        }
        l.swap(i, k);
        i = k;
    }
}

/// `ks_heapmake(lsize, l)`.
pub fn ks_heapmake<T>(l: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    let lsize = l.len();
    let mut i = lsize >> 1;
    while i != 0 {
        ks_heapadjust(i - 1, lsize, l, lt);
        i -= 1;
    }
}

/// `ks_heapsort(lsize, l)` (call [`ks_heapmake`] first, as in C).
pub fn ks_heapsort<T>(l: &mut [T], lt: &mut impl FnMut(&T, &T) -> bool) {
    let lsize = l.len();
    if lsize < 1 {
        return;
    }
    let mut i = lsize - 1;
    while i > 0 {
        l.swap(0, i);
        ks_heapadjust(0, i, l, lt);
        i -= 1;
    }
}

/// `__ks_insertsort(s, t)` over `a[s..t]`.
fn insertsort<T>(a: &mut [T], s: usize, t: usize, lt: &mut impl FnMut(&T, &T) -> bool) {
    let mut i = s + 1;
    while i < t {
        let mut j = i;
        while j > s && lt(&a[j], &a[j - 1]) {
            a.swap(j, j - 1);
            j -= 1;
        }
        i += 1;
    }
}

/// `ks_combsort(n, a)` over `a[s..s + n]`.
fn combsort<T>(a: &mut [T], s: usize, n: usize, lt: &mut impl FnMut(&T, &T) -> bool) {
    const SHRINK_FACTOR: f64 = 1.247_330_950_103_978_6;
    let mut gap = n;
    loop {
        if gap > 2 {
            // `gap = (size_t)(gap / shrink_factor)`
            #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
            {
                gap = (gap as f64 / SHRINK_FACTOR) as usize;
            }
            if gap == 9 || gap == 10 {
                gap = 11;
            }
        }
        let mut do_swap = false;
        // `for (i = a; i < a + n - gap; ++i)`
        let mut i = s;
        while i + gap < s + n {
            let j = i + gap;
            if lt(&a[j], &a[i]) {
                a.swap(i, j);
                do_swap = true;
            }
            i += 1;
        }
        if !(do_swap || gap > 2) {
            break;
        }
    }
    if gap != 1 {
        insertsort(a, s, s + n, lt);
    }
}

/// `ks_introsort(n, a)`: quicksort with median-of-three, a combsort fallback past twice the
/// expected depth and a final insertion sort (not stable). The two scanning loops of C rely
/// on the pivot stopping them (`__sort_lt(rp, rp)` is false); here they also stop at the
/// ends of the array, where a comparator that is true for equal elements would make C read
/// outside it.
pub fn ks_introsort<T: Copy>(a: &mut [T], mut lt: impl FnMut(&T, &T) -> bool) {
    let n = a.len();
    if n < 1 {
        return;
    }
    if n == 2 {
        if lt(&a[1], &a[0]) {
            a.swap(0, 1);
        }
        return;
    }
    let mut d: u32 = 2;
    while (1usize << d) < n {
        d += 1;
    }
    // ks_isort_stack_t { left, right, depth }
    let mut stack: Vec<(usize, usize, u32)> = Vec::with_capacity(2 * d as usize);
    let mut s: usize = 0;
    let mut t: usize = n - 1;
    d <<= 1;
    loop {
        if s < t {
            d -= 1;
            if d == 0 {
                combsort(a, s, t - s + 1, &mut lt);
                t = s;
                continue;
            }
            let mut i = s;
            let mut j = t;
            let mut k = i + ((j - i) >> 1) + 1;
            if lt(&a[k], &a[i]) {
                if lt(&a[k], &a[j]) {
                    k = j;
                }
            } else {
                k = if lt(&a[j], &a[i]) { i } else { j };
            }
            let rp = a[k];
            if k != t {
                a.swap(k, t);
            }
            loop {
                // do ++i; while (__sort_lt(*i, rp));
                loop {
                    i += 1;
                    if i >= n || !lt(&a[i], &rp) {
                        break;
                    }
                }
                // do --j; while (i <= j && __sort_lt(rp, *j));
                loop {
                    if j == 0 {
                        break;
                    }
                    j -= 1;
                    if !(i <= j && lt(&rp, &a[j])) {
                        break;
                    }
                }
                if j <= i {
                    break;
                }
                a.swap(i, j);
            }
            let i = i.min(n - 1);
            a.swap(i, t);
            if i - s > t - i {
                if i - s > 16 {
                    stack.push((s, i - 1, d));
                }
                s = if t - i > 16 { i + 1 } else { t };
            } else {
                if t - i > 16 {
                    stack.push((i + 1, t, d));
                }
                t = if i - s > 16 { i - 1 } else { s };
            }
        } else if let Some((l, r, dd)) = stack.pop() {
            s = l;
            t = r;
            d = dd;
        } else {
            insertsort(a, 0, n, &mut lt);
            return;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tiny deterministic generator for the tests.
    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        *seed >> 33
    }

    #[test]
    fn mergesort_is_stable_and_sorted() {
        let mut seed = 7;
        for n in [0usize, 1, 2, 3, 5, 8, 17, 64, 100, 1000] {
            let mut v: Vec<(u32, usize)> =
                (0..n).map(|i| ((lcg(&mut seed) % 7) as u32, i)).collect();
            let mut want = v.clone();
            want.sort_by_key(|x| x.0); // a stable reference
            ks_mergesort(&mut v, |a, b| a.0 < b.0);
            assert_eq!(v, want, "n={n}");
        }
    }

    /// Any number of threads gives the serial result, also with comparators that contradict
    /// themselves (NaN, and one that is not transitive at all).
    #[test]
    fn mergesort_with_threads_is_mergesort() {
        let mut seed = 11;
        for n in [0usize, 1, 2, 1023, 1024, 1025, 2048, 5000, 16_384, 20_001] {
            for threads in [0, 1, 2, 3, 4, 7, 11, 64] {
                let v: Vec<(u32, usize)> = (0..n)
                    .map(|i| ((lcg(&mut seed) % 1000) as u32, i))
                    .collect();
                let nan: Vec<f64> = v
                    .iter()
                    .map(|x| f64::from(x.0) / f64::from(u8::from(x.0 % 9 != 0)))
                    .map(|x| if x.is_finite() { x } else { f64::NAN })
                    .collect();
                let ctx = format!("n {n}, threads {threads}");
                let (mut a, mut b) = (v.clone(), v.clone());
                ks_mergesort(&mut a, |x, y| x.0 < y.0);
                ks_mergesort_threads(&mut b, threads, |x, y| x.0 < y.0);
                assert_eq!(a, b, "{ctx}");
                let odd = |x: &(u32, usize), y: &(u32, usize)| (x.0 * 7 + y.0 * 3) % 5 < 2;
                let (mut a, mut b) = (v.clone(), v);
                ks_mergesort(&mut a, odd);
                ks_mergesort_threads(&mut b, threads, odd);
                assert_eq!(a, b, "{ctx}, no order");
                let (mut a, mut b) = (nan.clone(), nan);
                ks_mergesort(&mut a, |x, y| x < y);
                ks_mergesort_threads(&mut b, threads, |x, y| x < y);
                let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&a), bits(&b), "{ctx}, NaN");
            }
        }
    }

    /// The comparison sequence matters for a comparator that is not a strict weak order:
    /// with "NaN is never less", C's merge passes leave NaNs where they meet the merge.
    #[test]
    fn mergesort_keeps_cs_order_with_nan() {
        let mut v = [3.0, f64::NAN, 1.0, 2.0, f64::NAN, 0.5];
        ks_mergesort(&mut v, |a: &f64, b: &f64| a < b);
        // pairs: (3,NaN) -> 3,NaN ; (1,2) -> 1,2 ; (NaN,0.5) -> NaN,0.5
        // width 2: [3,NaN]+[1,2] -> 1,2,3,NaN ; [NaN,0.5] alone
        // width 4: [1,2,3,NaN]+[NaN,0.5] -> NaN never less: 1,2,3,NaN,NaN,0.5
        let got: Vec<String> = v.iter().map(|x| format!("{x}")).collect();
        assert_eq!(got, ["1", "2", "3", "NaN", "NaN", "0.5"]);
    }

    #[test]
    fn heap_pops_in_order() {
        let mut seed = 11;
        let mut v: Vec<u64> = (0..200).map(|_| lcg(&mut seed) % 50).collect();
        let mut want = v.clone();
        want.sort_unstable();
        let mut lt = |a: &u64, b: &u64| a < b;
        ks_heapmake(&mut v, &mut lt);
        ks_heapsort(&mut v, &mut lt);
        assert_eq!(v, want);
    }

    #[test]
    fn heapadjust_keeps_a_min_heap_with_a_reversed_comparator() {
        // bam_sort.c uses heap_lt(a, b) = "a > b": the root is the smallest
        let mut v = vec![5u32, 3, 9, 1, 7, 2];
        let mut gt = |a: &u32, b: &u32| a > b;
        ks_heapmake(&mut v, &mut gt);
        // the merge loop: take the root, replace it by an "empty" entry that sinks, adjust
        let n = v.len();
        let mut out = Vec::new();
        while v[0] != u32::MAX {
            out.push(v[0]);
            v[0] = u32::MAX;
            ks_heapadjust(0, n, &mut v, &mut gt);
        }
        assert_eq!(out, [1, 2, 3, 5, 7, 9]);
    }

    #[test]
    fn introsort_sorts() {
        let mut seed = 3;
        for n in [0usize, 1, 2, 3, 16, 17, 40, 500, 5000] {
            let mut v: Vec<u64> = (0..n).map(|_| lcg(&mut seed) % 97).collect();
            let mut want = v.clone();
            want.sort_unstable();
            ks_introsort(&mut v, |a, b| a < b);
            assert_eq!(v, want, "n={n}");
        }
        // already sorted and all equal (the depth fallback to combsort)
        let mut v: Vec<u64> = (0..3000).collect();
        ks_introsort(&mut v, |a, b| a < b);
        assert!(v.windows(2).all(|w| w[0] <= w[1]));
        let mut v = vec![4u64; 3000];
        ks_introsort(&mut v, |a, b| a < b);
        assert!(v.iter().all(|&x| x == 4));
    }
}
