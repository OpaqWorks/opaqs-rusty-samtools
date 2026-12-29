//! Memory whose size a file names (ledger D15). `vec![0; n]`, `resize` and `with_capacity`
//! end the program when the allocation fails (the shipped build aborts), so a few bytes of
//! a damaged CRAM file could do that. These give the failure back, and the caller goes the
//! way C goes after a failed `malloc`.

/// `n` zero bytes, or `None` when there is no room for them.
pub(crate) fn zeroed(n: usize) -> Option<Vec<u8>> {
    let mut v = Vec::new();
    if !limit::allows(n) || v.try_reserve_exact(n).is_err() {
        return None;
    }
    v.resize(n, 0);
    Some(v)
}

/// `n` zeros of any number type, or `None` when there is no room for them.
pub(crate) fn zeros<T: Copy + Default>(n: usize) -> Option<Vec<T>> {
    let mut v: Vec<T> = Vec::new();
    if !grow(&mut v, n) {
        return None;
    }
    v.resize(n, T::default());
    Some(v)
}

/// A copy of `b` with room for `more` further bytes, or `None`.
pub(crate) fn copy(b: &[u8], more: usize) -> Option<Vec<u8>> {
    let mut v = Vec::new();
    if !limit::allows(b.len()) || v.try_reserve_exact(b.len() + more).is_err() {
        return None;
    }
    v.extend_from_slice(b);
    Some(v)
}

/// Room for `more` further elements in `v`; false when there is none. The vector grows as
/// `push` grows it.
#[inline]
pub(crate) fn grow<T>(v: &mut Vec<T>, more: usize) -> bool {
    if v.capacity() - v.len() >= more {
        return true;
    }
    limit::allows(
        v.len()
            .saturating_add(more)
            .saturating_mul(std::mem::size_of::<T>()),
    ) && v.try_reserve(more).is_ok()
}

#[cfg(not(test))]
mod limit {
    #[inline]
    pub(super) fn allows(_: usize) -> bool {
        true
    }
}

/// In unit tests a thread can say how many bytes one allocation may have: the only way to
/// see a failed allocation without filling the machine's memory.
#[cfg(test)]
pub(crate) mod limit {
    use std::cell::Cell;

    thread_local!(static MOST: Cell<usize> = const { Cell::new(usize::MAX) });

    pub(super) fn allows(n: usize) -> bool {
        n <= MOST.get()
    }

    /// `f` with no allocation of [`super`] over `n` bytes.
    pub(crate) fn with<R>(n: usize, f: impl FnOnce() -> R) -> R {
        MOST.set(n);
        let r = f();
        MOST.set(usize::MAX);
        r
    }
}
