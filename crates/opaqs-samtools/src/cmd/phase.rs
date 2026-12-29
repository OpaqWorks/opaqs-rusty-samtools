//! `samtools phase` (phase.c): two-haplotype phasing of heterozygous sites, optionally
//! writing the reads into one BAM per haplotype and one for chimeras.
use crate::Io;
use crate::cmd::bam_sort::{add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::bam_split::format_extension;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno, zeros};
use opaqs_hts::cnum::{atoi, c_int};
use opaqs_hts::errmod::Errmod;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::khash::KhMap;
use opaqs_hts::kseq::{GzFile, KLines};
use opaqs_hts::ksort::ks_introsort;
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::pileup::{Plp, PlpSource};
use opaqs_hts::rand48::Rand48;
use opaqs_hts::realn::SEQ_NT16_INT;
use opaqs_hts::record::{BAM_FDUP, BAM_FQCFAIL, BAM_FREVERSE, BAM_FSECONDARY, BAM_FUNMAP, Bam1};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::io::{Read, Write};

const MAX_VARS: usize = 256;
const FLIP_PENALTY: u32 = 2;
const FLIP_THRES: i32 = 4;
const MASK_THRES: i32 = 3;

const FLAG_FIX_CHIMERA: i32 = 0x1;
const FLAG_LIST_EXCL: i32 = 0x4;
const FLAG_DROP_AMBI: i32 = 0x8;

/// `frag_t` (the bit fields as plain numbers; every value C stores fits their width).
#[derive(Clone)]
#[allow(clippy::struct_excessive_bools)]
struct Frag {
    seq: [i8; MAX_VARS],
    vpos: i32,
    beg: i32,
    vlen: i32,
    single: bool,
    flip: bool,
    phase: i32,
    phased: bool,
    ambig: bool,
    inn: i32,
    out: i32,
}

impl Default for Frag {
    fn default() -> Self {
        Self {
            seq: [0; MAX_VARS],
            vpos: 0,
            beg: 0,
            vlen: 0,
            single: false,
            flip: false,
            phase: 0,
            phased: false,
            ambig: false,
            inn: 0,
            out: 0,
        }
    }
}

type NSeq = KhMap<u64, Frag>;

/// `X31_hash_string` of phase.c: 64 bits, over C's signed `char`.
fn x31_hash_string(s: &[u8]) -> u64 {
    let c = |b: u8| i64::from(b as i8) as u64;
    let s = &s[..s.iter().position(|&b| b == 0).unwrap_or(s.len())];
    let Some((&first, rest)) = s.split_first() else {
        return 0;
    };
    let mut h = c(first);
    if h != 0 {
        for &b in rest {
            h = (h << 5).wrapping_sub(h).wrapping_add(c(b));
        }
    }
    h
}

/// The reader (`readaln`) and the alignment queue of `phaseg_t`.
struct Reader<'a> {
    fp: HtsFile<'a>,
    hdr: SamHdr,
    keep: bool,
    queue: Vec<Bam1>,
}

impl PlpSource for Reader<'_> {
    type Ctx = ();
    type Cd = ();

    fn read(&mut self, (): &mut (), b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        loop {
            let ret = self.fp.read1(&mut self.hdr, b, log);
            if ret < 0 {
                return ret;
            }
            if b.core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP) != 0 {
                continue;
            }
            if self.keep {
                self.queue.push(b.clone());
            }
            return ret;
        }
    }
}

/// The outputs of `-b`.
struct Outs<'a> {
    name: [String; 3],
    out: [Option<SamOut<'a>>; 3],
    hdr: [SamHdr; 3],
}

/// `phaseg_t` without the reader.
struct G<'a> {
    flag: i32,
    k: i32,
    vpos_shift: i32,
    outs: Option<Outs<'a>>,
}

fn count1(l: usize, seq: &[u8], cnt: &mut [i32]) {
    if seq[l - 1] == 0 {
        return; // do nothing is the last base is ambiguous
    }
    #[allow(clippy::naive_bytecount)]
    let n_ambi = seq[..l].iter().filter(|&&c| c == 0).count();
    if l - n_ambi <= 1 {
        return; // only one SNP
    }
    for x in 0..1u32 << n_ambi {
        let mut j = 0;
        let mut z: u32 = 0;
        for &s in &seq[..l] {
            let c = if s != 0 {
                u32::from(s) - 1
            } else {
                let c = x >> j & 1;
                j += 1;
                c
            };
            z = z << 1 | c;
        }
        cnt[z as usize] += 1;
    }
}

/// `count_all(l, vpos, hash)`; `None` after the message.
fn count_all(
    out: &mut dyn Write,
    log: &mut Log<'_>,
    l: i32,
    vpos: i32,
    hash: &mut NSeq,
) -> Option<Vec<Vec<i32>>> {
    let lu = l as usize;
    let cnt_sz = 1usize << lu;
    let fail = |out: &mut dyn Write, log: &mut Log<'_>| {
        print_error_errno(
            out,
            log.err(),
            "phase",
            b"Couldn't allocate memory for counts",
            Some(Errno::NoMem),
        );
        None
    };
    let mut cnt: Vec<Vec<i32>> = Vec::new();
    if cnt.try_reserve_exact(vpos as usize).is_err() {
        return fail(out, log);
    }
    for _ in 0..vpos {
        let mut v: Vec<i32> = Vec::new();
        if v.try_reserve_exact(cnt_sz).is_err() {
            return fail(out, log);
        }
        v.resize(cnt_sz, 0);
        cnt.push(v);
    }
    let mut seq = vec![0u8; lu];
    for k in 0..hash.end() {
        if !hash.exist(k) {
            continue;
        }
        let f = hash.val_mut(k);
        if f.vpos >= vpos || f.single {
            continue; // out of region; or singleton
        }
        if f.vlen == 1 {
            // such reads should be flagged as deleted previously if everything is right
            f.single = true;
            continue;
        }
        for j in 1..f.vlen {
            for i in 0..l {
                seq[i as usize] = if j < l - 1 - i {
                    0
                } else {
                    f.seq[(j - (l - 1 - i)) as usize] as u8
                };
            }
            count1(lu, &seq, &mut cnt[(f.vpos + j) as usize]);
        }
    }
    Some(cnt)
}

/// `dynaprog(l, vpos, w)`: the path; `None` when there is no room (2^(l-1) numbers, and as many
/// bytes for each site).
fn dynaprog(l: i32, vpos: i32, w: &[Vec<i32>]) -> Option<Vec<i8>> {
    let z: u32 = 1u32 << (l - 1);
    let mask: u32 = (1u32 << l).wrapping_sub(1);
    let mut f = [zeros::<i32>(z as usize)?, zeros::<i32>(z as usize)?];
    let mut b: Vec<Vec<i8>> = Vec::with_capacity(vpos as usize);
    let (mut prev, mut curr) = (0usize, 1usize);
    // fill the backtrack matrix
    for wi in w.iter().take(vpos as usize) {
        let mut bi = zeros::<i8>(z as usize)?;
        for x in 0..z {
            // x0 is the smaller
            let xc = !x & mask;
            let y0 = x >> 1;
            let y1 = xc >> 1;
            let c0 = f[prev][y0 as usize]
                .wrapping_add(wi[x as usize])
                .wrapping_add(wi[xc as usize]);
            let c1 = f[prev][y1 as usize]
                .wrapping_add(wi[x as usize])
                .wrapping_add(wi[xc as usize]);
            if c0 > c1 {
                bi[x as usize] = 0;
                f[curr][x as usize] = c0;
            } else {
                bi[x as usize] = 1;
                f[curr][x as usize] = c1;
            }
        }
        b.push(bi);
        std::mem::swap(&mut prev, &mut curr);
    }
    // backtrack
    let mut h = vec![0i8; vpos as usize];
    let (mut max, mut max_x) = (0i32, 0u32);
    for x in 0..z {
        if f[prev][x as usize] > max {
            max = f[prev][x as usize];
            max_x = x;
        }
    }
    let mut which = false;
    let mut x = max_x;
    for i in (0..vpos as usize).rev() {
        h[i] = if which { (!x & 1) as i8 } else { (x & 1) as i8 };
        let bx = b[i][x as usize] != 0;
        which = if bx { !which } else { which };
        x = if bx { (!x & mask) >> 1 } else { x >> 1 };
    }
    Some(h)
}

/// `fragphase(vpos, path, hash, flip)`: the counts per site.
fn fragphase(vpos: i32, path: &[i8], hash: &mut NSeq, flip: bool) -> Vec<u64> {
    let mut pcnt = vec![0u64; vpos as usize];
    let mut left: Vec<u32> = Vec::new();
    let mut rght: Vec<u32> = Vec::new();
    for k in 0..hash.end() {
        if !hash.exist(k) {
            continue;
        }
        let f = hash.val_mut(k);
        if f.vpos >= vpos {
            continue;
        }
        let pth = |i: i32| i32::from(path[(f.vpos + i) as usize]);
        // get the phase
        let mut c = [0i32; 2];
        for i in 0..f.vlen {
            let s = i32::from(f.seq[i as usize]);
            if s == 0 {
                continue;
            }
            c[usize::from(s != pth(i) + 1)] += 1;
        }
        f.phase = i32::from(c[0] <= c[1]);
        f.inn = c[f.phase as usize] & 0xffff;
        f.out = c[(1 - f.phase) as usize] & 0xffff;
        f.phased = f.inn != f.out;
        f.ambig = f.inn != 0 && f.out != 0 && f.out < 3 && f.inn <= f.out + 1;
        // fix chimera
        f.flip = false;
        if flip && c[0] >= 3 && c[1] >= 3 {
            let vl = f.vlen as usize;
            if left.len() < vl {
                left.resize(vl, 0);
                rght.resize(vl, 0);
            }
            let phase = f.phase;
            let code = |s: i8| {
                if phase != 0 {
                    2 - i32::from(s)
                } else {
                    i32::from(s) - 1
                }
            };
            let mut sum = [0u32; 2];
            for i in 0..vl {
                if f.seq[i] != 0 {
                    sum[usize::from(code(f.seq[i]) != pth(i as i32))] += 1;
                }
                left[i] = sum[1] << 16 | sum[0];
            }
            let mut sum = [0u32; 2];
            for i in (0..vl).rev() {
                if f.seq[i] != 0 {
                    sum[usize::from(code(f.seq[i]) != pth(i as i32))] += 1;
                }
                rght[i] = sum[1] << 16 | sum[0];
            }
            // find the best flip point
            let (mut m, mut mi, mut md) = (0i32, -1i32, -1i32);
            for i in 0..vl.saturating_sub(1) {
                let a0 = (left[i] & 0xffff)
                    .wrapping_add(rght[i + 1] >> 16 & 0xffff)
                    .wrapping_sub((rght[i + 1] & 0xffff).wrapping_mul(FLIP_PENALTY))
                    as i32;
                let a1 = (left[i] >> 16 & 0xffff)
                    .wrapping_add(rght[i + 1] & 0xffff)
                    .wrapping_sub((rght[i + 1] >> 16 & 0xffff).wrapping_mul(FLIP_PENALTY))
                    as i32;
                if a0 > a1 {
                    if a0 > m {
                        m = a0;
                        md = 0;
                        mi = i as i32;
                    }
                } else if a1 > m {
                    m = a1;
                    md = 1;
                    mi = i as i32;
                }
            }
            if m - c[0] >= FLIP_THRES && m - c[1] >= FLIP_THRES {
                // then flip
                f.flip = true;
                let range = if md == 0 {
                    (mi + 1) as usize..vl // flip the tail
                } else {
                    0..(mi + 1) as usize // flip the head
                };
                for i in range {
                    if f.seq[i] == 1 {
                        f.seq[i] = 2;
                    } else if f.seq[i] == 2 {
                        f.seq[i] = 1;
                    }
                }
            }
        }
        // update pcnt[]
        if !f.single {
            for i in 0..f.vlen {
                let s = f.seq[i as usize];
                if s == 0 {
                    continue;
                }
                let c = if f.phase != 0 {
                    2 - i32::from(s)
                } else {
                    i32::from(s) - 1
                };
                let at = (f.vpos + i) as usize;
                let add: u64 = match (c == pth(i), f.phase == 0) {
                    (true, true) => 1,
                    (true, false) => 1 << 32,
                    (false, true) => 1 << 16,
                    (false, false) => 1 << 48,
                };
                pcnt[at] = pcnt[at].wrapping_add(add);
            }
        }
    }
    pcnt
}

/// `genmask(vpos, pcnt, &n)`.
fn genmask(vpos: i32, pcnt: &[u64]) -> Vec<u64> {
    let mut list = Vec::new();
    let (mut max, mut max_i, mut beg, mut score) = (0i32, -1i32, 0i32, 0i32);
    let mut i = 0i32;
    while i < vpos {
        let x = pcnt[i as usize];
        let c = [
            (x & 0xffff) as i32,
            (x >> 16 & 0xffff) as i32,
            (x >> 32 & 0xffff) as i32,
            (x >> 48 & 0xffff) as i32,
        ];
        let pre = score;
        let mut s = if c[1] + c[3] == 0 {
            -(c[0] + c[2])
        } else {
            c[1] + c[3] - 1
        };
        if c[3] > c[2] {
            s += c[3] - c[2];
        }
        if c[1] > c[0] {
            s += c[1] - c[0];
        }
        score += s;
        if score < 0 {
            score = 0;
        }
        if pre == 0 && score > 0 {
            beg = i; // change from zero to non-zero
        }
        if (i == vpos - 1 || score == 0) && max >= MASK_THRES {
            list.push((beg as u64) << 32 | (i64::from(max_i) as u64));
            i = max_i; // reset i to max_i
            score = 0;
        } else if score > max {
            max = score;
            max_i = i;
        }
        if score == 0 {
            max = 0;
        }
        i += 1;
    }
    list
}

/// `clean_seqs(vpos, hash)`: true if an element has its vpos >= vpos.
fn clean_seqs(vpos: i32, hash: &mut NSeq) -> bool {
    let mut ret = false;
    for k in 0..hash.end() {
        if !hash.exist(k) {
            continue;
        }
        let f = hash.val_mut(k);
        if f.vpos >= vpos {
            ret = true;
            continue;
        }
        let vl = f.vlen as usize;
        let beg = f.seq[..vl].iter().position(|&c| c != 0).unwrap_or(vl);
        let end = f.seq[..vl]
            .iter()
            .rposition(|&c| c != 0)
            .map_or(0, |i| i + 1);
        if end as i64 - beg as i64 <= 0 {
            hash.del(k);
        } else {
            if beg != 0 {
                f.seq.copy_within(beg..end, 0);
            }
            f.vpos += beg as i32;
            f.vlen = (end - beg) as i32;
            f.single = f.vlen == 1;
        }
    }
    ret
}

/// `dump_aln(g, min_pos, hash)`.
fn dump_aln(
    g: &mut G<'_>,
    queue: &mut Vec<Bam1>,
    min_pos: i32,
    hash: &NSeq,
    rng: &mut Rand48,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> i32 {
    let drop_ambi = g.flag & FLAG_DROP_AMBI != 0;
    let is_flip = rng.drand48() < 0.5;
    let mut i = 0;
    while i < queue.len() {
        let b = &mut queue[i];
        let key = x31_hash_string(b.qname());
        let end = b.endpos() as i32;
        if end > min_pos {
            break;
        }
        let k = hash.get_key(&key);
        let mut which;
        if k == hash.end() {
            which = 3;
        } else {
            let f = hash.val(k);
            if f.ambig {
                which = if drop_ambi { 2 } else { 3 };
            } else if f.phased && f.flip {
                which = 2;
            } else if !f.phased {
                which = 3;
            } else {
                // phased and not flipped
                which = f.phase;
                let _ = b.aux_append(b"ZP", b'A', b"Y");
            }
            if which < 2 && is_flip {
                which = 1 - which; // increase the randomness
            }
        }
        if which == 3 {
            which = i32::from(rng.drand48() < 0.5);
        }
        if let Some(o) = g.outs.as_mut() {
            let w = which as usize;
            let r = match o.out[w].as_mut() {
                Some(f) => f.write1(&o.hdr[w], b, log),
                None => Ok(()),
            };
            if let Err(e) = r {
                print_error_errno(
                    out,
                    log.err(),
                    "phase",
                    format!("error writing to '{}'", o.name[w]).as_bytes(),
                    e,
                );
                queue.drain(..i);
                return -1;
            }
        }
        i += 1;
    }
    queue.drain(..i);
    0
}

/// One `printf`: the line out, the buffer emptied.
fn put(out: &mut dyn Write, line: &mut Vec<u8>) {
    let _ = out.write_all(line);
    line.clear();
}

/// The site code of `cns[i]`.
fn ch(x: u64) -> u8 {
    b"ACGTX"[(x & 3) as usize]
}

/// `phase(g, chr, vpos, cns, hash)`: -1 on failure.
#[allow(clippy::too_many_arguments)]
fn phase(
    g: &mut G<'_>,
    queue: &mut Vec<Bam1>,
    chr: &[u8],
    vpos: i32,
    cns: &[u64],
    hash: &mut NSeq,
    rng: &mut Rand48,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> i32 {
    if vpos == 0 {
        return 0;
    }
    let p1 = |x: u64| ((x >> 32) as i32).wrapping_add(1);
    let i = clean_seqs(vpos, hash); // true if hash has an element with its vpos >= vpos
    let min_pos = if i {
        (cns[vpos as usize] >> 32) as i32
    } else {
        0x7fff_ffff
    };
    let mut line: Vec<u8> = Vec::new();
    if vpos == 1 {
        line.extend_from_slice(b"PS\t");
        line.extend_from_slice(chr);
        line.extend_from_slice(format!("\t{}\t{}\n", p1(cns[0]), p1(cns[0])).as_bytes());
        put(out, &mut line);
        line.extend_from_slice(b"M0\t");
        line.extend_from_slice(chr);
        line.extend_from_slice(format!("\t{}\t{}\t", p1(cns[0]), p1(cns[0])).as_bytes());
        line.push(ch(cns[0]));
        line.push(b'\t');
        line.push(ch(cns[0] >> 16));
        line.extend_from_slice(
            format!("\t{}\t0\t0\t0\t0\n//\n", g.vpos_shift.wrapping_add(1)).as_bytes(),
        );
        put(out, &mut line);
        for k in 0..hash.end() {
            if !hash.exist(k) {
                continue;
            }
            let f = hash.val_mut(k);
            if f.vpos != 0 {
                continue;
            }
            f.flip = false;
            if f.seq[0] == 0 {
                f.phased = false;
            } else {
                f.phased = true;
                f.phase = i32::from(f.seq[0]) - 1;
            }
        }
        if dump_aln(g, queue, min_pos, hash, rng, out, log) < 0 {
            return -1;
        }
        g.vpos_shift += 1;
        return 1;
    }
    // phase
    line.extend_from_slice(b"PS\t");
    line.extend_from_slice(chr);
    line.extend_from_slice(
        format!("\t{}\t{}\n", p1(cns[0]), p1(cns[(vpos - 1) as usize])).as_bytes(),
    );
    put(out, &mut line);
    let mut sitemask = vec![0u8; vpos as usize];
    if !(1..=31).contains(&g.k) {
        // count_all and dynaprog shift by k and by k-1 (ledger D4)
        log.error(
            "phase",
            format!(
                "block length -k {} is outside 1-31 (samtools 1.25 shifts a number by more \
                 than its width or by a negative count here); refused",
                g.k
            ),
        );
        return -1;
    }
    let Some(cnt) = count_all(out, log, g.k, vpos, hash) else {
        return -1;
    };
    let Some(path) = dynaprog(g.k, vpos, &cnt) else {
        print_error_errno(
            out,
            log.err(),
            "phase",
            b"Dynamic programming failed",
            Some(Errno::NoMem),
        );
        return -1;
    };
    drop(cnt);
    let mut pcnt = fragphase(vpos, &path, hash, false); // do not fix chimeras when masking
    let mask = genmask(vpos, &pcnt);
    let mut regmask: Vec<u64> = Vec::with_capacity(mask.len());
    for &m in &mask {
        regmask.push(cns[(m >> 32) as usize] >> 32 << 32 | cns[(m as u32) as usize] >> 32);
        let mut j = (m >> 32) as i32;
        while j <= m as i32 {
            sitemask[j as usize] = 1;
            j += 1;
        }
    }
    if g.flag & FLAG_FIX_CHIMERA != 0 {
        pcnt = fragphase(vpos, &path, hash, true);
    }
    for &r in &regmask {
        line.extend_from_slice(b"FL\t");
        line.extend_from_slice(chr);
        line.extend_from_slice(
            format!(
                "\t{}\t{}\n",
                ((r >> 32) as i32).wrapping_add(1),
                (r as i32).wrapping_add(1)
            )
            .as_bytes(),
        );
        put(out, &mut line);
    }
    for i in 0..vpos as usize {
        let x = pcnt[i];
        let c0 = if (cns[i] & 0xffff) >> 2 == 0 {
            4
        } else {
            cns[i] & 3
        };
        let c1 = if (cns[i] >> 16 & 0xffff) >> 2 == 0 {
            4
        } else {
            cns[i] >> 16 & 3
        };
        let c = [c0, c1];
        let p = path[i] as u8;
        line.extend_from_slice(format!("M{}\t", sitemask[i] + 1).as_bytes());
        line.extend_from_slice(chr);
        line.extend_from_slice(format!("\t{}\t{}\t", p1(cns[0]), p1(cns[i])).as_bytes());
        line.push(b"ACGTX"[c[usize::from(p)] as usize]);
        line.push(b'\t');
        line.push(b"ACGTX"[c[usize::from(1u8.wrapping_sub(p))] as usize]);
        line.extend_from_slice(
            format!(
                "\t{}\t{}\t{}\t{}\t{}\n",
                (i as i32).wrapping_add(g.vpos_shift).wrapping_add(1),
                (x & 0xffff) as i32,
                (x >> 16 & 0xffff) as i32,
                (x >> 32 & 0xffff) as i32,
                (x >> 48 & 0xffff) as i32
            )
            .as_bytes(),
        );
        put(out, &mut line);
    }
    let mut seqs: Vec<u32> = (0..hash.end())
        .filter(|&k| hash.exist(k) && hash.val(k).vpos < vpos && !hash.val(k).single)
        .collect();
    ks_introsort(&mut seqs, |&a, &b| hash.val(a).vpos < hash.val(b).vpos);
    for &k in &seqs {
        let f = hash.val(k);
        line.extend_from_slice(b"EV\t0\t");
        line.extend_from_slice(chr);
        line.extend_from_slice(
            format!(
                "\t{}\t40\t{}M\t*\t0\t0\t",
                f.vpos.wrapping_add(1).wrapping_add(g.vpos_shift),
                f.vlen
            )
            .as_bytes(),
        );
        for j in 0..f.vlen as usize {
            let c = cns[f.vpos as usize + j] as u32;
            if f.seq[j] == 0 {
                line.push(b'N');
            } else {
                line.push(b"ACGT"[if f.seq[j] == 1 { c & 3 } else { c >> 16 & 3 } as usize]);
            }
        }
        line.extend_from_slice(
            format!(
                "\t*\tYP:i:{}\tYF:i:{}\tYI:i:{}\tYO:i:{}\tYS:i:{}\n",
                f.phase,
                i32::from(f.flip),
                f.inn,
                f.out,
                f.beg.wrapping_add(1)
            )
            .as_bytes(),
        );
        put(out, &mut line);
    }
    line.extend_from_slice(b"//\n");
    put(out, &mut line);
    let _ = out.flush();
    g.vpos_shift += vpos;
    if dump_aln(g, queue, min_pos, hash, rng, out, log) < 0 {
        return -1;
    }
    vpos
}

/// `update_vpos(vpos, hash)`.
fn update_vpos(vpos: i32, hash: &mut NSeq) {
    for k in 0..hash.end() {
        if !hash.exist(k) {
            continue;
        }
        if hash.val(k).vpos < vpos {
            hash.del(k);
        } else {
            hash.val_mut(k).vpos -= vpos;
        }
    }
}

/// A directory "opened" as Linux opens it: the first read fails with `EISDIR`.
struct DirReader;

impl Read for DirReader {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        Err(std::io::Error::other("Is a directory"))
    }
}

/// `loadpos(fn, h)`: `None` after the message.
fn loadpos(
    fname: &str,
    h: &mut SamHdr,
    stdin: Option<std::fs::File>,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> Option<KhMap<u64, ()>> {
    let src: Box<dyn Read> = if fname == "-" {
        match stdin {
            Some(f) => Box::new(f),
            None => Box::new(std::io::empty()),
        }
    } else if std::fs::metadata(fname).is_ok_and(|m| m.is_dir()) {
        Box::new(DirReader)
    } else {
        match opaqs_hts::hfile::open_file(std::path::Path::new(fname)) {
            Ok(f) => Box::new(f),
            Err(e) => {
                print_error_errno(
                    out,
                    log.err(),
                    "phase",
                    format!("Couldn't open site file '{fname}'").as_bytes(),
                    Some(e),
                );
                return None;
            }
        }
    };
    let mut ks = KLines::new(GzFile::new(src), 16384);
    let mut hash: KhMap<u64, ()> = KhMap::new();
    let mut s: Vec<u8> = Vec::new();
    let mut dret = 0;
    let mut r;
    loop {
        r = ks.getword(&mut s, &mut dret);
        if r < 0 {
            break;
        }
        let name = s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())].to_vec();
        let tid = h.name2tid(&name, log);
        if tid >= 0 && dret != i32::from(b'\n') {
            r = ks.getword(&mut s, &mut dret);
            if r >= 0 {
                let x = (tid as u64) << 32 | (i64::from(atoi(&s).wrapping_sub(1)) as u64);
                if hash.put_key(x).is_err() {
                    break;
                }
            } else {
                break;
            }
        }
        if dret != i32::from(b'\n') {
            loop {
                dret = ks.getc();
                if dret <= 0 || dret == i32::from(b'\n') {
                    break;
                }
            }
        }
        if dret < 0 {
            r = i64::from(dret);
            break;
        }
    }
    // ledger D17: gzip data that ends inside a member is the end of the list in C
    if r < -1 || ks.file().damaged() {
        let e = ks.file().errno;
        print_error_errno(
            out,
            log.err(),
            "phase",
            format!(
                "Failed to read \"{}\"",
                if fname == "-" { "stdin" } else { fname }
            )
            .as_bytes(),
            e,
        );
        return None;
    }
    Some(hash)
}

/// `gl2cns(q)`.
fn gl2cns(q: &[f32; 16]) -> i32 {
    let (mut min, mut min2) = (1e30f32, 1e30f32);
    let mut min_ij: i32 = -1;
    for i in 0..4 {
        for j in i..4 {
            let v = q[i << 2 | j];
            if v < min {
                min_ij = (i << 2 | j) as i32;
                min2 = min;
                min = v;
            } else if v < min2 {
                min2 = v;
            }
        }
    }
    if (min_ij >> 2 & 3) == (min_ij & 3) {
        0
    } else {
        1 << 18
            | (min_ij >> 2 & 3) << 16
            | (min_ij & 3)
            | c_int(f64::from(min2 - min) + 0.499).wrapping_shl(2)
    }
}

/// The name of an output: `PREFIX.MIDDLE.EXTENSION`.
fn output_name(pre: &str, middle: &str, ga: &GlobalArgs) -> String {
    let ext = format_extension(&ga.out.format).unwrap_or("unknown");
    format!("{pre}.{middle}.{ext}")
}

/// `start_output(g, c, middle, fmt)`.
#[allow(
    clippy::result_large_err,
    clippy::too_many_arguments,
    clippy::type_complexity
)]
fn start_output<'a>(
    pre: &str,
    middle: &str,
    ga: &GlobalArgs,
    hdr: &SamHdr,
    arg_list: Option<&str>,
    no_pg: bool,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> Result<(String, SamOut<'a>, SamHdr), Option<(String, SamOut<'a>, SamHdr)>> {
    let name = output_name(pre, middle, ga);
    let fmt = out_fmt_of(ga);
    let cap = crate::util::stdout_hfile_capacity();
    let mut f = match SamOut::open(&name, "wb", &fmt, None, cap, log) {
        Ok(f) => f,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            print_error_errno(
                out,
                log.err(),
                "phase",
                format!("Failed to open output file '{name}'").as_bytes(),
                e,
            );
            return Err(None);
        }
    };
    let mut h = hdr.clone();
    if add_pg_line(&mut h, arg_list, no_pg, log).is_err() {
        print_error(out, log.err(), "phase", b"failed to add PG line to header");
        return Err(Some((name, f, h)));
    }
    if let Err(e) = f.hdr_write_log(&h, log) {
        print_error_errno(
            out,
            log.err(),
            "phase",
            format!("Failed to write header for '{name}'").as_bytes(),
            e,
        );
        return Err(Some((name, f, h)));
    }
    Ok((name, f, h))
}

fn usage(err: &mut dyn Write, k: i32, min_var_lod: i32, min_base_q: i32, max_depth: i32) {
    let _ = write!(
        err,
        "\nUsage:   samtools phase [options] <in.bam>\n\n\
Options: -k INT    block length [{k}]\n\
\x20        -b STR    prefix of BAMs to output [null]\n\
\x20        -q INT    min het phred-LOD [{min_var_lod}]\n\
\x20        -Q, --min-BQ INT\n\
\x20                  min base quality in het calling [{min_base_q}]\n\
\x20        -D INT    max read depth [{max_depth}]\n\
\x20        -F        do not attempt to fix chimeras\n\
\x20        -A        drop reads with ambiguous phase\n\
\x20        --no-PG   do not add a PG line\n\
\n"
    );
    sam_global_opt_help(err, "-....--.");
}

/// `main_phase`; `args[0]` is the program, `args[1]` `phase`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let argv = &args[1..];
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut lopts = global_lopts([b'-', 0, 0, 0, 0, b'-']);
    lopts.extend([
        LongOpt::new("min-BQ", HasArg::Required, i32::from(b'Q')),
        LongOpt::new("min-bq", HasArg::Required, i32::from(b'Q')),
        LongOpt::new("no-PG", HasArg::No, 1),
    ]);
    let mut flag = FLAG_FIX_CHIMERA;
    let (mut min_var_lod, mut k, mut min_base_q, mut max_depth) = (37, 13, 13, 256);
    let mut pre: Option<String> = None;
    let mut fn_list: Option<String> = None;
    let mut no_pg = false;
    let mut bad_usage = false;
    let mut g = Getopt::new(argv, "Q:eFq:k:b:l:D:A", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match c {
            0x44 => max_depth = atoi(oas.as_bytes()),   // 'D'
            0x71 => min_var_lod = atoi(oas.as_bytes()), // 'q'
            0x51 => min_base_q = atoi(oas.as_bytes()),  // 'Q'
            0x6b => k = atoi(oas.as_bytes()),           // 'k'
            0x46 => flag &= !FLAG_FIX_CHIMERA,          // 'F'
            0x65 => flag |= FLAG_LIST_EXCL,             // 'e'
            0x41 => flag |= FLAG_DROP_AMBI,             // 'A'
            0x62 => pre = Some(oas),                    // 'b'
            0x6c => fn_list = Some(oas),                // 'l'
            1 => no_pg = true,
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    bad_usage = true;
                }
            }
        }
        if bad_usage {
            break;
        }
    }
    let ops = g.operands().to_vec();
    if bad_usage || ops.is_empty() {
        usage(log.err(), k, min_var_lod, min_base_q, max_depth);
        return 1;
    }
    let permuted = g.argv().to_vec();
    let fname = &ops[0];
    // gzdopen(fileno(stdin)) of `-l -`: fd 0, apart from what the input holds
    let site_stdin = if fn_list.as_deref() == Some("-") {
        io.stdin.try_dup()
    } else {
        None
    };
    let mut fp = match sam_open_in(fname, &ga, io.stdin.reborrow(), &mut log) {
        Ok(f) => f,
        Err(e) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "phase",
                format!("Couldn't open '{fname}'").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let Ok(mut hdr) = fp.hdr_read(&mut log) else {
        let _ = writeln!(
            log.err(),
            "[main_phase] Failed to read header for '{fname}'"
        );
        let _ = fp.close();
        return 1;
    };
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], &permuted));
    let mut set: Option<KhMap<u64, ()>> = None;
    if let Some(l) = &fn_list {
        // read the list of sites to phase
        set = loadpos(l, &mut hdr, site_stdin, io.stdout, &mut log);
        if set.is_none() {
            return 1;
        }
    } else {
        flag &= !FLAG_LIST_EXCL;
    }
    let mut gg = G {
        flag,
        k,
        vpos_shift: 0,
        outs: None,
    };
    if let Some(p) = &pre {
        // open BAMs to write
        if ga.out.format.is_empty() {
            ga.out.format = "bam".into(); // default via "wb"
        }
        // ledger D17 (f): an output that is the input would be cut before it is read
        for middle in ["0", "1", "chimera"] {
            let name = output_name(p, middle, &ga);
            if let Some(i) = crate::util::output_is_an_input(&name, [fname.as_str()]) {
                let m = crate::util::output_is_an_input_message(&name, i);
                print_error(io.stdout, log.err(), "phase", &m);
                return 1;
            }
        }
        let mut names: Vec<String> = Vec::new();
        let mut files: Vec<SamOut<'_>> = Vec::new();
        let mut hdrs: Vec<SamHdr> = Vec::new();
        for middle in ["0", "1", "chimera"] {
            match start_output(
                p,
                middle,
                &ga,
                &hdr,
                arg_list.as_deref(),
                no_pg,
                io.stdout,
                &mut log,
            ) {
                Ok((n, f, h)) => {
                    names.push(n);
                    files.push(f);
                    hdrs.push(h);
                }
                Err(_) => return 1,
            }
        }
        let mut fi = files.into_iter();
        let mut hi = hdrs.into_iter();
        gg.outs = Some(Outs {
            name: [names[0].clone(), names[1].clone(), names[2].clone()],
            out: [fi.next(), fi.next(), fi.next()],
            hdr: [
                hi.next().unwrap_or_default(),
                hi.next().unwrap_or_default(),
                hi.next().unwrap_or_default(),
            ],
        });
    }
    let mut plp = Plp::new(Reader {
        fp,
        hdr,
        keep: pre.is_some(),
        queue: Vec::new(),
    });
    let mut status = 1;
    let mut seqs: NSeq = KhMap::new();
    let em = Errmod::new(1. - 0.83);
    let mut rng = Rand48::default();
    'out: {
        if max_depth < 0 {
            // calloc(max_depth, 2) of a negative count
            print_error_errno(
                io.stdout,
                log.err(),
                "phase",
                b"Couldn't start",
                Some(Errno::NoMem),
            );
            break 'out;
        }
        let _ = io.stdout.write_all(
            b"CC\n\
CC\tDescriptions:\nCC\n\
CC\t  CC      comments\n\
CC\t  PS      start of a phase set\n\
CC\t  FL      filtered region\n\
CC\t  M[012]  markers; 0 for singletons, 1 for phased and 2 for filtered\n\
CC\t  EV      supporting reads; SAM format\n\
CC\t  //      end of a phase set\nCC\n\
CC\tFormats of PS, FL and M[012] lines (1-based coordinates):\nCC\n\
CC\t  PS  chr  phaseSetStart  phaseSetEnd\n\
CC\t  FL  chr  filterStart    filterEnd\n\
CC\t  M?  chr  PS  pos  allele0  allele1  hetIndex  #supports0  #errors0  #supp1  #err1\n\
CC\nCC\n",
        );
        let _ = io.stdout.flush();
        let mut cns: Vec<u64> = Vec::new();
        let (mut vpos, mut lasttid, mut tid) = (0i32, -1i32, -1i32);
        let mut n;
        let mut bases: Vec<u16> = Vec::new();
        loop {
            let r = plp.auto32(&mut (), &mut log);
            n = r.n;
            if !r.has {
                break;
            }
            tid = r.tid;
            let pos = r.pos as i32;
            if tid < 0 {
                break;
            }
            if tid != lasttid {
                // change of chromosome
                gg.vpos_shift = 0;
                if lasttid >= 0 {
                    let chr = plp.src.hdr.tid2name(lasttid).unwrap_or(b"").to_vec();
                    let q = &mut plp.src.queue;
                    if phase(
                        &mut gg, q, &chr, vpos, &cns, &mut seqs, &mut rng, io.stdout, &mut log,
                    ) < 0
                    {
                        break 'out;
                    }
                    update_vpos(0x7fff_ffff, &mut seqs);
                }
                lasttid = tid;
                vpos = 0;
            }
            let key = (tid as u64) << 32 | (i64::from(pos) as u64);
            let in_set = set.as_ref().is_some_and(|s| s.get_key(&key) != s.end());
            if n > max_depth {
                continue; // do not proceed if the depth is too high
            }
            let ents = plp.entries()[..usize::try_from(n).unwrap_or(0)].to_vec();
            // fill the bases array and check if there is a variant
            bases.clear();
            for p in &ents {
                let b = plp.rec(p.node);
                if p.is_del || p.is_refskip || p.qpos >= b.core.l_qseq {
                    continue;
                }
                let qpos = p.qpos as usize;
                let base_q = i32::from(b.data[b.qual_offset() + qpos]);
                if base_q < min_base_q {
                    continue;
                }
                let byte = b.data[b.seq_offset() + (qpos >> 1)];
                let bb = SEQ_NT16_INT[usize::from((byte >> ((!qpos & 1) << 2)) & 0xf)];
                if bb > 3 {
                    continue;
                }
                let mapq = i32::from(b.core.qual);
                let q = (if base_q < mapq { base_q } else { mapq }).clamp(4, 63);
                let rev = u16::from(b.core.flag & BAM_FREVERSE != 0);
                bases.push((q as u16) << 5 | rev << 4 | u16::from(bb));
            }
            if bases.is_empty() {
                continue;
            }
            let mut q = [0.0f32; 16];
            em.cal(bases.len() as i32, 4, &mut bases, &mut q, &mut rng); // genotype likelihood
            let c = gl2cns(&q); // get the consensus
            // tell if to proceed
            if set.is_some() && (gg.flag & FLAG_LIST_EXCL) != 0 && !in_set {
                continue; // not in the list
            }
            if !in_set && (c & 0xffff) >> 2 < min_var_lod {
                continue; // not a variant
            }
            // add the variant
            if vpos as usize == cns.len() {
                let m = if cns.is_empty() { 128 } else { cns.len() << 1 };
                cns.resize(m, 0);
            }
            let cv = (i64::from(pos) as u64) << 32 | (i64::from(c) as u64);
            cns[vpos as usize] = cv;
            let mut dophase = true;
            for p in &ents {
                let b = plp.rec(p.node);
                if p.is_del || p.is_refskip {
                    continue;
                }
                if b.core.qual == 0 {
                    continue;
                }
                // get the base code
                if p.qpos >= b.core.l_qseq {
                    // phase.c:895 reads the base without the check of line 857. With tags the
                    // bytes are inside the record, and C counts them as a base for one of the
                    // haplotypes, exit status 0; without tags they are outside (ledger D4, D17)
                    let mut m = b"Read ".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(
                        b": it has no SEQ (samtools 1.25 takes the bytes behind it for a base \
                          here); refused",
                    );
                    log.error("main_phase", m);
                    break 'out;
                }
                let qpos = p.qpos as usize;
                let byte = b.data[b.seq_offset() + (qpos >> 1)];
                let mut c =
                    u64::from(SEQ_NT16_INT[usize::from((byte >> ((!qpos & 1) << 2)) & 0xf)]);
                c = if c == (cv & 3) {
                    1
                } else if c == (cv >> 16 & 3) {
                    2
                } else {
                    0
                };
                // write to seqs
                let key = x31_hash_string(b.qname());
                let Ok((kk, tmp)) = seqs.put_key(key) else {
                    print_error_errno(
                        io.stdout,
                        log.err(),
                        "phase",
                        b"Couldn't add hash table entry",
                        Some(Errno::NoMem),
                    );
                    break 'out;
                };
                let f = seqs.val_mut(kk);
                if tmp == 0 {
                    // present in the hash table
                    if i64::from(vpos - f.vpos + 1) < MAX_VARS as i64 {
                        f.vlen = (vpos - f.vpos + 1) & 0xffff;
                        f.seq[(f.vlen - 1) as usize] = c as i8;
                    }
                    dophase = false;
                } else {
                    // absent
                    f.seq = [0; MAX_VARS];
                    f.beg = b.core.pos as i32;
                    f.vpos = vpos;
                    f.vlen = 1;
                    f.seq[0] = c as i8;
                    f.single = false;
                    f.phased = false;
                    f.flip = false;
                    f.ambig = false;
                }
            }
            if dophase {
                let chr = plp.src.hdr.tid2name(tid).unwrap_or(b"").to_vec();
                let q = &mut plp.src.queue;
                if phase(
                    &mut gg, q, &chr, vpos, &cns, &mut seqs, &mut rng, io.stdout, &mut log,
                ) < 0
                {
                    break 'out;
                }
                update_vpos(vpos, &mut seqs);
                cns[0] = cns[vpos as usize];
                vpos = 0;
            }
            vpos += 1;
        }
        if tid >= 0 {
            let chr = plp.src.hdr.tid2name(tid).unwrap_or(b"").to_vec();
            let q = &mut plp.src.queue;
            if phase(
                &mut gg, q, &chr, vpos, &cns, &mut seqs, &mut rng, io.stdout, &mut log,
            ) < 0
            {
                break 'out;
            }
        }
        if n < 0 {
            print_error(
                io.stdout,
                log.err(),
                "phase",
                format!("error reading from '{fname}'").as_bytes(),
            );
            break 'out;
        }
        // ledger D17: C never writes the reads after the last phase set it printed (all of
        // them when there is no het site); they go out as the unphased reads do
        if gg.outs.is_some() && !plp.src.queue.is_empty() {
            let q = &mut plp.src.queue;
            if dump_aln(
                &mut gg,
                q,
                0x7fff_ffff,
                &seqs,
                &mut rng,
                io.stdout,
                &mut log,
            ) < 0
            {
                break 'out;
            }
        }
        status = 0;
    }
    let src = plp.destroy(&mut ());
    let _ = src.fp.close();
    if let Some(o) = gg.outs {
        let mut res = false;
        for (f, name) in o.out.into_iter().zip(o.name.iter()) {
            if let Some(f) = f
                && f.close_log(&mut log) < 0
            {
                let _ = writeln!(log.err(), "[main_phase] error on closing '{name}'");
                res = true;
            }
        }
        if res {
            status = 1;
        }
    }
    status
}
