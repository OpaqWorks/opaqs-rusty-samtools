//! Differential tests: the rANS 4x8 (CRAM block method 4), rANS Nx16 (5) and
//! arithmetic (6) codecs of `opaqs_hts::codecs` against the blocks the reference samtools
//! writes.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_codecs -- --ignored --nocapture`.
//!
//! Each case is a SAM text written here (record counts from 1 to 1500, reads of 1 to 300
//! bases, qualities over 1 to 41 symbols or absent, runs, N bases, four name styles, aux
//! tags with integer, text and byte arrays) that the reference writes as CRAM 3.0 or 3.1
//! (`no_ref=1`) with a random profile (fast, normal, small, archive), level, slice size and
//! codec switches. A test-only parser (file definition, container header, block header,
//! ITF8/LTF8, CRCs skipped) takes out every block of method 4, 5 or 6. For each: our
//! decoder must give the declared raw size (CRAM decodes with out=NULL and compares,
//! cram_io.c 1440-1475), and our encoder, given the decoded bytes and one of the orders
//! CRAM asks for (rANS 4x8: 0, 1; Nx16: 0, 1, 64, 9, 128, 129, 192, 193 with SIMD_AUTO;
//! arith: the same without; cram_io.c 1578-1626), must write the reference's bytes. The
//! orders whose flags agree with the stream header are tried first; a block passes when
//! one of them writes it. Stage floors make sure every method and flag form is compared,
//! X_32 included (blocks of 50000 bytes and more: the reference's AVX2 coder, the port's
//! scalar one).
//!
//! Also here: an in-process random-bytes round trip and a no-panic fuzz of the decoders on
//! malformed input (not ignored), and the edge list `tests/data/codecs7a_edge_cases.txt`
//! (its `codec` lines in process, its `cram` lines through the reference).
//!
//! `OPAQS_CODECS_CRAM=<file.cram>` with `cram_file_blocks_match` checks the blocks of one
//! existing CRAM file: the real-data gate `tools/realdata_gate7a.py` runs it.
//!
//! Phase 7b (the `diff_fqzcomp*` and `diff_tok3*` tests): the fqzcomp (method 7) and tok3
//! (method 8) blocks of the same kind of reference-written CRAMs, 3.1 with every profile
//! and 3.0 as a control that must hold none. Each fqzcomp block is decoded (declared size,
//! record lengths against the SAM) and written again from the slice's record lengths and
//! BAM flags with the four CRAM strategies (fqz_compress vers 3, strat 0-3; cram_io.c
//! 1545-1568); each tok3 block is decoded and written again at the levels CRAM uses (rANS
//! 1 and 3, arith 1-9; cram_io.c 1629-1640). The bytes must be equal. Arith streams that
//! ask bzip2 (X_EXT) decode and encode natively (phases 7c-1 and 7c-2). Also here: the edge list `tests/data/codecs7b_edge_cases.txt`
//! (`fqz` and `tok3` lines in process, `cram7b` lines through the reference), a round trip
//! and a no-panic fuzz in process, and `diff_fqzcomp_tok3_cram_file_blocks_match` for one
//! existing CRAM file (`OPAQS_CODECS_CRAM` with its SAM in `OPAQS_CODECS_SAM`).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::many_single_char_names
)]

mod diff_harness;

use diff_harness::{Check, Rng, by_chance, iters, kept, run_in, seed};
use opaqs_hts::codecs::bzip2::{self, BZ2_RNUMS, Bz2Error, bz2_crc_update};
use opaqs_hts::codecs::flags::{SIMD_AUTO, X_32, X_CAT, X_PACK, X_RLE, X_STRIPE};
use opaqs_hts::codecs::{
    CodecError, arith_compress, arith_uncompress, arith_uncompress_to, fqz_compress,
    fqz_decompress, rans_compress, rans_compress_4x16, rans_uncompress, rans_uncompress_4x16,
    rans_uncompress_to_4x16, tok3_decode_names, tok3_encode_names, varint,
};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::OnceLock;

// ---------------------------------------------------------------- the CRAM block parser

/// ITF8 (CRAM 3.1 spec 2.3).
fn itf8(b: &[u8], p: &mut usize) -> Result<i32, String> {
    let g = |i: usize| {
        b.get(*p + i)
            .copied()
            .map(u32::from)
            .ok_or("ITF8 past the end")
    };
    let b0 = g(0)?;
    let (v, n) = if b0 < 0x80 {
        (b0, 1)
    } else if b0 < 0xC0 {
        (((b0 & 0x3f) << 8) | g(1)?, 2)
    } else if b0 < 0xE0 {
        (((b0 & 0x1f) << 16) | (g(1)? << 8) | g(2)?, 3)
    } else if b0 < 0xF0 {
        (
            ((b0 & 0x0f) << 24) | (g(1)? << 16) | (g(2)? << 8) | g(3)?,
            4,
        )
    } else {
        (
            ((b0 & 0x0f) << 28) | (g(1)? << 20) | (g(2)? << 12) | (g(3)? << 4) | (g(4)? & 0x0f),
            5,
        )
    };
    *p += n;
    Ok(v as i32)
}

/// LTF8 (CRAM 3.1 spec 2.4): the count of leading 1 bits is the count of extra bytes.
fn ltf8(b: &[u8], p: &mut usize) -> Result<i64, String> {
    let b0 = *b.get(*p).ok_or("LTF8 past the end")?;
    let n = b0.leading_ones() as usize;
    let mut v = if n < 8 {
        u64::from(b0 & (0x7f >> n))
    } else {
        0
    };
    for i in 1..=n {
        v = (v << 8) | u64::from(*b.get(*p + i).ok_or("LTF8 past the end")?);
    }
    *p += n + 1;
    Ok(v as i64)
}

struct Block {
    method: u8,
    content_type: u8,
    content_id: i32,
    raw: usize,
    data: Vec<u8>,
}

/// Every block of every container (CRAM 3.x: CRC32 after each container header and block).
fn cram_blocks(f: &[u8]) -> Result<Vec<Block>, String> {
    if f.len() < 26 || &f[..4] != b"CRAM" {
        return Err("not a CRAM file".into());
    }
    if f[4] != 3 {
        return Err(format!("CRAM {}.{}: only 3.x is parsed here", f[4], f[5]));
    }
    let mut out = Vec::new();
    let mut p = 26usize;
    while p < f.len() {
        let len = i32::from_le_bytes(
            f.get(p..p + 4)
                .ok_or("container length")?
                .try_into()
                .unwrap(),
        );
        p += 4;
        for _ in 0..4 {
            itf8(f, &mut p)?; // reference, start, span, records
        }
        ltf8(f, &mut p)?; // record counter
        ltf8(f, &mut p)?; // bases
        let n_blocks = itf8(f, &mut p)?;
        let n_land = itf8(f, &mut p)?;
        for _ in 0..n_land {
            itf8(f, &mut p)?;
        }
        p += 4; // CRC32
        let end = p + usize::try_from(len).map_err(|_| "negative container length")?;
        if end > f.len() {
            return Err("container past the end".into());
        }
        // the header container is padded after its blocks: count the blocks
        let mut q = p;
        for _ in 0..n_blocks {
            let method = *f.get(q).ok_or("block header")?;
            let content_type = *f.get(q + 1).ok_or("block header")?;
            q += 2;
            let content_id = itf8(f, &mut q)?;
            let csize = itf8(f, &mut q)? as usize;
            let raw = itf8(f, &mut q)? as usize;
            let data = f
                .get(q..q + csize)
                .ok_or("block data past the end")?
                .to_vec();
            q += csize + 4;
            out.push(Block {
                method,
                content_type,
                content_id,
                raw,
                data,
            });
        }
        if q > end {
            return Err("blocks past their container".into());
        }
        p = end;
    }
    Ok(out)
}

// ---------------------------------------------------------------- one block

/// The orders CRAM gives the Nx16 and arith encoders (cram_io.c 1600, 1621).
const CRAM_ORDERS: [i32; 8] = [0, 1, 64, 9, 128, 129, 192, 193];

/// The stages a block counts for: method and the flag forms in its stream header.
fn forms(method: u8, data: &[u8]) -> Vec<&'static str> {
    let h = i32::from(data.first().copied().unwrap_or(0));
    let mut v = Vec::new();
    match method {
        4 => v.push(if h == 0 { "4x8 o0" } else { "4x8 o1" }),
        5 | 6 => {
            let nx = method == 5;
            if h & X_STRIPE != 0 {
                v.push(if nx { "nx16 stripe" } else { "arith stripe" });
                v.push("stripe, nx16 or arith");
                return v;
            }
            if h & X_CAT != 0 {
                v.push(if nx { "nx16 cat" } else { "arith cat" });
            } else if h & 1 == 0 {
                v.push(if nx { "nx16 o0" } else { "arith o0" });
            } else {
                v.push(if nx { "nx16 o1" } else { "arith o1" });
            }
            if h & X_PACK != 0 {
                v.push(if nx { "nx16 pack" } else { "arith pack" });
            }
            if h & X_RLE != 0 {
                v.push(if nx { "nx16 rle" } else { "arith rle" });
            }
            if nx && h & X_32 != 0 && h & X_CAT == 0 {
                v.push(if h & 1 == 0 {
                    "nx16 x32 o0"
                } else {
                    "nx16 x32 o1"
                });
                v.push("nx16 x32, o0 or o1");
            }
        }
        _ => {}
    }
    v
}

fn encode(method: u8, input: &[u8], order: i32) -> Result<Vec<u8>, CodecError> {
    match method {
        4 => rans_compress(input, order),
        5 => rans_compress_4x16(input, order | SIMD_AUTO),
        _ => arith_compress(input, order),
    }
}

/// Decodes a block, checks its size and finds a CRAM order that writes it again.
fn check_block(method: u8, data: &[u8], raw: usize) -> Result<Vec<&'static str>, String> {
    let dec = match method {
        4 => rans_uncompress(data, raw),
        5 => rans_uncompress_4x16(data, raw),
        _ => arith_uncompress(data, raw),
    }
    .map_err(|e| format!("method {method}: our decoder failed: {e}"))?;
    if dec.len() != raw {
        return Err(format!(
            "method {method}: decoded {} bytes, the block says {raw}",
            dec.len()
        ));
    }
    let h = i32::from(data[0]);
    let mut cands: Vec<i32> = if method == 4 {
        vec![0, 1]
    } else {
        CRAM_ORDERS.to_vec()
    };
    // the orders whose flags the header shows first
    let agree = |c: i32| {
        let mut s = 0;
        for f in [X_PACK, X_RLE, X_STRIPE, 1] {
            s += i32::from((c & f != 0) == (h & f != 0));
        }
        -s
    };
    cands.sort_by_key(|&c| agree(c));
    let mut tried = String::new();
    for c in cands {
        match encode(method, &dec, c) {
            Ok(e) if e == data => return Ok(forms(method, data)),
            Ok(e) => {
                let first = e.iter().zip(data).position(|(a, b)| a != b);
                let _ = write!(
                    tried,
                    " [order {c}: {} bytes, first difference {first:?}]",
                    e.len()
                );
            }
            Err(e) => {
                let _ = write!(tried, " [order {c}: {e}]");
            }
        }
    }
    Err(format!(
        "method {method}, header {h:#04x}, {} bytes from {raw}: no CRAM order writes it again:{tried}",
        data.len()
    ))
}

/// Checks every codec block of a CRAM file; counts into `c`, failures named by `what`.
fn check_cram(c: &mut Check, f: &[u8], what: &str, failed_blocks: &mut Vec<(usize, Vec<u8>)>) {
    let blocks = match cram_blocks(f) {
        Ok(b) => b,
        Err(e) => {
            c.fail(format!("{what}: {e}"));
            return;
        }
    };
    for (k, b) in blocks.iter().enumerate() {
        match b.method {
            4..=6 => match check_block(b.method, &b.data, b.raw) {
                Ok(forms) => {
                    for s in forms {
                        c.hit(s);
                    }
                    if b.raw >= 50_000 {
                        c.hit("block of 50000 bytes or more");
                    }
                }
                Err(m) => {
                    c.fail(format!(
                        "{what}: block {k} (content type {}, id {}): {m}",
                        b.content_type, b.content_id
                    ));
                    failed_blocks.push((k, b.data.clone()));
                }
            },
            7 | 8 => c.hit("fqzcomp/tok3 block (not 7a)"),
            _ => c.hit("other block"),
        }
    }
}

// ---------------------------------------------------------------- SAM inputs

/// The shape of a SAM input.
#[derive(Clone, Debug)]
struct Spec {
    n: usize,
    len: usize,
    varlen: bool,
    /// 0 one value, 1 two, 2 four, 3 eight (binned), 4 sixteen, 5 41, 6 `*`, 7 runs, 8 ramp
    qual: u8,
    /// 0 random, 1 with N, 2 low complexity
    seq: u8,
    /// 0 Illumina, 1 r<i>, 2 random letters, 3 pairs of one name
    names: u8,
    /// 0 none, 1 integers, 2 + text, 3 + byte arrays, 4 + 16/32-bit arrays
    aux: u8,
    unmapped_pct: u64,
}

fn rand_spec(r: &mut Rng) -> Spec {
    let n = match r.below(10) {
        0 => 1 + r.below(5) as usize,
        1..=4 => 5 + r.below(200) as usize,
        5..=7 => 200 + r.below(800) as usize,
        _ => 600 + r.below(900) as usize,
    };
    let len = match r.below(6) {
        0 => 1 + r.below(10) as usize,
        1 => 36,
        2 => 76,
        3 => 100,
        4 => 151,
        _ => 1 + r.below(300) as usize,
    };
    Spec {
        n,
        len,
        varlen: r.chance(30),
        qual: r.below(9) as u8,
        seq: r.below(3) as u8,
        names: r.below(4) as u8,
        aux: r.below(5) as u8,
        unmapped_pct: [0, 0, 10, 50, 100][r.below(5) as usize],
    }
}

fn sam_text(r: &mut Rng, s: &Spec) -> String {
    const Q8: &[u8] = b"#',:<?CF";
    let mut t =
        String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:50000\n");
    t.push_str("@RG\tID:g1\tSM:x\n@RG\tID:g2\tSM:y\n");
    let mut qrun = (0u8, 0u64);
    // qualities 3, 4 and 5 walk: each value depends on the one before (order-1 context)
    let mut walk = 0u64;
    for i in 0..s.n {
        let len = if s.varlen {
            s.len / 2 + 1 + r.below(s.len as u64 / 2 + 1) as usize
        } else {
            s.len
        }
        .max(1);
        let name = match s.names {
            0 => format!(
                "A00910:121:HGFGMDSXY:{}:{}:{}:{}",
                1 + r.below(4),
                1101 + r.below(2000),
                r.below(32000),
                r.below(37000)
            ),
            1 => format!("r{i}"),
            2 => (0..=r.below(20))
                .map(|_| char::from(b'A' + r.below(26) as u8))
                .collect(),
            _ => format!("pair{}", i / 2),
        };
        let mut seq: Vec<u8> = (0..len)
            .map(|_| match s.seq {
                1 if r.chance(5) => b'N',
                _ => b"ACGT"[r.below(4) as usize],
            })
            .collect();
        if s.seq == 2 {
            let mut k = 0;
            while k < len {
                let b = b"ACGTN"[r.below(5) as usize];
                let run = 1 + r.below(15) as usize;
                for x in seq.iter_mut().skip(k).take(run) {
                    *x = b;
                }
                k += run;
            }
        }
        let qual: Vec<u8> = (0..len)
            .map(|k| match s.qual {
                0 => b'F',
                1 => b"F:"[r.below(2) as usize],
                2 => b"#,:F"[r.below(4) as usize],
                3..=5 => {
                    let k = [8, 16, 42][usize::from(s.qual) - 3];
                    if k == 0 || r.chance(40) {
                        walk = (walk + k - 1 + r.below(3)) % k;
                    }
                    match s.qual {
                        3 => Q8[walk as usize],
                        4 => b'!' + 2 * walk as u8,
                        _ => b'!' + walk as u8,
                    }
                }
                7 => {
                    if qrun.1 == 0 {
                        qrun = (b'!' + r.below(42) as u8, 1 + r.below(60));
                    }
                    qrun.1 -= 1;
                    qrun.0
                }
                _ => b'!' + (41 - (k * 38 / len.max(1)) as u8).min(41) - r.below(3) as u8,
            })
            .collect();
        let qual = if s.qual == 6 {
            "*".to_string()
        } else {
            String::from_utf8(qual).unwrap()
        };
        let seq = String::from_utf8(seq).unwrap();
        let unmapped = r.below(100) < s.unmapped_pct;
        let line = if unmapped {
            format!(
                "{name}\t{}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}",
                [4, 77, 141][r.below(3) as usize]
            )
        } else {
            let rname = if r.chance(70) { "c1" } else { "c2" };
            let pos = 1 + r.below(40_000);
            let cigar = match r.below(4) {
                0 if len > 6 => format!("3S{}M", len - 3),
                1 if len > 6 => format!("2M2I{}M", len - 4),
                2 if len > 6 => format!("{}M3D{}M", len / 2, len - len / 2),
                _ => format!("{len}M"),
            };
            let flag = [0, 16, 99, 147, 83, 163, 256][r.below(7) as usize];
            let mate = if flag & 1 != 0 {
                format!("=\t{}\t{}", pos + r.below(500), r.below(1000))
            } else {
                "*\t0\t0".to_string()
            };
            format!(
                "{name}\t{flag}\t{rname}\t{pos}\t{}\t{cigar}\t{mate}\t{seq}\t{qual}",
                r.below(61)
            )
        };
        t.push_str(&line);
        if s.aux >= 1 {
            let _ = write!(t, "\tNM:i:{}\tAS:i:{}", r.below(10), r.below(200));
        }
        if s.aux >= 2 {
            let txt: String = (0..r.below(30))
                .map(|_| char::from(b' ' + r.below(94) as u8))
                .collect();
            let _ = write!(t, "\tRG:Z:g{}\tXT:Z:{txt}", 1 + r.below(2));
        }
        if s.aux >= 3 {
            let bytes: Vec<String> = (0..r.below(40)).map(|_| r.below(256).to_string()).collect();
            if !bytes.is_empty() {
                let _ = write!(t, "\tXB:B:C,{}", bytes.join(","));
            }
        }
        if s.aux >= 4 {
            // small values: the upper bytes of each integer repeat (the stripe form's case)
            let a: Vec<String> = (0..=r.below(40))
                .map(|_| r.below(300).to_string())
                .collect();
            let _ = write!(t, "\tXI:B:i,{}\tXS:B:s,{}", a.join(","), r.below(30_000));
        }
        if s.aux >= 5 {
            // (edge lines only) every other byte 0, the others 32 common values and 223
            // rare ones: in the order-1 row of 0 the many symbols raised to 1 overshoot the
            // total by more than half the largest count, rANS 4x8's `normalise_harder`
            // (rANS_static.c 449-452)
            let v: Vec<String> = (0..600)
                .map(|k| {
                    let x = if k % 2 == 0 {
                        0
                    } else if r.chance(98) {
                        1 + r.below(32)
                    } else {
                        33 + r.below(223)
                    };
                    x.to_string()
                })
                .collect();
            let _ = write!(t, "\tXH:B:C,{}", v.join(","));
        }
        t.push('\n');
    }
    t
}

/// The CRAM options after `cram,no_ref=1`.
fn rand_opts(r: &mut Rng) -> String {
    let mut o = format!(",version={}", if r.chance(35) { "3.0" } else { "3.1" });
    o.push(',');
    o.push_str(r.pick(&["fast", "normal", "small", "archive"]));
    if r.chance(25) {
        let _ = write!(
            o,
            ",seqs_per_slice={}",
            [1, 7, 100, 1000][r.below(4) as usize]
        );
    }
    if r.chance(40) {
        let _ = write!(o, ",level={}", 1 + r.below(9));
    }
    for (opt, pct) in [
        ("use_fqz=0", 50),
        ("use_tok=0", 50),
        ("use_arith=1", 30),
        ("use_rans=1", 20),
        ("use_rans=0", 15),
        ("use_bzip2=1", 15),
        ("use_lzma=1", 10),
    ] {
        if r.chance(pct) {
            o.push(',');
            o.push_str(opt);
        }
    }
    o
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    // inside the build tree, not the user's %TEMP%
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp")
}

/// Runs one case: the reference writes `in.sam` as CRAM with `opts`, every block is checked.
fn run_case(c: &mut Check, dir: &Path, sam: &str, opts: &str, what: &str) -> bool {
    std::fs::create_dir_all(dir).expect("case dir");
    std::fs::write(dir.join("in.sam"), sam).expect("in.sam");
    std::fs::write(dir.join("opts.txt"), opts).expect("opts");
    let fmt = format!("cram,no_ref=1{opts}");
    let o = run_in(
        &c.reference,
        dir,
        &["view", "-O", &fmt, "-o", "out.cram", "in.sam"],
        None,
    );
    if o.0 != 0 {
        c.fail(format!(
            "{what}: the reference failed ({}): {}",
            o.0,
            String::from_utf8_lossy(&o.2)
        ));
        return false;
    }
    let f = std::fs::read(dir.join("out.cram")).expect("out.cram");
    let before = c.fails.len();
    let mut bad = Vec::new();
    check_cram(c, &f, what, &mut bad);
    for (k, data) in &bad {
        let _ = std::fs::write(dir.join(format!("block{k}.bin")), data);
    }
    c.fails.len() == before
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn codec_blocks_match_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7a_");
    for it in 0..iters() {
        let spec = rand_spec(&mut r);
        let sam = sam_text(&mut r, &spec);
        let opts = rand_opts(&mut r);
        let case = dir.path().join(format!("i{it}"));
        let what = format!("case {it} ({opts}; {spec:?})");
        if !run_case(&mut c, &case, &sam, &opts, &what) {
            kept(&case);
        }
        let _ = std::fs::remove_dir_all(&case);
    }
    let n = iters();
    // the lower of the counts of 200 cases with seeds 20271801 and 20271802, halved (a
    // few cases with arith or big blocks carry many of them), scaled to the run and
    // lowered to what chance alone still reaches. The four rare forms (5 to 9 per 200
    // cases) are reported but not required one by one: at about 3 expected per seed a
    // seed reaches none of one of them about 5 % of the time (gate g30: seeds 20272020 and
    // 20272021, no case differed); their pairs are required instead.
    let f = |per200: u64| by_chance(per200 * n / 400);
    c.finish(
        "codecs7a",
        seed,
        &[
            ("4x8 o0", f(1643)),
            ("4x8 o1", f(58)),
            ("nx16 o0", f(1626)),
            ("nx16 o1", f(96)),
            ("nx16 x32 o0", 0),
            ("nx16 x32 o1", 0),
            ("nx16 x32, o0 or o1", f(15)),
            ("nx16 rle", f(400)),
            ("nx16 pack", f(2391)),
            ("nx16 cat", f(2900)),
            ("nx16 stripe", 0),
            ("arith o0", f(1144)),
            ("arith o1", f(98)),
            ("arith rle", f(53)),
            ("arith pack", f(208)),
            ("arith cat", f(171)),
            ("arith stripe", 0),
            ("stripe, nx16 or arith", f(10)),
            ("block of 50000 bytes or more", f(59)),
        ],
    );
}

/// The blocks of the CRAM file named by `OPAQS_CODECS_CRAM` (the real-data gate).
#[test]
#[ignore = "real data: needs OPAQS_CODECS_CRAM"]
fn cram_file_blocks_match() {
    let Some(path) = std::env::var_os("OPAQS_CODECS_CRAM") else {
        println!("OPAQS_CODECS_CRAM is not set: nothing to check");
        return;
    };
    let f = std::fs::read(&path).expect("read the CRAM file");
    let mut c = Check {
        reference: Path::new(&path).to_path_buf(),
        ours: Path::new(&path).to_path_buf(),
        fails: Vec::new(),
        stages: std::collections::BTreeMap::new(),
    };
    let mut bad = Vec::new();
    check_cram(
        &mut c,
        &f,
        &Path::new(&path).display().to_string(),
        &mut bad,
    );
    if let Some(keep) = std::env::var_os("OPAQS_DIFF_KEEP_DIR") {
        for (k, data) in &bad {
            let _ = std::fs::write(Path::new(&keep).join(format!("block{k}.bin")), data);
        }
    }
    println!("blocks compared: {:?}", c.stages);
    assert!(c.fails.is_empty(), "{} blocks differ", c.fails.len());
}

// ---------------------------------------------------------------- in process

/// Random bytes in random shapes, every CRAM order, through encode and decode.
#[test]
fn random_bytes_round_trip() {
    let mut r = Rng(20_271_800);
    for it in 0..300 {
        let len = match it % 4 {
            0 => r.below(40) as usize,
            1 => r.below(2000) as usize,
            2 => 1000 + r.below(200) as usize,
            _ => r.below(20_000) as usize,
        };
        let nsym = 1 + r.below(256);
        let runs = r.chance(30);
        let mut v = Vec::with_capacity(len);
        while v.len() < len {
            let b = (r.below(nsym) * 7 % 256) as u8;
            let k = if runs { 1 + r.below(20) as usize } else { 1 };
            for _ in 0..k.min(len - v.len()) {
                v.push(b);
            }
        }
        for o in [0, 1] {
            let e = rans_compress(&v, o).unwrap();
            assert_eq!(rans_uncompress(&e, len).unwrap(), v, "4x8 o{o} len {len}");
        }
        for o in CRAM_ORDERS {
            let e = rans_compress_4x16(&v, o | SIMD_AUTO).unwrap();
            assert_eq!(
                rans_uncompress_4x16(&e, len).unwrap(),
                v,
                "nx16 {o} len {len}"
            );
            let e = arith_compress(&v, o).unwrap();
            assert_eq!(arith_uncompress(&e, len).unwrap(), v, "arith {o} len {len}");
        }
    }
}

/// Damaged streams through every decoder: an error is fine, a panic is not.
#[test]
fn malformed_streams_never_panic() {
    let mut r = Rng(20_271_801);
    let mut seeds = Vec::new();
    for len in [0usize, 1, 5, 30, 300, 3000] {
        let v: Vec<u8> = (0..len).map(|i| b"ACGTN#F:"[(i * 7 + i / 5) % 8]).collect();
        for o in [0, 1] {
            seeds.push(rans_compress(&v, o).unwrap());
        }
        for o in CRAM_ORDERS {
            seeds.push(rans_compress_4x16(&v, o | SIMD_AUTO).unwrap());
            seeds.push(arith_compress(&v, o).unwrap());
        }
    }
    for _ in 0..5000 {
        let mut s = seeds[r.below(seeds.len() as u64) as usize].clone();
        for _ in 0..=r.below(3) {
            if s.is_empty() {
                s.push(r.next() as u8);
            }
            let at = r.below(s.len() as u64) as usize;
            match r.below(5) {
                0 => s[at] = r.next() as u8,
                1 => s[at] ^= 1 << r.below(8),
                2 => s.truncate(at),
                3 => s.insert(at, r.next() as u8),
                _ => s[at] = [0, 0x80, 0xff, 0x08, 0x40][r.below(5) as usize],
            }
        }
        let cap = r.below(4000) as u32;
        let _ = rans_uncompress(&s, 1 << 15);
        let _ = rans_uncompress_4x16(&s, 1 << 15);
        let _ = rans_uncompress_to_4x16(&s, cap);
        let _ = arith_uncompress(&s, 1 << 15);
        let _ = arith_uncompress_to(&s, cap);
    }
}

// ---------------------------------------------------------------- the edge list

fn edge_lines() -> Vec<(usize, Vec<String>)> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/codecs7a_edge_cases.txt");
    let t = std::fs::read_to_string(&p).expect("edge list");
    t.lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|(i, l)| (i + 1, l.split_whitespace().map(str::to_string).collect()))
        .collect()
}

/// `const:B:N`, `seq:N` (i mod 256), `alpha:K:N` (K symbols), `runs:N` (runs at both
/// ends), `hex:..`.
fn edge_data(spec: &str) -> Vec<u8> {
    let p: Vec<&str> = spec.split(':').collect();
    let num = |s: &str| s.parse::<usize>().expect("number");
    match p[0] {
        "const" => vec![num(p[1]) as u8; num(p[2])],
        "seq" => (0..num(p[1])).map(|i| i as u8).collect(),
        "alpha" => {
            let k = num(p[1]);
            (0..num(p[2]))
                .map(|i| (33 + (i * 7 + i / 3) % k) as u8)
                .collect()
        }
        "runs" => {
            let n = num(p[1]);
            (0..n)
                .map(|i| {
                    if i < n / 3 {
                        b'A'
                    } else if i >= n - n / 3 {
                        b'Z'
                    } else {
                        b"ACGT"[i % 4]
                    }
                })
                .collect()
        }
        "hex" => (0..p[1].len() / 2)
            .map(|i| u8::from_str_radix(&p[1][2 * i..2 * i + 2], 16).unwrap())
            .collect(),
        _ => panic!("unknown data {spec}"),
    }
}

fn edge_mutate(s: &mut Vec<u8>, m: &str) {
    let p: Vec<&str> = m.split(':').collect();
    let num = |s: &str| s.parse::<usize>().expect("number");
    match p[0] {
        "none" => {}
        "keep" => s.truncate(num(p[1])),
        "cut" => s.truncate(s.len().saturating_sub(num(p[1]))),
        "set" => s[num(p[1])] = u8::from_str_radix(p[2], 16).unwrap(),
        "xor" => s[num(p[1])] ^= u8::from_str_radix(p[2], 16).unwrap(),
        _ => panic!("unknown mutation {m}"),
    }
}

/// The `codec` lines: `codec ID CODEC ORDER DATA MUTATION EXPECT`; the expectations come
/// from the C source (cited in the list).
#[test]
fn codecs7a_edge_cases_in_process() {
    let mut n = 0;
    let mut bad = Vec::new();
    for (line, w) in edge_lines() {
        if w[0] != "codec" {
            continue;
        }
        n += 1;
        let (id, codec, order, data, mutation, expect) = (&w[1], &w[2], &w[3], &w[4], &w[5], &w[6]);
        let order: i32 = order.parse().expect("order");
        let input = edge_data(data);
        let enc = match codec.as_str() {
            "r4x8" => rans_compress(&input, order),
            "nx16" => rans_compress_4x16(&input, order),
            _ => arith_compress(&input, order),
        };
        let mut s = match enc {
            Ok(s) => s,
            Err(e) => {
                if expect.as_str() != "encode-fails" {
                    bad.push(format!("line {line} {id}: encode {e}, expected {expect}"));
                }
                continue;
            }
        };
        edge_mutate(&mut s, mutation);
        let size = input.len();
        let dec = match codec.as_str() {
            "r4x8" => rans_uncompress(&s, size),
            "nx16" if order & 0x10 != 0 => rans_uncompress_to_4x16(&s, size as u32),
            "nx16" => rans_uncompress_4x16(&s, size),
            _ if order & 0x10 != 0 => arith_uncompress_to(&s, size as u32),
            _ => arith_uncompress(&s, size),
        };
        let got = match &dec {
            Ok(v) if *v == input => "same".to_string(),
            Ok(v) => format!("other-{}", v.len()),
            Err(CodecError::Failed(_)) => "fails".into(),
            Err(CodecError::TooLarge) => "toolarge".into(),
            Err(CodecError::Undefined(_)) => "undefined".into(),
            Err(CodecError::Unsupported(_)) => "unsupported".into(),
        };
        let want: Vec<&str> = expect.split('|').collect();
        let head = format!("head-{:02x}", s.first().copied().unwrap_or(0));
        let ok = want.iter().any(|w| {
            *w == got
                || (w.starts_with("head-") && got == "same" && *w == head)
                || (*w == "other" && got.starts_with("other"))
        });
        if !ok {
            bad.push(format!(
                "line {line} {id}: got {got} ({head}), expected {expect}"
            ));
        }
    }
    assert!(n >= 30, "only {n} codec lines");
    assert!(
        bad.is_empty(),
        "{} edge lines differ:
{}",
        bad.len(),
        bad.join(
            "
"
        )
    );
}

/// The `cram` lines: `cram ID OPTIONS N LEN QUAL SEQ NAMES AUX UNMAPPED%`, through the
/// reference (every block checked as in the random cases).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn codecs7a_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let dir = tmpdir("p7a_edge_");
    let mut r = Rng(7);
    let mut n = 0;
    for (line, w) in edge_lines() {
        if w[0] != "cram" {
            continue;
        }
        n += 1;
        let num = |i: usize| w[i].parse::<usize>().expect("number");
        let spec = Spec {
            n: num(3),
            len: num(4),
            varlen: false,
            qual: num(5) as u8,
            seq: num(6) as u8,
            names: num(7) as u8,
            aux: num(8) as u8,
            unmapped_pct: num(9) as u64,
        };
        let opts = if w[2] == "-" {
            String::new()
        } else {
            format!(",{}", w[2])
        };
        let sam = sam_text(&mut r, &spec);
        let case = dir.path().join(format!("l{line}"));
        if !run_case(&mut c, &case, &sam, &opts, &format!("line {line} {}", w[1])) {
            kept(&case);
        }
    }
    assert!(n >= 10, "only {n} cram lines");
    c.finish(
        "codecs7a edge",
        0,
        &[("4x8 o0", 1), ("nx16 o0", 1), ("arith o0", 1)],
    );
}

// ================================================================ phase 7b: fqzcomp, tok3

/// The bzip2 1.0.x tool named by `OPAQS_BZIP2`: the oracle of the bzip2 differentials.
struct Bz2Tool {
    exe: PathBuf,
}

impl Bz2Tool {
    /// The tool with `args` on stdin: its stdout when it exits 0.
    fn exec(&self, args: &[&str], input: &[u8]) -> Option<Vec<u8>> {
        let mut child = Command::new(&self.exe)
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .ok()?;
        let mut stdin = child.stdin.take()?;
        let data = input.to_vec();
        let feeder = std::thread::spawn(move || {
            let _ = stdin.write_all(&data);
        });
        let out = child.wait_with_output().ok()?;
        let _ = feeder.join();
        out.status.success().then_some(out.stdout)
    }
}

fn bz2_tool() -> Option<&'static Bz2Tool> {
    static BZ: OnceLock<Option<Bz2Tool>> = OnceLock::new();
    BZ.get_or_init(|| {
        std::env::var_os("OPAQS_BZIP2").map(|e| Bz2Tool {
            exe: PathBuf::from(e),
        })
    })
    .as_ref()
}

/// Per SAM record, in order: the bytes CRAM puts in the quality block and the BAM flag,
/// what `fqz_slice` gets (cram_io.c 1552-1566). The length is the sequence's; for `*` it
/// is the CIGAR's query length when mapped and 0 when not (cram_encode.c 3640-3667,
/// 3696-3726). Every CRAM here is written with `no_ref=1`, where each inserted base of a
/// mapped read with a sequence also puts its quality in the block as a Q feature, ahead of
/// the whole array (cram_encode.c 3582-3596, 2600-2612): those bytes count too.
fn sam_records(sam: &[u8]) -> Vec<(u32, u32)> {
    let mut v = Vec::new();
    for line in sam.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'@' {
            continue;
        }
        let f: Vec<&[u8]> = line.splitn(11, |&b| b == b'\t').collect();
        let flag: u32 = std::str::from_utf8(f[1]).unwrap().parse().unwrap();
        let (mut n, mut query, mut ins) = (0u32, 0u32, 0u32);
        for &b in f[5] {
            if b.is_ascii_digit() {
                n = n * 10 + u32::from(b - b'0');
            } else {
                if b"MIS=X".contains(&b) {
                    query += n;
                }
                if b == b'I' {
                    ins += n;
                }
                n = 0;
            }
        }
        let len = if flag & 4 != 0 {
            if f[9] == b"*" { 0 } else { f[9].len() as u32 }
        } else if f[9] == b"*" {
            query
        } else {
            f[9].len() as u32 + ins
        };
        v.push((len, flag));
    }
    v
}

/// The bytes a `no_ref` CRAM puts in the quality block for one SAM line, before the
/// reversal of reverse-strand arrays: the qualities of inserted bases (Q features), then the
/// whole array, 255 for `*` (cram_encode.c 3582-3596, 3693-3723). `len` is the record's
/// length from `sam_records`.
fn qs_bytes(line: &str, len: u32) -> Vec<u8> {
    let f: Vec<&str> = line.split('\t').collect();
    if f[10] == "*" {
        return vec![255; len as usize];
    }
    let qual: Vec<u8> = f[10].bytes().map(|b| b - 33).collect();
    let mut out = Vec::new();
    if f[1].parse::<u32>().unwrap() & 4 == 0 && f[9] != "*" {
        let (mut n, mut spos) = (0usize, 0usize);
        for b in f[5].bytes() {
            if b.is_ascii_digit() {
                n = n * 10 + usize::from(b - b'0');
                continue;
            }
            if b == b'I' {
                out.extend_from_slice(&qual[spos..spos + n]);
            }
            if b"MIS=X".contains(&b) {
                spos += n;
            }
            n = 0;
        }
    }
    out.extend_from_slice(&qual);
    out
}

/// The record counter and record count of a slice header (CRAM 3.1 spec 8.5).
fn slice_span(b: &Block) -> Result<(usize, usize), String> {
    let d = &b.data;
    let mut p = 0;
    for _ in 0..3 {
        itf8(d, &mut p)?;
    }
    let n = itf8(d, &mut p)?;
    let counter = ltf8(d, &mut p)?;
    Ok((counter as usize, n as usize))
}

/// Bytes `read_array` (fqzcomp_qual.c 146-190) takes for a table of `size` entries.
fn fqz_array_len(b: &[u8], size: i32) -> usize {
    let (mut i, mut z, mut last) = (0usize, 0i32, -1i32);
    while z < size && i < b.len() {
        let run = i32::from(b[i]);
        z += run;
        if run == last {
            i += 1;
            z += run * i32::from(b.get(i).copied().unwrap_or(0));
        }
        last = run;
        i += 1;
    }
    i
}

/// The forms an fqzcomp stream shows in its parameters (fqz_store_parameters, 675-731).
fn fqz_forms(data: &[u8]) -> Vec<&'static str> {
    let mut v = Vec::new();
    let Ok((_, nb)) = varint::var_get_u32(data, 0, Some(data.len())) else {
        return v;
    };
    let Some(&gflags) = data.get(nb + 1) else {
        return v;
    };
    let mut q = nb + 2;
    if gflags & 1 != 0 {
        v.push("fqz several parameter blocks");
        q += 1;
    }
    if gflags & 2 != 0 {
        v.push("fqz selector");
        q += 1 + fqz_array_len(data.get(q + 1..).unwrap_or(&[]), 256);
    }
    if gflags & 4 != 0 {
        v.push("fqz reversed records");
    }
    let pflags = data.get(q + 2).copied().unwrap_or(0);
    for (bit, name) in [
        (2, "fqz dedup"),
        (4, "fqz fixed length"),
        (16, "fqz qual map"),
        (32, "fqz position table"),
        (64, "fqz delta table"),
    ] {
        if pflags & bit != 0 {
            v.push(name);
        }
    }
    v
}

const FQZ_STRATS: [&str; 4] = [
    "fqz strat 0 (FQZ)",
    "fqz strat 1 (FQZ_b)",
    "fqz strat 2 (FQZ_c)",
    "fqz strat 3 (FQZ_d)",
];

/// Decodes an fqzcomp block, checks its size and the record lengths it carries, and finds
/// the CRAM strategy (fqz_compress with vers 3, strat 0-3; cram_io.c 1545-1568,
/// 1809-1812) that writes it again from the slice's records.
fn check_fqz(data: &[u8], raw: usize, recs: &[(u32, u32)]) -> Result<Vec<&'static str>, String> {
    let dec = fqz_decompress(data, raw).map_err(|e| format!("fqzcomp: our decoder failed: {e}"))?;
    if dec.data.len() != raw {
        return Err(format!(
            "fqzcomp: decoded {} bytes, the block says {raw}",
            dec.data.len()
        ));
    }
    let lens: Vec<u32> = recs.iter().map(|r| r.0).collect();
    let flags: Vec<u32> = recs.iter().map(|r| r.1).collect();
    // zero-length records after the last quality are never reached (fqzcomp_qual.c 1112)
    let k = dec.lengths.len();
    if k > lens.len() || dec.lengths[..] != lens[..k] || lens[k..].iter().any(|&l| l != 0) {
        let at = (0..lens.len()).find(|&i| dec.lengths.get(i).copied().unwrap_or(0) != lens[i]);
        let first = at.map_or(String::new(), |i| {
            format!(
                ": record {i} of the slice is {} in the stream, {} from the SAM (flag {})",
                dec.lengths.get(i).copied().unwrap_or(0),
                lens[i],
                flags[i]
            )
        });
        return Err(format!(
            "fqzcomp: the stream's {k} record lengths differ from the SAM's {}{first}",
            lens.len()
        ));
    }
    let mut tried = String::new();
    for (strat, name) in FQZ_STRATS.iter().enumerate() {
        match fqz_compress(3, &lens, &flags, &dec.data, strat as i32) {
            Ok(e) if e == data => {
                let mut v = fqz_forms(data);
                v.push(name);
                if strat > 0 {
                    v.push("fqz strat 1 to 3 (FQZ_b, FQZ_c, FQZ_d)");
                }
                if raw >= 300_000 {
                    v.push("fqz 300000 qualities or more");
                }
                if recs.len() == 1 {
                    v.push("fqz one record");
                }
                return Ok(v);
            }
            Ok(e) => {
                let first = e.iter().zip(data).position(|(a, b)| a != b);
                let _ = write!(
                    tried,
                    " [strat {strat}: {} bytes, first difference {first:?}]",
                    e.len()
                );
            }
            Err(e) => {
                let _ = write!(tried, " [strat {strat}: {e}]");
            }
        }
    }
    Err(format!(
        "fqzcomp: {} bytes from {raw} in {} records: no strategy writes it again:{tried}",
        data.len(),
        recs.len()
    ))
}

const TOK3_FORMS: [[&str; 5]; 2] = [
    ["tok3 rans level 1", "tok3 rans level 3", "", "", ""],
    [
        "tok3 arith level 1",
        "tok3 arith level 3",
        "tok3 arith level 5",
        "tok3 arith level 7",
        "tok3 arith level 9",
    ],
];

/// The forms a tok3 stream shows in its descriptor list (tok3_encode_names 1606-1654).
fn tok3_forms(data: &[u8]) -> Vec<&'static str> {
    let mut v = Vec::new();
    let arith = data.get(8).copied().unwrap_or(0) != 0;
    let mut o = 9usize;
    let (mut dup, mut bz, mut types) = (false, false, 0u32);
    while o < data.len() {
        let t = data[o];
        o += 1;
        if t & 128 != 0 {
            types += 1;
        }
        if t & 64 != 0 {
            dup = true;
            o += 2;
            continue;
        }
        let Ok((clen, nb)) = varint::var_get_u32(data, o, Some(data.len())) else {
            break;
        };
        if arith && data.get(o + nb).is_some_and(|&m| m & 4 != 0 && m & 8 == 0) {
            bz = true;
        }
        o += nb + clen as usize;
    }
    if dup {
        v.push("tok3 duplicate stream");
    }
    if bz {
        v.push("tok3 bzip2 stream");
    }
    if types >= 20 {
        v.push("tok3 20 tokens or more");
    }
    v
}

/// The level CRAM gives tok3 for a `-O cram,...` option list: `fd->level` (5, cram_io.c
/// 121, 5016), set by `level=N` and by a profile only while it is still 5 (fast 1, small 6,
/// archive 7; cram_io.c 5629-5660), options applied in their order (hts.c 1316-1325, 1343).
fn cram_level(opts: &str) -> i32 {
    let mut level = 5;
    for o in opts.split(',') {
        if let Some(v) = o.strip_prefix("level=") {
            level = v.parse().expect("level=N");
        } else if level == 5 {
            match o {
                "fast" => level = 1,
                "small" => level = 6,
                "archive" => level = 7,
                _ => {}
            }
        }
    }
    level
}

/// Decodes a tok3 block, checks its size, and writes it again at CRAM's level (`lev`, at
/// most 3 for TOK3, cram_io.c 1629-1638) when the options are known, else at the first odd
/// level that gives the same bytes.
fn check_tok3(data: &[u8], raw: usize, level: Option<i32>) -> Result<Vec<&'static str>, String> {
    let dec = match tok3_decode_names(data, raw) {
        Ok(d) => d,
        Err(e) => return Err(format!("tok3: our decoder failed: {e}")),
    };
    if dec.len() != raw {
        return Err(format!(
            "tok3: decoded {} bytes, the block says {raw}",
            dec.len()
        ));
    }
    let arith = data[8] != 0;
    let mut tried = String::new();
    let levels = match level {
        Some(l) if !arith && l > 3 => vec![3],
        Some(l) => vec![l],
        None if arith => vec![1, 3, 5, 7, 9],
        None => vec![1, 3],
    };
    for lv in levels {
        match tok3_encode_names(&dec, lv, arith) {
            Ok(e) if e == data => {
                let mut v = tok3_forms(data);
                // the row of tokenise_name3.c 1274-1276, by the test's own count
                let row = usize::try_from((lv - 1) / 2).unwrap_or(0).min(4);
                v.push(TOK3_FORMS[usize::from(arith)][row]);
                return Ok(v);
            }
            Ok(e) => {
                let first = e.iter().zip(data).position(|(a, b)| a != b);
                let _ = write!(
                    tried,
                    " [level {lv}: {} bytes, first difference {first:?}]",
                    e.len()
                );
            }
            Err(e) => {
                let _ = write!(tried, " [level {lv}: {e}]");
            }
        }
    }
    Err(format!(
        "tok3 ({}, CRAM level {level:?}), {} bytes from {raw}: not written again:{tried}",
        if arith { "arith" } else { "rANS" },
        data.len()
    ))
}

/// Checks the fqzcomp (7) and tok3 (8) blocks of a CRAM file; `recs` are the SAM's records
/// in file order (fqzcomp needs each slice's lengths and flags). Returns the count of
/// method 7 and 8 blocks.
fn check_cram_7b(
    c: &mut Check,
    f: &[u8],
    what: &str,
    recs: Option<&[(u32, u32)]>,
    level: Option<i32>,
    failed: &mut Vec<(usize, Vec<u8>)>,
) -> (usize, usize) {
    let blocks = match cram_blocks(f) {
        Ok(b) => b,
        Err(e) => {
            c.fail(format!("{what}: {e}"));
            return (0, 0);
        }
    };
    let mut slice: Option<(usize, usize)> = None;
    let mut n = (0, 0);
    for (k, b) in blocks.iter().enumerate() {
        if b.content_type == 2 && b.method == 0 {
            slice = slice_span(b).ok();
            continue;
        }
        let checked = match b.method {
            7 => {
                n.0 += 1;
                match (recs, slice) {
                    (Some(recs), Some((from, cnt))) => match recs.get(from..from + cnt) {
                        Some(rs) => check_fqz(&b.data, b.raw, rs),
                        None => Err(format!(
                            "slice records {from}+{cnt} past the SAM's {}",
                            recs.len()
                        )),
                    },
                    _ => match fqz_decompress(&b.data, b.raw) {
                        Ok(d) if d.data.len() == b.raw => Ok(vec!["fqz decoded only (no records)"]),
                        Ok(d) => Err(format!(
                            "fqzcomp: decoded {} bytes, the block says {}",
                            d.data.len(),
                            b.raw
                        )),
                        Err(e) => Err(format!("fqzcomp: our decoder failed: {e}")),
                    },
                }
            }
            8 => {
                n.1 += 1;
                check_tok3(&b.data, b.raw, level)
            }
            _ => continue,
        };
        match checked {
            Ok(forms) => {
                for s in forms {
                    c.hit(s);
                }
            }
            Err(m) => {
                c.fail(format!(
                    "{what}: block {k} (content type {}, id {}): {m}",
                    b.content_type, b.content_id
                ));
                failed.push((k, b.data.clone()));
            }
        }
    }
    n
}

/// The shape of a phase 7b SAM input.
#[derive(Clone, Debug)]
struct Spec7b {
    n: usize,
    len: usize,
    varlen: bool,
    /// 0 one value, 1 two, 2 four (NovaSeq), 3 eight (HiSeq X), 4 forty-one with a slope,
    /// 5 good and bad reads, 6 read 2 below read 1, 7 repeats of the read before, 8 runs,
    /// 9 `*`
    qual: u8,
    /// 0 Illumina, 1 r<i>, 2 random letters, 3 pairs, 4 ONT, 5 IonTorrent, 6 PacBio,
    /// 7 zero-padded numbers, 8 long, 9 mixed
    names: u8,
    paired: bool,
    unmapped_pct: u64,
    /// percent of mapped reads written with SEQ and QUAL `*`
    star_pct: u64,
}

fn rand_spec_7b(r: &mut Rng) -> Spec7b {
    let n = match r.below(10) {
        0 => 1 + r.below(4) as usize,
        1..=4 => 5 + r.below(300) as usize,
        5..=7 => 300 + r.below(1200) as usize,
        _ => 1500 + r.below(2500) as usize,
    };
    let len = match r.below(6) {
        0 => 1 + r.below(12) as usize,
        1 => 36,
        2 => 100,
        3 => 151,
        4 => 250,
        _ => 1 + r.below(300) as usize,
    };
    Spec7b {
        n,
        len,
        varlen: r.chance(30),
        qual: r.below(10) as u8,
        names: r.below(10) as u8,
        paired: r.chance(50),
        unmapped_pct: [0, 0, 0, 10, 100][r.below(5) as usize],
        star_pct: if r.chance(10) { 5 } else { 0 },
    }
}

fn qname(r: &mut Rng, style: u8, i: usize, st: &mut (u64, u64)) -> String {
    match style {
        0 => {
            st.0 += r.below(400);
            if r.chance(3) {
                st.1 += 1;
                st.0 = r.below(100);
            }
            format!(
                "A00910:121:HGFGMDSXY:{}:{}:{}:{}",
                1 + st.1 / 50 % 4,
                1101 + st.1,
                st.0,
                r.below(37000)
            )
        }
        1 => format!("r{i}"),
        2 => (0..=r.below(20))
            .map(|_| char::from(b'A' + r.below(26) as u8))
            .collect(),
        3 => format!("pair{}", i / 2),
        4 => format!(
            "{:08x}-{:04x}-{:04x}-{:04x}-{:012x}{}",
            r.next() as u32,
            r.below(65536),
            r.below(65536),
            r.below(65536),
            r.next() & 0xffff_ffff_ffff,
            if r.chance(50) {
                "_Basecall_1D_template"
            } else {
                ""
            }
        ),
        5 => format!(
            "ZQ{}{}{}:{:05}:{:05}",
            char::from(b'A' + r.below(26) as u8),
            'K',
            'X',
            r.below(100_000),
            r.below(100_000)
        ),
        6 => format!(
            "m140415_143853_42175_c{:033}_s1_p0/{}/{}_{}",
            100_635_972_550_000_001_u64 + st.1,
            st.0 + r.below(3),
            r.below(5000),
            r.below(15000)
        ),
        7 => {
            st.0 += r.below(3);
            let w = if r.chance(5) { 9 } else { 6 };
            format!("SRR1234567.{:0w$}", st.0)
        }
        _ => {
            let mut v: String = (0..80 + r.below(150))
                .map(|_| char::from(b'a' + r.below(26) as u8))
                .collect();
            let _ = write!(v, ":{}:{}", r.below(1 << 30), i);
            v
        }
    }
}

fn sam_text_7b(r: &mut Rng, s: &Spec7b) -> String {
    const Q8: &[u8] = b"#',:<?CF";
    let mut t = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100000\n");
    let mut st = (0u64, 0u64);
    let mut prev_q: Vec<u8> = Vec::new();
    let mut qrun = (0u8, 0u64);
    let mut name = String::new();
    for i in 0..s.n {
        let len = if s.varlen {
            s.len / 2 + 1 + r.below(s.len as u64 / 2 + 1) as usize
        } else {
            s.len
        }
        .max(1);
        let style = if s.names == 9 {
            r.below(9) as u8
        } else {
            s.names
        };
        if !(s.paired && i % 2 == 1) || style != 3 {
            name = qname(r, style, i, &mut st);
        }
        let read2 = s.paired && i % 2 == 1;
        let good = r.chance(50);
        let seq: String = (0..len)
            .map(|_| char::from(b"ACGT"[r.below(4) as usize]))
            .collect();
        let mut q: Vec<u8> = (0..len)
            .map(|k| match s.qual {
                0 | 9 => b'F',
                1 => b"F:"[usize::from(r.chance(20))],
                2 => {
                    b"#-8F"[(3 - (k * 3 / len).min(3))
                        .max(usize::from(r.chance(10)) * 3)
                        .min(3)]
                }
                3 => Q8[(7 - k * 4 / len).min(7) - r.below(3) as usize],
                4 => b'!' + (41 - (k * 30 / len) as u8).saturating_sub(r.below(6) as u8),
                5 => {
                    let base = if good { 38 } else { 14 };
                    b'!' + base - r.below(6) as u8
                }
                6 => {
                    let base = if read2 { 20 } else { 39 };
                    b'!' + base - r.below(5) as u8 - (k * 6 / len) as u8
                }
                8 => {
                    if qrun.1 == 0 {
                        qrun = (b'!' + r.below(42) as u8, 1 + r.below(40));
                    }
                    qrun.1 -= 1;
                    qrun.0
                }
                // good and bad reads d apart over eight values: near the saving the
                // average-quality selector asks for (fqzcomp_qual.c 582-597)
                q @ 10..=19 => b'!' + 30 - if good { 0 } else { q - 10 } - r.below(8) as u8,
                // read 2 below read 1 by 1, or by 2 with chance t/10, over seven values
                // on a slope (the slope lets fqzcomp win the block): near the READ2
                // split's threshold (fqzcomp_qual.c 626-662, 649-650)
                q @ 20..=29 => {
                    let d = if read2 {
                        1 + u8::from(r.below(10) < u64::from(q - 20))
                    } else {
                        0
                    };
                    b'!' + 38 - (k * 8 / len) as u8 - d - r.below(7) as u8
                }
                _ => b'!' + 25 + r.below(15) as u8,
            })
            .collect();
        if s.qual == 7 && prev_q.len() == len && r.chance(50) {
            q.clone_from(&prev_q);
        }
        prev_q.clone_from(&q);
        let mut qual = String::from_utf8(q).unwrap();
        let mut seq = seq;
        if s.qual == 9 {
            qual = "*".into();
        }
        let unmapped = r.below(100) < s.unmapped_pct;
        let flag = if unmapped {
            if s.paired {
                if read2 { 141 } else { 77 }
            } else {
                4
            }
        } else if s.paired {
            if read2 {
                [147, 163][r.below(2) as usize]
            } else {
                [99, 83][r.below(2) as usize]
            }
        } else {
            [0, 16, 0, 16, 256][r.below(5) as usize]
        };
        let line = if unmapped {
            format!("{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}")
        } else {
            if r.below(100) < s.star_pct {
                seq = "*".into();
                qual = "*".into();
            }
            let pos = 1 + r.below(90_000);
            let mate = if flag & 1 != 0 {
                format!("=\t{}\t{}", pos + r.below(500), r.below(1000))
            } else {
                "*\t0\t0".into()
            };
            // one read in five gets an insertion: under no_ref its qualities enter the
            // quality block twice (see `sam_records`); taken from `pos`, so the other
            // fields keep the random draws they had
            let cigar = if pos.is_multiple_of(5) && len > 8 {
                let k = 1 + (pos / 5 % 4) as usize;
                format!("{}M{k}I{}M", len / 3, len - len / 3 - k)
            } else {
                format!("{len}M")
            };
            format!(
                "{name}\t{flag}\tc1\t{pos}\t{}\t{cigar}\t{mate}\t{seq}\t{qual}",
                r.below(61)
            )
        };
        t.push_str(&line);
        t.push('\n');
    }
    t
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind7b {
    Fqz,
    Tok,
}

/// The CRAM options of a phase 7b case: one in ten is CRAM 3.0 (the control: no method 7
/// or 8 block may appear), the rest 3.1 with a random profile, level and switches.
fn rand_opts_7b(r: &mut Rng, kind: Kind7b) -> (String, bool) {
    let v30 = r.chance(10);
    let mut o = format!(",version={}", if v30 { "3.0" } else { "3.1" });
    o.push(',');
    o.push_str(r.pick(&["fast", "normal", "small", "archive"]));
    if r.chance(25) {
        let _ = write!(
            o,
            ",seqs_per_slice={}",
            [1, 50, 300, 2000][r.below(4) as usize]
        );
    }
    if r.chance(40) {
        let _ = write!(o, ",level={}", 1 + r.below(9));
    }
    let (on, off) = match kind {
        Kind7b::Fqz => ("use_fqz=1", "use_fqz=0"),
        Kind7b::Tok => ("use_tok=1", "use_tok=0"),
    };
    if r.chance(60) {
        o.push(',');
        o.push_str(on);
    } else if r.chance(15) {
        o.push(',');
        o.push_str(off);
    }
    if r.chance(35) {
        o.push_str(",use_arith=1");
    }
    (o, v30)
}

/// One phase 7b case: the reference writes `in.sam` as CRAM, every fqzcomp and tok3
/// block is checked; a 3.0 file, or a switched-off codec, must show none of its blocks.
fn run_case_7b(c: &mut Check, dir: &Path, sam: &str, opts: &str, what: &str) -> bool {
    std::fs::create_dir_all(dir).expect("case dir");
    std::fs::write(dir.join("in.sam"), sam).expect("in.sam");
    std::fs::write(dir.join("opts.txt"), opts).expect("opts");
    let fmt = format!("cram,no_ref=1{opts}");
    let o = run_in(
        &c.reference,
        dir,
        &["view", "-O", &fmt, "-o", "out.cram", "in.sam"],
        None,
    );
    if o.0 != 0 {
        c.fail(format!(
            "{what}: the reference failed ({}): {}",
            o.0,
            String::from_utf8_lossy(&o.2)
        ));
        return false;
    }
    let f = std::fs::read(dir.join("out.cram")).expect("out.cram");
    let recs = sam_records(sam.as_bytes());
    let before = c.fails.len();
    let mut bad = Vec::new();
    let (nf, nt) = check_cram_7b(c, &f, what, Some(&recs), Some(cram_level(opts)), &mut bad);
    let last = |k: &str| opts.rfind(&format!("{k}=1")) >= opts.rfind(&format!("{k}=0"));
    if opts.contains("version=3.0") {
        c.hit("3.0 control case");
        if nf + nt > 0 {
            c.fail(format!(
                "{what}: CRAM 3.0 with {nf} fqzcomp and {nt} tok3 blocks"
            ));
        }
    } else {
        if opts.contains("use_fqz=0") && !last("use_fqz") && nf > 0 {
            c.fail(format!("{what}: use_fqz=0 yet {nf} fqzcomp blocks"));
        }
        if opts.contains("use_tok=0") && !last("use_tok") && nt > 0 {
            c.fail(format!("{what}: use_tok=0 yet {nt} tok3 blocks"));
        }
    }
    for p in ["fast", "normal", "small", "archive"] {
        if opts.contains(&format!(",{p}")) && !opts.contains("version=3.0") {
            if nf > 0 {
                c.hit(match p {
                    "fast" => "fqz under fast",
                    "normal" => "fqz under normal",
                    "small" => "fqz under small",
                    _ => "fqz under archive",
                });
            }
            if nt > 0 {
                c.hit(match p {
                    "fast" => "tok3 under fast",
                    "normal" => "tok3 under normal",
                    "small" => "tok3 under small",
                    _ => "tok3 under archive",
                });
            }
        }
    }
    for (k, data) in &bad {
        let _ = std::fs::write(dir.join(format!("block{k}.bin")), data);
    }
    c.fails.len() == before
}

fn run_7b(kind: Kind7b, name: &str, mins: &[(&str, u64)]) {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7b_");
    for it in 0..iters() {
        let mut spec = rand_spec_7b(&mut r);
        if kind == Kind7b::Tok && r.chance(50) {
            spec.n = spec.n.min(400); // names matter, not qualities
        }
        let sam = sam_text_7b(&mut r, &spec);
        let (opts, _) = rand_opts_7b(&mut r, kind);
        let case = dir.path().join(format!("i{it}"));
        let what = format!("case {it} ({opts}; {spec:?})");
        if !run_case_7b(&mut c, &case, &sam, &opts, &what) {
            kept(&case);
        }
        let _ = std::fs::remove_dir_all(&case);
    }
    let n = iters();
    let scaled: Vec<(&str, u64)> = mins
        .iter()
        .map(|&(s, per200)| (s, by_chance(per200 * n / 400)))
        .collect();
    c.finish(name, seed, &scaled);
}

/// fqzcomp blocks the reference writes, decoded and written again byte for byte.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn diff_fqzcomp_blocks_match_the_reference() {
    // the lower count of 200 cases with seeds 20271811 and 20271812, halved and scaled
    run_7b(
        Kind7b::Fqz,
        "codecs7b fqzcomp",
        &[
            ("fqz strat 0 (FQZ)", 23),
            // each of FQZ_b, FQZ_c and FQZ_d alone is rare (1 to 4 blocks per seed)
            ("fqz strat 1 to 3 (FQZ_b, FQZ_c, FQZ_d)", 6),
            ("fqz reversed records", 29),
            ("fqz selector", 3),
            ("fqz dedup", 18),
            // an insertion lengthens one mapped read in five (see `sam_text_7b`)
            ("fqz fixed length", 9),
            ("fqz qual map", 14),
            ("fqz position table", 27),
            ("fqz delta table", 29),
            ("fqz 300000 qualities or more", 7),
            ("3.0 control case", 20),
        ],
    );
}

/// tok3 blocks the reference writes, decoded and written again byte for byte.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn diff_tok3_blocks_match_the_reference() {
    // the lower count of 200 cases with seeds 20271811 and 20271812, halved and scaled
    run_7b(
        Kind7b::Tok,
        "codecs7b tok3",
        &[
            ("tok3 rans level 1", 5),
            ("tok3 rans level 3", 23),
            ("tok3 arith level 1", 6),
            ("tok3 arith level 3", 2),
            ("tok3 arith level 5", 12),
            ("tok3 arith level 7", 17),
            ("tok3 duplicate stream", 20),
            ("tok3 20 tokens or more", 18),
            ("3.0 control case", 19),
        ],
    );
}

/// The fqzcomp and tok3 blocks of the CRAM file named by `OPAQS_CODECS_CRAM`, with the
/// records of the SAM named by `OPAQS_CODECS_SAM` (the same records, in order).
#[test]
#[ignore = "real data: needs OPAQS_CODECS_CRAM and OPAQS_CODECS_SAM"]
fn diff_fqzcomp_tok3_cram_file_blocks_match() {
    let (Some(path), Some(sam)) = (
        std::env::var_os("OPAQS_CODECS_CRAM"),
        std::env::var_os("OPAQS_CODECS_SAM"),
    ) else {
        println!("OPAQS_CODECS_CRAM or OPAQS_CODECS_SAM is not set: nothing to check");
        return;
    };
    let f = std::fs::read(&path).expect("read the CRAM file");
    let recs = sam_records(&std::fs::read(&sam).expect("read the SAM file"));
    let mut c = Check {
        reference: Path::new(&path).to_path_buf(),
        ours: Path::new(&path).to_path_buf(),
        fails: Vec::new(),
        stages: std::collections::BTreeMap::new(),
    };
    // OPAQS_CODECS_OPTS: the options after `cram,` the file was written with
    let level = std::env::var("OPAQS_CODECS_OPTS")
        .ok()
        .map(|o| cram_level(&o));
    if level.is_none() {
        println!("OPAQS_CODECS_OPTS is not set: tok3 levels are searched");
    }
    let mut bad = Vec::new();
    let (nf, nt) = check_cram_7b(
        &mut c,
        &f,
        &Path::new(&path).display().to_string(),
        Some(&recs),
        level,
        &mut bad,
    );
    if let Some(keep) = std::env::var_os("OPAQS_DIFF_KEEP_DIR") {
        for (k, data) in &bad {
            let _ = std::fs::write(Path::new(&keep).join(format!("block{k}.bin")), data);
        }
    }
    println!("fqzcomp blocks {nf}, tok3 blocks {nt}");
    println!("7b blocks compared: {:?}", c.stages);
    assert!(c.fails.is_empty(), "{} blocks differ", c.fails.len());
}

// ---------------------------------------------------------------- phase 7b edge list

fn edge7b_lines() -> Vec<(usize, Vec<String>)> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/codecs7b_edge_cases.txt");
    let t = std::fs::read_to_string(&p).expect("edge list");
    t.lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|(i, l)| (i + 1, l.split_whitespace().map(str::to_string).collect()))
        .collect()
}

/// `RECS` of an fqz line: `-` none, `N*L`, or `L,L,..`.
fn edge7b_recs(s: &str) -> Vec<u32> {
    if s == "-" {
        return Vec::new();
    }
    if let Some((n, l)) = s.split_once('*') {
        return vec![l.parse().unwrap(); n.parse().unwrap()];
    }
    s.split(',').map(|x| x.parse().unwrap()).collect()
}

/// `QUAL` of an fqz line, for records of `lens`: `const:V`, `cycle:A/B/..` (by position),
/// `ramp:M` ((7 record + position) mod M+1), `r2:LO/HI` (odd records LO), `dupe:K` (every
/// K-th record repeats the one before, the others (31 record + 7 position) mod 41), or
/// `total:N:V` (N bytes V whatever the lengths say).
fn edge7b_quals(spec: &str, lens: &[u32]) -> Vec<u8> {
    let (kind, arg) = spec.split_once(':').unwrap_or((spec, ""));
    if kind == "total" {
        let (n, v) = arg.split_once(':').expect("total:N:V");
        return vec![v.parse().unwrap(); n.parse().unwrap()];
    }
    let vals: Vec<usize> = arg
        .split('/')
        .filter(|s| !s.is_empty())
        .map(|x| x.parse().unwrap())
        .collect();
    let mut q: Vec<u8> = Vec::new();
    for (i, &l) in lens.iter().enumerate() {
        let start = q.len();
        for p in 0..l as usize {
            q.push(match kind {
                "const" => vals[0] as u8,
                "cycle" => vals[p % vals.len()] as u8,
                "ramp" => ((7 * i + p) % (vals[0] + 1)) as u8,
                "r2" => vals[usize::from(i % 2 == 0)] as u8,
                "dupe" => ((31 * i + 7 * p) % 41) as u8,
                _ => panic!("unknown qual {spec}"),
            });
        }
        if kind == "dupe" && i > 0 && i % vals[0] == 0 && lens[i - 1] == l {
            let prev = q[start - l as usize..start].to_vec();
            q[start..].copy_from_slice(&prev);
        }
    }
    q
}

/// `FLAGS` of an fqz line: `0`, `rev` / `r2` / `rev+r2` (odd records), `sel:K` (record i
/// gets i mod K above bit 16), `selv:V` (every record V).
fn edge7b_flags(spec: &str, n: usize) -> Vec<u32> {
    (0..n)
        .map(|i| {
            let odd = u32::from(i % 2 == 1);
            match spec.split_once(':') {
                Some(("sel", k)) => (i as u32 % k.parse::<u32>().unwrap()) << 16,
                Some(("selv", v)) => v.parse::<u32>().unwrap() << 16,
                _ => match spec {
                    "0" => 0,
                    "rev" => 16 * odd,
                    "r2" => 128 * odd,
                    "rev+r2" => 144 * odd,
                    _ => panic!("unknown flags {spec}"),
                },
            }
        })
        .collect()
}

/// `NAMES` of a tok3 line: `list:a,b,..` (`%HH` escapes), `rep:TEXT:N[:TAIL]` (TEXT
/// repeated N times then TAIL, one name), `seq:PREFIX:FROM:N:WIDTH` (PREFIX and a number,
/// zero-padded to WIDTH), `twin:N` (`x<i>y<i>`, i from 1), `uuid:N`, `hex:..` (the block
/// as it is); every name but `hex` ends with `\0`.
fn edge7b_names(spec: &str) -> Vec<u8> {
    let (kind, arg) = spec.split_once(':').unwrap_or((spec, ""));
    let unesc = |s: &str| -> Vec<u8> {
        let b = s.as_bytes();
        let mut v = Vec::new();
        let mut i = 0;
        while i < b.len() {
            if b[i] == b'%' {
                v.push(u8::from_str_radix(&s[i + 1..i + 3], 16).unwrap());
                i += 3;
            } else {
                v.push(b[i]);
                i += 1;
            }
        }
        v
    };
    let mut out = Vec::new();
    match kind {
        "list" => {
            for n in arg.split(',') {
                out.extend(unesc(n));
                out.push(0);
            }
        }
        "rep" => {
            let p: Vec<&str> = arg.split(':').collect();
            out.extend(unesc(p[0]).repeat(p[1].parse().unwrap()));
            if let Some(t) = p.get(2) {
                out.extend(unesc(t));
            }
            out.push(0);
        }
        "twin" => {
            for k in 1..=arg.parse::<u32>().unwrap() {
                out.extend(format!("x{k}y{k}").into_bytes());
                out.push(0);
            }
        }
        "seq" => {
            let p: Vec<&str> = arg.split(':').collect();
            let (from, n, w): (u64, u64, usize) = (
                p[1].parse().unwrap(),
                p[2].parse().unwrap(),
                p[3].parse().unwrap(),
            );
            for k in from..from + n {
                out.extend(format!("{}{k:0w$}", p[0]).into_bytes());
                out.push(0);
            }
        }
        "uuid" => {
            let mut r = Rng(42);
            for _ in 0..arg.parse::<usize>().unwrap() {
                out.extend(
                    format!(
                        "{:08x}-{:04x}-{:04x}-{:04x}-{:012x}",
                        r.next() as u32,
                        r.below(65536),
                        r.below(65536),
                        r.below(65536),
                        r.next() & 0xffff_ffff_ffff
                    )
                    .into_bytes(),
                );
                out.push(0);
            }
        }
        "hex" => {
            out = (0..arg.len() / 2)
                .map(|i| u8::from_str_radix(&arg[2 * i..2 * i + 2], 16).unwrap())
                .collect();
        }
        _ => panic!("unknown names {spec}"),
    }
    out
}

/// The `(token, type, written as a duplicate)` streams of a tok3 stream and its token count.
fn tok3_streams(s: &[u8]) -> (Vec<(i32, u8, bool)>, i32) {
    let mut v = Vec::new();
    let (mut o, mut tnum) = (9usize, -1i32);
    while o < s.len() {
        let t = s[o];
        o += 1;
        if t & 128 != 0 {
            tnum += 1;
        }
        v.push((tnum, t & 15, t & 64 != 0));
        if t & 64 != 0 {
            o += 2;
            continue;
        }
        let Ok((clen, nb)) = varint::var_get_u32(s, o, Some(s.len())) else {
            break;
        };
        o += nb + clen as usize;
    }
    (v, tnum + 1)
}

/// Checks the `+FORM` predictions of an edge line against the encoded stream.
fn edge7b_forms(codec: &str, enc: &[u8], forms: &[&str]) -> Vec<String> {
    let mut bad = Vec::new();
    if codec == "fqz" {
        let have = fqz_forms(enc);
        for f in forms {
            let (neg, f) = f.strip_prefix("no-").map_or((false, *f), |x| (true, x));
            let name = match f {
                "rev" => "fqz reversed records",
                "sel" => "fqz selector",
                "dedup" => "fqz dedup",
                "fixed" => "fqz fixed length",
                "qmap" => "fqz qual map",
                "ptab" => "fqz position table",
                "dtab" => "fqz delta table",
                _ => panic!("unknown fqz form {f}"),
            };
            if have.contains(&name) == neg {
                bad.push(format!("{}{f}", if neg { "no-" } else { "" }));
            }
        }
    } else {
        let (streams, ntok) = tok3_streams(enc);
        let has = |t: i32, k: u8| streams.iter().any(|s| (s.0, s.1) == (t, k));
        for f in forms {
            let ok = if let Some(n) = f.strip_prefix("ntok-") {
                ntok == n.parse::<i32>().unwrap()
            } else if let Some(t) = f.strip_prefix("notype-") {
                !has(t.parse().unwrap(), 0)
            } else if let Some(t) = f.strip_prefix("type-") {
                has(t.parse().unwrap(), 0)
            } else if let Some(x) = f.strip_prefix("dup-") {
                let (t, k) = x.split_once('/').expect("dup-T/K");
                streams.contains(&(t.parse().unwrap(), k.parse().unwrap(), true))
            } else {
                let (neg, x) = f.strip_prefix("no-").map_or((false, *f), |x| (true, x));
                let x = x.strip_prefix("has-").unwrap_or(x);
                let (t, k) = x
                    .split_once('/')
                    .unwrap_or_else(|| panic!("unknown tok3 form {f}"));
                has(t.parse().unwrap(), k.parse().unwrap()) != neg
            };
            if !ok {
                bad.push((*f).to_string());
            }
        }
    }
    bad
}

fn outcome<T>(r: &Result<T, CodecError>, same: impl Fn(&T) -> bool) -> String {
    match r {
        Ok(v) if same(v) => "same".into(),
        Ok(_) => "other".into(),
        Err(CodecError::Failed(_)) => "fails".into(),
        Err(CodecError::TooLarge) => "toolarge".into(),
        Err(CodecError::Undefined(_)) => "undefined".into(),
        Err(CodecError::Unsupported(_)) => "unsupported".into(),
    }
}

/// The `fqz` and `tok3` lines, in process: the encoder's outcome or the decoder's on the
/// (mutated) stream, and the stream forms the C source predicts.
fn run_edge7b(which: &str) -> usize {
    let mut n = 0;
    let mut bad = Vec::new();
    for (line, w) in edge7b_lines() {
        if w[0] != which {
            continue;
        }
        n += 1;
        let id = &w[1];
        let (enc, want_dec, mutation, expect): (Result<Vec<u8>, CodecError>, Vec<u8>, &str, &str) =
            if which == "fqz" {
                let lens = edge7b_recs(&w[4]);
                let q = edge7b_quals(&w[5], &lens);
                let flags = edge7b_flags(&w[6], lens.len());
                let vers: i32 = w[2].parse().unwrap();
                let strat: i32 = w[3].parse().unwrap();
                (
                    fqz_compress(vers, &lens, &flags, &q, strat),
                    q,
                    &w[7],
                    &w[8],
                )
            } else {
                let level: i32 = w[2].parse().unwrap();
                let names = edge7b_names(&w[4]);
                let mut want: Vec<u8> = names
                    .iter()
                    .map(|&b| if b == b'\n' { 0 } else { b })
                    .collect();
                let end = want.iter().rposition(|&b| b == 0).map_or(0, |p| p + 1);
                want.truncate(end);
                (
                    tok3_encode_names(&names, level, w[3] != "0"),
                    want,
                    &w[5],
                    &w[6],
                )
            };
        let mut parts = expect.split('+');
        let head = parts.next().unwrap();
        let forms: Vec<&str> = parts.collect();
        let enc = match enc {
            Ok(e) => e,
            Err(e) => {
                let got = format!("encode-{}", outcome::<()>(&Err(e), |()| true));
                if head != got {
                    bad.push(format!("line {line} {id}: {got}, expected {expect}"));
                }
                continue;
            }
        };
        let fb = edge7b_forms(which, &enc, &forms);
        if !fb.is_empty() {
            bad.push(format!("line {line} {id}: forms not as predicted: {fb:?}"));
        }
        let mut s = enc.clone();
        edge_mutate(&mut s, mutation);
        let got = if which == "fqz" {
            outcome(&fqz_decompress(&s, want_dec.len()), |d| d.data == want_dec)
        } else {
            outcome(&tok3_decode_names(&s, want_dec.len().max(1)), |d| {
                *d == want_dec
            })
        };
        if !head.split('|').any(|h| h == got) {
            bad.push(format!("line {line} {id}: got {got}, expected {expect}"));
        }
    }
    assert!(
        bad.is_empty(),
        "{} edge lines differ:\n{}",
        bad.len(),
        bad.join("\n")
    );
    n
}

/// The `fqz` lines of the 7b edge list (model, selector, dedup and reverse paths).
#[test]
fn diff_fqzcomp_edge_cases_in_process() {
    let n = run_edge7b("fqz");
    assert!(n >= 25, "only {n} fqz lines");
}

/// The `tok3` lines of the 7b edge list (token types, deltas, digits0, duplicates, very
/// long and empty names).
#[test]
fn diff_tok3_edge_cases_in_process() {
    let n = run_edge7b("tok3");
    assert!(n >= 25, "only {n} tok3 lines");
}

/// The `cram7b` lines: `cram7b ID OPTIONS N LEN QUAL NAMES PAIRED UNMAPPED% STAR%`,
/// through the reference (every fqzcomp and tok3 block checked as in the random cases).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn diff_fqzcomp_tok3_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let dir = tmpdir("p7b_edge_");
    let mut r = Rng(7);
    let mut n = 0;
    for (line, w) in edge7b_lines() {
        if w[0] != "cram7b" {
            continue;
        }
        n += 1;
        let num = |i: usize| w[i].parse::<usize>().expect("number");
        let spec = Spec7b {
            n: num(3),
            len: num(4),
            varlen: false,
            qual: num(5) as u8,
            names: num(6) as u8,
            paired: num(7) == 1,
            unmapped_pct: num(8) as u64,
            star_pct: num(9) as u64,
        };
        let opts = if w[2] == "-" {
            String::new()
        } else {
            format!(",{}", w[2])
        };
        let sam = sam_text_7b(&mut r, &spec);
        let case = dir.path().join(format!("l{line}"));
        if !run_case_7b(&mut c, &case, &sam, &opts, &format!("line {line} {}", w[1])) {
            kept(&case);
        }
    }
    assert!(n >= 10, "only {n} cram7b lines");
    c.finish(
        "codecs7b edge",
        0,
        &[
            ("fqz strat 0 (FQZ)", 1),
            ("tok3 rans level 3", 1),
            ("3.0 control case", 1),
        ],
    );
}

// ---------------------------------------------------------------- phase 7b in process

/// Names and qualities from the SAM generator, through both codecs in every CRAM form.
#[test]
fn diff_fqzcomp_tok3_round_trip_in_process() {
    let mut r = Rng(20_271_810);
    for it in 0..40 {
        let mut spec = rand_spec_7b(&mut r);
        spec.n = spec.n.min(800);
        let sam = sam_text_7b(&mut r, &spec);
        let recs = sam_records(sam.as_bytes());
        // the quality block as CRAM fills it (see `qs_bytes`)
        let mut q = Vec::new();
        let mut names = Vec::new();
        for (line, &(len, _)) in sam.lines().filter(|l| !l.starts_with('@')).zip(&recs) {
            names.extend_from_slice(line.split('\t').next().unwrap().as_bytes());
            names.push(0);
            let b = qs_bytes(line, len);
            assert_eq!(b.len(), len as usize, "{line}");
            q.extend(b);
        }
        let lens: Vec<u32> = recs.iter().map(|x| x.0).collect();
        let flags: Vec<u32> = recs.iter().map(|x| x.1).collect();
        for strat in 0..4 {
            match fqz_compress(3, &lens, &flags, &q, strat) {
                Ok(e) => {
                    let d = fqz_decompress(&e, q.len()).unwrap();
                    assert_eq!(d.data, q, "case {it} strat {strat}");
                }
                Err(CodecError::Failed(_)) if lens.contains(&0) => {}
                Err(e) => panic!("case {it} strat {strat}: {e}"),
            }
        }
        for (lv, arith) in [(1, false), (3, false), (1, true), (5, true), (9, true)] {
            let e = tok3_encode_names(&names, lv, arith).unwrap();
            let d = tok3_decode_names(&e, names.len()).unwrap();
            assert_eq!(d, names, "case {it} level {lv} arith {arith}");
        }
    }
}

/// Damaged fqzcomp and tok3 streams: errors are fine, panics are not.
#[test]
fn diff_fqzcomp_tok3_malformed_never_panic() {
    let mut r = Rng(20_271_819);
    let mut seeds: Vec<(bool, Vec<u8>)> = Vec::new();
    for _ in 0..10 {
        let mut spec = rand_spec_7b(&mut r);
        spec.n = spec.n.min(300);
        spec.star_pct = 0;
        spec.unmapped_pct = 0;
        let sam = sam_text_7b(&mut r, &spec);
        let recs = sam_records(sam.as_bytes());
        let mut names = Vec::new();
        let mut q = Vec::new();
        for (line, &(len, _)) in sam.lines().filter(|l| !l.starts_with('@')).zip(&recs) {
            names.extend_from_slice(line.split('\t').next().unwrap().as_bytes());
            names.push(0);
            q.extend(qs_bytes(line, len));
        }
        let lens: Vec<u32> = recs.iter().map(|x| x.0).collect();
        let flags: Vec<u32> = recs.iter().map(|x| x.1).collect();
        for strat in 0..4 {
            if let Ok(e) = fqz_compress(3, &lens, &flags, &q, strat) {
                seeds.push((false, e));
            }
        }
        for (lv, arith) in [(3, false), (9, true)] {
            seeds.push((true, tok3_encode_names(&names, lv, arith).unwrap()));
        }
    }
    for i in 0..3000u64 {
        let (tok, mut s) = seeds[r.below(seeds.len() as u64) as usize].clone();
        for _ in 0..=r.below(4) {
            if s.is_empty() {
                break;
            }
            let at = r.below(s.len() as u64) as usize;
            match r.below(4) {
                0 => s[at] = r.next() as u8,
                1 => s[at] ^= 1 << r.below(8),
                2 => s.truncate(at),
                _ => s.insert(at, r.next() as u8),
            }
        }
        let cap = if i % 3 == 0 {
            r.below(1 << 16) as usize
        } else {
            1 << 20
        };
        if tok {
            let _ = tok3_decode_names(&s, cap);
        } else {
            let _ = fqz_decompress(&s, cap);
        }
    }
}

// ================================================================ phase 7c-1: bzip2

/// The bzip2 test writer of `opaqs-hts` (randomised blocks, small blocks); it reads
/// `BZ2_RNUMS` and `bz2_crc_update` from this crate's root.
#[path = "../../opaqs-hts/src/codecs/bzip2/testwriter.rs"]
mod bz2w;

/// `bzip2 -d` on stdin over the native decoder (bzip2.c 452-545): stream after stream; a
/// bad magic after the first stream is trailing garbage (exit 0), any other error fails.
fn bz2_cli(c: &[u8]) -> Option<Vec<u8>> {
    let (mut pos, mut out, mut n) = (0usize, Vec::new(), 0);
    loop {
        n += 1;
        let s = bzip2::bz2_decompress_stream(&c[pos..], usize::MAX);
        match s.result {
            Ok(v) => {
                out.extend_from_slice(&v);
                pos += s.consumed;
                if pos == c.len() {
                    return Some(out);
                }
            }
            Err(Bz2Error::Magic) if n > 1 => return Some(out),
            Err(_) => return None,
        }
    }
}

/// Input of one shape, and the level it must be compressed at (block-boundary sizes).
fn bz2_shape(r: &mut Rng, it: u64) -> (Vec<u8>, Option<u32>) {
    if it % 16 == 15 {
        // a block holds 100000 * level - 19 first-stage bytes (bzlib.c 160)
        let level = 1 + r.below(9) as u32;
        let len = (level as usize * 100_000 - 19 + r.below(3) as usize).saturating_sub(1);
        return ((0..len).map(|_| r.next() as u8).collect(), Some(level));
    }
    let kind = r.below(8);
    if kind >= 6 {
        let mut v = Vec::new();
        for _ in 0..=r.below(8) {
            let k = r.below(6);
            let part = bz2_piece(r, k);
            v.extend_from_slice(&part[..part.len().min(3000)]);
        }
        return (v, None);
    }
    (bz2_piece(r, kind), None)
}

/// One shape: empty, one byte, runs (lengths around 4 and 255), all 256 bytes, noise, text.
fn bz2_piece(r: &mut Rng, kind: u64) -> Vec<u8> {
    let mut v = Vec::new();
    match kind {
        0 => {}
        1 => v.push(r.next() as u8),
        2 => {
            for _ in 0..=r.below(40) {
                let n = [1, 2, 3, 4, 5, 254, 255, 256, 257, 258, 259, 260, 511, 1000];
                let k = if r.chance(70) {
                    n[r.below(n.len() as u64) as usize]
                } else {
                    1 + r.below(600) as usize
                };
                v.extend(std::iter::repeat_n(r.below(4) as u8 * 60, k));
            }
        }
        3 => {
            for _ in 0..=r.below(30) {
                let mut p: Vec<u8> = (0..=255).collect();
                for i in (1..256).rev() {
                    p.swap(i, r.below(i as u64 + 1) as usize);
                }
                v.extend_from_slice(&p);
            }
        }
        4 => v.extend((0..r.below(50_000)).map(|_| r.next() as u8)),
        _ => v.extend((0..r.below(20_000)).map(|_| b"ACGT\n"[r.below(5) as usize])),
    }
    v
}

/// bzip2 1.0.8 decoding against the tool named by `OPAQS_BZIP2` (bzip2 1.0.x): inputs of
/// many shapes and every level, compressed by the tool, decode to the input with exactly
/// the room they need and fail `BZ_OUTBUFF_FULL` with one byte less; damaged streams (bit
/// flips, truncation, trailing bytes, concatenation, the randomised bit set) and streams
/// of the test writer (randomised blocks, small blocks) give the tool's `-d` outcome and
/// bytes. Seeds 20271821 and 20271822 in the default build, 20271823 with
/// `--features model-win32-long`.
#[test]
#[ignore = "needs OPAQS_BZIP2 (a bzip2 1.0.x tool)"]
fn diff_bzip2_matches_the_tool() {
    let tool = bz2_tool().expect("set OPAQS_BZIP2 to a bzip2 1.0.x tool");
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed);
    let mut bad = Vec::new();
    let mut tally: HashMap<&'static str, (u64, u64)> = HashMap::new();
    let (mut rooms, mut big) = (0u64, 0u64);
    for it in 0..n {
        let (data, forced) = bz2_shape(&mut r, it);
        let level = forced.unwrap_or(1 + r.below(9) as u32);
        let lv = format!("-{level}");
        let comp = tool
            .exec(&[&lv, "-z", "-c"], &data)
            .expect("the tool compresses");
        big += u64::from(forced.is_some());
        if bzip2::bz2_decompress(&comp, data.len()).as_ref() != Ok(&data) {
            bad.push(format!(
                "case {it}: {} bytes at {lv} not decoded",
                data.len()
            ));
        }
        if !data.is_empty()
            && bzip2::bz2_decompress(&comp, data.len() - 1) != Err(Bz2Error::OutbuffFull)
        {
            bad.push(format!("case {it}: one byte short is not BZ_OUTBUFF_FULL"));
        }
        rooms += 1;
        // the damaged forms
        let mut forms: Vec<(&'static str, Vec<u8>)> = Vec::new();
        let mut f = comp.clone();
        let p = 4 + r.below(f.len() as u64 - 4) as usize;
        f[p] ^= 1 << r.below(8);
        forms.push(("flip", f));
        forms.push((
            "trunc",
            comp[..r.below(comp.len() as u64) as usize].to_vec(),
        ));
        let tails: [&[u8]; 6] = [b"B", b"BZ", b"BZh9", b"BZh0", b"\0\0\0\0", b"garbage!"];
        let mut t = comp.clone();
        t.extend_from_slice(tails[r.below(6) as usize]);
        forms.push(("trail", t));
        let other = &data[..data.len().min(r.below(4000) as usize)];
        let comp2 = tool
            .exec(&[&format!("-{}", 1 + r.below(9)), "-z", "-c"], other)
            .expect("the tool compresses");
        let mut cat = comp.clone();
        cat.extend_from_slice(&comp2);
        forms.push(("concat", cat.clone()));
        let q = comp.len() + r.below(comp2.len() as u64) as usize;
        cat[q] ^= 1 << r.below(8);
        forms.push(("concat-flip", cat));
        if comp.len() > 14 {
            let mut rb = comp.clone();
            rb[14] |= 0x80;
            forms.push(("randbit", rb));
        }
        let small = &data[..data.len().min(30_000)];
        let chunk = [small.len().max(1), 1 + r.below(5000) as usize][r.below(2) as usize];
        let randomised = r.chance(50);
        let w = bz2w::compress(small, chunk, level as u8, randomised);
        let mut wf = w.clone();
        let p = r.below(wf.len() as u64) as usize;
        wf[p] ^= 1 << r.below(8);
        forms.push((if randomised { "writer-rand" } else { "writer" }, w));
        forms.push(("writer-flip", wf));
        for (name, s) in forms {
            let ours = bz2_cli(&s);
            if name.starts_with("writer") && name != "writer-flip" && ours.as_deref() != Some(small)
            {
                bad.push(format!(
                    "case {it} {name}: the writer's stream is not read back"
                ));
            }
            let theirs = tool.exec(&["-d", "-c"], &s);
            let e = tally.entry(name).or_default();
            if theirs.is_some() {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
            if ours != theirs {
                bad.push(format!(
                    "case {it} {name}: ours {:?}, tool {:?}",
                    ours.map(|v| v.len()),
                    theirs.map(|v| v.len())
                ));
            }
        }
    }
    let mut names: Vec<_> = tally.iter().collect();
    names.sort();
    eprintln!(
        "bzip2 seed {seed}: {n} inputs, {rooms} room checks, {big} block-boundary sizes; tool ok/err per form {names:?}"
    );
    assert!(
        bad.is_empty(),
        "{} differences: {:#?}",
        bad.len(),
        &bad[..bad.len().min(20)]
    );
    let ok = |k: &str| tally.get(k).map_or(0, |e| e.0);
    let err = |k: &str| tally.get(k).map_or(0, |e| e.1);
    assert!(
        ok("concat") > 0 && ok("trail") > 0 && err("trail") > 0,
        "{names:?}"
    );
    assert!(
        ok("writer") + ok("writer-rand") > 0 && ok("writer-rand") > 0,
        "{names:?}"
    );
    assert!(
        err("trunc") > 0 && err("flip") > 0 && err("randbit") > 0,
        "{names:?}"
    );
}

// ================================================================ phase 7c-2: bzip2 encoder

/// Does `data` end with the block full at `level` (`nblock >= nblockMAX` after the last
/// byte, bzlib.c 194 and 260-329)? A model of the first run-length stage, kept apart from
/// the compressor.
fn bz2_ends_block_full(data: &[u8], level: i32) -> bool {
    let max = 100_000 * level as usize - 19;
    let (mut nblock, mut ch, mut len) = (0usize, 256u32, 0usize);
    for &b in data {
        if nblock >= max {
            nblock = 0;
        }
        let b = u32::from(b);
        if b != ch || len == 255 {
            if ch < 256 {
                nblock += if len >= 4 { 5 } else { len };
            }
            ch = b;
            len = 1;
        } else {
            len += 1;
        }
    }
    nblock >= max
}

/// Input of one encoder shape, its name and the level it must be compressed at.
fn bz2_enc_shape(r: &mut Rng, it: u64) -> (&'static str, Vec<u8>, Option<i32>) {
    let noise = |r: &mut Rng, n: usize| (0..n).map(|_| r.next() as u8).collect::<Vec<u8>>();
    if it % 16 == 15 {
        let level = 1 + r.below(9) as i32;
        let max = 100_000 * level as usize - 19;
        if r.chance(50) {
            let n = max - 1 + r.below(4) as usize;
            return ("boundary", noise(r, n), Some(level));
        }
        // a run across the block boundary, the input ending in it or after it
        let head = max - 1 - r.below(4) as usize;
        let mut v = noise(r, head);
        let run = [4, 5, 6, 254, 255, 256, 257, 300][r.below(8) as usize];
        v.extend(std::iter::repeat_n(r.next() as u8, run));
        let tail = [0, 1, 1000][r.below(3) as usize];
        v.extend(noise(r, tail));
        return ("straddle", v, Some(level));
    }
    let lines = |r: &mut Rng, n: usize, f: &dyn Fn(&mut Rng, u64) -> String| {
        let mut v = Vec::new();
        let mut i = 0;
        while v.len() < n {
            i += 1;
            v.extend_from_slice(f(r, i).as_bytes());
        }
        v.truncate(n);
        v
    };
    match r.below(10) {
        0 => ("empty", Vec::new(), None),
        1 => {
            let n = 1 + r.below(20) as usize;
            ("tiny", noise(r, n), None)
        }
        2 => ("runs", bz2_piece(r, 2), None),
        3 => {
            let n = r.below(60_000) as usize;
            ("noise", noise(r, n), None)
        }
        4 => {
            let n = r.below(200_000) as usize;
            (
                "acgt",
                (0..n).map(|_| b"ACGT"[r.below(4) as usize]).collect(),
                None,
            )
        }
        5 => {
            let n = r.below(100_000) as usize;
            let f = |r: &mut Rng, _: u64| {
                let mut s: String = (0..100)
                    .map(|_| {
                        if r.chance(70) {
                            char::from(b'F' + r.below(5) as u8)
                        } else {
                            char::from(b'#' + r.below(30) as u8)
                        }
                    })
                    .collect();
                s.push('\n');
                s
            };
            ("qual", lines(r, n, &f), None)
        }
        6 => {
            let n = r.below(100_000) as usize;
            let f = |r: &mut Rng, i: u64| {
                format!(
                    "SRR0{}.{i} HWI-ST{}:8:{}:{}:{}\n",
                    1_234_567 + r.below(2),
                    1200 + r.below(3),
                    1101 + r.below(16),
                    r.below(20_000),
                    r.below(200_000)
                )
            };
            ("names", lines(r, n, &f), None)
        }
        7 => {
            // a short period: equal rotations, mainSort runs out of budget (fallbackSort)
            let p = 1 + r.below(64) as usize;
            let unit = noise(r, p);
            let n = r.below(300_000) as usize;
            (
                "period",
                unit.iter().copied().cycle().take(n).collect(),
                None,
            )
        }
        8 => ("all256", bz2_piece(r, 3), None),
        _ => {
            let mut v = Vec::new();
            for _ in 0..=r.below(8) {
                let k = r.below(6);
                let part = bz2_piece(r, k);
                v.extend_from_slice(&part[..part.len().min(3000)]);
            }
            ("mix", v, None)
        }
    }
}

/// bzip2 1.0.8 compression against the tool named by `OPAQS_BZIP2` (`bzip2 -z -c -<level>`,
/// work factor 30): `bz2_compress_like_tool` must write the tool's bytes for inputs of many
/// shapes (empty, tiny, runs, noise, ACGT, quality-like and read-name-like lines, short
/// periods that take `fallbackSort`, all 256 bytes, mixes, and every 16th input a size at
/// a block boundary of its level or a run across it). `bz2_compress` (one `BZ_FINISH`) must
/// write the same bytes except when the input ends with the block full, decode to the
/// input, fit a room of exactly its size and fail `BZ_OUTBUFF_FULL` with one byte less.
#[test]
#[ignore = "needs OPAQS_BZIP2 (a bzip2 1.0.x tool)"]
fn diff_bzip2_compress_matches_the_tool() {
    let tool = bz2_tool().expect("set OPAQS_BZIP2 to a bzip2 1.0.x tool");
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed);
    let mut bad = Vec::new();
    let mut tally: HashMap<&'static str, (u64, u64)> = HashMap::new();
    let (mut split, mut bytes) = (0u64, 0u64);
    for it in 0..n {
        let (shape, data, forced) = bz2_enc_shape(&mut r, it);
        let level = forced.unwrap_or(1 + r.below(9) as i32);
        bytes += data.len() as u64;
        let theirs = tool
            .exec(&[&format!("-{level}"), "-z", "-c"], &data)
            .expect("the tool compresses");
        let ours = bzip2::bz2_compress_like_tool(&data, level).unwrap();
        let e = tally.entry(shape).or_default();
        if ours == theirs {
            e.0 += 1;
        } else {
            e.1 += 1;
            let first = ours.iter().zip(&theirs).position(|(a, b)| a != b);
            bad.push(format!(
                "case {it} {shape}: {} bytes at -{level}: ours {} bytes, tool {}, first difference {first:?}",
                data.len(),
                ours.len(),
                theirs.len()
            ));
        }
        let one = bzip2::bz2_compress(&data, level, 30, usize::MAX).unwrap();
        let full = bz2_ends_block_full(&data, level);
        split += u64::from(full);
        if (one != ours) != full {
            bad.push(format!(
                "case {it} {shape}: one-shot and tool-like streams differ: {}, block full at the end: {full}",
                one != ours
            ));
        }
        if bzip2::bz2_decompress(&one, data.len()).as_ref() != Ok(&data) {
            bad.push(format!(
                "case {it} {shape}: the one-shot stream does not decode"
            ));
        }
        if data.len() < 100_000 {
            let room_ok = bzip2::bz2_compress(&data, level, 30, one.len()).as_ref() == Ok(&one);
            let short = bzip2::bz2_compress(&data, level, 30, one.len() - 1);
            if !room_ok || short != Err(Bz2Error::OutbuffFull) {
                bad.push(format!(
                    "case {it} {shape}: room exact {room_ok}, one short {short:?}"
                ));
            }
        }
    }
    let mut names: Vec<_> = tally.iter().collect();
    names.sort();
    let (same, diff) = tally.values().fold((0, 0), |a, v| (a.0 + v.0, a.1 + v.1));
    eprintln!(
        "bzip2 encoder seed {seed}: {n} inputs ({bytes} bytes), same {same}, different {diff}, ending with the block full {split}; same/different per shape {names:?}"
    );
    assert!(
        bad.is_empty(),
        "{} differences: {:#?}",
        bad.len(),
        &bad[..bad.len().min(20)]
    );
}
