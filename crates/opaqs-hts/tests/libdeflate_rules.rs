//! `ldinflate` against verdicts recorded from libdeflate 1.26 itself (the library samtools
//! 1.25 ships with): damaged and hand-made deflate streams, each with the output room it was
//! given, the result code, and for a success the length and MD5 of the output.
use opaqs_hts::ldinflate::{Inflater, decompress, decompress_plain, window};
use opaqs_hts::md5::Md5;

fn le32(b: &[u8], at: &mut usize) -> usize {
    let v = u32::from_le_bytes([b[*at], b[*at + 1], b[*at + 2], b[*at + 3]]) as usize;
    *at += 4;
    v
}

fn md5(b: &[u8]) -> [u8; 16] {
    let mut m = Md5::new();
    m.update(b);
    m.finish()
}

/// Both entry points on one input: the plain decoder, and the fast one with the plain one
/// behind it (that of a BGZF block, when the room is that of a block). A success comes back
/// as (0, length, MD5 of the output).
fn answers(src: &[u8], cap: usize) -> [(i32, usize, [u8; 16]); 2] {
    let one = |r: Result<usize, i32>, out: &[u8]| match r {
        Ok(n) => (0, n, md5(&out[..n])),
        Err(c) => (c, 0, [0; 16]),
    };
    let mut out = vec![0u8; cap];
    let a = one(decompress_plain(src, &mut out).map(|r| r.0), &out);
    let mut out = vec![0u8; cap];
    let b = one(decompress(src, &mut out), &out);
    if cap == 0x10000 {
        let mut out = window();
        let r = Inflater::new().bgzf_block(src, src.len(), &mut out);
        assert_eq!(b, one(r, &out[..]));
        // and in a buffer that goes on behind the input
        let longer = [src, &vec![0xa5; 0x10008]].concat();
        out.fill(0);
        let r = Inflater::new().bgzf_block(&longer, src.len(), &mut out);
        assert_eq!(b, one(r, &out[..]));
    }
    [a, b]
}

#[test]
fn decoder_follows_recorded_libdeflate_verdicts() {
    let data = include_bytes!("data/libdeflate_cases.bin");
    let mut at = 0;
    let mut n = 0;
    let mut codes = [0usize; 4];
    while at < data.len() {
        let len = le32(data, &mut at);
        let src = &data[at..at + len];
        at += len;
        let cap = le32(data, &mut at);
        let code = i32::from(data[at]);
        at += 1;
        let out_len = le32(data, &mut at);
        let mut digest = [0u8; 16];
        digest.copy_from_slice(&data[at..at + 16]);
        at += 16;
        let want = if code == 0 {
            (0, out_len, digest)
        } else {
            (code, 0, [0; 16])
        };
        for (path, got) in ["decoder", "fast path + decoder"]
            .iter()
            .zip(answers(src, cap))
        {
            assert_eq!(
                got, want,
                "case {n} ({path}), {len} input bytes, room {cap}"
            );
        }
        codes[code as usize] += 1;
        n += 1;
    }
    assert!(n >= 100, "only {n} cases");
    // every verdict kind is in the fixture
    assert!(codes[0] > 10 && codes[1] > 10 && codes[3] > 10, "{codes:?}");
}

/// Differential harness for the libdeflate oracle (scratch, not part of the product):
/// `OPAQS_LD_CORPUS` holds records `u32 len, bytes, u32 room`; `OPAQS_LD_ANSWERS` receives
/// per record, for the decoder and the fast path: `u8 code, u32 length, [u8; 16] md5`.
#[test]
#[ignore = "differential harness; needs OPAQS_LD_CORPUS and OPAQS_LD_ANSWERS"]
fn answer_a_corpus() {
    let corpus = std::env::var("OPAQS_LD_CORPUS").expect("OPAQS_LD_CORPUS");
    let target = std::env::var("OPAQS_LD_ANSWERS").expect("OPAQS_LD_ANSWERS");
    let data = std::fs::read(corpus).expect("read corpus");
    let mut at = 0;
    let mut w = Vec::new();
    while at < data.len() {
        let len = le32(&data, &mut at);
        let src = &data[at..at + len];
        at += len;
        let cap = le32(&data, &mut at);
        for (code, n, digest) in answers(src, cap) {
            w.push(code as u8);
            w.extend_from_slice(&(n as u32).to_le_bytes());
            w.extend_from_slice(&digest);
        }
    }
    std::fs::write(target, w).expect("write answers");
}
