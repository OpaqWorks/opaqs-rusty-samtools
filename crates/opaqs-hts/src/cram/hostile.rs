//! CRAM files made by hand to do harm: counts and lengths that cost the file no bytes, a
//! container that points back at itself, an encoding nested without end. Each must end in an
//! error, never in a stopped program or an endless loop (ledger D15).

use super::codecs::{Codec, E_BYTE_ARRAY_LEN, E_EXTERNAL, E_HUFFMAN, Ty};
use super::enc::{EBlock, block_bytes, itf8_put, ltf8_put};
use super::encode::{Container, container_bytes};
use super::io::{COMPRESSION_HEADER, CORE, MAPPED_SLICE};
use super::{CramRange, CramReader};
use crate::codecs;
use crate::hfile::HFile;
use crate::log::Log;
use crate::record::Bam1;
use crate::room::limit;

const MIB: usize = 1 << 20;

fn block(content_type: u8, data: &[u8]) -> Vec<u8> {
    let mut b = EBlock::new(content_type, 0);
    b.data.extend_from_slice(data);
    b.uplen();
    let mut o = Vec::new();
    block_bytes(&b, 3, &mut o);
    o
}

/// `size, count, entries` of a compression header map.
fn map(count: i32, entries: &[u8]) -> Vec<u8> {
    let mut body = Vec::new();
    itf8_put(&mut body, count);
    body.extend_from_slice(entries);
    let mut o = Vec::new();
    itf8_put(&mut o, body.len() as i32);
    o.extend_from_slice(&body);
    o
}

/// The compression header block: every named data series one value that takes no bits (a
/// HUFFMAN code of one symbol of length 0), `td` the tag dictionary.
fn comp_header(series: &[(&[u8; 2], i32)], td: &[u8]) -> Vec<u8> {
    // names not stored with every record, positions absolute, no reference needed
    let mut pres = b"RN\0AP\0RR\0TD".to_vec();
    itf8_put(&mut pres, td.len() as i32);
    pres.extend_from_slice(td);
    let mut recs = Vec::new();
    for (key, value) in series {
        let mut code = vec![1];
        itf8_put(&mut code, *value);
        code.extend_from_slice(&[1, 0]);
        recs.extend_from_slice(*key);
        if matches!(*key, b"RN" | b"SC") {
            // bytes, none of them: the length one HUFFMAN symbol, the text EXTERNAL block 9,
            // which is not there
            itf8_put(&mut recs, E_BYTE_ARRAY_LEN);
            recs.extend_from_slice(&[9, 3, 4, 1, 0, 1, 0, 1, 1, 9]);
            continue;
        }
        itf8_put(&mut recs, E_HUFFMAN);
        itf8_put(&mut recs, code.len() as i32);
        recs.extend_from_slice(&code);
    }
    let mut d = map(4, &pres);
    d.extend_from_slice(&map(series.len() as i32, &recs));
    d.extend_from_slice(&map(0, &[]));
    block(COMPRESSION_HEADER, &d)
}

/// A container of one slice of `n` records on reference `rid` at `start..start + span`.
/// `length` replaces the length its header should give.
fn container(
    comp: &[u8],
    n: i32,
    (rid, start, span): (i32, i32, i32),
    length: Option<i32>,
) -> Vec<u8> {
    let mut sh = Vec::new();
    for v in [rid, start, span, n] {
        itf8_put(&mut sh, v);
    }
    ltf8_put(&mut sh, 0);
    // one block, one content id (0), no embedded reference, no MD5
    for v in [1, 1, 0, -1] {
        itf8_put(&mut sh, v);
    }
    sh.extend_from_slice(&[0; 16]);
    let mut body = comp.to_vec();
    body.extend_from_slice(&block(MAPPED_SLICE, &sh));
    body.extend_from_slice(&block(CORE, &[]));
    let mut c = Container::new(0, 0);
    c.length = length.unwrap_or(body.len() as i32);
    c.ref_seq_id = rid;
    c.ref_seq_start = i64::from(start);
    c.ref_seq_span = i64::from(span);
    c.num_records = n;
    c.num_blocks = 3;
    c.landmarks = vec![comp.len() as i32];
    let mut o = container_bytes(&c, 3);
    o.extend_from_slice(&body);
    o
}

fn file(containers: &[Vec<u8>]) -> Vec<u8> {
    let text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100000\n";
    let mut data = (text.len() as i32).to_le_bytes().to_vec();
    data.extend_from_slice(text);
    let b = block(0, &data);
    let mut c = Container::new(0, 0);
    c.length = b.len() as i32;
    c.num_blocks = 1;
    c.landmarks = vec![0];
    let mut o = b"CRAM\x03\x00".to_vec();
    o.extend_from_slice(&[0; 20]);
    o.extend_from_slice(&container_bytes(&c, 3));
    o.extend_from_slice(&b);
    for c in containers {
        o.extend_from_slice(c);
    }
    o
}

/// Reads up to `most` records: the last result of `read1` and what was logged.
fn read_all(data: Vec<u8>, range: Option<CramRange>, most: usize) -> (i32, String) {
    let mut err = Vec::new();
    let mut log = Log::new(&mut err);
    let mut r = CramReader::open(HFile::from_bytes(data), "x.cram", &mut log).expect("opens");
    if let Some(x) = range {
        r.set_range_noseek(x);
    }
    let mut b = Bam1::default();
    let mut ret = 0;
    for _ in 0..most {
        ret = r.read1(&mut b, &mut log);
        if ret < 0 {
            break;
        }
    }
    drop(r);
    (ret, String::from_utf8_lossy(&err).into_owned())
}

const UNMAPPED: [(&[u8; 2], i32); 8] = [
    (b"BF", 4),
    (b"CF", 0),
    (b"RL", 0),
    (b"AP", 0),
    (b"RG", -1),
    (b"RN", 0),
    (b"TL", 0),
    (b"BA", 0x41),
];

/// The series of [`UNMAPPED`] with some of them given another value, and `more`.
fn series(
    change: &[(&'static [u8; 2], i32)],
    more: &[(&'static [u8; 2], i32)],
) -> Vec<(&'static [u8; 2], i32)> {
    let mut v: Vec<(&'static [u8; 2], i32)> = UNMAPPED
        .iter()
        .map(|&(k, x)| {
            let new = change.iter().find(|c| c.0 == k);
            (k, new.map_or(x, |c| c.1))
        })
        .collect();
    v.extend_from_slice(more);
    v
}

const NO_MEMORY: &str = "Not enough memory for the records this slice declares";

/// The file fails with [`NO_MEMORY`] when no allocation may pass `most` bytes, and is read
/// without a limit.
fn fails_for_memory(data: &[u8], most: usize) {
    let (ret, err) = read_all(data.to_vec(), None, 1);
    assert!(ret >= 0, "{ret} {err}");
    let (ret, err) = limit::with(most, || read_all(data.to_vec(), None, 1));
    assert!(ret == -2 && err.contains(NO_MEMORY), "{ret} {err}");
}

#[test]
fn a_read_length_without_room_is_an_error() {
    let c = comp_header(&series(&[(b"RL", 8 << 20)], &[]), &[0]);
    fails_for_memory(&file(&[container(&c, 1, (-1, 0, 0), None)]), 4 * MIB);
}

#[test]
fn a_record_count_without_room_is_an_error() {
    let c = comp_header(&series(&[], &[]), &[0]);
    fails_for_memory(&file(&[container(&c, 200_000, (-1, 0, 0), None)]), 4 * MIB);
}

#[test]
fn a_feature_count_without_room_is_an_error() {
    // soft clips of a read without SEQ: one CIGAR operation each, no bits
    let s = series(
        &[(b"BF", 0), (b"AP", 5)],
        &[
            (b"FN", 1 << 20),
            (b"FC", i32::from(b'S')),
            (b"FP", 1),
            (b"SC", 0x41),
            (b"MQ", 9),
        ],
    );
    let d = file(&[container(&comp_header(&s, &[0]), 1, (-1, 0, 0), None)]);
    fails_for_memory(&d, 2 * MIB);
}

#[test]
fn a_tag_dictionary_without_room_is_an_error() {
    // one byte of the block is one tag list in memory
    let c = comp_header(&series(&[], &[]), &vec![0; MIB]);
    let d = file(&[container(&c, 1, (-1, 0, 0), None)]);
    assert!(read_all(d.clone(), None, 1).0 >= 0);
    assert_eq!(limit::with(4 * MIB, || read_all(d, None, 1)).0, -2);
}

/// Every decoder of a CRAM block gives an error, not a stopped program, when the size its
/// stream declares has no room.
#[test]
fn every_codec_reports_a_size_without_room() {
    use crate::codecs::flags::{ORDER, X_32, X_EXT, X_PACK, X_RLE, X_STRIPE};
    let n = MIB / 4;
    let one = vec![b'A'; n];
    let two: Vec<u8> = (0..n).map(|i| b"AC"[i * i % 7 % 2]).collect();
    let took = std::cell::RefCell::new(Vec::new());
    let check = |what: &str, want: &[u8], f: &dyn Fn() -> Option<Vec<u8>>| {
        assert!(f().as_deref() == Some(want), "{what}: with room");
        if limit::with(MIB / 8, f).is_some() {
            took.borrow_mut().push(what.to_string());
        }
    };
    // `xz -0 --check=crc32` of 256 KiB of 'A', and qualities as fqzcomp stores them
    let xz = "fd377a585a0000016922de36020021010c0000008f98419ce3ffff006a5d0020effbbffea3b15ee5f83fb2\
              aa2655f868704170150f8dfd1e4c1b8a42b719f4691871ae66238a8a4d2fa30dd97fa6e38c231153e059\
              18c5758ae277f8b6947f0c6ac0de744964e2e95c53b204d8f7440cab5f0d6d46e9e5c37688b79657acb6\
              4de1691d6fabfceb3a00000000d2c7acca000182018080100054f7e3eb3e300d8b020000000001595a";
    let xz: Vec<u8> = (0..xz.len() / 2)
        .map(|i| u8::from_str_radix(&xz[2 * i..2 * i + 2], 16).expect("hex"))
        .collect();
    check("xz", &one, &|| codecs::xz_decompress(&xz, n).ok());
    let quals: Vec<u8> = (0..n).map(|i| (i % 40) as u8).collect();
    let z = codecs::fqz_compress(4, &[256; MIB / 1024], &[0; MIB / 1024], &quals, 0).expect("fqz");
    check("fqzcomp", &quals, &|| {
        codecs::fqz_decompress(&z, n).ok().map(|d| d.data)
    });
    for d in [&one, &two] {
        for order in [0, 1] {
            let z = codecs::rans_compress(d, order).expect("rans");
            check("rans 4x8", d, &|| codecs::rans_uncompress(&z, n).ok());
        }
        for o in [0, X_32, X_STRIPE | (4 << 8), X_RLE, X_PACK, X_PACK | X_RLE] {
            for order in [o, o | ORDER] {
                let z = codecs::rans_compress_4x16(d, order).expect("rans nx16");
                check(&format!("rans nx16 {order:#x}"), d, &|| {
                    codecs::rans_uncompress_4x16(&z, n).ok()
                });
            }
        }
        for o in [0, X_EXT, X_STRIPE | (4 << 8), X_RLE, X_PACK] {
            for order in [o, o | ORDER] {
                let z = codecs::arith_compress(d, order).expect("arith");
                check(&format!("arith {order:#x}"), d, &|| {
                    codecs::arith_uncompress(&z, n).ok()
                });
            }
        }
        let z = codecs::bz2_compress(d, 9, 30, 2 * n).expect("bzip2");
        check("bzip2", d, &|| codecs::bz2_decompress(&z, n).ok());
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut gz, d).expect("gzip");
        let z = gz.finish().expect("gzip");
        check("gzip", d, &|| super::io::gzip_decompress(&z, n).ok());
    }
    let mut names = Vec::new();
    for i in 0..8_000 {
        names.extend_from_slice(format!("a_read_name_with_a_long_prefix_{i}\0").as_bytes());
    }
    let z = codecs::tok3_encode_names(&names, 3, false).expect("tok3");
    check("tok3", &names, &|| {
        codecs::tok3_decode_names(&z, 4 * n).ok()
    });
    let took = took.into_inner();
    assert!(took.is_empty(), "decoded without room: {took:?}");
}

/// A container before the range whose header gives the negated size of that header: C seeks
/// back by it and reads the same container for ever (cram_decode.c:3434).
#[test]
fn a_negative_container_length_ends_the_read() {
    let c = comp_header(&series(&[(b"AP", 1)], &[]), &[0]);
    let skipped = |start| {
        let back = -(container_header_len(&c, start) as i32);
        container(&c, 1, (0, start, 10), Some(back))
    };
    let far = CramRange {
        refid: 0,
        start: 5000,
        end: 6000,
    };
    // the first container of the file, and one after a container inside the range
    let whole = container(&c, 1, (0, 1, 90_000), None);
    for d in [file(&[skipped(1)]), file(&[whole, skipped(2)])] {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(read_all(d, Some(far), 4));
        });
        let (ret, err) = rx
            .recv_timeout(std::time::Duration::from_secs(20))
            .expect("the read does not end");
        assert!(
            ret == -2 && err.contains("Container header with a negative length"),
            "{ret} {err}"
        );
    }
}

/// The size of the container header itself (it does not depend on the length it gives).
fn container_header_len(comp: &[u8], start: i32) -> usize {
    let mut c = Container::new(0, 0);
    c.ref_seq_id = 0;
    c.ref_seq_start = i64::from(start);
    c.ref_seq_span = 10;
    c.num_records = 1;
    c.num_blocks = 3;
    c.landmarks = vec![comp.len() as i32];
    container_bytes(&c, 3).len()
}

/// BYTE_ARRAY_LEN inside BYTE_ARRAY_LEN: a few levels are read as C reads them, a header
/// that nests them without end is refused like an encoding the reader does not know (C
/// overflows its stack).
#[test]
fn byte_array_len_nests_only_so_deep() {
    let nested = |depth: usize| {
        // the innermost value: EXTERNAL block 7
        let (mut enc, mut data) = (E_EXTERNAL, vec![7u8]);
        // built from the inside out, back to front
        for _ in 0..depth {
            let mut head = Vec::new();
            for v in [E_EXTERNAL, 1, 7, enc, data.len() as i32] {
                itf8_put(&mut head, v);
            }
            head.append(&mut data);
            (enc, data) = (E_BYTE_ARRAY_LEN, head);
        }
        data
    };
    let mut err = Vec::new();
    let mut log = Log::new(&mut err);
    for depth in [1, 4] {
        let d = nested(depth);
        assert!(
            Codec::init(E_BYTE_ARRAY_LEN, &d, Ty::ByteArrayBlock, 3, &mut log).is_some(),
            "depth {depth}"
        );
    }
    let d = nested(20_000);
    assert!(Codec::init(E_BYTE_ARRAY_LEN, &d, Ty::ByteArrayBlock, 3, &mut log).is_none());
    let err = String::from_utf8_lossy(&err);
    assert!(
        err.contains("Unimplemented codec of type BYTE_ARRAY_LEN"),
        "{err}"
    );
}
