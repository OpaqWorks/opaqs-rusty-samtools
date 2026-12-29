//! The icon of the EXE, drawn here: a reference line and the reads below it, with one column
//! where the reads differ from it.
//!
//! Every shape lies on a grid of 16 by 16, so that the edges are sharp at 16, 32, 48, 64, 128
//! and 256 pixels.
use flate2::Compression;
use flate2::write::ZlibEncoder;
use std::io::Write;

/// The sizes in the `.ico`, as Windows asks for them at the usual display scales.
pub const SIZES: [usize; 9] = [16, 20, 24, 32, 40, 48, 64, 128, 256];

type Rgb = [f64; 3];

const GROUND: Rgb = [22., 50., 74.];
const REFERENCE: Rgb = [232., 238., 242.];
const READ: Rgb = [224., 112., 58.];
const VARIANT: Rgb = [86., 208., 190.];

/// Left, top, right, bottom on the grid, corner radius, colour; later ones lie on top.
const SHAPES: [([f64; 4], f64, Rgb); 9] = [
    ([0., 0., 16., 16.], 3.5, GROUND),
    ([2., 2., 14., 4.], 0.5, REFERENCE),
    ([2., 6., 9., 8.], 0.5, READ),
    ([11., 6., 14., 8.], 0.5, READ),
    ([4., 9., 14., 11.], 0.5, READ),
    ([2., 12., 11., 14.], 0.5, READ),
    ([6., 6., 8., 8.], 0., VARIANT),
    ([6., 9., 8., 11.], 0., VARIANT),
    ([6., 12., 8., 14.], 0., VARIANT),
];

fn inside(b: &[f64; 4], radius: f64, x: f64, y: f64) -> bool {
    // the distance to the rectangle whose corners are the centres of the rounded ones
    let dx = (b[0] + radius - x).max(x - (b[2] - radius)).max(0.);
    let dy = (b[1] + radius - y).max(y - (b[3] - radius)).max(0.);
    if radius > 0. {
        dx * dx + dy * dy <= radius * radius
    } else {
        dx + dy <= 0.
    }
}

/// The picture at `size` pixels: RGBA rows from the top, 8 by 8 samples in every pixel.
pub fn draw(size: usize) -> Vec<[u8; 4]> {
    const S: usize = 8;
    let unit = 16. / (size * S) as f64;
    let mut out = Vec::with_capacity(size * size);
    for py in 0..size {
        for px in 0..size {
            let mut sum = [0f64; 3];
            let mut hits = 0;
            for s in 0..S * S {
                let x = ((px * S + s % S) as f64 + 0.5) * unit;
                let y = ((py * S + s / S) as f64 + 0.5) * unit;
                if let Some(c) = SHAPES
                    .iter()
                    .rev()
                    .find(|(b, r, _)| inside(b, *r, x, y))
                    .map(|s| s.2)
                {
                    hits += 1;
                    for (a, v) in sum.iter_mut().zip(c) {
                        *a += v;
                    }
                }
            }
            let mean = |v: f64| (v / f64::from(hits.max(1))).round() as u8;
            let alpha = (f64::from(hits) * 255. / (S * S) as f64).round() as u8;
            out.push([mean(sum[0]), mean(sum[1]), mean(sum[2]), alpha]);
        }
    }
    out
}

/// The picture as a PNG file (8-bit RGBA).
pub fn png(size: usize) -> Vec<u8> {
    let mut raw = Vec::with_capacity(size * (size * 4 + 1));
    for row in draw(size).chunks(size) {
        raw.push(0); // no filter
        raw.extend(row.iter().flatten());
    }
    let mut z = ZlibEncoder::new(Vec::new(), Compression::best());
    z.write_all(&raw).expect("a write to memory");
    let data = z.finish().expect("a write to memory");
    let mut head = Vec::new();
    head.extend_from_slice(&(size as u32).to_be_bytes());
    head.extend_from_slice(&(size as u32).to_be_bytes());
    head.extend_from_slice(&[8, 6, 0, 0, 0]);
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    for (kind, body) in [(b"IHDR", head), (b"IDAT", data), (b"IEND", Vec::new())] {
        out.extend_from_slice(&(body.len() as u32).to_be_bytes());
        let start = out.len();
        out.extend_from_slice(kind);
        out.extend_from_slice(&body);
        let crc = crc32fast::hash(&out[start..]);
        out.extend_from_slice(&crc.to_be_bytes());
    }
    out
}

/// The picture as the bitmap of an icon: `BITMAPINFOHEADER` with twice the height, BGRA rows
/// from the bottom, then the 1-bit mask.
fn bitmap(size: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for v in [40u32, size as u32, 2 * size as u32] {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&[1, 0, 32, 0]); // planes, bits
    out.extend_from_slice(&[0; 24]);
    let px = draw(size);
    for row in px.chunks(size).rev() {
        for &[r, g, b, a] in row {
            out.extend_from_slice(&[b, g, r, a]);
        }
    }
    for row in px.chunks(size).rev() {
        let mut mask = vec![0u8; size.div_ceil(32) * 4];
        for (x, p) in row.iter().enumerate() {
            if p[3] == 0 {
                mask[x / 8] |= 0x80 >> (x % 8);
            }
        }
        out.extend_from_slice(&mask);
    }
    out
}

/// The `.ico` file with every size of [`SIZES`]: bitmaps, and a PNG for 256.
pub fn ico() -> Vec<u8> {
    let images: Vec<Vec<u8>> = SIZES
        .iter()
        .map(|&s| if s == 256 { png(s) } else { bitmap(s) })
        .collect();
    let mut out = vec![0, 0, 1, 0];
    out.extend_from_slice(&(SIZES.len() as u16).to_le_bytes());
    let mut at = 6 + 16 * SIZES.len();
    for (&s, i) in SIZES.iter().zip(&images) {
        let edge = if s == 256 { 0 } else { s as u8 };
        out.extend_from_slice(&[edge, edge, 0, 0, 1, 0, 32, 0]);
        out.extend_from_slice(&(i.len() as u32).to_le_bytes());
        out.extend_from_slice(&(at as u32).to_le_bytes());
        at += i.len();
    }
    for i in images {
        out.extend_from_slice(&i);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_picture_is_sharp_at_16() {
        let p = draw(16);
        let at = |x: usize, y: usize| p[y * 16 + x];
        assert_eq!(at(0, 0)[3], 0);
        assert_eq!(at(8, 1), [22, 50, 74, 255]);
        assert_eq!(at(8, 2), [232, 238, 242, 255]);
        assert_eq!(at(8, 4), [22, 50, 74, 255]);
        assert_eq!(at(4, 7), [224, 112, 58, 255]);
        assert_eq!(at(7, 13), [86, 208, 190, 255]);
        assert_eq!(at(9, 7), [22, 50, 74, 255]);
    }

    #[test]
    fn the_ico_file_says_where_its_images_are() {
        let f = ico();
        assert_eq!(f[..6], [0, 0, 1, 0, 9, 0]);
        let n = |o: usize| u32::from_le_bytes([f[o], f[o + 1], f[o + 2], f[o + 3]]) as usize;
        let mut at = 6 + 16 * 9;
        for (i, &s) in SIZES.iter().enumerate() {
            let e = 6 + 16 * i;
            assert_eq!(usize::from(f[e]), s % 256);
            assert_eq!(n(e + 12), at);
            if s == 256 {
                assert_eq!(f[at..at + 4], *b"\x89PNG");
            } else {
                assert_eq!((n(at), n(at + 4), n(at + 8)), (40, s, 2 * s));
                assert_eq!(n(e + 8), 40 + s * s * 4 + s * s.div_ceil(32) * 4);
            }
            at += n(e + 8);
        }
        assert_eq!(at, f.len());
    }

    #[test]
    fn the_file_beside_the_exe_is_this_picture() {
        let p = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../opaqs-samtools/assets/opaqs-rusty-samtools.ico"
        );
        let f = std::fs::read(p).expect("the icon: run opaqs-release --write-icon");
        assert!(f == ico(), "run opaqs-release --write-icon");
    }
}
