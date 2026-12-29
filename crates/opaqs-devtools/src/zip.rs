//! A ZIP file of a few small files, written and read back. All entries carry the same date
//! (1 January 1980, the first a ZIP file can hold): the package says nothing about when or
//! where it was made.
use flate2::Compression;
use flate2::read::DeflateDecoder;
use flate2::write::DeflateEncoder;
use std::io::{Read, Write};

const LOCAL: u32 = 0x0403_4b50;
const CENTRAL: u32 = 0x0201_4b50;
const END: u32 = 0x0605_4b50;
/// 1980-01-01.
const DATE: u16 = 1 << 5 | 1;

fn u16_to(out: &mut Vec<u8>, v: &[u16]) {
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
}

fn u32_to(out: &mut Vec<u8>, v: &[u32]) {
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
}

/// The ZIP file with these files (name, content), all deflated.
///
/// # Errors
/// A file or the whole is larger than a plain ZIP file can say.
pub fn write(files: &[(&str, &[u8])]) -> Result<Vec<u8>, String> {
    let small = |n: usize| u32::try_from(n).map_err(|_| "too large for a ZIP file".to_string());
    let (mut out, mut dir) = (Vec::new(), Vec::new());
    for (name, data) in files {
        let mut z = DeflateEncoder::new(Vec::new(), Compression::best());
        z.write_all(data).map_err(|e| e.to_string())?;
        let packed = z.finish().map_err(|e| e.to_string())?;
        let at = small(out.len())?;
        let name_len = name.len() as u16;
        // version needed 2.0, no flags, deflate, time, date
        let head = [20, 0, 8, 0, DATE];
        let sizes = [
            crc32fast::hash(data),
            small(packed.len())?,
            small(data.len())?,
        ];
        u32_to(&mut out, &[LOCAL]);
        u16_to(&mut out, &head);
        u32_to(&mut out, &sizes);
        u16_to(&mut out, &[name_len, 0]);
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&packed);
        u32_to(&mut dir, &[CENTRAL]);
        u16_to(&mut dir, &[20]);
        u16_to(&mut dir, &head);
        u32_to(&mut dir, &sizes);
        // no extra field, no comment, disk 0, no attributes
        u16_to(&mut dir, &[name_len, 0, 0, 0, 0]);
        u32_to(&mut dir, &[0, at]);
        dir.extend_from_slice(name.as_bytes());
    }
    let (at, n) = (small(out.len())?, files.len() as u16);
    let len = small(dir.len())?;
    out.extend_from_slice(&dir);
    u32_to(&mut out, &[END]);
    u16_to(&mut out, &[0, 0, n, n]);
    u32_to(&mut out, &[len, at]);
    u16_to(&mut out, &[0]);
    Ok(out)
}

/// The files of a ZIP file as [`write`] makes it, every checksum compared.
///
/// # Errors
/// What is wrong with it.
pub fn read(zip: &[u8]) -> Result<Vec<(String, Vec<u8>)>, String> {
    let u16_at = |o: usize| -> Result<usize, String> {
        let b = zip.get(o..o + 2).ok_or("the ZIP file is cut")?;
        Ok(usize::from(u16::from_le_bytes([b[0], b[1]])))
    };
    let u32_at = |o: usize| -> Result<usize, String> { Ok(u16_at(o)? | u16_at(o + 2)? << 16) };
    let end = zip.len().checked_sub(22).ok_or("not a ZIP file")?;
    if u32_at(end)? != END as usize {
        return Err("no end record".into());
    }
    let mut files = Vec::new();
    let mut o = u32_at(end + 16)?;
    for _ in 0..u16_at(end + 10)? {
        if u32_at(o)? != CENTRAL as usize {
            return Err("the directory is damaged".into());
        }
        let (crc, packed, len) = (u32_at(o + 16)?, u32_at(o + 20)?, u32_at(o + 24)?);
        let name_len = u16_at(o + 28)?;
        let local = u32_at(o + 42)?;
        let name = zip.get(o + 46..o + 46 + name_len).ok_or("a cut name")?;
        let name = String::from_utf8_lossy(name).into_owned();
        if u32_at(local)? != LOCAL as usize || u32_at(local + 14)? != crc {
            return Err(format!("{name}: directory and file disagree"));
        }
        let start = local + 30 + u16_at(local + 26)?;
        let body = zip.get(start..start + packed).ok_or("a cut file")?;
        let mut data = Vec::new();
        DeflateDecoder::new(body)
            .read_to_end(&mut data)
            .map_err(|e| format!("{name}: {e}"))?;
        if data.len() != len || crc32fast::hash(&data) as usize != crc {
            return Err(format!("{name}: the checksum differs"));
        }
        files.push((name, data));
        o += 46 + name_len;
    }
    Ok(files)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_written_is_read_and_damage_is_seen() {
        let big: Vec<u8> = (0..200_000u32)
            .flat_map(|i| i.wrapping_mul(i).to_le_bytes())
            .collect();
        let files: [(&str, &[u8]); 3] = [("a.txt", b"hello\r\n"), ("empty", b""), ("big", &big)];
        let z = write(&files).expect("write");
        let back = read(&z).expect("read");
        assert_eq!(back.len(), 3);
        for (f, b) in files.iter().zip(&back) {
            assert_eq!((f.0, f.1), (b.0.as_str(), b.1.as_slice()));
        }
        // the known layout of the first header
        assert_eq!(z[..8], [0x50, 0x4b, 3, 4, 20, 0, 0, 0]);
        assert_eq!(z[10..14], [0, 0, 0x21, 0]);
        let mut bad = z.clone();
        bad[1000] ^= 4;
        assert!(read(&bad).is_err());
        assert!(read(&z[..z.len() - 1]).is_err());
    }
}
