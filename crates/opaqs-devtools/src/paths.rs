//! No folder and no name of the PC that builds may be in the EXE: the compiler is told to
//! write other prefixes, and the EXE is searched afterwards.
use std::path::Path;

/// What the EXE must not name: a text for the report, and the bytes that were looked for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Forbidden {
    pub what: &'static str,
    pub text: String,
}

/// The rustflags of the release build: the C runtime inside the EXE, and the folders of this
/// PC replaced in every path the compiler writes. A later prefix wins over an earlier one.
///
/// `-x86-branches-within-32B-boundaries` pads the code so that no branch lies across a 32-byte
/// boundary: Intel's microcode for the processors of the years 2015 to 2019 runs such branches
/// slowly. It asks for nothing of the processor and changes no result.
///
/// # Errors
/// A folder that a TOML literal string cannot hold.
pub fn rustflags(home: &str, cargo_home: &str, workspace: &str) -> Result<String, String> {
    let registry = format!("{cargo_home}\\registry\\src");
    let mut flags: Vec<String> = [
        "-C",
        "target-feature=+crt-static",
        "-C",
        "llvm-args=-x86-branches-within-32B-boundaries",
    ]
    .map(String::from)
    .into();
    for (from, to) in [
        (home, "home"),
        (cargo_home, "cargo"),
        (&registry, "crates"),
        (workspace, "opaqs"),
    ] {
        if from.contains(['\'', '=', '\n']) {
            return Err(format!("cannot name this folder to the compiler: {from}"));
        }
        flags.push(format!("--remap-path-prefix={from}={to}"));
    }
    let list: Vec<String> = flags.iter().map(|f| format!("'{f}'")).collect();
    Ok(format!(
        "target.x86_64-pc-windows-msvc.rustflags=[{}]",
        list.join(",")
    ))
}

/// The first folder below the drive: everything of a project at `X:\a\b` lies in `X:\a`.
fn top_folder(p: &Path) -> Option<String> {
    let mut all: Vec<&Path> = p.ancestors().collect();
    all.pop(); // the drive itself
    all.last().map(|p| p.display().to_string())
}

/// The folders and names to look for. `names` (user, computer) shorter than four letters say
/// nothing and are left out.
pub fn forbidden(folders: &[&Path], names: &[&str]) -> Vec<Forbidden> {
    let mut v: Vec<Forbidden> = Vec::new();
    let mut add = |what, text: String| {
        if !text.is_empty() && !v.iter().any(|f| f.text == text) {
            v.push(Forbidden { what, text });
        }
    };
    for f in folders {
        add("folder", f.display().to_string());
        if let Some(t) = top_folder(f) {
            add("folder", t);
        }
    }
    for n in names {
        if n.len() >= 4 {
            add("name", (*n).to_string());
        }
    }
    v
}

/// `Some(offset)` of `needle` in `hay`, both lower case.
fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    let (&first, rest) = needle.split_first()?;
    let mut at = 0;
    while let Some(i) = hay[at..].iter().position(|&b| b == first) {
        at += i;
        if hay[at + 1..].starts_with(rest) {
            return Some(at);
        }
        at += 1;
    }
    None
}

/// The first of `list` that `exe` holds, in any letter case, with `\`, `/` or `\\` between
/// the folders, in 8-bit or 16-bit characters: what it is and the text around it.
pub fn named(exe: &[u8], list: &[Forbidden]) -> Option<String> {
    let hay = exe.to_ascii_lowercase();
    for f in list {
        let t = f.text.to_ascii_lowercase();
        let wide = |s: &str| -> Vec<u8> { s.encode_utf16().flat_map(u16::to_le_bytes).collect() };
        let slashes = t.replace('\\', "/");
        for form in [
            t.clone().into_bytes(),
            slashes.clone().into_bytes(),
            t.replace('\\', "\\\\").into_bytes(),
            wide(&t),
            wide(&slashes),
        ] {
            if let Some(at) = find(&hay, &form) {
                let near: String = exe[at.saturating_sub(20)..(at + 120).min(exe.len())]
                    .iter()
                    .map(|&b| {
                        if (0x20..0x7f).contains(&b) {
                            b as char
                        } else {
                            '.'
                        }
                    })
                    .collect();
                return Some(format!("{} {}, near: {near}", f.what, f.text));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_flags_replace_the_registry_after_the_home_folder() {
        let f = rustflags(r"X:\home\me", r"X:\home\me\.cargo", r"X:\work\ws").expect("flags");
        assert_eq!(
            f,
            r"target.x86_64-pc-windows-msvc.rustflags=['-C','target-feature=+crt-static','-C','llvm-args=-x86-branches-within-32B-boundaries','--remap-path-prefix=X:\home\me=home','--remap-path-prefix=X:\home\me\.cargo=cargo','--remap-path-prefix=X:\home\me\.cargo\registry\src=crates','--remap-path-prefix=X:\work\ws=opaqs']"
        );
        assert!(rustflags(r"X:\o'neil", "a", "b").is_err());
    }

    #[test]
    #[cfg(windows)]
    fn every_spelling_of_a_folder_is_found() {
        let list = forbidden(&[Path::new(r"X:\Work\deep\ws")], &["somebody", "abc"]);
        let texts: Vec<&str> = list.iter().map(|f| f.text.as_str()).collect();
        assert_eq!(texts, [r"X:\Work\deep\ws", r"X:\Work", "somebody"]);
        let wide: Vec<u8> = r"x:\work\other"
            .encode_utf16()
            .flat_map(u16::to_le_bytes)
            .collect();
        for exe in [
            br"..panicked at X:\work\deep\ws\a.rs".to_vec(),
            b"..x:/WORK/deep/a.rs".to_vec(),
            br"..X:\\Work\\deep".to_vec(),
            [b"\x01\x02".as_slice(), &wide].concat(),
            b"C:\\Users\\SomeBody\\x".to_vec(),
        ] {
            assert!(named(&exe, &list).is_some(), "{exe:?}");
        }
        assert_eq!(named(b"opaqs\\crates\\a.rs abc xx:\\w", &list), None);
        let hit = named(b"\x00at X:\\Work\\q\xff", &list).expect("found");
        assert_eq!(hit, r"folder X:\Work, near: .at X:\Work\q.");
    }
}
