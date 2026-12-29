//! `opaqs-release`: the release of `OpaqsRustySamtools`, from the tests to the ZIP file.
//!
//! 1. `cargo fmt --check`, clippy and the tests of the two crates (`--skip-tests`: not).
//! 2. The release build, with the folders of this PC replaced in every path.
//! 3. The EXE is searched for those folders, the user's and the computer's name, its icon
//!    and version resource are looked up, and it is started.
//! 4. `OpaqsRustySamtools-<version>-win64.zip` is written, read back and compared.
//!
//! Exit code 0 only when every step passed. Nothing is uploaded or installed.
use opaqs_devtools::{icon, package, paths, zip};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};

const PACKAGES: [&str; 4] = ["-p", "opaqs-hts", "-p", "opaqs-samtools"];
const EXE: &str = "OpaqsRustySamtools.exe";
const ICON: &str = "crates/opaqs-samtools/assets/opaqs-rusty-samtools.ico";

const USAGE: &str = "opaqs-release --out DIR [--skip-tests] [--jobs N]\n\
                     opaqs-release --write-icon\n\
                     \x20 --out DIR      where the ZIP file is written\n\
                     \x20 --skip-tests   no fmt, clippy and tests (a dry run)\n\
                     \x20 --jobs N       parallel jobs of cargo\n\
                     \x20 --write-icon   only draw the icon into the source tree\n";

#[derive(Debug, Default)]
struct Args {
    out: Option<PathBuf>,
    skip_tests: bool,
    jobs: Option<u32>,
    write_icon: bool,
}

fn parse(mut it: impl Iterator<Item = String>) -> Result<Args, String> {
    let mut a = Args::default();
    while let Some(w) = it.next() {
        let mut value = || it.next().ok_or(format!("{w} needs a value"));
        match w.as_str() {
            "--out" => a.out = Some(PathBuf::from(value()?)),
            "--jobs" => a.jobs = Some(value()?.parse().map_err(|_| "--jobs needs a number")?),
            "--skip-tests" => a.skip_tests = true,
            "--write-icon" => a.write_icon = true,
            _ => return Err(format!("unknown argument {w}")),
        }
    }
    if a.out.is_none() && !a.write_icon {
        return Err("--out DIR is missing".into());
    }
    Ok(a)
}

/// The cargo workspace this tool was built from.
fn workspace() -> PathBuf {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    here.ancestors().nth(2).unwrap_or(here).to_path_buf()
}

/// `cargo` in the workspace, without network, and without flags of the caller's shell that
/// would replace the ones given here.
fn cargo(ws: &Path, args: &[&str], jobs: Option<u32>) -> Command {
    let mut c = Command::new("cargo");
    c.current_dir(ws)
        .args(args)
        .env_remove("RUSTFLAGS")
        .env_remove("CARGO_ENCODED_RUSTFLAGS");
    if args[0] != "fmt" {
        c.arg("--frozen");
        if let Some(n) = jobs {
            c.args(["--jobs", &n.to_string()]);
        }
    }
    c
}

fn step(name: &str) {
    println!("\n=== {name}");
}

fn gates(ws: &Path, jobs: Option<u32>) -> Result<(), String> {
    let run = |args: Vec<&str>, tail: &[&str]| -> Result<(), String> {
        step(&format!("cargo {}", args.join(" ")));
        let s = cargo(ws, &args, jobs)
            .args(tail)
            .status()
            .map_err(|e| format!("cargo does not start: {e}"))?;
        s.success()
            .then_some(())
            .ok_or(format!("cargo {} failed", args[0]))
    };
    run([&["fmt"][..], &PACKAGES].concat(), &["--", "--check"])?;
    run(
        [&["clippy"][..], &PACKAGES, &["--all-targets"]].concat(),
        &["--", "-D", "warnings"],
    )?;
    run([&["test"][..], &PACKAGES].concat(), &[])
}

/// The release build: the path of the EXE, from cargo's own messages.
fn build(ws: &Path, flags: &str, jobs: Option<u32>) -> Result<PathBuf, String> {
    step("cargo build --release -p opaqs-samtools (paths replaced)");
    let o = cargo(ws, &["build", "--release", "-p", "opaqs-samtools"], jobs)
        .args(["--message-format=json-render-diagnostics", "--config"])
        .arg(flags)
        .stderr(Stdio::inherit())
        .output()
        .map_err(|e| format!("cargo does not start: {e}"))?;
    if !o.status.success() {
        return Err("the build failed".into());
    }
    String::from_utf8_lossy(&o.stdout)
        .lines()
        .filter_map(|l| serde_json::from_str::<serde_json::Value>(l).ok())
        .filter_map(|m| m["executable"].as_str().map(PathBuf::from))
        .find(|p| p.file_name().is_some_and(|n| n == EXE))
        .ok_or(format!("cargo names no {EXE}"))
}

/// What `EXE --version-only` says: the program's version and the samtools release.
fn versions(text: &str) -> Option<(String, String)> {
    let (compat, rest) = text.trim_end().split_once("+htslib-")?;
    let own = rest
        .split_once(" (OpaqsRustySamtools ")?
        .1
        .strip_suffix(')')?;
    Some((own.to_string(), compat.to_string()))
}

fn output(exe: &Path, arg: &str) -> Result<String, String> {
    let o = Command::new(exe)
        .arg(arg)
        .stdin(Stdio::null())
        .output()
        .map_err(|e| format!("the EXE does not start: {e}"))?;
    if !o.status.success() {
        return Err(format!("{EXE} {arg}: {}", o.status));
    }
    String::from_utf8(o.stdout).map_err(|e| e.to_string())
}

fn holds(exe: &[u8], what: &[u8]) -> bool {
    exe.windows(what.len()).any(|w| w == what)
}

/// The checks of the finished EXE: its version and the samtools release.
fn check_exe(
    path: &Path,
    exe: &[u8],
    list: &[paths::Forbidden],
) -> Result<(String, String), String> {
    step("the EXE");
    if let Some(hit) = paths::named(exe, list) {
        return Err(format!("the EXE names this PC: {hit}"));
    }
    println!("no folder and no name of this PC in {} bytes", exe.len());
    if holds(exe, b"VCRUNTIME140") {
        return Err("the EXE needs the Visual C++ runtime".into());
    }
    let version = output(path, "version")?;
    let only = output(path, "--version-only")?;
    let (own, compat) = versions(&only).ok_or(format!("--version-only says {only:?}"))?;
    // a build with the test-only model says so in its first line
    if !version.starts_with(&format!(
        "OpaqsRustySamtools {own} (samtools {compat} compatible)\n"
    )) {
        return Err("`version` does not begin with the program's name".into());
    }
    let wide = |s: &str| -> Vec<u8> { s.encode_utf16().flat_map(u16::to_le_bytes).collect() };
    for (what, bytes) in [
        ("the icon", icon::png(256)),
        ("a version resource", wide("ProductVersion")),
        ("its version", wide(&own)),
        (
            "the samtools release",
            wide(&format!("samtools {compat} compatible")),
        ),
    ] {
        if !holds(exe, &bytes) {
            return Err(format!("the EXE lacks {what}"));
        }
    }
    println!("version {own}, samtools {compat} compatible, icon and version resource found");
    Ok((own, compat))
}

/// The package: written, read back, every checksum of its list computed again.
fn pack(ws: &Path, exe: &[u8], version: &str, compat: &str, out: &Path) -> Result<PathBuf, String> {
    step("the package");
    let read = |n: &str| {
        let p = ws.join("crates/opaqs-samtools").join(n);
        std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))
    };
    let (samtools, htslib) = (read("LICENSE-samtools")?, read("LICENSE-htslib")?);
    let (own, third) = (read("LICENSE")?, read("THIRD-PARTY-LICENSES.txt")?);
    let readme = package::readme(version, compat);
    let mut files: Vec<(&str, &[u8])> = vec![
        (EXE, exe),
        ("LICENSE", &own),
        ("LICENSE-samtools", &samtools),
        ("LICENSE-htslib", &htslib),
        ("README.txt", readme.as_bytes()),
        ("THIRD-PARTY-LICENSES.txt", &third),
    ];
    for (name, data) in &files[1..] {
        // (the licences of others are given as they are, addresses included)
        if *name == "THIRD-PARTY-LICENSES.txt" {
            continue;
        }
        if let Some(f) = package::text_fault(&String::from_utf8_lossy(data)) {
            return Err(format!("{name}, {f}"));
        }
    }
    let sums = package::sums(&files);
    files.push(("SHA256SUMS.txt", sums.as_bytes()));
    let data = zip::write(&files)?;
    let path = out.join(format!("OpaqsRustySamtools-{version}-win64.zip"));
    std::fs::create_dir_all(out).map_err(|e| format!("{}: {e}", out.display()))?;
    std::fs::write(&path, &data).map_err(|e| format!("{}: {e}", path.display()))?;
    let back = std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let back = zip::read(&back)?;
    if back.len() != files.len()
        || !back
            .iter()
            .zip(&files)
            .all(|(b, f)| b.0 == f.0 && b.1 == f.1)
    {
        return Err("the ZIP file does not hold what was put in".into());
    }
    for (name, d) in &back {
        println!("{:>10}  {}  {name}", d.len(), package::sha256(d));
    }
    println!(
        "{:>10}  {}  {}",
        data.len(),
        package::sha256(&data),
        path.display()
    );
    Ok(path)
}

fn run(a: &Args) -> Result<PathBuf, String> {
    let ws = workspace();
    let ico = ws.join(ICON);
    if a.write_icon {
        if let Some(d) = ico.parent() {
            std::fs::create_dir_all(d).map_err(|e| e.to_string())?;
        }
        std::fs::write(&ico, icon::ico()).map_err(|e| format!("{}: {e}", ico.display()))?;
        return Ok(ico);
    }
    let out = a.out.as_ref().ok_or("--out DIR is missing")?;
    let out = std::path::absolute(out).map_err(|e| e.to_string())?;
    if std::fs::read(&ico).ok() != Some(icon::ico()) {
        return Err(format!(
            "{ICON} is not the icon of this tool: run --write-icon"
        ));
    }
    let env = |n: &str| std::env::var(n).unwrap_or_default();
    let home = env("USERPROFILE");
    if home.is_empty() {
        return Err("USERPROFILE is not set: it is not known which folder to look for".into());
    }
    let cargo_home = match env("CARGO_HOME") {
        c if c.is_empty() => format!("{home}\\.cargo"),
        c => c,
    };
    if a.skip_tests {
        println!("--skip-tests: fmt, clippy and tests were not run");
    } else {
        gates(&ws, a.jobs)?;
    }
    let flags = paths::rustflags(&home, &cargo_home, &ws.display().to_string())?;
    let path = build(&ws, &flags, a.jobs)?;
    let exe = std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let user = Path::new(&home)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let list = paths::forbidden(
        &[&ws, Path::new(&home), Path::new(&cargo_home), &path],
        &[&user, &env("USERNAME"), &env("COMPUTERNAME")],
    );
    let (version, compat) = check_exe(&path, &exe, &list)?;
    pack(&ws, &exe, &version, &compat, &out)
}

fn main() -> ExitCode {
    let args = match parse(std::env::args().skip(1)) {
        Ok(a) => a,
        Err(e) => {
            eprint!("{e}\n{USAGE}");
            return ExitCode::FAILURE;
        }
    };
    match run(&args) {
        Ok(p) => {
            println!("\nOK: {}", p.display());
            ExitCode::SUCCESS
        }
        Err(e) => {
            println!("\nFAILED: {e}\nNothing to ship.");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arguments() {
        let p = |a: &[&str]| parse(a.iter().map(|s| (*s).to_string()));
        let a = p(&["--out", "x", "--skip-tests", "--jobs", "6"]).expect("arguments");
        assert_eq!(
            (a.out, a.skip_tests, a.jobs),
            (Some("x".into()), true, Some(6))
        );
        assert!(p(&["--write-icon"]).expect("arguments").write_icon);
        for bad in [&[][..], &["--out"], &["--jobs", "x"], &["--install"]] {
            assert!(p(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn the_version_of_an_exe() {
        assert_eq!(
            versions("1.25+htslib-1.25 (OpaqsRustySamtools 1.0.0)\n"),
            Some(("1.0.0".into(), "1.25".into()))
        );
        assert_eq!(versions("samtools 1.25"), None);
    }
}
