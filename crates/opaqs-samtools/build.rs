//! The version as it is shown, and the icon and the version resource of
//! `OpaqsRustySamtools.exe`. `opaqs-release` refuses an EXE without them; a build without the
//! Windows SDK only warns.

/// The crate's version `1.25.0-R6` is shown as `1.25-R6`: the samtools release, and the
/// count of this program (in Rust) for it. Also the four numbers of it.
fn version() -> (String, [u64; 4]) {
    let of = |k: &str| std::env::var(format!("CARGO_PKG_VERSION_{k}")).unwrap_or_default();
    let (major, minor, own) = (of("MAJOR"), of("MINOR"), of("PRE"));
    let number = |n: &str| {
        let n = n.parse().ok();
        n.expect("the version is to be SAMTOOLS.0-ROWN, as in 1.25.0-R6")
    };
    assert_eq!(of("PATCH"), "0", "samtools has two numbers");
    let numbers = [
        number(&major),
        number(&minor),
        0,
        number(own.strip_prefix('R').unwrap_or_default()),
    ];
    (format!("{major}.{minor}-{own}"), numbers)
}

fn main() {
    const ICON: &str = "assets/opaqs-rusty-samtools.ico";
    println!("cargo:rerun-if-changed={ICON}");
    println!("cargo:rerun-if-changed=build.rs");
    let (version, numbers) = version();
    println!("cargo:rustc-env=OPAQS_VERSION={version}");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        let mut res = winresource::WindowsResource::new();
        res.set_icon(ICON);
        let packed = numbers.iter().fold(0, |v, n| (v << 16) | (n & 0xffff));
        res.set_version_info(winresource::VersionInfo::FILEVERSION, packed);
        res.set_version_info(winresource::VersionInfo::PRODUCTVERSION, packed);
        res.set("FileVersion", &version);
        res.set("ProductVersion", &version);
        res.set("ProductName", "OpaqsRustySamtools");
        res.set(
            "FileDescription",
            "OpaqsRustySamtools (samtools 1.25 compatible)",
        );
        res.set(
            "LegalCopyright",
            "Port of samtools and htslib, Copyright (C) Genome Research Ltd. MIT/Expat licence.",
        );
        res.set("InternalName", "OpaqsRustySamtools");
        res.set("OriginalFilename", "OpaqsRustySamtools.exe");
        if let Err(e) = res.compile_for("OpaqsRustySamtools") {
            println!("cargo:warning=no icon and version resource: {e}");
        }
    }
}
