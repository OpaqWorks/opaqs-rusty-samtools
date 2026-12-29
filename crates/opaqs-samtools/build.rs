//! The icon and the version resource of `OpaqsRustySamtools.exe` (the version is the crate's).
//! `opaqs-release` refuses an EXE without them; a build without the Windows SDK only warns.

fn main() {
    const ICON: &str = "assets/opaqs-rusty-samtools.ico";
    println!("cargo:rerun-if-changed={ICON}");
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        let mut res = winresource::WindowsResource::new();
        res.set_icon(ICON);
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
