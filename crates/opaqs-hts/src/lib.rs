//! `opaqs-hts`: the SAM/BAM half of htslib 1.25, ported rule for rule to Rust.
//!
//! Derived from htslib (MIT/Expat, Copyright (C) Genome Research Ltd.); see `LICENSE-htslib`.
//!
//! * [`bgzf`], [`bam`], [`fasta`]: the seed engine copied from `opaqs-bam-extractor`
//!   (parallel whole-file BGZF inflate, `.bai`, record views, `.fai`).
//! * [`log`]: `hts_log` and `errno`.
//! * [`getopt`]: glibc `getopt_long`.
//! * [`kstring`]: `kputw`/`kputll`/`kputd` and C `%g`.
//! * [`hfile`], [`bgzfio`]: htslib's `hFILE` and BGZF reader/writer.
//!   [`ldinflate`]: libdeflate 1.26's decoder for BGZF blocks and its verdict on damaged ones.
//! * [`tpool`]: the worker threads of `-@`; the BGZF, SAM and CRAM readers and writers use
//!   them.
//! * [`record`]: `bam1_t` and its helpers; [`sam`]: `sam_parse1` / `sam_format1`;
//!   [`fastq`]: the FASTQ/FASTA record writer (`fastq_format1`, `fastq_state_set`).
//! * [`header`]: `sam_hdr_t` / `sam_hrecs_t`; [`htsfile`]: `htsFile` reading and writing.
//! * [`index`]: `.bai`/`.csi` loading for `idxstats`; [`idxbuild`]: building them;
//!   [`khash`]: htslib's integer hash table (its bucket order is the order of the bins).
//! * [`ksort`]: `ksort.h` (merge sort, heap, introsort); [`rand48`]: `os/rand.c`.
//! * [`pileup`]: the pileup engine of `sam.c`; [`probaln`], [`realn`]: BAQ; [`mods`]:
//!   `sam_mods.c`; [`cnum`]: C's float-to-int conversions and atoi as x86-64 does them.
//! * [`codecs`]: the rANS 4x8, rANS Nx16 and arithmetic codecs of CRAM (htscodecs 1.6.7).
//! * [`zlib`]: zlib 1.4's deflate (`deflate.c`, `trees.c`), for BGZF's gzip mode (the
//!   `.crai` index).
#![allow(
    // ported functions keep the shape and the variable names (p, q, s, b, c) of the C
    // source so that they can be checked against it line by line
    clippy::too_many_lines,
    clippy::many_single_char_names,
    clippy::similar_names,
    // C's integer conversions (uint32 -> int32 and so on) are reproduced on purpose
    clippy::cast_possible_wrap,
    // htslib's BGZF state is a set of flags; the struct mirrors it
    clippy::struct_excessive_bools,
    // htslib reports the error itself (to the Log) and returns only "failed"
    clippy::result_unit_err,
    // seed code copied from opaqs-bam-extractor keeps its own style
    clippy::format_collect,
    clippy::naive_bytecount,
    clippy::single_match_else,
    clippy::doc_markdown
)]
pub mod bam;
pub mod bgzf;
mod bgzf_mt;
pub mod bgzfio;
pub mod cnum;
pub mod codecs;
pub mod cram;
pub mod deflate;
pub mod errmod;
pub mod expr;
pub mod faidx;
pub mod fasta;
pub mod fastq;
pub mod getopt;
pub mod header;
pub mod hfile;
pub mod htsfile;
pub mod idxbuild;
pub mod index;
pub mod itr;
pub mod khash;
pub mod kseq;
pub mod ksort;
pub mod kstring;
pub mod ldinflate;
pub mod log;
pub mod md5;
pub mod mods;
pub mod pileup;
pub mod probaln;
pub mod rand48;
pub mod realn;
pub mod record;
pub mod regex;
mod room;
pub mod sam;
mod sam_mt;
pub mod samout;
pub mod tpool;
pub mod zlib;
