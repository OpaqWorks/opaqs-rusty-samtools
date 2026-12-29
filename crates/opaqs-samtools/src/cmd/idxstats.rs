//! `samtools idxstats` (bam_index.c: `bam_idxstats`, `slow_idxstats`).
use crate::Io;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{Format, HtsFile};
use opaqs_hts::index::sam_index_load2;
use opaqs_hts::log::Log;
use opaqs_hts::record::{BAM_FUNMAP, Bam1};
use std::io::Write;

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools idxstats [options] <in.bam>\n  -X           Include customized index file\n",
    );
    sam_global_opt_help(fp, "-.---@-.");
}

/// `slow_idxstats`: 0 on success (counts printed), -1 on failure.
fn slow_idxstats(
    fp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> i32 {
    // bam_index.c:177 (no-op off CRAM; never fails on a CRAM reader). Not with an input filter,
    // which may look at any field (ledger D17, `cram_fields_no_md`)
    if fp.filter.is_none()
        && fp
            .set_cram_opt(
                "required_fields",
                i64::from(opaqs_hts::cram::decode::SAM_RNAME | opaqs_hts::cram::decode::SAM_FLAG),
                b"",
                log,
            )
            .is_err()
    {
        return -1;
    }
    let nref = h.nref();
    let mut counts = vec![[0u64; 2]; nref + 1];
    let mut last_tid: i64 = -2;
    let mut b = Bam1::default();
    let ret = loop {
        let r = fp.read1_core(h, &mut b, log);
        if r < 0 {
            break r;
        }
        let tid = i64::from(b.core.tid);
        if tid >= nref as i64 || tid < -1 {
            return -1;
        }
        let k = (tid + 1) as usize;
        if tid != last_tid {
            if last_tid >= -1 && counts[k][0] + counts[k][1] != 0 {
                print_error(out, log.err(), "idxstats", b"file is not position sorted");
                return -1;
            }
            last_tid = tid;
        }
        counts[k][usize::from(b.core.flag & BAM_FUNMAP != 0)] += 1;
    };
    if ret == -1 {
        // one write per printf, as stdio sees them
        for i in 0..nref {
            let mut o = h.tid2name(i as i32).unwrap_or(b"").to_vec();
            o.extend_from_slice(
                format!(
                    "\t{}\t{}\t{}\n",
                    h.tid2len(i as i32),
                    counts[i + 1][0],
                    counts[i + 1][1]
                )
                .as_bytes(),
            );
            let _ = out.write_all(&o);
        }
        let _ = out.write_all(format!("*\t0\t{}\t{}\n", counts[0][0], counts[0][1]).as_bytes());
        0
    } else {
        -1
    }
}

/// `bam_idxstats`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let lopts = global_lopts([b'-', 0, b'-', b'-', b'-', b'@']);
    let mut has_index_file = false;
    let mut g = Getopt::new(args, "@:X", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        if c == i32::from(b'X') {
            has_index_file = true;
            continue;
        }
        if c != i32::from(b'?')
            && parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) == 0
        {
            continue;
        }
        usage(log.err());
        return 1;
    }
    let ops = g.operands().to_vec();
    let file_names = if has_index_file { 2 } else { 1 };
    let index_name = if has_index_file {
        ops.get(1).cloned()
    } else {
        None
    };
    if ops.len() != file_names {
        if ops.is_empty() {
            usage(io.stdout);
            return 0;
        }
        usage(log.err());
        return 1;
    }
    let fname = ops[0].clone();
    let mut fp = match sam_open_in(&fname, &ga, io.stdin.reborrow(), &mut log) {
        Ok(f) => f,
        Err(e) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "idxstats",
                format!("failed to open \"{fname}\"").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let Ok(mut h) = fp.hdr_read(&mut log) else {
        print_error(
            io.stdout,
            log.err(),
            "idxstats",
            format!("failed to read header for \"{fname}\"").as_bytes(),
        );
        return 1;
    };
    let mut slow = fp.get_format().format != Format::Bam;
    if !slow {
        match sam_index_load2(&fname, index_name.as_deref(), &mut log) {
            None => {
                print_error(
                    io.stdout,
                    log.err(),
                    "idxstats",
                    format!("fail to load index for \"{fname}\", reverting to slow method")
                        .as_bytes(),
                );
                slow = true;
            }
            Some(idx) => {
                // one write per printf, as stdio sees them
                for i in 0..h.nref() {
                    let mut o = h.tid2name(i as i32).unwrap_or(b"").to_vec();
                    o.extend_from_slice(format!("\t{}", h.tid2len(i as i32)).as_bytes());
                    let _ = io.stdout.write_all(&o);
                    // htslib leaves u, v unset when the index has no stats for this
                    // reference (uninitialised in samtools); this port prints 0
                    let (u, v) = idx.get_stat(i).unwrap_or((0, 0));
                    let _ = io.stdout.write_all(format!("\t{u}\t{v}\n").as_bytes());
                }
                let _ = io
                    .stdout
                    .write_all(format!("*\t0\t0\t{}\n", idx.n_no_coor).as_bytes());
            }
        }
    }
    if slow && slow_idxstats(&mut fp, &mut h, io.stdout, &mut log) < 0 {
        print_error(
            io.stdout,
            log.err(),
            "idxstats",
            format!("failed to process \"{fname}\"").as_bytes(),
        );
        return 1;
    }
    let _ = fp.close();
    0
}
