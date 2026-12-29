//! `samtools reset` (reset.c, the whole file): records back to their unaligned form
//! (flags, strand, aux tags), a new header with `@HD`, optionally the `@RG` lines and the
//! `@PG` chain up to `--reject-PG`.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored.
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d);
//!   `-T/--reference` reaches the input as `reference=`, as in C.
//! * The aux tag sets are asked for membership only (C's khash `aux_exists` is never
//!   iterated), so a `HashSet` of C's `TAGNUM` keys stands for them.
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::{parse_aux_list_from, sam_open_mode};
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{
    BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, SEQ_NT16_STR, SetAln, bam_set1, skip_aux,
};
use opaqs_hts::samout::SamOut;
use std::cell::RefCell;
use std::collections::HashSet;
use std::io::Write;

/// `RESET_KEEPDUPFLAG`.
const RESET_KEEPDUPFLAG: i32 = 1;
/// `LONG_OPT('x')`.
const LONG_OPT_X: i32 = 128 + b'x' as i32;
/// `SAM_FORMAT_VERSION`.
const SAM_FORMAT_VERSION: &[u8] = b"1.6";

/// `conf_data`.
struct Conf {
    keep_rgs: bool,
    no_pg_entry: bool,
    ctrl_flags: i32,
    aux_keep: Option<HashSet<i32>>,
    aux_remove: Option<HashSet<i32>>,
    pgid: Option<String>,
}

/// `TAGNUM(X)` on `const char *`: signed chars, as on x86-64.
fn tagnum(a: u8, b: u8) -> i32 {
    (i32::from(a as i8) << 8) | i32::from(b as i8)
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools reset [options]\n\
\x20 -o FILE      Output file\n\
\x20 -x, --remove-tag STR\n\
\x20              Aux tags to be removed\n\
\x20     --keep-tag STR\n\
\x20              Aux tags to be retained. Equivalent to -x ^STR\n\
\x20     --reject-PG ID\n\
\x20              Removes PG line with ID matching to input and succeeding PG lines\n\
\x20     --no-RG  To have RG lines or not\n\
\x20     --no-PG  To have PG entry or not for reset operation\n\
\x20     --dupflag\n\
\x20              Keeps the duplicate flag as it is\n",
    );
    sam_global_opt_help(fp, "-.O.T@--");
}

/// `update_aux_conf`.
fn update_aux_conf(c: &mut Conf) {
    const DEFAULT_TAGS: [&[u8; 2]; 15] = [
        b"AS", b"CC", b"CG", b"CP", b"H1", b"H2", b"HI", b"H0", b"IH", b"MC", b"MD", b"MQ", b"NM",
        b"SA", b"TS",
    ];
    if c.aux_keep.is_none() && c.aux_remove.is_none() {
        // none of aux tag filter in use, create remove filter
        c.aux_remove = Some(HashSet::new());
    }
    if let Some(k) = &mut c.aux_keep
        && !c.keep_rgs
    {
        k.remove(&tagnum(b'R', b'G'));
    }
    if let Some(r) = &mut c.aux_remove {
        if !c.keep_rgs {
            r.insert(tagnum(b'R', b'G'));
        }
        for t in DEFAULT_TAGS {
            r.insert(tagnum(t[0], t[1]));
        }
    }
}

/// "Corrupted aux data for read %s flag %d" of `bam_aux_next` / `bam_aux_remove`.
fn corrupt(cx: &mut Cx<'_, '_, '_>, func: &str, qname: &[u8], flag: u16) {
    let mut m = b"Corrupted aux data for read ".to_vec();
    m.extend_from_slice(qname);
    m.extend_from_slice(format!(" flag {flag}").as_bytes());
    cx.log.error(func, m);
}

/// `removeauxtags(bamdata, config)` on `data[..l]`. The buffer keeps the bytes past `l`, as
/// C's does after a `memmove`: when the aux data ends in a fragment shorter than a tag, the
/// tag name of that fragment is read from them (`s[-1]` at `data + l_data`).
fn remove_aux_tags(
    cx: &mut Cx<'_, '_, '_>,
    data: &mut [u8],
    l: &mut usize,
    aux0: usize,
    qname: &[u8],
    flag: u16,
    c: &Conf,
) {
    // bam_aux_first
    let mut cur = if (*l as i64) - (aux0 as i64) <= 2 {
        None
    } else {
        Some(aux0 + 2)
    };
    while let Some(s) = cur {
        let key = tagnum(data[s - 2], data[s - 1]);
        let remove = match (&c.aux_keep, &c.aux_remove) {
            (Some(k), _) => !k.contains(&key),
            (None, Some(r)) => r.contains(&key),
            (None, None) => false,
        };
        let end = *l;
        let Some(next) = skip_aux(data, s, end) else {
            corrupt(
                cx,
                if remove {
                    "bam_aux_remove"
                } else {
                    "bam_aux_next"
                },
                qname,
                flag,
            );
            return;
        };
        if remove {
            // bam_aux_remove
            *l -= next - (s - 2);
            if next >= end {
                return;
            }
            data.copy_within(next..end, s - 2);
            cur = Some(s);
        } else {
            // bam_aux_next
            cur = if (end as i64) - (next as i64) <= 2 {
                None
            } else {
                Some(next + 2)
            };
        }
    }
}

/// `bam_seqi(s, i)`.
fn seqi(seq: &[u8], i: usize) -> usize {
    usize::from((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf)
}

/// `getRGlines`: 1 on failure.
fn get_rg_lines(cx: &mut Cx<'_, '_, '_>, inh: &mut SamHdr, outh: &mut SamHdr) -> i32 {
    let Ok(count) = inh.count_lines(b"RG", &mut cx.log) else {
        cx.eprint(b"Failed to get RG count!\n");
        return 1;
    };
    for i in 0..count {
        let Ok(Some(line)) = inh.find_line_pos(b"RG", i as i32, &mut cx.log) else {
            cx.eprint(b"Failed to get RG data!\n");
            return 1;
        };
        if outh.add_lines(&line, &mut cx.log).is_err() {
            cx.eprint(b"Failed to add RG data!\n");
            return 1;
        }
    }
    0
}

/// `getPGlines`: 1 (or -1 from the `@PG` of this run) on failure.
fn get_pg_lines(
    cx: &mut Cx<'_, '_, '_>,
    inh: &mut SamHdr,
    outh: &mut SamHdr,
    c: &Conf,
    argdump: Option<&str>,
) -> i32 {
    let Ok(count) = inh.count_lines(b"PG", &mut cx.log) else {
        cx.eprint(b"Failed to get PG count!\n");
        return 1;
    };
    let mut ret = 0;
    let reject = c.pgid.as_deref().filter(|p| !p.is_empty());
    for i in 0..count {
        if let Some(pgid) = reject {
            // when reject-PG is given, and is not empty, remove given pg onwards
            let Ok(Some(id)) = inh.find_tag_pos(b"PG", i as i32, b"ID", &mut cx.log) else {
                cx.eprint(
                    format!("Failed to get PG entry fields for line {}!\n", i + 1).as_bytes(),
                );
                break;
            };
            if id == pgid.as_bytes() {
                break;
            }
        }
        let Ok(Some(line)) = inh.find_line_pos(b"PG", i as i32, &mut cx.log) else {
            cx.eprint(format!("Failed to get PG data at {}!\n", i + 1).as_bytes());
            ret = 1;
            break;
        };
        if outh.add_lines(&line, &mut cx.log).is_err() {
            cx.eprint(b"Failed to add PG data!\n");
            ret = 1;
            break;
        }
    }
    if ret == 0 && add_pg_line(outh, argdump, c.no_pg_entry, &mut cx.log).is_err() {
        cx.eprint(b"Failed to set PG entry!\n");
        ret = -1;
    }
    ret
}

/// `reset(infile, outfile, config, args)`: 0 or 1.
fn reset(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    out: &mut SamOut<'_>,
    c: &Conf,
    args: Option<&str>,
) -> i32 {
    let Ok(mut inh) = inp.hdr_read(&mut cx.log) else {
        cx.eprint(b"Failed to read header from file!\n");
        return 1;
    };
    let mut outh = SamHdr::new();
    if outh
        .add_line(*b"HD", &[(b"VN", SAM_FORMAT_VERSION)], &mut cx.log)
        .is_err()
    {
        cx.eprint(b"Failed to set header data!\n");
        return 1;
    }
    if (c.keep_rgs && get_rg_lines(cx, &mut inh, &mut outh) != 0)
        || get_pg_lines(cx, &mut inh, &mut outh, c, args) != 0
    {
        return 1;
    }
    if let Err(e) = out.hdr_write_log(&outh, &mut cx.log) {
        let e = e.or(cx.errno);
        cx.perr_errno(
            "reset",
            format!(
                "Output header write failed ({})!\n",
                e.map_or(0, Errno::num)
            )
            .as_bytes(),
            e,
        );
        return 1;
    }
    let mut b = Bam1::default();
    let mut outdata = Bam1::default();
    let mut ret_r;
    let mut ret_w = 0;
    loop {
        ret_r = inp.read1(&mut inh, &mut b, &mut cx.log);
        if ret_r < 0 {
            break;
        }
        let f = b.core.flag;
        if f & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
            continue;
        }
        let mut flags = f & !BAM_FPROPER_PAIR; // reset pair info
        flags |= BAM_FUNMAP; // mark as unmapped
        if f & BAM_FPAIRED != 0 {
            flags |= BAM_FMUNMAP; // mark mate as unmapped, if it was a pair
        }
        flags &= !BAM_FMREVERSE; // reset mate orientation
        if c.ctrl_flags & RESET_KEEPDUPFLAG == 0 {
            flags &= !BAM_FDUP;
        }
        let l_qseq = usize::try_from(b.core.l_qseq).unwrap_or(0);
        let (so, qo) = (b.seq_offset(), b.qual_offset());
        let mut query = Vec::with_capacity(l_qseq);
        let mut qual = Vec::with_capacity(l_qseq);
        if f & BAM_FREVERSE != 0 {
            // stored reverse complemented: back to the read's own order
            for i in (0..l_qseq).rev() {
                query.push(b"=TGKCYSBAWRDMHVN"[seqi(&b.data[so..], i)]);
                qual.push(b.data[qo + i]);
            }
            flags &= !BAM_FREVERSE;
        } else {
            for i in 0..l_qseq {
                query.push(SEQ_NT16_STR[seqi(&b.data[so..], i)]);
            }
            qual.extend_from_slice(&b.data[qo..qo + l_qseq]);
        }
        let aux0 = b.aux_offset();
        let qname_c = b.qname().to_vec();
        let mut l = b.data.len();
        remove_aux_tags(cx, &mut b.data, &mut l, aux0, &qname_c, f, c);
        b.data.truncate(l);
        let l_aux = b.data.len() - aux0;
        // l_qname - l_extranul - 1 as size_t
        let nlen = i64::from(b.core.l_qname) - i64::from(b.core.l_extranul) - 1;
        let qn: Vec<u8> = match usize::try_from(nlen) {
            Ok(n) => b.data[..n.min(b.data.len())].to_vec(),
            // a size_t that wraps: "Query name too long"
            Err(_) => vec![b'*'; 255],
        };
        let aln = SetAln {
            flag: flags,
            tid: -1,
            pos: -1,
            mapq: 0,
            cigar: &[],
            mtid: -1,
            mpos: -1,
            isize: 0,
        };
        if bam_set1(
            &mut outdata,
            &qn,
            &aln,
            &query,
            Some(&qual),
            l_aux,
            &mut cx.log,
        )
        .is_err()
        {
            cx.perr_errno(
                "reset",
                b"Failed to set output data (22)!\n",
                Some(Errno::Inval),
            );
            ret_w = -1;
            break;
        }
        outdata.data.extend_from_slice(&b.data[aux0..]);
        if let Err(e) = out.write1(&outh, &outdata, &mut cx.log) {
            // errno = 0 before the write
            cx.perr_errno(
                "reset",
                format!(
                    "Failed to write output data ({})!\n",
                    e.map_or(0, Errno::num)
                )
                .as_bytes(),
                e,
            );
            ret_w = -1;
            break;
        }
    }
    if ret_r < -1 || ret_w < 0 {
        cx.eprint(
            format!(
                "Error during {}!\n",
                if ret_r < -1 { "read" } else { "write" }
            )
            .as_bytes(),
        );
        return 1;
    }
    0
}

/// `main_reset`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, b'O', 0, b'T', b'@']);
    lopts.extend([
        LongOpt::new("keep-tag", Required, LONG_OPT_X),
        LongOpt::new("remove-tag", Required, i32::from(b'x')),
        LongOpt::new("no-RG", No, 1),
        LongOpt::new("reject-PG", Required, i32::from(b'p')),
        LongOpt::new("no-PG", No, 2),
        LongOpt::new("dupflag", No, 3),
    ]);
    let mut ga = GlobalArgs::default();
    let mut conf = Conf {
        keep_rgs: true,
        no_pg_entry: false,
        ctrl_flags: 0,
        aux_keep: None,
        aux_remove: None,
        pgid: None,
    };
    let mut outname: Option<String> = None;
    let mut g = Getopt::new(argv, "o:@:x:O:T:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        let bad = match c {
            1 => {
                // --no-RG: twice is an error
                let twice = !conf.keep_rgs;
                conf.keep_rgs = false;
                twice
            }
            2 => {
                let twice = conf.no_pg_entry;
                conf.no_pg_entry = true;
                twice
            }
            3 => {
                conf.ctrl_flags |= RESET_KEEPDUPFLAG;
                false
            }
            0x70 => {
                // 'p': --reject-PG
                let twice = conf.pgid.is_some();
                conf.pgid = Some(oa.clone());
                twice
            }
            0x6f => {
                // 'o'
                let twice = outname.is_some();
                outname = Some(oa.clone());
                twice
            }
            0x78 => {
                // 'x': "^LIST" keeps, "LIST" removes
                if let Some(rest) = oa.strip_prefix('^') {
                    parse_aux_list_from(
                        &mut conf.aux_keep,
                        rest.as_bytes(),
                        "main_reset",
                        &mut cx.log,
                    ) != 0
                } else {
                    parse_aux_list_from(
                        &mut conf.aux_remove,
                        oa.as_bytes(),
                        "main_reset",
                        &mut cx.log,
                    ) != 0
                }
            }
            LONG_OPT_X => {
                parse_aux_list_from(&mut conf.aux_keep, oa.as_bytes(), "main_reset", &mut cx.log)
                    != 0
            }
            0x3f => true,
            _ => parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0,
        };
        if bad {
            usage(cx.log.err());
            return 1;
        }
    }
    if argv.len() == 1 && io.stdin_is_tty {
        // no args and input is stdin -- it is the usage check
        let mut sh = Sh(&stdout_cell);
        usage(&mut sh);
        return 0;
    }
    let outname = outname.unwrap_or_else(|| "-".to_string());
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() > 1 {
        usage(cx.log.err());
        return 1;
    }
    let inname = operands.first().cloned().unwrap_or_else(|| "-".to_string());
    update_aux_conf(&mut conf);
    let mut outmode = "w".to_string();
    if let Some(m) = sam_open_mode(&outname) {
        outmode.push_str(m);
    }
    let infile = sam_open_in(&inname, &ga, io.stdin.reborrow(), &mut cx.log).ok();
    // ledger D17: an output that is the input would be truncated before it is read
    if let Some(i) = crate::util::output_is_an_input(&outname, [inname.as_str()]) {
        cx.perr(
            "reset",
            &crate::util::output_is_an_input_message(&outname, i),
        );
        if let Some(f) = infile {
            let _ = f.close();
        }
        return 1;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let outfile = SamOut::open(
        &outname,
        &outmode,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    )
    .ok();
    let (mut infile, mut outfile) = match (infile, outfile) {
        (Some(i), Some(o)) => (i, o),
        (i, o) => {
            // both opens were tried (the output exists now); the failed ones are named
            let msg = format!(
                "Could not open {}{}{}\n",
                if i.is_none() { inname.as_str() } else { "" },
                if i.is_none() && o.is_none() { ", " } else { "" },
                if o.is_none() { outname.as_str() } else { "" }
            );
            cx.eprint(msg.as_bytes());
            if let Some(i) = i {
                let _ = i.close();
            }
            if let Some(o) = o {
                let _ = o.close_log(&mut cx.log);
            }
            return 1;
        }
    };
    let arg_list = stringify_argv(&args[0], g.argv());
    let mut ret = reset(&mut cx, &mut infile, &mut outfile, &conf, Some(&arg_list));
    let _ = infile.close();
    // C does not look at the result of this close, which writes the buffered tail and the EOF
    // block (ledger D17: a full disk ended in a cut file and exit 0)
    if outfile.close_log(&mut cx.log) < 0 && ret == 0 {
        cx.perr(
            "reset",
            format!("error closing output file '{outname}'").as_bytes(),
        );
        ret = 1;
    }
    ret
}
