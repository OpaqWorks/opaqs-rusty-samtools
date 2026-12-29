//! `samtools targetcut` (cut_target.c): target regions of a fosmid pool from the consensus
//! of a pileup and a two-state dynamic programme.
use crate::Io;
use crate::cmd::bam_plcmd::fai_load;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cnum::{atoi, c_int};
use opaqs_hts::errmod::Errmod;
use opaqs_hts::faidx::Faidx;
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::log::Log;
use opaqs_hts::pileup::{Pileup1, Plp, PlpSource};
use opaqs_hts::rand48::Rand48;
use opaqs_hts::realn::{SEQ_NT16_INT, sam_prob_realn};
use opaqs_hts::record::{BAM_FDUP, BAM_FQCFAIL, BAM_FREVERSE, BAM_FSECONDARY, BAM_FUNMAP, Bam1};
use std::io::Write;

/// `ERR_DEP`.
const ERR_DEP: f64 = 0.83;

/// `score_param_t`.
struct ScoreParam {
    e: [[i32; 3]; 2],
    p: [[i32; 2]; 2],
}

/// `ct_t`, the reader's half.
struct Ct<'a> {
    tid: i32,
    fp: HtsFile<'a>,
    h: SamHdr,
    refseq: Vec<u8>,
    len: i64,
    fai: Option<Faidx<'static>>,
    /// The reference could not be read, and that has been said.
    no_ref: bool,
}

impl PlpSource for Ct<'_> {
    type Ctx = ();
    type Cd = ();

    /// `read_aln`.
    fn read(&mut self, (): &mut (), b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        loop {
            let ret = self.fp.read1(&mut self.h, b, log);
            if ret < 0 {
                return ret;
            }
            if b.core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP) != 0 {
                continue;
            }
            if let Some(fai) = self.fai.as_mut()
                && b.core.tid >= 0
            {
                if b.core.tid != self.tid {
                    // then load the sequence
                    let name = self.h.tid2name(b.core.tid).unwrap_or(b"").to_vec();
                    let (s, len) = fai.fetch64(&name, log);
                    if s.is_none() && len == -1 {
                        // the index has the name, the file not the bases (ledger D17: C goes on
                        // without BAQ, exit status 0)
                        let mut m = b"cannot read the reference sequence \"".to_vec();
                        m.extend_from_slice(&name);
                        m.extend_from_slice(
                            b"\" that the index of the reference file names; refused",
                        );
                        log.error("targetcut", m);
                        self.no_ref = true;
                        return -2;
                    }
                    self.refseq = s.unwrap_or_default();
                    self.len = len;
                    self.tid = b.core.tid;
                }
                if let Err(e) = sam_prob_realn(b, &self.refseq, self.len, 1 << 1 | 1, log) {
                    let mut m = b"Read ".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(b": ");
                    m.extend_from_slice(e.text().as_bytes());
                    log.error("sam_prob_realn", m);
                    return -2;
                }
            }
            return ret;
        }
    }
}

/// `gencns(cns_out, g, n, plp)`.
fn gencns(
    min_base_q: i32,
    em: &Errmod,
    rng: &mut Rand48,
    bases: &mut Vec<u16>,
    plp: &Plp<Ct<'_>>,
    ents: &[Pileup1],
) -> u16 {
    bases.clear();
    for p in ents {
        let b = plp.rec(p.node);
        if p.is_refskip || p.is_del || p.qpos >= b.core.l_qseq {
            continue;
        }
        let qpos = p.qpos as usize;
        let base_q = i32::from(b.data[b.qual_offset() + qpos]);
        if base_q < min_base_q {
            continue;
        }
        let byte = b.data[b.seq_offset() + (qpos >> 1)];
        let bb = SEQ_NT16_INT[usize::from((byte >> ((!qpos & 1) << 2)) & 0xf)];
        if bb > 3 {
            continue;
        }
        let mapq = i32::from(b.core.qual);
        let mut q = if base_q < mapq { base_q } else { mapq };
        q = q.clamp(4, 63);
        let rev = u16::from(b.core.flag & BAM_FREVERSE != 0);
        bases.push((q as u16) << 5 | rev << 4 | u16::from(bb));
    }
    let k = bases.len() as i32;
    if k == 0 {
        return 0;
    }
    let mut q = [0.0f32; 16];
    em.cal(k, 4, bases, &mut q, rng);
    let mut sum = [0i32; 4];
    for i in 0..4 {
        sum[i] = c_int(f64::from(q[i << 2 | i]) + 0.499).wrapping_shl(2) | i as i32;
    }
    for i in 1..4 {
        // insertion sort
        let mut j = i;
        while j > 0 && sum[j] < sum[j - 1] {
            sum.swap(j, j - 1);
            j -= 1;
        }
    }
    let qual = (sum[1] >> 2) - (sum[0] >> 2);
    let k = if k < 256 { k } else { 255 };
    let ret = (if qual < 63 { qual } else { 63 }) << 2 | (sum[0] & 3);
    (ret << 8 | k) as u16
}

/// `process_cns(h, tid, l, cns)`.
#[allow(clippy::verbose_bit_mask)]
fn process_cns(out: &mut dyn Write, h: &SamHdr, tid: i32, l: i64, cns: &[u16], g: &ScoreParam) {
    let lu = usize::try_from(l).unwrap_or(0);
    let mut b = vec![0u8; lu]; // backtrack array
    let mut f = [[0i32; 2]; 2];
    let (mut prev, mut curr) = (0usize, 1usize);
    // fill the backtrack matrix
    for i in 0..lu {
        let c = if cns[i] == 0 {
            0
        } else if cns[i] >> 8 == 0 {
            1
        } else {
            2
        };
        // compute f[0]
        let tmp0 = f[prev][0].wrapping_add(g.e[0][c]).wrapping_add(g.p[0][0]); // (s[i+1],s[i])=(0,0)
        let tmp1 = f[prev][1].wrapping_add(g.e[0][c]).wrapping_add(g.p[1][0]); // (0,1)
        if tmp0 > tmp1 {
            f[curr][0] = tmp0;
            b[i] = 0;
        } else {
            f[curr][0] = tmp1;
            b[i] = 1;
        }
        // compute f[1]
        let tmp0 = f[prev][0].wrapping_add(g.e[1][c]).wrapping_add(g.p[0][1]); // (1,0)
        let tmp1 = f[prev][1].wrapping_add(g.e[1][c]).wrapping_add(g.p[1][1]); // (1,1)
        if tmp0 > tmp1 {
            f[curr][1] = tmp0;
        } else {
            f[curr][1] = tmp1;
            b[i] |= 1 << 1;
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    // backtrack
    let mut s: i64 = i64::from(f[prev][0] <= f[prev][1]);
    let mut i = l - 1;
    while i > 0 {
        let iu = i as usize;
        b[iu] |= (s << 2) as u8;
        s = i64::from(b[iu] >> s & 1);
        i -= 1;
    }
    // print
    let name = h.tid2name(tid).unwrap_or(b"(null)");
    let mut s: i64 = -1;
    let mut i: i64 = 0;
    while i < i64::MAX && i <= l {
        let bi = if i < l { b[i as usize] } else { 0 };
        if i == l || ((bi >> 2 & 3) == 0 && s >= 0) {
            if s >= 0 {
                let mut line = Vec::new();
                line.extend_from_slice(name);
                line.extend_from_slice(format!(":{}-{i}\t0\t", s + 1).as_bytes());
                line.extend_from_slice(name);
                line.extend_from_slice(
                    format!("\t{}\t60\t{}M\t*\t0\t0\t", s + 1, i - s).as_bytes(),
                );
                for j in s..i {
                    let c = cns[j as usize] >> 8;
                    line.push(if c == 0 {
                        b'N'
                    } else {
                        b"ACGT"[usize::from(c & 3)]
                    });
                }
                line.push(b'\t');
                for j in s..i {
                    line.push((33 + (cns[j as usize] >> 8 >> 2)) as u8);
                }
                line.push(b'\n');
                let _ = out.write_all(&line);
            }
            s = -1;
        } else if (bi >> 2 & 3) != 0 && s < 0 {
            s = i;
        }
        i += 1;
    }
}

fn usage(err: &mut dyn Write) {
    let _ = err.write_all(
        b"Usage: samtools targetcut [-Q minQ] [-i inPen] [-0 em0] [-1 em1] [-2 em2] <in.bam>\n",
    );
    sam_global_opt_help(err, "-.--f--.");
}

/// `kroundup32` of a 64-bit value (the macro shifts up to 16 only).
fn kroundup32_64(mut x: i64) -> i64 {
    x -= 1;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x + 1
}

/// `main_cut_target`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut g_param = ScoreParam {
        e: [[0, 0, 0], [-4, 1, 6]],
        p: [[0, -14000], [0, 0]],
    };
    let mut min_base_q = 13;
    let mut bad_usage = false;
    let lopts = global_lopts([b'-', 0, b'-', b'-', b'f', b'-']);
    let mut g = Getopt::new(args, "f:Q:i:o:0:1:2:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match c {
            0x51 => min_base_q = atoi(oas.as_bytes()), // 'Q' quality cutoff
            0x69 => g_param.p[0][1] = atoi(oas.as_bytes()).wrapping_neg(), // 'i' 0->1 penalty
            0x30 => g_param.e[1][0] = atoi(oas.as_bytes()), // '0' emission score
            0x31 => g_param.e[1][1] = atoi(oas.as_bytes()), // '1'
            0x32 => g_param.e[1][2] = atoi(oas.as_bytes()), // '2'
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    bad_usage = true;
                }
            }
        }
    }
    let ops = g.operands().to_vec();
    let mut fai = None;
    if let Some(r) = ga.reference.clone() {
        fai = fai_load(&r, &mut io.stdin, &mut log);
        if fai.is_none() {
            let _ = log
                .err()
                .write_all(b"[main_cut_target] fail to load the fasta index.\n");
        }
    }
    if bad_usage || ops.is_empty() {
        usage(log.err());
        return 1;
    }
    let fname = &ops[0];
    let mut fp = match sam_open_in(fname, &ga, io.stdin.reborrow(), &mut log) {
        Ok(f) => f,
        Err(e) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "targetcut",
                format!("can't open \"{fname}\"").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let Ok(h) = fp.hdr_read(&mut log) else {
        print_error(
            io.stdout,
            log.err(),
            "targetcut",
            format!("couldn't read header for \"{fname}\"").as_bytes(),
        );
        let _ = fp.close();
        return 1;
    };
    let em = Errmod::new(1. - ERR_DEP);
    let mut rng = Rand48::default();
    let mut plp = Plp::new(Ct {
        tid: -1,
        fp,
        h,
        refseq: Vec::new(),
        len: 0,
        fai,
        no_ref: false,
    });
    let mut status = 0;
    let mut cns: Vec<u16> = Vec::new();
    let mut bases: Vec<u16> = Vec::new();
    let (mut l, mut max_l) = (0i64, 0i64);
    let mut lasttid = -1;
    let mut n;
    'out: {
        loop {
            let r = plp.auto32(&mut (), &mut log);
            n = r.n;
            if !r.has {
                break;
            }
            let (tid, pos) = (r.tid, r.pos as i32);
            if tid < 0 {
                break;
            }
            if tid != lasttid {
                // change of chromosome
                if !cns.is_empty() {
                    process_cns(io.stdout, &plp.src.h, lasttid, l, &cns, &g_param);
                }
                l = plp.src.h.tid2len(tid);
                if max_l < l {
                    max_l = kroundup32_64(l);
                    let want = usize::try_from(max_l).unwrap_or(usize::MAX);
                    if cns
                        .try_reserve_exact(want.saturating_sub(cns.len()))
                        .is_err()
                    {
                        print_error(io.stdout, log.err(), "targetcut", b"out of memory");
                        status = 1;
                        break 'out;
                    }
                    cns.resize(want, 0);
                }
                cns.fill(0);
                lasttid = tid;
            }
            if i64::from(pos) < l {
                if pos < 0 {
                    // cut_target.c:253 writes cns[-1] (ledger D4)
                    log.error(
                        "main_cut_target",
                        format!(
                            "a read is mapped before the first base of reference id {tid} \
                             (samtools 1.25 writes in front of its buffer here); refused"
                        ),
                    );
                    status = 1;
                    break 'out;
                }
                let ents = plp.entries()[..usize::try_from(n).unwrap_or(0)].to_vec();
                cns[pos as usize] = gencns(min_base_q, &em, &mut rng, &mut bases, &plp, &ents);
            } else {
                print_error(
                    io.stdout,
                    log.err(),
                    "targetcut",
                    format!("alignments in \"{fname}\" extend beyond reference length in header")
                        .as_bytes(),
                );
                status = 1;
                break 'out;
            }
        }
        process_cns(io.stdout, &plp.src.h, lasttid, l, &cns, &g_param);
        if n < 0 {
            if !plp.src.no_ref {
                print_error(
                    io.stdout,
                    log.err(),
                    "targetcut",
                    format!("error reading from \"{fname}\"").as_bytes(),
                );
            }
            status = 1;
        }
    }
    let src = plp.destroy(&mut ());
    let _ = src.fp.close();
    status
}
