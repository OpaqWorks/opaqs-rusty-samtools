# Differences from samtools 1.25

Every place where OpaqsRustySamtools answers differently from samtools 1.25 on purpose, or
where the tests have to allow for a difference between platforms. The numbers (D1, D17 (v), ...)
are those the comments in the source and the tests call "the ledger". "C" is samtools or htslib
1.25, "the port" is this program. These are working notes, kept because the tests refer to them.

The notes were written against samtools for Windows. A comparison with samtools 1.25 built on
Linux (28 December 2026) added three points: C on Linux ends many messages with the text of a stale
`errno` (`No such file or directory`), the port does not; `phase` and `targetcut` draw from an
unseeded `drand48`, which starts elsewhere in glibc (with the same start both give the same
output); `import --order TAG:-2147483648` pads the number with spaces in glibc, not in the port.

| # | Where | samtools | OpaqsSamtools | Why |
|---|---|---|---|---|
| D1 | BGZF compressed bytes | zlib/libdeflate stream | zlib-rs stream | Deflate output is not specified; **decompressed bytes are identical**, block payload boundaries follow htslib's rule. Indexes of *our* BAM therefore differ in the compressed-offset half of virtual offsets; indexing the *same input file* gives a byte-identical `.bai` (written uncompressed) and a `.csi` that is identical after decompression (a `.csi` is itself BGZF-compressed). |
| D2 | `@PG` line | `PN:samtools VN:1.25` | `ID:OpaqsRustySamtools PN:OpaqsRustySamtools VN:<ours>` (no spaces in VN; `CL:` is the real command line; ID chaining with `.1`, `.2` and `PP:` exactly as htslib does it) | Provenance must name the program that really wrote the file. Tests compare with `--no-PG` or modulo this line. |
| D3 | getopt diagnostics | platform libc wording | glibc wording, fixed | Upstream reference platform is Linux; the text is not part of samtools. |
| D5 | Platform-dependent C behaviour | differs between the Linux and Windows builds of samtools itself | always the **Linux (glibc, LP64)** behaviour | Linux is the platform samtools is developed and tested on. Known cases: C `long` is 64-bit (`flags 9999999999` prints `1410065407`; the Windows reference saturates at `0x7fffffff`); `#ifdef _WIN32` branches are not taken (`bgzf_check_EOF` on files under 28 bytes); `strtol` without the C23 `0b` prefix; glibc `strerror` wording. The differential test excludes exactly these, by name. |
| D6 | `idxstats`, reference present in the header but not in the index | prints uninitialised stack values (`hts_idx_get_stat` returns without setting them) | prints `0 0` | Undefined behaviour cannot be reproduced; zero is what the code means. |
| D7 | BGZF inflate (libdeflate build) | number or text depending on whether htslib was built with libdeflate; libdeflate 1.26 decides every block, damaged ones included | the libdeflate form (`Inflate operation failed: <n>`) and libdeflate 1.26's decisions on every block (since Fix A, 2026-11-30): zlib-rs inflates first, and a block it refuses goes to `ldinflate`, a decoder that follows libdeflate: litlen 286/287 = length 258, offset 30/31 = 24577 + 13 bits, up to 288/32 symbols declared, an empty code reads symbol 0 in one bit, a single length-1 codeword answers both codewords, no end-of-block codeword needed, offsets reach back to the first output byte; bad data when a header or symbol starts more than 8 bits past the input or the final block ends past it; insufficient space (3) at the literal or match that does not fit; a damaged block libdeflate accepts reaches the CRC check (`CRC32 checksum mismatch`, error 33) | The common release builds (bioconda, MSYS2) use libdeflate. Rules measured on the shipped libdeflate.dll; fixture `opaqs-hts/tests/data/libdeflate_cases.bin` (see Fix A notes). |
| D4 | Memory-unsafe behaviour | reads/writes outside the record in a few malformed cases (e.g. overlap fix-up on a mate without SEQ) | clean error | Reproduced where htslib stays inside the record; refused where it leaves it. Each case named in the test that covers it. |
| D8 | xz-compressed input | htslib built with liblzma looks inside, finds SAM/BAM, opens the file and fails while reading (`quickcheck` exit 8) | "format unknown" at open, exactly what htslib built without liblzma does (`hts.c:599-607`; `quickcheck` exit 2) | Both refuse the file. The xz decoder arrives with CRAM (its LZMA blocks are xz streams); the peek is added then. Pinned by a unit test. |
| D9 | htsget ticket file | follows the ticket and reads the parts it names (`multipart.c`) | refused at open (`Exec format error`) | Following a ticket is remote I/O, which is out of scope (section 3). Pinned by a unit test. A crypt4gh container is NOT a deviation: the port prints htslib's own "needs the crypt4gh plug-in" error. |
| D10 | Closed output pipe (`... \| head`) | Linux: killed by SIGPIPE, no message. Windows build: keeps reading the whole input, then "closing standard output failed" | stops at the first failed write to a closed pipe (stdout or stderr), no message, exit status 141 | 141 is what a shell reports for a SIGPIPE death; a real signal death needs `unsafe`. |
| D11 | Other stdout write error (disk full) | reported at exit only when the final flush fails too; an earlier lost write can end in exit 0 | the first error is always reported: `closing standard output failed: <text>`, exit 1 | Lost output must never end in exit 0. |
| D12 | `index -m N` for values on which the C program never terminates (its level loop overflows: 36, 63, 100, ...) | hangs | `samtools index: invalid min_shift`, exit 1 | A hang cannot be reproduced usefully. Every value on which C terminates gives C's result. |
| D13 | `-@ N` | C reads and writes through a thread pool; on damaged input its messages differ from the single-threaded ones, with CRAM output it moves container boundaries and codec choices, and on a BAM cut inside its first block it never ends | worker threads inflate, uncompress, compress and sort; every output byte, message, index and exit status is that of the run without `-@`. A warning of the CRAM compressor ("method FQZ_d failed, redoing trial") may stand some lines later among the messages (2026-12-28). The one other exception is `sort`'s line "merging from X files and N in-memory blocks", which is C's for the same `-@`, since memory is `-m` times N | Two things follow from C's own design: a comparison that contradicts itself (a NaN in the float tag of `sort -t`) gives an order that depends on where the input is cut into blocks, so on `-m` and `-@`; and a write error in the last blocks is reported at the close by commands other than `view`, `sort` and `merge`. |

Additions to entries above. D1: the `.gzi` written for a BGZF *output*
(`faidx --write-index`) has the same number of entries and the same uncompressed offsets, its
compressed offsets come from our deflate; BGZF `-o` output is identical after decompression,
block for block. D5: files that the Windows build writes through C stdio in text mode get
CRLF there (`dict -o`, the `.fai` of `faidx --write-index`); the port writes LF, as on Linux.

Additions (2026-11-20). D4: `view -c --write-index` and `view -c -o FILE`
with an early option error crash in samtools 1.25 (a NULL output is used); the port refuses
both with a message that names the case, exit 1. In the read-rest branch of `hts_itr_next` C
reads an uninitialised `int tid` after a failed read; the port keeps 0, which is what the
reference binary shows ("retrieval of region #0 failed"). D5: the Windows reference links the
TRE regex library (other `regerror` wordings; the port speaks glibc's); it has its own `rand`,
so every non-zero `view` subsampling seed, the automatic one included, keeps other reads
there (the port follows glibc `random_r.c`; only seed 0 can be compared against the
reference); it writes the `view -c -o` count file in text mode; and its C runtime has no text
for `EPROTONOSUPPORT` ("Unknown error" where Linux says "Protocol not supported").
D9 extended: every URL scheme other than `data:`,
`file:`, `preload:`, `mem:` and `crypt4gh:` is handled as htslib handles an unknown scheme
(the literal name is tried as a local file, `ENOENT` becomes "Protocol not supported");
htslib's own http/ftp reader and the libcurl schemes are not ported. D11 extended
(implemented): C ignores the result of the final `fclose` of the `view -c -o` count file;
the port reports a failed write there.

Additions from the phase 2 fix pass and the final review (2026-11-20). D4: `view -B` on a
record whose CIGAR reaches past the record's data is refused (C reads outside it);
`bed_filter` in C allocates `q->n + p->n` entries and can write `q->n × p->n` (many BED lines
times many command-line regions): the port gives the result the code means, without the
overflow. D5: on a closed fd 0 (`view -L - -`) only the Windows build fails inside `hopen`
(its `setmode` call, `hfile.c:769-771`); Linux fails at the first read and prints one more
line, `[E::hts_hopen] Failed to open file -`, which the port prints too. The reference was
built without plug-ins, so its crypt4gh text has one more sentence ("You also need to rebuild
HTSlib with plug-ins enabled."); the port prints the text of a build with plug-ins. The
`file:///C:/` drive-letter rule of the Windows build is not taken, and Windows "invalid name"
errors are reported as "No such file or directory", as Linux reports a missing file.

Additions from the last phase 2 fix round (2026-11-20). D5: an output name that is a
directory fails with "Is a directory" (Windows: "Permission denied") and a path through a
regular file with "Not a directory" (Windows: "No such file or directory"), in `view -c -o`,
`dict -o` and the `.fai` of `faidx --write-index`. `view -t DIR`: Linux opens a directory for
reading, the read fails and `hclose` reports it (`[E::sam_hdr_build_from_sam_file] Error on
closing DIR`, `header.c:1445-1485`); the Windows build fails inside `hopen` and prints only
the samtools line. The port prints the Linux line. D6: the differential applies it by name
in the damaged-index test (an index whose reference count was damaged to less than the
header's: columns 3 and 4 of those lines must be `0 0` in the port, whatever the reference's
uninitialised variables held). D14: implemented as written. D16 (below) was already the
port's behaviour but had no entry.

| # | Topic | samtools 1.25 | OpaqsRustySamtools | Why |
|---|---|---|---|---|
| D14 | Regular expressions in filter expressions (`=~`, `!~`) | glibc `regcomp(REG_EXTENDED \| REG_NOSUB)` / `regexec`. (a) A back-reference (`\1`..`\9`) is a glibc extension to POSIX ERE whose results follow quirks of glibc's matcher (`(a+){2}\1` does not match `aaa`, `()*\1` matches `x`). (c) glibc expands `<re>+` and every interval but `{0}`, `{0,1}`, `{0,}`, `{1}` with copies of `<re>` (`duplicate_tree`), marks the copies, and by a slip in `calc_eclosure_iter` an anchor that is followed by a marked node constrains nothing: `(^a)+b` matches `aab`, `(a$){2}` matches `aa`. No size limit other than memory. | (a) A pattern with a back-reference that glibc would compile is refused: `Failed regex: back-references are not supported in OpaqsRustySamtools`, then the lines and exit 1 of any regex failure. (c) A pattern with an anchor (`^`, `$`, `\b`, `\B`, `\<`, `\>` and the two buffer anchors) inside a group that glibc would copy is refused the same way: `Failed regex: an anchor inside a repeated group is not supported in OpaqsRustySamtools`. In both cases a pattern glibc rejects still gives glibc's error. (b) A pattern that needs more than 4,194,304 matcher instructions gives `Memory exhausted`. | Without glibc's code these results cannot be reproduced with certainty; a silently different set of reads is not acceptable, a refusal is. `^(a|b)+$`, `(^|_)x{2}` and `(^a)*` are not affected: the anchor must sit inside the copied group. Everything else (syntax errors, their wording, match / no match) follows glibc and is checked against two programs that carry the same regex code: GNU sed (which, however, asks gnulib's `dfa.c` first, so it hides matches that only glibc makes) and GNU find (the glibc engine alone, whole-name match): `OpaqsSamtools\tools\regex_oracle.py`. Residual risk, stated: find keeps group nodes that `REG_NOSUB` drops, so a glibc slip that needs the `REG_NOSUB` tree and that `dfa.c` vetoes in sed would be seen by neither. |
| D15 | Counts read from a damaged index, `.gzi` or BED | allocates from the count: fails with `Cannot allocate memory`, or succeeds and fails at the next read, depending on the size and on `malloc` | never allocates from an unchecked count: reads until the data ends and reports that read failure; the BED linear index is limited to 2^28 entries (`ENOMEM`) | The C outcome depends on the machine; the port must not commit gigabytes because four bytes of a file say so. Messages can differ only for counts that no real file has. |
| D16 | Records from FASTA/FASTQ input | a file detected as FASTA or FASTQ is read as unaligned records (`fastq_read1`): `flagstat x.fa` counts them | refused: `[E::sam_read1] FASTA/FASTQ input is not yet ported in OpaqsRustySamtools`, then the command's own read-error line and exit status | The FASTQ layer belongs to phase 6 (`fastq`, `fasta`, `import`). The detection is ported, so both programs agree on what is FASTA/FASTQ (also for a damaged gzip of which only `@SQ` can be read). The differential skips a comparison for this reason only when the reference's own `htsfile` calls the same input FASTA or FASTQ (stage `not-ported-fastx-input`); phase 6 removes the refusal and the skip. |
| D18 | File names that are not valid UTF-8 | A name is a string of bytes: taken from the command line, from a list (`merge -b`, `cat -b`, `samples -F`, names on `samples`' standard input) or built from data (`split`: the input's name, a read-group ID, a tag value). The Windows build reads those bytes in the system's code page. | Names are UTF-8 text. A name that is not valid UTF-8 is **refused** with a message that says so and exit status 1: an argument (`samtools: argument N is not valid UTF-8 ...`), a line of a list (`[E::hts_readlines] 'LIST': a file name that is not valid UTF-8 ...`, then the command's own "Invalid file list"), an output name of `split`, a listed name of `samples`. | The port once rewrote such bytes into U+FFFD, which is another name: two tag values of `split` fell on one file, and a list entry could have opened a file the user did not name. A UTF-8 name works the same in both programs on Linux; on Windows the port opens the file the UTF-8 name says, the C build the one its code page says. **Owed (open list):** messages that quote data (a read name, an `@RG` ID) still pass through a lossy conversion in about 80 places of both crates; for bytes that are not UTF-8 their stderr text differs from C's. |
| D19 | Temp files of a failed `collate` | left behind, all of them (`bamshuf.c`, label `fail`: the names are freed, the files stay), next to the output or in the temp folder | removed on every path | Up to `-n` files holding the whole input are litter nobody asked for. The differential and the real-data gate drop the reference's left-over temp files of a failed run from the comparison by name (stage `collate-temporary-files-kept-by-the-reference`) and count any the port leaves as a difference. |

Additions from the final review of phase 3 and its fix pass (2026-11-21). Three more silent
losses of samtools 1.25, each reproduced on the reference binary by the reviewer, each ended
`collate -f`:** a record that the ring hands over to a temp file which cannot take it (a
position beyond BAM's range) is dropped: `bamshuf.c:322` tests `write_to_bin_file`'s result
with `< 0`, the function returns 1 on failure; exit status 0. The port takes the branch C
means: "[collate] ERROR: could not write line.", exit 1, temp files removed (D19). **D17 (e),
`sort` with an input filter and temp files:** C reopens its temp files with the *input*
options (`bam_sort.c:1920`), so `--input-fmt-option filter=...` runs a second time; with `-M`
it runs on records whose `pos`/`mpos`/`isize` hold the cached minimiser hash
(`bam_sort.c:3148-3154`), and records that had passed are dropped, exit status 0 (the
reviewer's case: 12,000 reads in, 3,260 out with `-m 1M`, all 12,000 with the default `-m`).
The port reads its temp files back without `filter=`/`FILTER=`, for every order (for the
orders that do not rewrite those fields the second pass changes nothing in C either). The
gates compare stdout and files with the reference's run *without* `-m`, exit status and
stderr with its run as given (stage `d17-sort-filter-applied-to-temp-files`, and
`d17-sort-filter-reference-lost-records` where the reference's run as given really differs).
**D17 (f), an output that is one of the inputs:** `cat -o X X Y` truncates X after its header
and exits 0; `merge -f -o X X Y` keeps a small X only by the chance of a 2 MiB read buffer
and destroys a large one; `addreplacerg`, `reset` and `collate` (also through the
`PREFIX.bam` a collate prefix makes) truncate their input before they read it. The port
refuses before the output is opened: `output file "X" is the same file as the input "Y"
(samtools 1.25 overwrites the input while it reads it and loses records); refused`, exit 1.
"The same file" is the file's identity (Linux: device and inode; Windows: volume serial
number and file index), so another spelling, a link and on Windows another letter case are
caught, and so is the same file named as a `file:` URL or behind `preload:` (the name is
resolved as `hopen` resolves it, `hfile::local_path`; `split`'s check of D17 (c) uses the same
function); standard input and output never are; a name that does not exist yet is no input.
**`sort -o X X` is not refused:** C opens its output after the input is read, sorting in
place works there and in the port (process test `sort_sorts_a_file_in_place`, in memory and
with temp files). The gates accept the refusal only for those five commands and only when
both names are on the command line (or in a `-b` list), are one file, the input is unchanged
and the exit status is 1 (stage `d17-output-is-an-input`). **D18:** a `$TMPDIR` that is not
valid Unicode is refused by `collate` and `reheader -c` (`the folder named by TMPDIR is not
valid UTF-8 text and cannot be used as it is; refused`, exit 1), never replaced by the
system's folder. The temp name in `reheader -c`'s message is cut at the character boundary
at or below the 1,038 bytes C's buffer holds (C may cut inside a character; the port once
panicked there). **D5:** a `reheader -c` temp template longer than that buffer is `EINVAL`,
as glibc's `mkstemp` answers a template that `snprintf` cut. **Gate hardening:** a refusal
"not yet ported" with exit status 0 now fails a case; the `split` refusal of D17 (c) is
accepted only when the command line explains it (the name is the input, the `-u` file, or
made twice by a format without `%#` under the conditions listed in `split_refusal_explained`
of `tests\differential_sort.rs`); the real-data gates end as void when a program cannot be
started at all (exit 0xC0000142), which both sides do alike.

Additions from phase 3b and the phase 3 review (2026-11-21). **D17 (c), a third silent loss,
found by the 3b coder and confirmed on the reference:** `split` opens every output with
"w", so two outputs that expand to one name (`-f` without `%#`/`%!`, `-u` equal to an output)
overwrite each other, and an output that is the input truncates the input while it is read:
`samtools split --output-fmt sam -u u.sam -f same.sam test/split/split.sam` exits 0 and
leaves a `same.sam` that `view` cannot read. The port refuses before the open, exit 1; the
refusal is a property of the command, so it stands also where one run of the reference
happens to keep its records (stages `d17-reference-lost-records-in-split`,
`d17-split-refused-though-the-reference-kept-its-records`). **Not a loss, and copied:**
`collate -f` writes only primary reads flagged READ1 or READ2 but not both; the manual says
so (`doc/samtools-collate.1`). **D4:** `cat` whose first input has nothing after its header
reads an unset `ebuf` (the reference warned and wrote 28 zero bytes; the port does
neither); `addreplacerg -r` with an unknown escape or a trailing backslash crashes C
(`get_rg_id(NULL)`), refused; `split --write-index` on a header that claims the tag's sort
order, with no tag output opened, crashes C (`sam_idx_save(NULL)`), refused; `split` failing
in `init` on such a header crashes in its cleanup after its messages, the port exits 1 with
the same messages; any failure inside `trans_tbl_init` of `merge` (an `@SQ` with an empty
`SN`, an `@RG`/`@PG` with an empty `ID`) makes C free the table twice (status 134 on glibc,
127 or a lucky pass on the Windows reference), the port prints the same message and exits 1.
**D3:** an option that takes an argument, given as the last word without one after a
non-option, is "option requires an argument" in glibc and in the port; the reference's
getopt (BSD code in mingw) has already moved the non-options behind it and takes the first
as the argument (stage `d3-mingw-getopt-takes-a-non-option-as-argument`). **D5:** the temp
folder of `collate` to standard output and of `reheader -c` is `$TMPDIR`, else `/tmp`, else
on Windows the system's temp folder (`crate::util::tmp_dir`: the one place where the port
follows a `_WIN32` branch, because a fixed `/tmp` is `\tmp` on the current drive there); the
name inside it is Linux's (`collate<pid>`); a temp path with a space is quoted in the
`reheader -c` command on Windows. `samples -o` is written with LF. The Windows C runtime
calls the null device a terminal, so commands that ask `isatty(stdin)` print their usage on
stdout there when stdin is NUL (`collate`, `sort`); `samples -X` reports `ENOTTY` after a
line without a tab, as Linux does. The Windows C runtime holds at most 8,192 files open;
Rust does not know that limit, so `collate` counts for it and stops where the reference
stops (measured: `collate -n 9000 -O in.sam` opens 8,188 temp files, then both print "Too
many open files" for `...8188.bam`; checked by hand, no permanent test: it needs 2 GB and
8,188 files). On Linux `EMFILE` now has its own text ("Too many open files", it was
reported as an I/O error). **D15:** the `-f` ring of `collate` and its per-file lists grow as
they are used; C allocates them from `-r` and `-n` up front. **Stream comparison (D1):** a
BGZF block counts in the gates only when it is whole and inflates to the size and CRC it
states; every other byte is compared as it is. That covers a damaged input copied by `cat`
or `reheader` next to blocks the program compressed itself, and one stdout that carries BAM
streams and text in turn (`view -b -U - --save-counts -`).

Additions from phase 3a (2026-11-21). **D5, the minimiser mask:** `sort -M` computes its k-mer
mask as `(1L << (2*kmer)) - 1` (`bam_sort.c:2530, 2736, 2872`). With the Windows build's
32-bit `long` that is another mask for k-mers of 16 to 31, **the default of 20 included**, so
the Windows reference orders unplaced reads differently from a Linux samtools; the port
computes with 64 bits, as Linux does. No Linux samtools exists on this PC, so the proof has
two halves: (1) for k-mers up to 15 both masks are equal and the port is compared with the
reference in full; (2) a test-only build of the port (cargo feature `model-win32-long`,
announced first by its `version`) computes that one mask as the Windows machine code does
(32-bit shift, count modulo 32, sign-extended), and is compared with the reference in full
for every k-mer size, in the fuzz and on real unmapped reads. What stays unproven by any
oracle is the one expression `(1u64 << 2k) - 1` for k of 16 and more, and that nothing else
in the path depends on the width of `long`; a Linux samtools would close it (three commands
on any Linux box). **D5, open temp files:** when the final output of `sort` cannot be
created, `bam_merge_simple` returns with its temp files open; Linux unlinks them, Windows
cannot, so only the Windows reference leaves them behind (stage
`win32-open-temporary-file-kept`); the port removes them. **D5, 32-bit `long`:** `merge -s`
beyond 2^31-1 is "Invalid random seed" on Windows only; `sort -m` values and `MC` numbers
beyond 2^31-1 saturate there; the fuzz stays inside 32 bits. **D5/D9, wording:**
`EPROTONOSUPPORT` for a `scheme:name` input has no text in the Windows C runtime ("Unknown
error"); mapped by name in every test that goes through `side_run` (stage
`win32-eprotonosupport`; the `view` fuzz met it on seed 20261213). **D4:** `merge -b LIST -X`
with `-R`/`-L` (C never stored index names for the list's files and reads an unset pointer)
and a reference id beyond `merge`'s translation table are refused with a message; an `MC`
value that ends in digits makes C step past its NUL, the port reads on inside the record and
stops at its end. The unset `int tid` of a failed read in the read-rest branch exists in
`hts_itr_multi_next` too (`hts.c:4462-4466`): the reference printed "retrieval of region #518
failed" where the port prints #-1; the differential blanks that number when a `*` region was
asked for (stage `d4-unset-tid-after-failed-read`). **D13:** with `-@ N` C multiplies the
memory budget by N and sorts one block per thread, so its temp-file count and the line
`[bam_sort_core] merging from N files and M in-memory blocks...` differ from the run without;
with threads its SAM parser also drops a "Parse error" warning. **D15:** `sort -m` above 2^47
bytes gives C's "couldn't allocate memory for bam_mem"; below that C's single `malloc(max_mem)`
succeeds or fails by machine, and the port never allocates `-m` up front. **D16:** `sort -I`
with a FASTA file is refused until phase 6 (`-I` with a SAM or BAM file works); three
real-data cases for it are in `realdata_gate3a.py` behind its optional FASTA argument. **Not
copied, on purpose (D17 above); copied, though it looks like a slip:** `merge` ending at
`goto fail` never closes its output, so the BGZF file of a failed merge is cut off where the
last 128 KiB buffer went out and has no EOF block.

Additions from phase 4, the pileup family. **D17, five more silent losses or wrong
numbers of samtools 1.25 with exit status 0, none copied. (g) `depth` and unsorted reads**
(bam2depth.c:329-333): C refuses a read that ends before the last position written, but takes
one that starts before the previous read and ends after it, and its bases before that
position are lost. The port refuses every read that starts before the previous one on its
reference, with C's own message (`samtools depth: Data is not position sorted`, exit 1; stage
`d17-depth-unsorted-refused`, accepted only when the input has such a pair). **(h) `depth`
and a 0-length `M`/`=`/`X`** (bam2depth.c:444-449): C adds 1 to every position up to the end
of its ring buffer (depths too high); the port adds nothing (stage
`d17-depth-zero-length-match`: the reference's run on the input without those operations is
the expectation). **(i) `bedcov` and a NUL byte in a BED line** (bedcov.c:355): C's `puts`
stops at it and the counts behind it are not printed; the port prints the line up to the NUL
and then the counts (one hand check, not fuzzed). **(j) `phase -b PREFIX`**: C writes reads
only when it prints a phase set, so the reads after the last one are never written (all of
them when the input has no heterozygous site; the reference wrote 668 of 696 reads of one
test file). The port writes them at the end the way C writes reads that are in no fragment
(to `.0` or `.1` by `drand48`, after every draw C makes), so the reference's three files are
prefixes of the port's (stage `d17-phase-tail-kept`). A damaged record in that tail then
fails the write as it would in any command that writes it. **(k) `consensus -f pileup -@ N`
on an input without an index** (bam_consensus.c:2294): C keeps the column lines in a buffer
that its serial loop never writes (only the end gaps of `-a`/`-aa` reach stdout); the port
prints every line, as without `-@` (stage `d17-consensus-threads-pileup-kept`).
**D4, refused with a message that names the reason, exit 1, where samtools 1.25 has no
defined result.** Reads or writes outside a buffer: `sam_cap_mapq` (`mpileup -C`;
realn.c:55-73) and `depth -q` (bam2depth.c:447-449) on a read whose CIGAR covers more bases
than SEQ/QUAL hold, and `sam_cap_mapq` and the pileup's reference column on a read at
position -1; `tweak_overlap_quality` past QUAL (sam.c:5948, 5960, 5981; inside the record's
data the bytes are read and written as C does); BAQ with a ZQ tag in front of a BQ tag (a
stale pointer, realn.c:156-171); BAQ on a read with no reference base under its matches
(`probaln_glocal` returns without setting what `sam_prob_realn` then reads, probaln.c:90,
realn.c:239-266: a read past the end of the FASTA sequence, and in `targetcut -f` every read
of a contig that the FASTA lacks, where samtools goes on with exit 0); a reference without a
name handed to `bed_overlap`/`faidx_fetch_seq64` (bam_plcmd.c:413-414, 483, 686, 721);
`coverage` dividing by zero, writing past its statistics, aborting in `center_text`
(coverage.c:155, 184-185, 554, 604, 610, 619); `depth` going on without a header
(bam2depth.c:958: the port prints `Failed to read header for "NAME"`, C crashes or exits 1
silently) and reading empty arrays when `-X` leaves no input (bam2depth.c:909, 518);
`targetcut` on a read at position -1 (`cns[-1]`, cut_target.c:253); `phase -k` outside 1-31
(shift counts; `-k 0` kills the reference); `consensus` with a base quality above 100, a
mapping quality outside 0-255 after `--scale-MQ`/`--low-MQ`/`--high-MQ`, a quality outside
the calibration tables, or a likelihood that is not a number (tables of 101 and 256 values
indexed past their ends: nonsense values of `--P-het`, `--P-indel`, `--het-scale`), a `-t`
file with a quality above 100, and `-T` or `-a` reaching past the end of the fetched
sequence. A read without SEQ whose deletion takes its "quality" from the tag bytes behind
the empty QUAL is computed as C computes it while that byte is at most 100, and refused
above (samtools prints a call there from the bytes behind its table). **Never ends:**
`consensus` on a CIGAR operation 9-15 (only a BAM can hold one) and on a `D` or `N` of
length 0 that its pileup steps into (at the read's start or after a clip, insertion, pad or
`0M`, e.g. `0D10M`; valid SAM text): samtools 1.25 prints `Unhandled cigar_op N` for ever,
or simply never returns; the port refuses (`... (samtools 1.25 never ends here); refused`,
exit 1). The zero-length operations on which samtools does end are equal. **D5 additions.**
(a) glibc prints the NaN of `0.0/0.0` as `-nan`, the Windows reference as `nan`
(`coverage`). (b) `-o` files of `mpileup`, `depth`, `coverage`, `consensus` are written in
text mode there (CRLF). (c) directory as output: also here. (d) `coverage -m` takes its
width from `COLUMNS` only, else 40 bins, which is what both platforms do when the stream is
no terminal; **open for interactive use:** Linux asks the terminal of stderr, Windows the
console of stdout. (e) 32-bit `long` of the Windows build: `bedcov`'s counts above 2^31-1,
every `atoi` option (`phase -k 4294967297` is 1 on Linux), the MD numbers of `consensus`
(the model build `model-win32-long` computes them as Windows does and is compared in full).
(f) `bedcov`'s `sscanf` of a number out of range: glibc's result, mingw's not compared.
(g) `lgamma` of errmod.c (`targetcut`, `phase`) is the reference's own: mingw-w64 links the
Cephes algorithm in, whose tables stand bit for bit in the reference's DLL; the port
computes that algorithm. glibc's `lgamma` can differ in the last bits: **not measured on
Linux.** (h) Wordings: "Not enough space" is "Cannot allocate memory", "Result too large"
is "Numerical result out of range", "Invalid seek" is "Illegal seek". (i) **zlib 1.4:** the
reference links zlib 1.4, whose `gzread` sets errno to 0 before every read of the file;
everything read through `gzopen` (BED files, `dict`'s FASTA, phase's site list) therefore
clears a stale errno, and the port follows it (found in `merge -L BED -X`, whose index
message lost its "No such file or directory"). A samtools built against an older zlib
keeps the stale text. (j) Two inputs named `-` share one descriptor in C; what the second
sees depends on buffer sizes and is not comparable with the Windows reference; the port
gives the second its own handle and fails in a defined way. **D11 addition:** `mpileup -o
FILE`: C ignores the result of `fclose` (bam_plcmd.c:1007); the port reports a failed final
write (untested). **D13 additions.** `consensus -@ N` with an index runs a
separate threaded loop in C (`pileup_loop_parallel`); the port runs its serial loop. On 312
valid cases (two indexed inputs, 78 option sets, block sizes 50 and 100,000, three formats,
both modes, `-a`/`-aa`, `-r`, BED files, `-T`) the reference's threaded output is the
port's, byte for byte. **Known thread-dependent result of samtools itself:** with a contig
that the `-T` FASTA lacks, its serial run fails (`samtools consensus: failed`, exit 1) and
its threaded run goes on with exit 0; the port fails as the serial run does, also with
`-@`. On a truncated input the reference's thread pool drops a `[E::bgzf_read_block]` line.
Without an index the port prints the reference's two lines (`Could not retrieve index
file`, `No index: multi-threading is limited to decompression only`). **D15 addition:**
`depth` grows its ring buffer to the span of one read; above 2^30 positions the port
refuses, C allocates and, when that fails, exits 1 without a message (untested).
**Copied, though they look like slips:** `mpileup` ending with the number of files as exit
status when a line cannot be formatted; `coverage` exiting 0 after a bad option;
`consensus -a` on an input without reads printing a line for reference `(null)`;
`Failed to load fai for (null)`.

Additions from phase 5, the edit family. **D17, three more silent losses or
wrong outputs of samtools 1.25, none copied.** **(l) `fixmate -M` trims MM/ML as the SAM tags
specification means** (bam_mate.c:619-774). Asked whether 1.25's damage should be copied,
session's reading. **Valid** means:
- each of MM/Mm, ML/Ml and MN/Mn at most once;
- MM of type Z, as the specification writes it and as htslib accepts it (`bam_parse_basemod2`,
  sam_mods.c 236-447): bases ACGTUN, strand `+`/`-`, lower-case letter codes or one ChEBI
  number of at most 2^31-1, an optional `.`/`?`, skips of digits of at most 2^31-1, each entry
  ending in `;`, fewer than 256 codes in all;
- ML absent, or `B:C` with exactly one value per position per code;
- every position inside the bases of its kind in the read's original orientation (every base
  for `N`).

A valid MM/ML is trimmed the way htslib's own MM reader counts (sam_mods.c 202-216, 361, 472),
in 1.25's bytes wherever 1.25 is right (a forward primary, an entry that is not `N`, an MN that
is the last tag). The first kept skip is printed again only where C's shrink branch prints it
(`%ld`: the first position, or one after a position before the 5' clip's last base); every
other kept skip keeps its text (`00` stays `00`). samtools 1.25 is wrong in six shapes:
1. An entry without positions copies its head through its `;`. The tags shift silently or
   are damaged, and the next tag and MN are lost; when MM is the record's last tag, one byte
   is written past the record (heap corruption on Windows, so its direct run is not compared:
   stage `d17-direct-run-undefined`).
2. An entry with several codes moves one ML value per position, so the record cannot be
   written.
3. A first position after the 5' clip that lies in the 3' clip is kept, so the validation
   deletes every base-modification tag.
4. A reverse-strand primary is counted in its stored orientation, not the original one:
   wrong positions and values with exit 0 (`C+m,0;` / `10` where the specification gives
   `C+m,1;` / `20`).
5. An `N` entry counts only the N bases of SEQ, so its positions are dropped silently
   (htslib counts every base for `N`).
6. An MN with a tag after it breaks the tag walk (`tag = bam_aux_next(cur, tag+2)`), so the
   record is not written: `Corrupted aux data`, exit 1.

An MM/ML that is not valid is trimmed as 1.25 trims it, its tag walk included: so are four
shapes htslib itself accepts (a `+` before a number, an entry with no codes, upper-case
codes, a tag twice). The proof is an oracle of up to three reference runs on equivalent
inputs that 1.25 handles right (stage `d17-fixmate-mm-trim-fixed`), run on every input both
programs accept: entries without positions taken out, multi-code entries split, 3' positions
out, every MN of the record moved last, a reverse primary's SEQ reverse-complemented, an all-N
primary for N entries.

**(m) `rmdup -s` past 2^20 queued reads.** A duplicate found through the best hash's name of
a read already written meets that read's node of the memory pool. When the node holds
another queued read again, samtools 1.25 marks it discarded or overwrites it with the
duplicate: a read is lost with exit 0 (the reference, 2,097,170 reads: one paired read
lost). The port refuses there; where the node is still in the pool it does what C does.

**(n) `ampliconclip`, a right clip that would drop CIGAR operations.** C writes the record
without them and, with the default `--unmap-len 0`, unmaps the read silently. The port
refuses.

**D17 (f) additions:**
- `fixmate IN IN`, `rmdup IN IN`, `depad -o IN IN` (measured: the input is cut to
  2,525-30,044 of 200,000 records, exit 1);
- `markdup IN IN`, `markdup -f IN`, `markdup -f OUT` (the statistics cut the open output);
- `ampliconclip -o`/`--rejects-file`/`-f`/`--primer-counts` naming the input, the BED or
  each other, and both outputs on standard output;
- `ampliconstats -o` naming the input or the BED (C creates `-o` while it parses the
  options; the port creates it there without truncating it).

**D4 additions, refused with a message that names the reason, exit 1.**
- `fixmate -M`:
  - an `MN` value cut by the end of the aux data;
  - an `MM` string without its NUL at the end of the data;
  - a tag walk of `trim_MM` that would grow past the record;
  - an `ML` array read past the record. Where C only copies ML values from behind the
    record (MM with positionless modifications), the port carries the step out with two
    values for the unknown byte and refuses only if the results differ (the byte would
    reach the output); otherwise the result is C's.

  These are reached only from an MM/ML that is not valid.
- `fixmate -z` without `pos`/`unmap` on a (BAM) read flagged mapped without a reference
  (`assert` in `plausibly_properly_paired`).
- `calmd`:
  - a (BAM) read mapped at position -1 (`ref[-1]`);
  - an RG tag that bam_aux.c's `__skip_tag` sizes outside the record (`-d`);
  - `-C` on a read with SEQ `*` (`sam_cap_mapq`).
- `depad`:
  - `-s` after `-u`/`-1` (`assert`);
  - a mapped read without a reference length (a NULL or stale buffer is read);
  - a read or mate position outside the loaded reference or its position map;
  - a mate on another reference of a read without one (a NULL name is fetched);
  - SEQ beyond the record.
- Paired `rmdup` on a key whose best read was freed (input out of position order, or TLEN
  >= 2^32).
- `markdup`: a duplicate chain that names a read already written, or that meets one while
  the root is alive (C follows a pointer into its queue's memory pool: a crash, or another
  read tagged optical), and a chain that loops. samtools 1.25 can loop for ever on such a
  chain (`md_loop_three.sam`, measured with a 10 s limit, not in the edge list).
- `ampliconclip`:
  - `-f`/`--primer-counts` that cannot be opened (C writes to a NULL `FILE`);
  - hard clipping more bases than a record holds;
  - a right clip that walks past the first CIGAR operation (C reads the four bytes in front
    of the CIGAR).
- `ampliconstats`:
  - reads outside the depth or coverage arrays;
  - allocations that cannot succeed (negative or huge `-a`/`-l` products).

Three of these refusals are reachable by valid data, and each has an avoidance on both
programs:
- `ampliconclip --hard-clip` on a read with SEQ `*`, and `calmd -C` or `depad` on such a
  read: `samtools view -u -e 'length(seq)>0' in.bam | ...`.
- `ampliconstats` on a paired read that overhangs the end of its reference:
  `samtools view -u -e 'rname!="REF" || endpos<=LEN' in.bam | samtools ampliconstats
  primers.bed -`.

**D9-like:** an ampliconstats header reference that is not in the BED is skipped for every
table size. From 16 buckets on (7 or more BED references), C reads past its table: a crash, a
silent exit -1, other output, or the same result, from run to run. Decided by the input
(stage `d4-ampliconstats-ref-not-in-bed`): any outcome of the reference is accepted there,
and the port is compared in full with the reference's run on the input without those
references.

**D5 additions.**
- **Text mode:** `markdup -f`, and the `ampliconclip`/`ampliconstats` statistics and report
  files, are written in text mode on Windows (CRLF).
- **NaN sign:** ampliconstats on a zero-length amplicon prints `-nan` (glibc), where the
  reference prints `nan`. Both samtools.exe and hts-3.dll link MinGW-w64's own printf (its
  `(null)`/`NaN`/`Inf` table is in each, and `__stdio_common_vfprintf` is their only UCRT
  printf import), and that printf writes every NaN without its sign. Phase 4's `coverage`
  NaN (D5 (a)) has the same cause. No output prints `-nan(ind)` (stage `win32-nan-ind`
  counts one, and the comparison then fails).
- **Regular expressions:** `regcomp`/`regexec` of markdup's `--read-coords`/`--barcode-rgx`
  are glibc's. The Windows build links TRE: other error texts, and other POSIX submatch
  rules where a pattern can split a match more than one way.
- **32 bits (D5 (e)):**
  - an option read by `atoi` beyond 32 bits is what glibc's `atoi` reads (`calmd -n`/`-C`,
    `markdup -l`/`-d`);
  - `strtol` of markdup coordinates and of `trim_MM`'s MM skips (and its ERANGE);
  - markdup's library size goes through a 64-bit `unsigned long`;
  - a value beyond 32 bits in the data changes only, per command, the MM/ML/MN tags, the
    records kept at the read's position, the duplicate marks and statistics, or the clip
    and primer counts. The model build compares them.
- **`qsort`** is glibc's merge sort (the model build: UCRT's). It decides markdup's order
  and `bed_entry_sort`'s ties: BED lines with equal ends decide which primer clips (with
  `--clipped`, whether the read is written at all), and the order of the primer counts.
- **Error texts:** a file name with `*?<>|` is ENOENT (Linux) where Windows says EINVAL;
  ampliconstats' `isatty` leaves ENOTTY.

**D1 addition:** `markdup -S`'s temporary file holds records raw-deflated by zlib-rs instead
of LZ4. The file is never an output; its name, creation, removal and messages are C's.

**D2 addition:** the ampliconstats report's "Samtools version" line names the port.

**D13 additions:**
- `-@` in `fixmate`, `markdup`, `ampliconclip` and `ampliconstats` as everywhere.
- A record that 1.25 writes damaged loses the whole threaded output, and its threaded reader
  parses past it with a `sam_parse1` warning. The `fixmate -M` oracle and the direct check
  therefore use the reference's run without threads.

Additions from phase 6a, fastq/fasta (2026-11-29; main-session decisions on the coder's
proposals, checked by the Sonnet review). **D17 (o):** `fastq` keeps the current read name as a
pointer into a record buffer (bam_fastq.c:1299); when a group's first copy without qualities is
replaced by a later copy with them, the next read lands in that buffer and C compares it with
itself, so a read of another name joins the group (dropped, or paired with the wrong mate),
exit 0. The port keeps its own copy of the name. **D17 (p):** `output_index` steps over the
barcode's NUL after a `*`/`0` part (bam_fastq.c:974) and writes reads made of the following aux
bytes into `--i1`/`--i2`, exit 0; the port never reads past the barcode. **D17 (q):** `-s` is
never shared with another output and other names are compared as text only, so two names of
one file (`-s X -1 X`, `-1 X -2 ./X`, `R1` against `r1` on Windows) write it through two
handles; refused after the opens, the null device and stdout excepted. **D17 (f)** now also
covers a `fastq` output naming the input. **D4:** `--no-sc` on a read whose CIGAR covers more
bases than SEQ; the quality byte of a copy without SEQ and aux data where it decides between two
copies; `-i` with a non-string `BC`/`QT` and no NUL after it; an `--index-format` read past its
end. **D5 (e):** `-f -F -G --rf` beyond 32 bits, `-c` (`atoi` into a `char`), index lengths.
**D13:** the Windows reference can hang at exit after an early failure with `-@` (5 of 6 runs on
a truncated BAM); the differential gives each run 60 s, then uses the reference's run without
threads. The review reproduced (o) and (p) on inputs of its own and found no false refusal
of (q).

Additions from fixes A and B (2026-11-30; main-session decisions, checked by one Sonnet review).
**D7:** the libdeflate 1.26 rules of `ldinflate.rs` (row above; the eleven rules in "Fix A notes").
**FASTQ/FASTA output of every command (fix B):** format and options as `hts_open_format` has them;
`--output-fmt fastq.gz` writes plain text as the reference does (hts.c:936-939). Nothing is lost,
so it is not a D17. **D5, `fastq_umi_regex`:** on FASTQ/FASTA output the pattern is compiled at
open, as C does (sam.c:3925-3935), and a refused pattern fails the open after the file was
created (hts.c:966-976, no strerror text); the coder's proposal to refuse the option as not
ported was not taken. The dialect is glibc's ERE (`opaqs_hts::regex`), so `a**` is accepted and
`*a` refused, where the Windows reference's TRE does the opposite on both. **D5 (e), `fixmate
-M`:** a first MM skip trimmed past 31 bits (bam_mate.c:654, `strtol` into a `long`) fails
htslib's 31-bit delta parse on Linux (sam_mods.c:364) and bam_mate.c:904 deletes every
base-modification tag; the Windows reference's 32-bit `long` clamps to 2147483646 and keeps them.
The differential compares such records without MM/ML/MN (seed 20271632, read t013); the model
build gives the reference's bytes.

Additions from phase 6b, FASTA/FASTQ input and `import` (2026-11-30; main-session decisions on
the coder's proposals, checked by one Sonnet review). **D16 ends:** every command reads FASTA/FASTQ
input as C does (`fastq_parse1` and the reading side of `fastq_state_set`); the differential stage
`not-ported-fastx-input` is gone. **D17 (r):** with CASAVA and aux parsing both on (`import -i -T`,
or `fastq_casava` with `fastq_aux`), C starts the comment's tag scan at `&kc->s[barcode_len]`
(sam.c:4146), a length and not an offset, so the scan starts inside the CASAVA field: with one
separator (what `samtools fastq -i -T` writes) the first tag is dropped, exit 0; where the barcode's
bytes pass the tag test (`XY2Z8`) C adds a junk tag. The port starts the scan after the barcode's
NUL. **D17 (f)** now also covers `import -o` naming one of its inputs (file identity, so `./X` and
`--i1 X` too); the review measured C keeping a 3,000-record input whole and losing 5,737 of 10,000
records with exit 0, the chance of a read buffer as with `merge -f`. **D4:** `import` of a SAM line
with a reference name (C parses it with a NULL header; the reference dies, status 139); an empty
tag name in `--barcode-tag`, `--quality-tag` or `--order`. **D5:** `--order TAG:N` takes glibc
`atoi` and `%0*` padding; errno 0 prints glibc's "Success" (the harnesses map Windows' "No error");
`fastq_umi_regex` reads with glibc's ERE. **D13:** `import -@` is accepted and ignored. **D19 in the
harness:** `differential_import` gives `collate` an explicit prefix in the case folder and leaves the
reference's leftover temporary files out of the comparison.

Additions from phase 6c, `checksum` and `reference`. **D17 (s):** C's
`reference` never moves the reference position over an N in the CIGAR (`cig_skip` marks N skipped,
`next_cigar_op` moves only the query position, reference.c:331-334, 363), so every base after an
intron is written that many positions early, exit 0. The port writes them at their real positions;
the harness compares with the reference's run on the same records split at their Ns. **D17 (f)**
now also covers `checksum -o` and `reference -o` naming an input; a side effect: `checksum` opens
`-o` only after its options, so an option error after `-o` leaves an existing file as it was, where
C has already emptied it (`reference` still empties it at option time, as C does). **D4:**
`checksum`: a tag name outside `0`..`z` when `-t` does not start with `*` (C loops forever, seen on
the reference), an `RG:Z` value without its NUL, an integer tag cut by the end of the record, a
report header of more than 11 columns, more than 65536 `-t` tags; `reference`: a region that starts
after the end of its reference (the reference crashes, with `-q` after writing the name line and
heap bytes), a SEQ base read outside the record, `-e` on SAM/BAM (crashes). **D5:** the Windows
build's 32-bit `strtoul`, `%d` and MD lengths (modelled by `model-win32-long`); the coverage of an
empty dump is glibc's `-nan` (Windows `nan`); report files for `-m` are read as Linux reads them, and
a folder given to `-m` is an empty report; `-o` files are written without CR (the reference writes
them in text mode, CRLF); the Windows runtime calls the null device a terminal (`isatty`), Linux
does not. **D13:** `-@` is accepted and ignored by both commands. **Copied, not a deviation:** a
read group named `all` drops out of a `checksum -m` merge, exit 0 (C skips every data line that
starts with `all`, the name of the report's total row; a fix would change the report format).

Additions from phase 6d, `stats`. **D17 (t):** `stats -S` keys its split
hash with `bam_aux2Z`'s pointer into the record buffer (`kh_put(c2stats, split_hash, split_name,
...)`, stats.c:2524; the `strdup` copy goes only to the statistics object), so later records
overwrite the keys and groups are renamed, merged or lost, exit 0 (seen on the reference in every
`-S` edge case and on real data: its split file of group `a` holds 4,062 reads where `split`'s part
holds 86,765). The port keys each group by its own copy of the value; the harness compares with the
reference's run on each group's own part. **D17 (u):** `stats -S -p` passes one pair table to the
split and the overall `collect_stats` (stats.c:2923-2926, 2958-2961); the split pass meets each mate
first and deletes the pair (`remove_overlaps`, :1113-1210), so overlap removal never applies to the
overall statistics. The port gives each statistics object its own table. **D4** (`stats`): a `-c`
step that divides by zero or `INT_MIN/-1` (the reference traps); a coverage index outside its table
(`-c 4,1,1`); insert size `INT_MIN`; a mismatch-cycle index outside its table, SEQ or QUAL read past
the record; a mapped read whose reference the header does not name under `-r`; `fai_gc_content`'s
assertion; a hard-clipped length below zero; a GC histogram index overflow; `-S ''`; `-X` with no
operand; a `--ref-stats-chunk` that cannot advance (C loops forever); a GC-depth bin C would print
forever; a read needing more than `int` in `n*nquals`. **D5:** `stats` prints `%ld` of a 64-bit
`long` and glibc's `-nan` (the model build cuts to 32 bits and prints `nan`); a folder given to
`-t` reads as an empty file; the Windows runtime calls the null device a terminal, so with no
operand the reference prints usage. For every command that takes flag options (`bam_str2flag`,
sam.c:5310-5311): a bare `0x` (`-f 0x`, `-F 0xZZ`) is 0 under glibc's `strtol`, which takes the
`0`; the Windows runtime takes nothing and C reports "Unknown flag" (found by the 6d review in
`stats` and `view`). **D13:** `stats -@` is accepted and ignored. **D15:** the coverage and
insert-size tables are sparse, so no `-c` or `-i` size allocates up front, and read buffers past
2^27 bases are not allocated (C's allocation failure message is printed). **D18:** a split file
name built from a tag value that is not UTF-8 is refused.

Additions from phase 7, CRAM and the compressors.

**Entries that end.** **D1** ends for everything a user keeps: BGZF (libdeflate 1.26), gzip (zlib)
and every CRAM block (libdeflate, bzip2, rANS, arith, fqzcomp, tok3) are the reference's bytes at
every level, and so are the virtual offsets in indexes of our own outputs, `.csi`, `.gzi` and `.crai`.
It stays for `markdup -S`'s private temporary file. **D8** ends for reading (xz-compressed SAM and
text, LZMA blocks of a CRAM); it stays for writing: `use_lzma=1`, and `archive` above level 7, are
refused, because the xz encoder is not ported. **D16** ended.

**D17, silent losses of the CRAM writer** (C: exit 0, the file gives back other records or none;
the port's file gives back its input in BOTH programs, and where the bytes differ from C's the
harness proves exactly that, case by case):
(v) *a container a default read does not give back*: a deletion past the slice's reference while the
decoder makes MD or NM; a slice that starts past the end of its contig, unmapped placed reads
included; an `LN` that is not the length of an embedded reference or of one found by M5.
Since 2026-12-27 also: a slice of several contigs with `embed_ref=2`. After a failed build of the embedded
reference C begins to pack several contigs into a container and then goes back to `embed_ref=2`; the reads
are compared with a reference the file neither holds nor names, every base that agreed comes back as `=`,
MD and NM are gone, exit 0 (found by the gate round, seed 20274602; test
`embed_ref_2_after_failed_builds_keeps_the_bases`). The port
writes such a container without a reference and as a multi-reference one (C's own form of
`no_ref=1,multi_seq_per_slice=1`; a plain container without a reference makes samtools 1.25 abort),
with one warning a file. Every other container is C's byte for byte; reads that only hang over the
end come back from C's file and stay C's.
(w) *CRAM 3.1, reads without a contig that share a POS*: C takes the first step from the first
read's POS, so it comes back as 0; the port counts from 0, as the slice header says.
(x) *mate pairs the decoder would change* (MREVERSE, TLEN, RNEXT to another contig, a third read, an
unmapped member): kept detached; with `lossy_names=1` a pair is attached only when the decoder gives
every field but the name back.
(y) *a quality block that C's fqzcomp trial leaves reversed*: kept as it was; and *an `NM:A` or `NM:f` equal
to the count*: stored as it is, where C drops it and its decoder gives back an `NM:i`.
(z) *`embed_ref=2` with several slices in a container*: each slice embeds and hashes its own
reference.
(aa) *refused with a message, exit 1, where C stores something else*: a read name or a tag name with a
NUL byte, a Z or H value with a TAB, two `RG:Z` tags of known groups, a CIGAR that is not as long as
its SEQ, a position or TLEN beyond 32 bits.

**D17, other silent losses.**
(ab) *A clip at the contig end counts bases* (`fixmate` by default, `view -z`, `checksum -z`; 2026-12-22):
`bam_trim` counts the deleted, skipped and padded positions of the clipped part as bases, so
`5M8D5M` becomes `5M3D10S` with ten bases; no reader takes that record back and the BAM ends there for
it, exit 0. The port counts the operations that use bases: `5M3D5S`. Proof: the port gives the same
for the input as it is and for the input clipped beforehand, and the reference agrees on the second
(stage `d17-clip-counts-bases`).
(ac) *Failed writes*: a CRAM's last flush, close or index that fails is reported, exit 1.
(ad) *Damage taken for the end of the file*: `index`, `cram-size` and `reference -e` fail at a
container header that does not read, and `index` leaves no `.crai`; `cat` reports a read error of its
BAM and CRAM inputs, and a block whose CRC is wrong is not given a new one.
(ae) *`reheader -i`* leaves a CRAM alone when the new header does not fit where the old one was or no
container starts where the header ends.
(f) *extended*: an output, its `##idx##` name or its `--write-index` index that is an input is refused by
every command that writes, `index -o X X` included. Side effect: an option error after `-o` leaves an
existing output of `depth` or `consensus` as it was.
(q) *extended*: `view -o X -U X` is refused before a record is written, as `fastq` does. Upstream's own
`view.test446` names one file for both sides and expects exit 0: samtools 1.25 loses 2 of its 10
records there. This is the one upstream case the port fails on purpose; with two file names it gives
what upstream expects.

**D4, refused with a message (C: outside a buffer, a failed assertion, a freed or null pointer, a
signed overflow).** Codec and block reads past their block, substitution codes above 3; a FASTA index
line without bases or with impossible lengths; `.crai` numbers that overflow; `REF_CACHE` ending in `%`;
contig numbers the region code aborts on; `reference -r` past the end of its sequence; an embedded
reference that does not fit its slice; `embed_ref=1` with `no_ref`; a slice MD5 range outside the
reference; a reference shorter than its `.fai`; a `UR` path longer than `PATH_MAX`; a compression level
libdeflate cannot take; `cat -q`, `cat -r` where a multi-reference container is copied whole or a slice did
not decode, `cat -r #:A-B` and `-p` numbers out of range, `cat` of a CRAM to a BAM or SAM format;
`reheader -i` of a compressed header block; a `coverage` histogram of a region that starts past its
contig's end (a stack overflow in C). Not refused, the value only: "retrieval of region #N failed"
prints 0 or -1 where C prints an unset `tid`.

**D5.** The M5 search follows the *Windows* build (`;` between `REF_PATH` elements, `PATH_MAX` 260, no
mmap); which file is found is the same on both. The gzip header's OS byte is the Windows
reference's (10). Pointer values are not printed; a temporary cache file is named by process, count and
time. A failed cache rename leaves no temporary file, as on Linux. `version=X.Y` that does not parse,
and a short read of a reference, print no stale `errno`.

**D6.** SEQ bases C never writes (QUAL asked for without SEQ; damaged feature positions) are N. With
`embed_ref=2` and a `.fai`, C clamps the built reference by a length it never set, so its file changes
from run to run; the port clamps by the `.fai` length.

**D9, extended: remote references are never fetched.** A `REF_PATH` element or `UR` tag that names
`http`, `https`, `ftp`, `s3`, `gs` or `mem` is logged and treated as not found. **New, names out of a
file's header:** on Windows a `UR` that names a network or device path is not opened, and an `M5` tag
is used only when it is 32 hexadecimal digits (C opens both). Names the user gives are not touched.

**D13, extended:** `view -@ N` with CRAM output moves container boundaries in C; the port writes the
file of the run without threads. samtools 1.25 also *hangs for ever* on `-@ 2` with a BAM cut inside
its first block (`index --threads=2 -c`, 60 of 60 runs, 0 CPU); the port gives the error of the run
without threads.

**D15.** Every count and size in a CRAM (records, features, blocks, tags, codes) is capped by the bytes
that are there or allocated with an error path; BYTE_ARRAY_LEN nests at most four deep (C: stack
overflow); a negative container length is an error (C reads the same container for ever).

**Not ported, refused at the open:** CRAM 1.0 (reading and writing) and the experimental 4.x.

**Kept as C, for the record:** an MD:Z equal to the computed one but for letter case comes back in the
decoder's case; a missing quality of a CRAM 2.x `no_ref` file the *user* asks for comes back as `?` and
spaces; the CRAM 2.x header container's length field is short; a read whose next operation starts exactly at the contig's end is made unmapped instead
of clipped (`bam_trim`'s third branch cannot be reached). (`depad` and a base stored as `=`: see D17 (af).)

Additions from phase 8 (2026-12-22/23). **D17, `tview -X`:** samtools 1.25 opens the index operand as the
alignment file and always fails; the port uses the operands as its usage text and the other commands
have them (stage `d17-index-operand`). **D4, `tview`:** where a view goes past the end of the FASTA
sequence C prints whatever follows it in memory between covered columns; the port prints `N`, as C does
for covered ones (stage `d4-past-reference-end`). **D20, new, `tview -d C`:** no ncurses. The same keys,
windows, colours and text, drawn with crossterm; not a terminal: a message, exit 1; a window that does not
fit moves up instead of being cut; `LINES` and `COLUMNS` do not override the size of the terminal.
**D13:** the wording of phase 8a now covers SAM text and CRAM output too: a write error may be met later than
without threads, and is reported all the same. **D5, `tview -w`** beyond 32 bits: taken as glibc's `atoi` takes it.

Additions of 2026-12-23. Each case has a test in `tests\process_9.rs` unless it says otherwise.

**D17, reads, tags or whole reports lost with exit status 0 in samtools 1.25.**
(af) *`depad` and a base stored as `=`:* C has the code 0 for a gap and for `=`, so such a base becomes a
deletion or a pad in the new CIGAR while SEQ keeps it; nobody can read that output. In the port `=` is a base
like any other. An embedded reference with `=` where a FASTA is given too: samtools takes it as equal to a gap
of the FASTA, the port reports a mismatch.
(ag) *Fields a CRAM is not asked for.* samtools tells the CRAM reader which fields a command needs and
forgets some: with `--input-fmt-option filter=...` the fields the filter looks at (`fastq`, `flagstat`,
`depth`, `coverage`, `view -c`, `idxstats`, `mpileup`: the filter then passes other reads of a CRAM than
of the BAM with the same reads); with `fastq`/`fasta -U` the tag that holds the UMI (the names come out
without it); with `fastq`/`fasta -d NM:..`, `-D MD:..`, `-T NM,MD` and `mpileup --output-extra NM,MD` the
two tags a CRAM does not store because they can be computed; with `view -c -n` the read group (the count is 0).
The port reads everything in the first case and asks for the missing part in the others. Kept as C:
`fastq -T '*'` on a CRAM does not print computed NM and MD tags.
(ah) *The region `.`*, which `view` documents as "all alignments": `mpileup`, `depth`, `consensus`,
`coverage` and `reference` read every record and then write nothing, zeros, or a header without bases;
`stats FILE .` prints a report of zeros, and so does `stats FILE '*'` for the reads without a place. In
the port `.` is the whole file (the index is still asked for, as in C) and `stats FILE '*'` counts the
reads without a place.
(ai) *`consensus -f pileup -a`* writes the gap in front of a position again for every position of a
deletion or an intron (a 1,000-base intron: 502,601 rows for a contig of 1,100), and with `--show-del no`
the whole contig before once more. The manual promises one row per location. The port writes each position
once; the rows themselves are C's (stage `d17-consensus-rows-once`).
(aj) *`import`*: exit status 1 for an output that cannot be opened, a header or `-r` line htslib refuses,
one without an `ID` (C: 0, and a file of 28 bytes without a header; stage `d17-import-header-line`);
for three or more inputs of different length when a short one is counted twice and hides a long one
(stage `d17-import-uneven-inputs`); and for a record that cannot be written and is not the last of its
round.
(ak) *`reference` and `cram-size`* end with 1 after a bad option (C: 0, with the `-o` file cut); `-h` and
`--help`, which are no options of theirs either, print the usage with 0 as in C.
(al) *`phase`, a read without SEQ over a phased site:* with tags on the read C takes the tag bytes for a
base and counts it for one of the haplotypes; refused, and the message says so.
(am) *`view -P` with a BED or regions that overlap or touch:* C merges the list and keeps the linear
index of the longer one; reads inside the regions are dropped. The port makes the index anew.
(an) *A damaged index:* a bin number above the bin of the counts, or a `.csi` with other than 0 to 10
levels, cannot be. C leaves the reads of such a bin out, or looks for them for ever (one flipped bit of a
`.bai` is enough). Refused when the index is read, with the advice to make it again. (10 levels: `tabix -C
-m 1` to `-m 3`; there any bin number is let through, and so is every `min_shift` up to 65,536, which
`index -c -m N` raises beyond 64 bits of position.)
(ao) *CRAM output of a read whose CIGAR ends in an insertion or a soft clip of no bases* (`10M0I`, `10M0S`, also
in front of a hard clip, also without SEQ): C stores it one position behind the read, and no program can read
that slice again, the good reads in it included. The port leaves the empty operation out: `10M`.
(ap) *`view` in a region* (region operands, `-M`, `-L` with them): a record that cannot be processed (a filter
that cannot be evaluated, a refused regular expression, damaged tags with `-x`, `--keep-tag` or `-z`) ends the
run with `error reading file` and exit status 1, as it does without a region. C (sam_view.c:805-814) leaves the
region without a word, and `-c` prints the short count (stage `d17-view-error-in-a-region`).
(aq) *`dict`* on a cut or damaged .gz, a FASTQ with a short quality line, or a folder: exit status 1 and
`Error reading`. C writes a dictionary of the contigs it saw, the last one with a wrong length and checksum. A
plain-text file that is cut, or a bgzip file cut exactly between two blocks, cannot be told from a whole one.
(ar) *Lists of regions* (`view -L`, `depth -b`, `mpileup -l`, `consensus --regions-file`, `merge -L`, `bedcov`,
`phase -l`): a .gz with a data error or an early end is refused, and a folder given as a list too. C goes on
with the regions in front of the damage.
(as) *`cat` and `reheader`* follow the chain of BGZF blocks they copy: an input that ends inside a block, or
holds something that is no block, is refused. C copies it, warns at most, and nothing reads the output from
there on, the good files behind it included. A BAM that only lacks its EOF block, or is cut exactly between two
blocks, is copied with C's warning, as everywhere in samtools (stage `d17-damaged-bam-not-copied`).
(at) *`mpileup -f`, `calmd`, `targetcut -f`*: a contig that the .fai names and whose bases cannot be read ends
the run with 1. C goes on with REF `N`, no BAQ and no MD. A contig the .fai does not name stays an absent
reference, as in samtools.
(au) *`view -q X` and `view -m X` with an X that is no number* (2026-12-28): C says so, writes nothing and ends
with 0, so an empty output passes for a result; the port ends with 1 (stage `d17-view-bad-number`).
(ab) *extended*: a hard clip inside the clipped part of a CIGAR (no aligner writes one there) stays a hard
clip: `4M2H1P` cut after two bases is `2M2S2H`, where C makes `2M2S3S`, which nobody can read back.
(f) *extended*: `faidx` / `fqidx`: an index (`-o`, `--fai-idx`, `--gzi-idx`) that is the FASTA / FASTQ itself, and
one name for both indexes, are refused. A side file that is read completely before the output is opened (BED,
name list, `--alt`, `cat -h`, `cat -b`) is not refused, by the rule for `sort -o X X`.
(q) *extended*: in `view` the file of `--save-counts`, the index of `--write-index` and the records may not be one
file, by any spelling; nor may `--save-counts -` share standard output with records, nor `-o -` and `-U -` (since
2026-12-28 in every format: C writes two buffers into one stream and cuts lines and BGZF blocks into each other;
30 MB of real reads as plain SAM came out with other lines than went in, `-O sam.gz` did not decompress, exit 0).
Refused before anything is opened. `-c --save-counts -` and the null device stay allowed. (`-c -o X --save-counts X`, which upstream's order of closing leaves
as neither a count nor JSON, is refused too.) Stage `d17-view-streams-refused`.

**D4.** A BED line whose end is 2^63 or more (`-1`) lies before its start: C writes past the end of its
index; in the port the line holds no read. (Unit test in `bedidx.rs`, process test.)

**D5.** *Random numbers without a seed:* `phase` and `targetcut` draw from `drand48` without ever seeding it.
glibc starts from 0, htslib's own copy (Windows, FreeBSD) from 0x1234abcd330e. The port draws the second
sequence on every system: it is the one of the reference build. Only reads without evidence for either side
and columns of more than 255 bases depend on it. *A damaged `.gzi`* of a reference given for CRAM output is
reported without the `errno` that an earlier call happened to leave. *A region of a file that comes through a
pipe:* htslib can go back and ahead as far as its buffer is filled, 128 KiB at most, and how much that is depends
on the writer. The port keeps the last 128 KiB at any time and reads on up to 128 KiB for a place ahead, so what
samtools can read this way it can read too.

**D13, consensus:** samtools `-@` drops the columns of reads that run past the end of their contig, at any
`-Z`, and with blocks of a few bases its rows with `-a` depend on `-Z`. The port gives the rows of the run
without threads.

**D14 (b), extended:** groups inside groups and repeated repetitions (`a{0,1}{0,1}...`) more than 2,000 deep
are "Memory exhausted"; glibc and TRE run out of stack or memory at some depth of their own.

**D15, extended.** Sizes that an option or a file names are allocated with an error path: `coverage -w`,
`depth` (the span of one read), `consensus` (the length of a contig), `phase -k`, the index over a BED list; a
sequence length in a `.fai` never makes room for more than the bytes that are there. `stats`: the per-cycle tables
are allocated exactly, a failed allocation gives C's `Could not realloc buffers` line and exit 1, and the report
leaves in pieces of 64 KiB. BAQ of a read that needs more memory than there is: the read keeps its qualities, as in
C (and nothing kept from the reads before it is in its way). The program runs on a stack of 64 MiB (Windows gives
1 MiB), so that a filter may hold as many operators in a row as a command line can.

**Kept as C, for the record:** CRAM 2.x has no flag for "no sequence": a mapped read with SEQ `*` comes back with
the bases of the reference (with `no_ref`: `=`). CRAM drops empty operations inside a CIGAR (`5M0I5M` reads as
`5M5M`). `view -B` on a read whose second `B` operation is too long: the port gives the read back unchanged, C
writes it with part of SEQ and QUAL overwritten (the port was right before this phase).

**An error of the port, ended in this phase:** digits 0 to 3 in a reference FASTA stand for A, C, G, T
(`seq_nt16_table`); the port took them for N in `calmd`, `mpileup`, `depad` and `fixmate -M`.

Not a deviation but written from knowledge, not from a source in the tree: the buffering of
stdout. C stdio holds stdout in a block buffer (4096 bytes for a pipe), htslib's messages go
to unbuffered stderr, so with `2>&1` a message lands at a block boundary of the output. The
port's stdout writer follows glibc's rule call by call so that merged output is byte-identical
(found by the real-data gate, case "cut head, merged streams").
