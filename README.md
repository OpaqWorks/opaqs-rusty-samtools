# OpaqsRustySamtools

**samtools 1.25, translated to pure Rust.** One program file for Windows or Linux, no `unsafe`
code of its own, nothing to install.

| | |
|---|---|
| Translated from | [samtools](https://github.com/samtools/samtools) **1.25** and the parts of [htslib](https://github.com/samtools/htslib) 1.25 it needs |
| Version of this program | **1.25-R7**: samtools 1.25, release 7 of this port in Rust (not a version of samtools itself) |
| Official samtools | [github.com/samtools/samtools](https://github.com/samtools/samtools) |

    OpaqsRustySamtools view -b -o out.bam in.sam
    OpaqsRustySamtools sort -@ 8 -o sorted.bam in.bam
    OpaqsRustySamtools help

**This is an independent project. The samtools and htslib authors have not made, reviewed or
endorsed it.** Please report its faults here, not to them. It is not a medical device.

## What to expect

Commands, options, output and exit codes are those of samtools 1.25. With `--no-PG` a file is
the same as from samtools, byte for byte, unless one of the points below applies.

On Windows it has been compared with samtools 1.25 on random command lines and files, on real
short and long reads, and on whole genomes:

- 12 commands on a large human genome: 11 gave identical output. `stats` differs because the
  Windows build of samtools counts with 32 bits in some places.
- HG002, the public reference sample of Genome in a Bottle, written as CRAM and read back:
  1,327,219,598 reads, none changed.
  samtools 1.25 changes the sign of `TLEN` in 478,542 of them.

The whole-genome runs were made with the build before 1.0.0; later versions were compared on
smaller real data.

On Linux (x86-64) all 629 tests pass, and 29 commands on each of samtools' own test files gave the
answers of samtools 1.25 built on the same machine (version 1.25-R7): 8,778 the same, 20 different as
described in the list of differences, 9 not compared: 3 took more than 10 seconds, 6 need more
memory than that machine has, in samtools too. The same comparison runs again with every change of
the source. The program has not been run on macOS.

## What differs on purpose

- The `@PG` line names this program.
- Where samtools 1.25 loses or changes data and still ends as a success, this program keeps the
  data or stops with a message. Examples: `view -P` with regions that overlap, `cat` and `reheader`
  on a BAM that was cut short, `view -U -` beside standard output, some CRAM files that cannot be
  read back.
- With `-@ N` every output file is that of the run without `-@`.
- CRAM 1.0 and 4.x are not read. Web, FTP and cloud addresses are not opened.
- Damaged input that makes samtools read outside its memory, or never end, is refused.
- `phase` and `targetcut` decide some ties by chance, always in the same order. This program makes
  the choices of samtools for Windows on every system; samtools on Linux makes others.
- samtools on Linux often ends an error message with the reason of an earlier, unrelated error
  (`No such file or directory`). This program leaves it out.

The full list is in [docs/DIFFERENCES.md](docs/DIFFERENCES.md).

## Speed on Windows

Compared with samtools 1.25 for Windows on one PC (Core i9-9900K), less time is better:

| Command | 1 thread, CPU time | 8 threads, elapsed time |
|---|---|---|
| `consensus` | -60 % | -62 % |
| `mpileup -B` | -42 % | -41 % |
| `stats` | -33 % | -44 % |
| `markdup` | -16 % | -21 % |
| `view -b` | -11 % | -8 % |
| `flagstat` | -10 % | -46 % |
| `sort` | -4 % | -15 % |
| `index` | -3 % | -45 % |
| `fastq` | -20 % | -30 % |
| `view -b` of a CRAM | -13 % | -23 % |
| `view -c` of a CRAM | -12 % | -13 % |
| `view -C` (write CRAM) | -9 % | -17 % |
| `view` to a SAM file | -3 % | -10 % |

Short runs on files of 26 to 116 MB; `fastq` is version 1.25-R7, `view` to SAM R6, the
three rows before it R5, the others R1 and R2. A `sort -n` of a 7 GB BAM with two threads took 540 s, samtools 574 s.

## Speed on Linux

Compared with samtools 1.25 built on the same machine with its usual settings (`configure`, `make`,
gcc `-O2`, libdeflate), less time is better:

| Command | 1 thread, CPU time | `-@ 4`, elapsed time |
|---|---|---|
| `consensus` | -51 % | -58 % |
| `stats` | -34 % | -40 % |
| `mpileup -B` | -35 % | (no threads) |
| `fastq` | -7 % | -29 % |
| `flagstat` | -4 % | -19 % |
| `view -b` of a CRAM, not compressed | -14 % | -18 % |
| `index` | -3 % | -18 % |
| `sort -n` | -23 % | -13 % |
| `view` to SAM | -7 % | -12 % |
| `view -C` (write CRAM) | -8 % | -9 % |
| `depth` | -1 % | -9 % |
| `markdup` | -5 % | -6 % |
| `view -b` | -6 % | -4 % |
| `sort` | -4 % | -3 % |
| `view -c` of a CRAM | -35 % | **+5 %** |

Version 1.25-R7, 1.7 million real reads (HG002, 4 Mb of chromosome 20, a BAM of 166 MB; `mpileup`,
`consensus` and `depth` on half a megabase), median of 7 runs with each program in turn, files in
memory, on GitHub's shared machines with 4 cores (this time Intel Xeon 6975P-C; the sorts, `markdup`
and `fastq` on AMD EPYC 9V74; `consensus`, `mpileup`, `depth` and the reading of CRAM on AMD EPYC
7763). From one machine to another the same comparison moves by 5 to 20 points: on an AMD EPYC 9V45
`view -c` of a CRAM was at -5 % and `view` to SAM at -2 %. `.github/speed.sh` repeats the
measurement.

## Installing

All files are on the [release page](https://github.com/OpaqWorks/opaqs-rusty-samtools/releases/latest).
The program is called `OpaqsRustySamtools`, or `opsam` for short, and leaves an installed samtools
as it is.

**Windows:** unpack the ZIP and call `OpaqsRustySamtools.exe`. For the short name copy or rename it to
`opsam.exe`.

**Red Hat, Rocky, Alma, Fedora, Amazon Linux** (or `yum` in place of `dnf`):

    sudo dnf install https://github.com/OpaqWorks/opaqs-rusty-samtools/releases/download/v1.25-R7/opaqs-rusty-samtools-1.25-R7.x86_64.rpm

**Debian, Ubuntu:**

    curl -fsSLO https://github.com/OpaqWorks/opaqs-rusty-samtools/releases/download/v1.25-R7/opaqs-rusty-samtools_1.25-R7_amd64.deb
    sudo apt install ./opaqs-rusty-samtools_1.25-R7_amd64.deb

**Any Linux with glibc 2.28 or newer, without installing:**

    curl -fsSL https://github.com/OpaqWorks/opaqs-rusty-samtools/releases/download/v1.25-R7/OpaqsRustySamtools-1.25-R7-linux-x86_64.tar.gz | tar -xz

The Linux files are for x86-64. The packages are not signed; the release page lists their checksums.

## Building

Rust 1.99 or newer:

    cargo build --release -p opaqs-samtools

`cargo test` also runs samtools' own test files, which are not in this repository: unpack the
[samtools 1.25 release](https://github.com/samtools/samtools/releases/tag/1.25) as
`third_party/samtools-1.25`, or name its folder in `OPAQS_SAMTOOLS_SRC`. The tests marked `ignored`
compare with the samtools program itself, in the folder named by `OPAQS_SAMTOOLS`.

## Questions and bug reports

Please open an issue on this page. For a wrong result, these help: the full command line, the output
of `OpaqsRustySamtools version`, and what samtools 1.25 gives for the same command. Issues are
public: do not attach reads or variants of a real person. A few made-up lines of SAM that show the
problem are best.

## How it was made

The port was carried out by Claude, the AI model of Anthropic, under the direction of Opaq, and
checked against samtools 1.25 as described above.

## Licence

samtools and htslib are the work of Genome Research Ltd and many contributors, published under the
MIT/Expat and Modified BSD licences. This program is a translation of their work, and their
copyright stays with them. Parts of htscodecs, libdeflate, zlib, bzip2 and liblzma are ported too.
[THIRD-PARTY-LICENSES.txt](THIRD-PARTY-LICENSES.txt) names everyone and holds their licences.

The translation itself is under the MIT licence as well ([LICENSE](LICENSE)). Thank you to the
samtools authors, whose work made this possible.

If you use it in research, cite the work it is based on: Danecek et al., *Twelve years of SAMtools
and BCFtools*, GigaScience 2021.
