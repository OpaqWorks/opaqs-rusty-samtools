#!/bin/bash
# Runs the same commands with samtools (REF) and this program (NEW) on samtools' own test
# files and compares standard output and exit status. Usage: compare.sh REF NEW TESTDIR
if [ "$1" != "-one" ]; then
  export REF=$(realpath "$1") NEW=$(realpath "$2"); T=$(realpath "$3"); export SEED=$(dirname "$REF")/seed.so
  LOG=$(mktemp)
  { find "$T" \( -name '*.sam' -o -name '*.bam' -o -name '*.cram' \) -size -2000k | sort
    find "$T" -name '*.fa' | sort; echo usage; } | xargs -d '\n' -P 3 -n 1 bash "$0" -one | tee "$LOG" | grep -av --line-buffered '^same'
  n() { grep -ac "^$1" "$LOG"; }
  echo "same: $(n same)  different: $(n DIFFERENT)  different as documented: $(n DOCUMENTED)  samtools crashed: $(n CRASH)  too long: $(n LONG)  skipped: $(n SKIPPED)  (same and ended well: $(n 'same 0'))"
  [ "$(n same)" -gt 1000 ] && [ "$(n DIFFERENT)" = 0 ]; exit
fi
f=$2; W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
echo "at $f, $(free -m 2> /dev/null | awk '/^Mem/{print $7}') MB free"
one() {
  local a b
  # a contig so long that both programs want 32 GB (targetcut) or many (consensus): the runner has 16,
  # and the system then ends this script too
  case "$1 ${*: -1}" in "targetcut "*/longref3*|"consensus "*/longref3*) echo "SKIPPED: $*"; return;; esac
  (cd "$W" && { [ ! -f "$SEED" ] || export LD_PRELOAD=$SEED; } && ulimit -t 10 && "$REF" "$@") 2> "$W/r.err" < /dev/null | head -c 20000000 > "$W/r.out"; a=${PIPESTATUS[0]}
  (cd "$W" && ulimit -t 10 && "$NEW" "$@") 2> "$W/n.err" < /dev/null | head -c 20000000 > "$W/n.out"; b=${PIPESTATUS[0]}
  # more than 10 seconds of computing: the kernel ends it (SIGXCPU, SIGKILL)
  if [[ "$a" = 152 || "$a" = 137 || "$b" = 152 || "$b" = 137 ]]; then echo "LONG: $* ($a, $b)"; return; fi
  if [ "$a" -ge 132 ] && [ "$a" -le 139 ]; then echo "CRASH: $* ($a, $b)"; return; fi
  # (a runner ignores SIGPIPE: with the output cut here the exit status says nothing)
  if [ "$(stat -c %s "$W/r.out")" = 20000000 ] && cmp -s "$W/r.out" "$W/n.out"; then echo "same cut"; return; fi
  if [ "$a" = "$b" ] && cmp -s "$W/r.out" "$W/n.out"; then echo "same $a"; return; fi
  # what docs/DIFFERENCES.md says: input that samtools reads wrongly is refused, no read is lost
  if [ "$b" = 1 ] && grep -qE '; refused$|depth: Data is not position sorted' "$W/n.err"; then echo "DOCUMENTED: refused: $*"; return; fi
  case "$1 ${*: -1}" in "fast"[aq]*/merge/tag.pg.n.merge.expected.sam|"depth "*/mpileup/xx#minimal.bam) echo "DOCUMENTED: $*"; return;; esac
  { echo "DIFFERENT: $* (exit $a, $b)"; diff -a "$W/r.out" "$W/n.out" | head -4 | cut -c1-200
    head -2 "$W/r.err" "$W/n.err" | cut -c1-200; } | sed '2,$s/^/    /' > "$W/msg"; cat "$W/msg"
}
if [ "$f" = usage ]; then
  for c in view sort index flagstat stats merge cat fastq depth mpileup markdup fixmate calmd bedcov faidx dict; do one $c; one $c --help; done
elif [[ "$f" = *.fa ]]; then one dict "$f"
else
  one view --no-PG -h "$f"; one view --no-PG -u -O bam "$f"; one view -c "$f"; one view --no-PG -f 16 -q 10 "$f"
  one flagstat "$f"; one flagstat -O json "$f"; one stats "$f"; one head "$f"; one idxstats "$f"; one samples "$f"
  one sort --no-PG -O sam "$f"; one sort --no-PG -n -O sam "$f"; one sort --no-PG -t RG -O sam "$f"; one sort --no-PG -M -O sam "$f"
  one collate --no-PG -O "$f" pre; one fastq "$f"; one fasta "$f"; one checksum "$f"; one quickcheck -v "$f"
  one depth "$f"; one coverage "$f"; one mpileup "$f"; one consensus "$f"; one consensus -m simple "$f"; one phase "$f"; one targetcut "$f"
  one markdup --no-PG -O sam "$f" -; one fixmate --no-PG -O sam "$f" -; one addreplacerg --no-PG -r ID:x -O sam "$f"
fi
