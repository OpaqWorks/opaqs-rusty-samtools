#!/bin/bash
# Time of samtools (REF) and this program (NEW) on real public reads, in turn, on one machine.
# Usage: speed.sh REF NEW FOLDER GROUP   (FOLDER: in.bam, ref.fa; a RAM disk)
REF=$1; NEW=$2; cd "$3" || exit 1; export TIMEFORMAT='%R %U %S'; ROUNDS=${ROUNDS:-7}
case $4 in
  a) C=("flagstat in.bam" "index -o x.bai in.bam" "stats in.bam" "view -b --no-PG -o x.bam in.bam" "view -h --no-PG -o x.sam in.bam" "view -C --no-PG -T ref.fa -o x.cram in.bam");;
  b) C=("sort --no-PG -T t -o x.bam mix.bam" "sort -n --no-PG -T t -o x.bam in.bam" "markdup --no-PG -T t mate.bam x.bam" "fastq -o x.fq mix.bam");;
  c) C=("mpileup -B -f ref.fa -o x.txt small.bam" "consensus -o x.fa small.bam" "depth -o x.txt small.bam" "view -c in.cram -T ref.fa");;
esac
printf '%-46s %8s %9s %9s %8s\n' command threads samtools rusty change
for c in "${C[@]}"; do for t in 1 4; do
  [ $t = 4 ] && [[ $c = mpileup* ]] && continue
  extra=(); [ $t = 4 ] && extra=(-@ 4)
  : > a.t; : > b.t
  for r in $(seq "$ROUNDS"); do
    for p in $([ $((r % 2)) = 1 ] && echo a b || echo b a); do
      exe=$REF; [ $p = b ] && exe=$NEW
      read -ra w <<< "$c"
      s=$( { time "$exe" "${w[0]}" "${extra[@]}" "${w[@]:1}" > out.$p 2> err.$p; } 2>&1 ) || { echo "failed: $exe $c"; head -3 err.$p; }
      # 1 thread: CPU seconds; 4 threads: elapsed seconds
      if [ $t = 1 ]; then awk '{print $2+$3}' <<< "$s"; else awk '{print $1}' <<< "$s"; fi >> $p.t
      rm -f x.*
    done
  done
  m() { sort -n "$1" | awk '{v[NR]=$1} END{print v[int((NR+1)/2)]}'; }
  awk -v c="$c" -v t=$t -v a="$(m a.t)" -v b="$(m b.t)" -v ra="$(sort -n a.t | sed -n '1p;$p' | paste -sd-)" -v rb="$(sort -n b.t | sed -n '1p;$p' | paste -sd-)" \
    'BEGIN{printf "%-46s %8s %9.2f %9.2f %+7.0f%%   (%s | %s)\n",c,t,a,b,(b/a-1)*100,ra,rb}'
done; done
