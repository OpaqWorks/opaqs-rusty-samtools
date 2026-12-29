#!/bin/bash
# Time of samtools (REF), the released version (OLD) and this one (NEW) on real public reads, in
# turn, on one machine: from machine to machine the same comparison moves by 5 to 20 points.
# Usage: speed.sh REF OLD NEW FOLDER GROUP   (FOLDER: in.bam, ref.fa; a RAM disk)
EXE=("$1" "$2" "$3"); cd "$4" || exit 1; export TIMEFORMAT='%R %U %S'; ROUNDS=${ROUNDS:-7}
case $5 in
  a) C=("flagstat in.bam" "index -o x.bai in.bam" "stats in.bam" "view -b --no-PG -o x.bam in.bam" "view -h --no-PG -o x.sam in.bam" "view -C --no-PG -T ref.fa -o x.cram in.bam");;
  b) C=("sort --no-PG -T t -o x.bam mix.bam" "sort -n --no-PG -T t -o x.bam in.bam" "markdup --no-PG -T t mate.bam x.bam" "fastq -o x.fq mix.bam");;
  c) C=("mpileup -B -f ref.fa -o x.txt small.bam" "consensus -o x.fa small.bam" "depth -o x.txt small.bam" "view -c in.cram -T ref.fa" "view -u --no-PG -T ref.fa -o x.bam in.cram");;
esac
middle() { sort -n "$1" | awk '{v[NR]=$1} END{print v[int((NR+1)/2)]}'; }
span() { sort -n "$1" | sed -n '1p;$p' | paste -sd-; }
printf '%-46s %7s %9s %9s %9s %12s %7s\n' command threads samtools released new "to samtools" "to old"
for c in "${C[@]}"; do for t in 1 4; do
  [ $t = 4 ] && [[ $c = mpileup* ]] && continue
  extra=(); [ $t = 4 ] && extra=(-@ 4)
  read -ra w <<< "$c"
  : > 0.t; : > 1.t; : > 2.t
  for r in $(seq "$ROUNDS"); do
    for k in 0 1 2; do
      p=$(((r + k) % 3)); exe=${EXE[$p]}
      s=$( { time "$exe" "${w[0]}" "${extra[@]}" "${w[@]:1}" > out.$p 2> err.$p; } 2>&1 ) || { echo "failed: $exe $c"; head -3 err.$p; }
      # 1 thread: CPU seconds; 4 threads: elapsed seconds
      if [ $t = 1 ]; then awk '{print $2+$3}' <<< "$s"; else awk '{print $1}' <<< "$s"; fi >> $p.t
      rm -f x.*
    done
  done
  awk -v c="$c" -v t=$t -v a="$(middle 0.t)" -v o="$(middle 1.t)" -v n="$(middle 2.t)" -v x="$(span 0.t) | $(span 1.t) | $(span 2.t)" \
    'BEGIN{printf "%-46s %7s %9.2f %9.2f %9.2f %+11.0f%% %+6.0f%%   (%s)\n",c,t,a,o,n,(n/a-1)*100,(n/o-1)*100,x}'
done; done
