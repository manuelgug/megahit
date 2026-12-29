#!/bin/bash
# bench_resume.sh <run id> <set> <threads> <repeats> <arms...>     like bench.sh, but runs that are already in results/speed_idle.tsv under this
# run id are skipped, so it can be started again after a crash. Keeps the contigs. MEM=48e9 sets megahit -m.
# Temperature, clock and throttling go to logs/<run id>.temp.tsv every 5 s, and the throttled time of each run to logs/<run id>.throttle.tsv
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1; ID=$1; n=$2; T=$3; N=$4; shift 4; A=("$@"); O=results/speed_idle.tsv; mkdir -p speed_idle/logs speed_idle/contigs logs
Z=$(grep -l x86_pkg_temp /sys/class/thermal/thermal_zone*/type | head -1); Z=${Z%type}temp; H=/sys/devices/system/cpu/cpu0/thermal_throttle/package_throttle_total_time_ms
grep -q "== $ID " results/speed_idle.machine.txt || { echo "== $ID threads=$T repeats=$N (bench_resume.sh)"; lscpu | grep -E 'Model name|^CPU\(s\)|MHz'; free -g | sed -n 2p; cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor; g++ --version | head -1; } >> results/speed_idle.machine.txt
( while kill -0 $$ 2>/dev/null; do printf '%s\t%s\t%s\t%s\n' "$(date +%F_%T)" $(($(<$Z)/1000)) "$(awk '/MHz/{s+=$4;k++}END{printf "%d",s/k}' /proc/cpuinfo)" "$(<$H)" >> logs/$ID.temp.tsv; sync logs/$ID.temp.tsv; sleep 5; done ) &
M=$!; trap 'kill $M 2>/dev/null' EXIT
cat reads/${n}_[12].fq.gz > /dev/null
for r in $(seq $N); do B=("${A[@]}"); for i in $(seq $r); do B=("${B[@]:1}" "${B[0]}"); done
 for a in "${B[@]}"; do awk -F'\t' -v n=$n -v a=$a -v r=$r -v i=$ID '$1==n&&$2==a&&$3==r&&$4=="TOTAL"&&$10==i{f=1}END{exit !f}' $O && { echo "$n $a $r: already done"; continue; }
  o=speed_idle/$ID.$n.$a.$r; [ -e $o ] && mv $o $o.unfinished.$(date +%H%M%S); L=$(cut -d' ' -f1 /proc/loadavg); h=$(<$H); echo "$(date +%F_%T) start $a $r"
  /usr/bin/time -f "%e %U %S %M" -o $o.time bin/$a/megahit -1 reads/${n}_1.fq.gz -2 reads/${n}_2.fq.gz -t $T -m ${MEM:-8e9} -o $o >/dev/null 2>&1 || { echo "FAILED $o"; exit 1; }
  X=$(python3 scripts/parse_time.py $n $a $r $o $T $L $ID) && [ -n "$X" ] || { echo "FAILED parse $o"; exit 1; }
  mv $o/log speed_idle/logs/$ID.$n.$a.$r.log; md5sum < $o/final.contigs.fa > speed_idle/logs/$ID.$n.$a.$r.md5; mv $o/final.contigs.fa speed_idle/contigs/$ID.$n.$a.$r.fa; rm -r $o
  printf '%s\t%s\t%s\t%s\n' $n $a $r $(($(<$H)-h)) >> logs/$ID.throttle.tsv; echo "$X" >> $O; sync; echo "$n $a $r: $(cut -d' ' -f1 < $o.time) s, throttled $(( ($(<$H)-h)/1000 )) s"
 done; done; echo "bench_resume finished"
