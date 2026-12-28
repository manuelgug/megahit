#!/bin/bash
# bench.sh [-t threads] [-r repeats] [-c cpus] [-f] [-s "sets"] [arms...]     speed on an IDLE computer, one run at a time
#   default: -t 8 -r 5 -s "real3 ctl_ani99_r30_s1", arms: master perf fix fix2
#   -c 0-15   pin to these CPUs (taskset). Use it on CPUs with fast and slow cores
# Sets in setup/bench_repeats.tsv have their own number of repeats
#   -f        run even if the computer is busy;  MEM=48e9 sets megahit -m (default 8e9); KEEP=1 keeps the contigs in speed_idle/contigs
# Appends to results/speed_idle.tsv; logs stay in speed_idle/. Show with: python3 scripts/speed_table.py results/speed_idle.tsv
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1; T=8; N=5; PIN=; F=0; S="real3 ctl_ani99_r30_s1"
while getopts "t:r:c:s:f" o; do case $o in t) T=$OPTARG;; r) N=$OPTARG;; c) PIN="taskset -c $OPTARG";; s) S=$OPTARG;; f) F=1;; *) exit 1;; esac; done; shift $((OPTIND - 1))
[ $# -gt 0 ] && A=("$@") || A=(master perf fix fix2)
L=$(cut -d' ' -f1 /proc/loadavg); if [ $F = 0 ] && awk "BEGIN{exit !($L > 1)}"; then echo "load average is $L: the computer is busy. Wait, or use -f"; exit 1; fi
O=results/speed_idle.tsv; [ -s $O ] || printf 'set\tarm\trep\tstage\twall\tcpu\trss_kb\tthreads\tload_before\trun\n' > $O; mkdir -p speed_idle; ID=$(date +%Y%m%d_%H%M%S)
{ echo "== $ID threads=$T pin='$PIN' repeats=$N"; lscpu | grep -E 'Model name|^CPU\(s\)|MHz'; free -g | sed -n 2p; cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null; for x in igzip pigz; do command -v $x >/dev/null && echo $x; done; g++ --version | head -1; } >> results/speed_idle.machine.txt
S=$(for n in $S; do echo "$(cat reads/${n}_[12].fq.gz | wc -c) $n"; done | sort -n | cut -d' ' -f2)   # small sets first
N0=$N; for n in $S; do cat reads/${n}_[12].fq.gz > /dev/null          # reads into the page cache
 N=$(awk -v n=$n -v d=$N0 '$1==n{x=$2}END{print x?x:d}' setup/bench_repeats.tsv); W=$(awk -v n=$n '$1==n{x=$3;f=1}END{print f?x:1}' setup/bench_repeats.tsv)
 for r in $(seq $((1-W)) $N); do                                       # run 0 warms up and is not recorded
  B=("${A[@]}"); for i in $(seq $r); do B=("${B[@]:1}" "${B[0]}"); done  # another order each time
  [ $r = 0 ] && B=("${A[0]}")
  for a in "${B[@]}"; do o=speed_idle/$ID.$n.$a.$r; L=$(cut -d' ' -f1 /proc/loadavg)
   /usr/bin/time -f "%e %U %S %M" -o $o.time $PIN bin/$a/megahit -1 reads/${n}_1.fq.gz -2 reads/${n}_2.fq.gz -t $T -m ${MEM:-8e9} -o $o >/dev/null 2>&1 || { echo "FAILED $o"; exit 1; }
   [ $r = 0 ] || python3 scripts/parse_time.py $n $a $r $o $T $L $ID >> $O; echo "$n $a $r: $(cut -d' ' -f1 < $o.time) s"
   mkdir -p speed_idle/logs; mv $o/log speed_idle/logs/$ID.$n.$a.$r.log; md5sum < $o/final.contigs.fa > speed_idle/logs/$ID.$n.$a.$r.md5; [ -z "$KEEP" ] || { mkdir -p speed_idle/contigs; mv $o/final.contigs.fa speed_idle/contigs/$ID.$n.$a.$r.fa; }; rm -r $o
  done; done; done
python3 scripts/speed_table.py $O
