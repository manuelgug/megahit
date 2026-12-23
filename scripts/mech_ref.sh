#!/bin/bash
# keep-tmp run for edge fates
E=$(cd "$(dirname "$0")/.." && pwd); n=$1; a=$2; o=$E/mech/$n/$a; mkdir -p $E/mech/$n
[ -e $o/done ] || nice -n 10 $E/bin/$a/megahit -1 $E/reads/${n}_1.fq.gz -2 $E/reads/${n}_2.fq.gz -t 4 -m 6e9 --k-list 21,29,39 --keep-tmp-files -o $o >/dev/null 2>&1
for k in 29 39; do python3 $E/scripts/edge_fate.py ${3:-$n} $o $k; done
