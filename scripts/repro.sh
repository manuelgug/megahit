#!/bin/bash
# repro.sh <reads> <arm> <threads> <tag>: repeat runs to separate run-to-run variation from version differences
E=$(cd "$(dirname "$0")/.." && pwd); o=$E/repro/$1.$2.t$3.$4; [ -e $o/done ] && exit 0; rm -rf $o
nice -n 10 $E/bin/$2/megahit -1 $E/reads/$1_1.fq.gz -2 $E/reads/$1_2.fq.gz -t $3 -m 8e9 -o $o >/dev/null 2>&1 && echo "ok $1 $2 t$3 $4 $(md5sum < $o/final.contigs.fa | cut -c1-12)"
