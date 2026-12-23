#!/bin/bash
# quast_all.sh <asm name> <ref name> <arms...>: QUAST for one community, all arms together
E=$(cd "$(dirname "$0")/.." && pwd); n=$1; ref=$2; shift 2
o=$E/results/quast/$n; [ -s $o/transposed_report.tsv ] && exit 0
mkdir -p $E/results/quast
nice -n 10 $E/env/bin/quast.py --fast -t 2 -m 500 --ambiguity-usage one -r $E/refs/$ref.fa -o $o -l "$(echo $@ | tr ' ' ,)" $(for a in $@; do echo $E/asm/$n/$a/final.contigs.fa; done) >/dev/null 2>$E/logs/quast_$n.err && echo "quast $n ok" || echo "quast $n FAIL"
