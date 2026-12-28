#!/bin/bash
# eval_real.sh [arms...]     the evaluation of REAL_DATA.md, after get_real.sh. Default arms: master2 local1 all1. Then run the speed part:
#   MEM=48e9 BASE=master2 scripts/bench.sh -t 16 -r 3 -s "gut ocean gut_hmp" master2 local1 all1
E=$(cd "$(dirname "$0")/.." && pwd); cd $E; [ $# -gt 0 ] && A=("$@") || A=(master2 local1 all1); mkdir -p results/real real; PY=env/bin/python
for s in gut ocean gut_hmp; do for a in "${A[@]}"; do echo $s $a; done; done | xargs -P 4 -L 1 scripts/run_asm.sh
for s in gut ocean gut_hmp; do for a in "${A[@]:1}"; do echo "$s ${A[0]} $a: $($PY scripts/same_contigs.py asm/$s/${A[0]}/final.contigs.fa asm/$s/$a/final.contigs.fa | tail -1)"; done; done | python3 -c "import re,sys; [print(re.sub(r'\[([^\]]{100,})\]', lambda m: str(m[1].count(',')+1)+' contigs', l), end='') for l in sys.stdin]" | tee results/real/same_contigs.txt
for s in gut ocean; do for a in "${A[@]}"; do o=results/real/$s.$a.json; [ -s $o ] || $PY scripts/score_real.py asm/$s/$a/final.contigs.fa reads/$s.hifi.fq.gz $o --threads 14 --control 200 --minimap2 env/bin/minimap2 | sed "s/^/$s $a /"; done; done
for s in gut ocean gut_hmp; do for a in "${A[@]}"; do echo $s $a 7; done; done | xargs -P 2 -L 1 scripts/bin_real.sh
