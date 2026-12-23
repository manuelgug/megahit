#!/bin/bash
# [ARMS="name ..."] chimera_all.sh: chimera test of these versions (default: perf fix fix2 v1.1.3) on all communities -> results/chimera.tsv
E=$(cd "$(dirname "$0")/.." && pwd); cd $E; export PATH=$E/env/bin:$PATH; mkdir -p results/chimera
for d in asm/*/; do n=$(basename $d); case $n in *_1pass) continue;; zymo*) r=zymo;; *) r=$n;; esac; for a in ${ARMS:-perf fix fix2 v1.1.3}; do [ -e $d$a/done ] && [ ! -s results/chimera/$n.$a.txt ] && echo $n $r $a; done; done | xargs -r -P 4 -L 1 bash -c 'nice python3 scripts/chimera.py refs/$1.fa refs/$1.tsv asm/$0/$2/final.contigs.fa --out results/chimera/$0.$2.tsv > results/chimera/$0.$2.txt'
(printf 'asm\tarm\tcontigs\tchimeric\tbp_in_chimeric\tspecies\tstrain\treplicon\trelocation\tinversion\n'; for f in results/chimera/*.txt; do b=$(basename $f .txt); case $b in *.v1.1.3) a=v1.1.3;; *) a=${b##*.};; esac; printf "${b%.$a}\t$a\t"; tr ' ' '\t' < $f | cut -f2- | sed 's/[a-z_]*=//g; s/%//'; done) > results/chimera.tsv
