#!/bin/bash
# evaluate.sh: score every finished assembly (QUAST, k-mer metrics, large indels, cleaning counts)
E=$(cd "$(dirname "$0")/.." && pwd); cd $E; export PATH=$E/env/bin:$PATH
mkdir -p results/kmer results/indels
list=$(for d in asm/*/; do n=$(basename $d); r=${n%_1pass}; case $r in zymo*) r=zymo;; esac; a=$(for x in $d*/done; do [ -e $x ] && basename $(dirname $x); done | grep -vE "^(x_|y_)" | sort | tr '\n' ' '); [ -n "$a" ] && echo "$n $r $a"; done)
# QUAST, all arms of a community at once; redo when arms were added
echo "$list" | while read n r a; do [ "$(cat results/quast/$n/arms 2>/dev/null)" = "$a" ] || { rm -rf results/quast/$n; echo "$n $r $a"; }; done | xargs -r -P 4 -L 1 bash -c 'scripts/quast_all.sh "$@" && echo "${*:3} " > results/quast/$1/arms' _
# k-mer metrics and indels
echo "$list" | while read n r a; do for x in $a; do [ -s results/kmer/$n.$x.asm.tsv ] || echo $n $r $x; done; done | xargs -r -P 4 -L 1 bash -c 'nice python3 scripts/metrics.py results/kmer/$1.$3 $1:$2:$3; python3 scripts/indels.py refs/$2.fa asm/$1/$3/ge500.fa 10 > results/indels/$1.$3.tsv' _
cat_h(){ awk 'FNR>1||NR==1' "$@"; }
cat_h results/kmer/*.asm.tsv > results/kmer_assembly.tsv; cat_h results/kmer/*.genome.tsv > results/kmer_genome.tsv
(printf 'asm\t'; head -1 $(ls results/quast/*/transposed_report.tsv | head -1); for f in results/quast/*/transposed_report.tsv; do n=$(basename $(dirname $f)); tail -n +2 $f | sed "s/^/$n\t/"; done) > results/quast.tsv
(printf 'asm\tarm\tindels_ge10bp\tdeleted_bp\tinserted_bp\n'; for f in results/indels/*.tsv; do b=$(basename $f .tsv); case $b in *.v1.1.3) a=v1.1.3;; *) a=${b##*.};; esac; awk -v n=${b%.$a} -v a=$a '{c++; if($3=="D")d+=$4; else i+=$4} END{print n"\t"a"\t"c+0"\t"d+0"\t"i+0}' $f; done) > results/indels.tsv
python3 scripts/parse_logs.py $(ls -d asm/*/*/done | xargs -n1 dirname) > results/cleaning.tsv
wc -l results/*.tsv
