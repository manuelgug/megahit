#!/bin/bash
# bin_real.sh <sample> <arm> [threads]     bins the contigs with MetaBAT2 and checks the bins with CheckM2. Needs docker, samtools and
#   CHECKM2DB=<folder with uniref100.KO.1.dmnd>. Writes results/real/<sample>.<arm>.bins.tsv
E=$(cd "$(dirname "$0")/.." && pwd); s=$1; a=$2; t=${3:-8}; W=$E/real/$s.$a; O=$E/results/real/$s.$a.bins.tsv; mkdir -p $W $E/results/real; [ -s $O ] && exit 0
[ -e "$CHECKM2DB/uniref100.KO.1.dmnd" ] || { echo "set CHECKM2DB"; exit 1; }; cd $W || exit 1; d="docker run --rm -u $(id -u):$(id -g) -e HOME=/tmp -v $W:/w -w /w"
awk '/^>/{print $1;next}{print}' $E/asm/$s/$a/final.contigs.fa > c.fa
$E/env/bin/minimap2 -ax sr -t $t c.fa $E/reads/${s}_1.fq.gz $E/reads/${s}_2.fq.gz 2>/dev/null | samtools sort -@ 4 -m 1G -o m.bam - 2>/dev/null; samtools index m.bam
samtools flagstat m.bam | awk '/primary mapped/{print "mapped",$1,$6} /properly paired/{print "proper",$1,$6}' > map.txt
$d quay.io/biocontainers/metabat2:2.17--hd498684_0 bash -c "jgi_summarize_bam_contig_depths --outputDepth d.txt m.bam && metabat2 -i c.fa -a d.txt -o bins/b -t $t --seed 1" > metabat.log 2>&1
$d -v "$CHECKM2DB":/db:ro quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_3 checkm2 predict -x fa -i bins -o cm --force -t $t --database_path /db/uniref100.KO.1.dmnd > checkm2.log 2>&1
[ -s cm/quality_report.tsv ] && cp cm/quality_report.tsv $O && rm -f m.bam m.bam.bai && awk -F'\t' -v n="$s $a" 'NR>1{b++; if($2>=90&&$3<=5)h++; else if($2>=50&&$3<=10)m++}END{print n": bins "b", high "h+0", medium "m+0}' $O || echo "FAILED $s $a"
