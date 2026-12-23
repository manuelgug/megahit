#!/bin/bash
# get_real.sh     downloads the real samples of REAL_DATA.md (about 16 GB) and makes reads/<name>_[12].fq.gz and reads/<name>.hifi.fq.gz
# Needs curl, docker (ncbi/sra-tools) and pigz or gzip
E=$(cd "$(dirname "$0")/.." && pwd); D=$E/datasets/real; mkdir -p $D $E/reads; cd $D || exit 1; Z=$(command -v pigz >/dev/null && echo 'pigz -p 6' || echo gzip); U=https://sra-pub-run-odp.s3.amazonaws.com/sra
get(){ r=$1; [ -e $r.sra ] && return; n=$(curl -sI --retry 5 $U/$r/$r | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}'); [ -n "$n" ] || { echo "no size for $r"; return 1; }; p=$((64*1024*1024)); mkdir -p $r.parts
 for try in 1 2 3 4 5; do seq 0 $(((n-1)/p)) | while read i; do a=$((i*p)); b=$((a+p-1)); [ $b -ge $n ] && b=$((n-1)); [ "$(stat -c %s $r.parts/$i 2>/dev/null)" = $((b-a+1)) ] || echo "$i $a-$b"; done > $r.todo; [ -s $r.todo ] || break
  xargs -P 8 -L 1 bash -c 'curl -sS --speed-limit 20000 --speed-time 30 -r $1 -o '$r.parts'/$0 '$U/$r/$r < $r.todo; done
 [ -s $r.todo ] && { echo "FAILED $r"; return 1; }; for i in $(seq 0 $(((n-1)/p))); do cat $r.parts/$i; done > $r.tmp && [ $(stat -c %s $r.tmp) = $n ] && mv $r.tmp $r.sra && rm -r $r.parts $r.todo; }
sra(){ docker run --rm -u $(id -u):$(id -g) -v $D:/d -w /d -e HOME=/tmp ncbi/sra-tools:3.2.1 "$@"; }
for r in SRR15489022 SRR15489009 SRR31951250 SRR31805822 SRR041654; do get $r || exit 1; sra vdb-validate $r.sra 2>&1 | grep -E "is consistent|err" | tail -1; done
conv(){ n=$1; r=$2; [ -e $E/reads/$n.real.ok ] || { sra fasterq-dump --split-3 -e 6 -t /d/tmp_$r -O /d ./$r.sra >/dev/null 2>&1; [ -s ${r}_1.fastq ] && for i in 1 2; do $Z -c ${r}_$i.fastq > $E/reads/${n}_$i.fq.gz; done || $Z -c $r.fastq > $E/reads/$n.fq.gz; rm -rf ${r}*.fastq tmp_$r; touch $E/reads/$n.real.ok; }; }
conv gut SRR15489022 & conv gut.hifi SRR15489009 & wait; conv ocean SRR31951250 & conv ocean.hifi SRR31805822 & wait; conv gut_hmp SRR041654
ls -l $E/reads | grep -E 'gut|ocean' | awk '{print $5,$9}'
