#!/bin/bash
# get_data.sh: make every read set and reference from public sources, then check them against setup/data.tsv.
# Existing files are kept. Needs curl, unzip, gzip and wgsim. Downloads about 1.3 GB and uses 5 GB of disk.
set -eo pipefail; E=$(cd "$(dirname "$0")/.." && pwd); cd "$E"; mkdir -p refs reads logs; PY=env/bin/python3; [ -x $PY ] || { echo "run setup/setup_tools.sh first"; exit 1; }
get(){ [ -s "$2" ] || { curl -fsSL --retry 3 "$1" -o "$2.part" && mv "$2.part" "$2"; }; }
# genomes. The accessions have fixed versions
if [ ! -d refs/ncbi/ncbi_dataset ]; then
  A=GCF_000005845.2,GCF_000022665.1,GCF_000017765.1,GCF_000008865.2,GCF_000013425.1,GCF_000010465.1,GCF_000011265.1,GCF_000025985.1,GCF_000210835.1,GCF_000009925.1,GCF_000011065.1,GCF_000020225.1,GCF_000007525.1,GCF_000008945.1,GCF_000203855.3
  get "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$A/download?include_annotation_type=GENOME_FASTA" refs/ncbi.zip; unzip -qo refs/ncbi.zip -d refs/ncbi; fi
if [ ! -d refs/zymo ]; then get https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip refs/zymo.zip; unzip -qo refs/zymo.zip -d refs/zymo; fi
[ -s refs/zymo.fa ] && [ -s refs/real3.fa ] && [ -s refs/zymo.tsv ] && [ -s refs/real3.tsv ] || $PY scripts/make_zymo.py refs
# real reads: the first pairs of two sequencing runs. Only the beginning of each file is fetched, in pieces of 16 MB that are kept if
# the download is interrupted. The server refuses many connections and its https is very slow; check_data.py verifies the content.
piece(){ # url, first byte, file
  [ -s "$3" ] || { curl -fsS --retry 2 --retry-all-errors --retry-delay 5 --speed-limit 20000 --speed-time 20 -r $2-$(($2 + 15999999)) -o "$3.part" "$1" 2>"$3.err" && mv "$3.part" "$3" && rm "$3.err" || return 1; }; }
export -f piece
first(){ # path at ENA, MB to fetch, pairs, name with mate
  mkdir -p reads/dl; local i; for i in $(seq 0 $((($2 + 15) / 16 - 1))); do echo "http://ftp.sra.ebi.ac.uk/vol1/fastq/$1 $((i * 16000000)) reads/dl/$4.$(printf %03d $i)"; done; }
R="ERR298/003/ERR2984773/ERR2984773_1.fastq.gz 300 2500000 zymo_even_1
ERR298/003/ERR2984773/ERR2984773_2.fastq.gz 335 2500000 zymo_even_2
ERR293/005/ERR2935805/ERR2935805_1.fastq.gz 300 4000000 zymo_log_1
ERR293/005/ERR2935805/ERR2935805_2.fastq.gz 315 4000000 zymo_log_2"
need=$(echo "$R" | while read u mb n f; do [ -s reads/$f.fq.gz ] || echo "$u $mb $n $f"; done)
if [ -n "$need" ]; then
  list=$(echo "$need" | while read a; do first $a; done)
  for round in 1 2 3 4 5 6 7 8; do   # the server stalls after a while: wait and ask again for what is missing
    left=$(echo "$list" | while read u b f; do [ -s $f ] || echo "$u $b $f"; done); [ -n "$left" ] || break
    echo "download round $round: $(echo "$left" | wc -l) of $(echo "$list" | wc -l) pieces missing"; [ $round = 1 ] || sleep 45
    echo "$left" | xargs -P 2 -L 1 bash -c 'piece "$@"' _ || true; done
  echo "$list" | while read u b f; do [ -s $f ] || exit 1; done || { echo "download incomplete: run this again to continue"; exit 1; }
  cut4(){ set +o pipefail; cat reads/dl/$4.[0-9][0-9][0-9] | gzip -dc 2>/dev/null | head -n $(($3 * 4)) | gzip -1 > reads/$4.part; [ $(gzip -dc reads/$4.part | wc -l) = $(($3 * 4)) ] && mv reads/$4.part reads/$4.fq.gz && rm reads/dl/$4.[0-9][0-9][0-9] || { echo "$4: not enough reads in the downloaded part"; return 1; }; }
  export -f cut4; echo "$need" | xargs -P 4 -L 1 bash -c 'cut4 "$@"' _
fi
[ -s reads/real3_1.fq.gz ] && [ -s reads/real3_2.fq.gz ] || $PY scripts/make_zymo.py real3
# simulated reads: only the missing ones
miss=$(tail -n +2 setup/sets.tsv | cut -f1 | grep -E '^(ctl|nat)_' | while read s; do [ -s reads/${s}_1.fq.gz ] && [ -s reads/${s}_2.fq.gz ] && [ -s refs/$s.fa ] && [ -s refs/$s.tsv ] || echo $s; done)
[ -z "$miss" ] || $PY scripts/make_communities.py $miss
$PY scripts/check_data.py
