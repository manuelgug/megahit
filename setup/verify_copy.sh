#!/bin/bash
# verify_copy.sh [--assemble]: check the copied data against setup/MANIFEST.sha256; --assemble also reruns one community
# with four versions and checks that the contigs are the same as those made on the old computer.
E=$(cd "$(dirname "$0")/.." && pwd); cd "$E" || exit 1
split -n l/8 setup/MANIFEST.sha256 ${TMPDIR:-/tmp}/manifest_$$. ; ls ${TMPDIR:-/tmp}/manifest_$$.* | xargs -P 8 -I{} sha256sum -c --quiet {} && echo "DATA OK: $(wc -l < setup/MANIFEST.sha256) files" || echo "DATA DIFFERS (see above)"
rm -f ${TMPDIR:-/tmp}/manifest_$$.*
[ "$1" = --assemble ] || exit 0
n=ctl_none_s1; mkdir -p verify
one(){ o=verify/$n.$1.$(date +%s); bin/$1/megahit -1 reads/${n}_1.fq.gz -2 reads/${n}_2.fq.gz -t 4 -m 8e9 -o $o >/dev/null 2>&1; echo "$1: $(python3 scripts/same_contigs.py asm/$n/$1/final.contigs.fa $o/final.contigs.fa 2>&1 | tail -1)"; }
export -f one; export n; printf '%s\n' perf fix fix2 v1.1.3 | xargs -P 2 -I{} bash -c 'one {}'
