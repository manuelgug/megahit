#!/bin/bash
# run_asm.sh <reads name> <arm> [suffix] [extra megahit options...]
E=$(cd "$(dirname "$0")/.." && pwd); n=$1; arm=$2; suf=$3; shift 3 2>/dev/null || shift $#
out=$E/asm/$n$suf/$arm; [ -e $out/done ] && exit 0
rm -rf $out; mkdir -p $(dirname $out)
nice -n 10 $E/bin/$arm/megahit -1 $E/reads/${n}_1.fq.gz -2 $E/reads/${n}_2.fq.gz -t 4 -m 8e9 -o $out "$@" >/dev/null 2>$out.err || { echo "FAIL $n $arm"; exit 1; }
rm -f $out.err; echo "ok $n$suf $arm $(tail -2 $out/log | head -1 | cut -d- -f4-)"
