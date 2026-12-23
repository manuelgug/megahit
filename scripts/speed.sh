#!/bin/bash
# speed.sh <reads> <rep> <arms...>: runs the arms at the same time with 3 threads each, appends CPU and wall time per stage
E=$(cd "$(dirname "$0")/.." && pwd); n=$1; r=$2; shift 2
for a in "$@"; do ( o=$E/speed/$n.$a.$r; rm -rf $o; /usr/bin/time -f "%e %U %S %M" -o $o.time $E/bin/$a/megahit -1 $E/reads/${n}_1.fq.gz -2 $E/reads/${n}_2.fq.gz -t 3 -m 6e9 -o $o >/dev/null 2>&1
 python3 - $n $a $r $o <<'P' >> $E/results/speed.tsv
import re,sys,collections
n,a,r,o=sys.argv[1:]; w,u,s,m=open(o+'.time').read().split()[-4:]; print(n,a,r,'TOTAL',w,float(u)+float(s),m,sep='\t')
T=collections.defaultdict(lambda:[0,0,0]); st=None
for l in open(o+'/log',errors='replace'):
    x=re.search(r' - command \S+ (\S+)',l)
    if x: st=x[1]
    x=re.search(r'Real: ([\d.]+)\D+([\d.]+)\D+([\d.]+)\D+(\d+)',l)
    if x and st: t=T[st]; t[0]+=float(x[1]); t[1]+=float(x[2])+float(x[3]); t[2]=max(t[2],int(x[4]))
for k,t in T.items(): print(n,a,r,k,f'{t[0]:.2f}',f'{t[1]:.2f}',t[2],sep='\t')
P
 rm -rf $o ) & done; wait
