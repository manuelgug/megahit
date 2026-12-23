#!/bin/bash
# quick.sh <community:ref> ... : compact comparison of all arms finished for these communities (cached in dev/q)
E=$(cd "$(dirname "$0")/.." && pwd); cd $E; Q=dev/q; mkdir -p $Q; export QPATH=$E/env/bin
for x in "$@"; do n=${x%%:*}; r=${x##*:}; for d in asm/$n/*/done; do echo $n $r $(basename $(dirname $d)); done; done > $Q/list.$$
xargs -P 6 -L 1 bash -c 'o='$Q'/$1.$3; [ -s $o.quast ] || { nice python3 scripts/metrics.py $o $1:$2:$3; python3 scripts/indels.py refs/$2.fa asm/$1/$3/ge500.fa 10 > $o.indels; PATH=$QPATH:$PATH nice env/bin/quast.py --fast -t 1 -m 500 --ambiguity-usage one -r refs/$2.fa -o $o.qd -l $3 asm/$1/$3/final.contigs.fa >/dev/null 2>&1; cp $o.qd/transposed_report.tsv $o.quast; rm -rf $o.qd; }' _ < $Q/list.$$
python3 - $Q/list.$$ <<'P'
import sys,csv,collections
R=collections.defaultdict(list)
for l in open(sys.argv[1]):
    n,r,a=l.split(); o=f'dev/q/{n}.{a}'
    q=list(csv.reader(open(o+'.quast'),delimiter='\t')); q=dict(zip(q[0],q[1])); m=list(csv.reader(open(o+'.asm.tsv'),delimiter='\t')); m=dict(zip(m[0],m[1]))
    g=list(csv.DictReader(open(o+'.genome.tsv'),delimiter='\t')); mi=[x for x in g if x['role']=='minor']; w=sum(float(x['diag_kmers']) for x in mi)
    mr=sum(float(x['diag_kmers'])*float(x['diag_recall']) for x in mi)/w if w else float('nan')
    ind=sum(1 for _ in open(o+'.indels')); v=lambda k:q.get(k,'-')
    R[n].append((a,v('# contigs'),v('N50'),v('NGA50'),v('auNGA'),v('Genome fraction (%)'),v('Duplication ratio'),v('# misassemblies'),v('# local misassemblies'),ind,v('# mismatches per 100 kbp'),v('# indels per 100 kbp'),m['false_kmers'],f"{float(m['recall']):.5f}",f'{mr:.3f}',m['switches']))
H=('arm','ctg','N50','NGA50','auNGA','genome%','dup','mis','loc','ind10','mism','indel','falsek','recall','minor','switch')
for n,L in R.items():
    print('==',n); L=[H]+L; W=[max(len(str(x[i])) for x in L) for i in range(len(H))]
    for x in L: print('  '.join(str(c).rjust(w) for c,w in zip(x,W)))
P
rm $Q/list.$$
