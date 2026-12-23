#!/usr/bin/env python3
"""Chimeric contigs, judged against the true genomes, without QUAST.
usage: chimera.py <refs.fa> <refs.tsv> <contigs.fa> [--reads r1 r2] [--plant N] [--out junctions.tsv]
A junction is where two uniquely placed pieces (>=300 bp, >=95% identity) of a contig are not neighbours in the genome:
  species    pieces of two species            relocation  same sequence, >1 kb apart from where it should be (also gaps >1 kb inside an alignment)
  replicon   two sequences of one species     inversion   opposite strands
Pieces in repeats (mapping quality 0) are skipped, so A-repeat-B is judged by comparing A with B.
Circular genomes are allowed to wrap. --reads: counts read pairs that span each junction.
--plant N: joins N random pairs of contig pieces first, to measure how many are detected."""
import argparse, collections, os, random, re, subprocess, sys, tempfile
p = argparse.ArgumentParser(); p.add_argument('ref'); p.add_argument('tsv'); p.add_argument('ctg'); p.add_argument('--reads', nargs=2); p.add_argument('--plant', type=int, default=0); p.add_argument('--out'); a = p.parse_args()
def fa(f): return {x.split(None, 1)[0]: x.split('\n', 1)[1].replace('\n', '') for x in open(f).read().split('>')[1:]}
sp = {l.split('\t')[0]: l.split('\t')[1] for l in open(a.tsv)}; species = lambda t: sp[t.split('|')[0]]
C = {k: v for k, v in fa(a.ctg).items() if len(v) >= 500}; tmp = tempfile.mkdtemp(prefix='chim_'); q = tmp + '/q.fa'; planted = set()
if a.plant:
    random.seed(5); big = [k for k in C if len(C[k]) >= 5000]; new = {}
    for i in range(a.plant):
        x, y = random.sample(big, 2); n, m = random.randrange(1000, 5000), random.randrange(1000, 5000)
        new[f'planted{i}'] = C[x][:n] + C[y][-m:]; planted.add(f'planted{i}')
    C = new
open(q, 'w').write(''.join(f'>{k}\n{v}\n' for k, v in C.items()))
S = collections.defaultdict(list); J = []
for l in subprocess.run(['minimap2', '-t', '4', '-cx', 'asm5', '--secondary=no', a.ref, q], capture_output=True, text=True).stdout.splitlines():
    t = l.split('\t')
    if int(t[11]) >= 5 and int(t[3]) - int(t[2]) >= 300 and float([x for x in t if x.startswith('de:f:')][0][5:]) <= .05:
        S[t[0]].append((int(t[2]), int(t[3]), t[4], t[5], int(t[6]), int(t[7]), int(t[8])))
        # the aligner may bridge a false join with one long gap
        qp, rp = 0, int(t[7]); n_q = int(t[3]) - int(t[2])
        for n, o in re.findall(r'(\d+)([MIDNSH=X])', [x for x in t if x.startswith('cg:Z:')][0][5:]):
            n = int(n)
            if o in 'ID' and n > 1000:
                at = int(t[2]) + qp if t[4] == '+' else int(t[3]) - qp
                J.append([t[0], len(C[t[0]]), at, at, 'relocation', f'{t[5]}:{rp}{t[4]}', f'{t[5]}:{rp + (n if o == "D" else 0)}{t[4]}', ''])
            if o in 'M=XI': qp += n
            if o in 'M=XDN': rp += n
for c, L in S.items():
    L.sort()
    for x, y in zip(L, L[1:]):
        if species(x[3]) != species(y[3]): k = 'species'
        elif x[3] != y[3]: k = 'strain' if x[3].split('|')[0] != y[3].split('|')[0] else 'replicon'
        elif x[2] != y[2]: k = 'inversion'
        else:
            gq = y[0] - x[1]; gr = y[5] - x[6] if x[2] == '+' else x[5] - y[6]
            d = abs(gr - gq); d = min(d, abs(d - x[4])); k = 'relocation' if d > 1000 else None
        if k: J.append([c, len(C[c]), x[1], y[0], k, f'{x[3]}:{x[6]}{x[2]}', f'{y[3]}:{y[5]}{y[2]}', ''])
if a.reads and J:
    sub = tmp + '/s.fa'; names = {j[0] for j in J}; open(sub, 'w').write(''.join(f'>{k}\n{v}\n' for k, v in C.items()))
    P = collections.defaultdict(list)
    pr = subprocess.Popen(f'minimap2 -t 6 -ax sr {sub} {a.reads[0]} {a.reads[1]} 2>/dev/null | samtools view -f 0x43 -F 0x904 -', shell=True, stdout=subprocess.PIPE, text=True)
    for l in pr.stdout:
        t = l.split('\t', 9)
        if t[2] in names:
            n = abs(int(t[8]))
            if 0 < n < 1500: s = int(t[3]) - 1 if int(t[8]) > 0 else int(t[7]) - 1; P[t[2]].append((s, s + n))
    for j in J:
        lo, hi = min(j[2], j[3]), max(j[2], j[3]); w = range(lo, hi + 1, 25)
        j[7] = min(sum(s + 25 <= x <= e - 25 for s, e in P[j[0]]) for x in w)     # weakest point of the junction
kinds = collections.Counter(j[4] for j in J); bad = {j[0] for j in J}; tot = sum(map(len, C.values()))
print(os.path.relpath(a.ctg, os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/asm') + ('' if not a.plant else ' PLANTED'), f'contigs={len(C)} chimeric={len(bad)} bp_in_chimeric={sum(len(C[c]) for c in bad)/tot:.1%}', *(f'{k}={kinds[k]}' for k in ('species', 'strain', 'replicon', 'relocation', 'inversion')), *( [f'junctions_with_<2_pairs={sum(j[7] < 2 for j in J)}'] if a.reads and J else []), sep='\t')
if a.plant: print('   detected', len(bad & planted), 'of', len(planted))
if a.out: open(a.out, 'w').write('contig\tlen\tq_end\tq_start\tkind\tleft\tright\tspanning_pairs\n' + ''.join('\t'.join(map(str, j)) + '\n' for j in J))
subprocess.run(['rm', '-r', tmp])
