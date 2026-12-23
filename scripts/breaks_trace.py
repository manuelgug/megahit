#!/usr/bin/env python3
"""read depth at the breaks found by breaks.py, and the k at which each version joins or breaks the locus
usage: breaks_trace.py <asm name> <ref.fa> <reads.bam> <breaks.tsv>"""
import collections, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
name, ref, bam, tsv = sys.argv[1:5]; W = 100
B = [l.split('\t') for l in open(tsv)][1:]; B = [(b[0], b[1], int(b[2]), b[3]) for b in B]
size = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(ref + '.fai')}
D = {g: np.zeros(n + 1, int) for g, n in size.items()}
for l in subprocess.run(['samtools', 'depth', '-a', '-Q', '1', bam], capture_output=True, text=True).stdout.splitlines():
    g, p, d = l.split('\t'); D[g][int(p)] = int(d)
KS = [21, 29, 39, 59, 79, 99, 119, 141]
def spans(x):
    arm, kind, k = x; f = f'{E}/asm/{name}/{arm}/intermediate_contigs/k{k}.{kind}.fa'
    if not os.path.exists(f): return x, None
    S = collections.defaultdict(list)
    for l in subprocess.run(f"cat {f} {f.replace('.contigs.', '.final.contigs.') if kind == 'contigs' else ''} | minimap2 -t 2 -cx asm5 -r 500 --secondary=no {ref} -", shell=True, capture_output=True, text=True).stdout.splitlines():
        t = l.split('\t'); S[t[5]].append((int(t[7]), int(t[8])))
    return x, {g: np.array(v) for g, v in S.items()}
with ThreadPoolExecutor(6) as ex: S = dict(ex.map(spans, [(a, c, k) for a in ('perf', 'fix') for c in ('contigs', 'local') for k in KS]))
def cov(key, g, p):
    s = S[key]
    if not s or g not in s: return False
    return bool(((s[g][:, 0] <= p - W) & (s[g][:, 1] >= p + W)).any())
print('kind\tgenome\tpos\trepeat\tmin_depth\tmean_depth\tfirst_k_old\tfirst_k_new\tbridged_by_local_old\tbridged_by_local_new')
for kind, g, p, r in B:
    w = D[g][max(1, p - 75):p + 75]; fk = [next((k for k in KS if cov((a, 'contigs', k), g, p)), 0) for a in ('perf', 'fix')]
    lo = [int(any(cov((a, 'local', k), g, p) for k in KS)) for a in ('perf', 'fix')]
    print(kind, g, p, r, w.min(), f'{w.mean():.1f}', *fk, *lo, sep='\t')
