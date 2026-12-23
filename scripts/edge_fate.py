#!/usr/bin/env python3
"""Fate of the edges that `iterate` adds, given the truth.
usage: edge_fate.py <ref name> <run dir made with --keep-tmp-files> <k> -> TSV rows
Classes: shared (in >1 genome), single, major, minor (in one genome only), false (in no genome).
An edge is 'kept' if its (k+1)-mer is in the contigs that assemble makes at this k, 'bubble' if it
is only in the bubble file. Both are passed to the next k. Edge files store bases last to first."""
import os, sys
import numpy as np
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ref, run, k = sys.argv[1], sys.argv[2].rstrip('/'), int(sys.argv[3]); n = k + 1
U = np.uint64
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i
def mix(hi, lo):
    x = hi * U(0x9E3779B97F4A7C15) ^ (lo + U(0x632BE59BD9B4E019)) * U(0xD6E8FEB86659FD93)
    x ^= x >> U(32); x *= U(0xD6E8FEB86659FD93); return x ^ (x >> U(29))
def canon(cols):
    """cols(j) gives base j of all n-mers; the result is a strand-independent 64-bit hash"""
    h = n // 2; fw = []; rc = []
    for a, b in ((0, h), (h, n)):
        x = y = None
        for j in range(a, b):
            p, q = cols(j).astype(U), U(3) - cols(n - 1 - j).astype(U)
            x = p if x is None else x << U(2) | p; y = q if y is None else y << U(2) | q
        fw.append(x); rc.append(y)
    return np.minimum(mix(*fw), mix(*rc))
def of_seqs(seqs):
    a = np.concatenate([np.append(LUT[np.frombuffer(s.encode(), np.uint8)], 4) for s in seqs] or [np.empty(0, np.uint8)]).astype(np.uint8)
    m = len(a) - n + 1
    if m <= 0: return np.empty(0, U)
    bad = np.concatenate([[0], np.cumsum(a == 4)]); ok = bad[n:] == bad[:-n]; a = a & 3
    return np.unique(canon(lambda j: a[j:j + m])[ok])
def fasta(f):
    if not os.path.exists(f): return {}
    return {x.split(None, 1)[0]: x.split('\n', 1)[1].replace('\n', '') for x in open(f).read().split('>')[1:]}
def isin(q, s):
    if not len(s): return np.zeros(len(q), bool)
    i = np.searchsorted(s, q); i[i == len(s)] = 0; return s[i] == q

w = (n * 2 + 16 + 31) // 32
d = np.fromfile(f'{run}/tmp/k{k}/{k}.edges.0', '<u4').reshape(-1, w)
mul = d[:, -1] & 0xffff
base = lambda j: (d[:, j // 16] >> np.uint32(30 - 2 * (j % 16))) & np.uint32(3)
e = canon(lambda j: base(n - 1 - j))
role = {l.split('\t')[0]: l.split('\t')[2] for l in open(f'{E}/refs/{ref}.tsv')}
cnt = np.zeros(len(e), int); cls = np.full(len(e), 'false', object)
for g, s in fasta(f'{E}/refs/{ref}.fa').items():
    h = isin(e, of_seqs([s])); cnt += h; cls[h] = role[g.split('|')[0]]
cls[cnt > 1] = 'shared'
p = f'{run}/intermediate_contigs/k{k}.'
kept = isin(e, np.union1d(of_seqs(fasta(p + 'contigs.fa').values()), of_seqs(fasta(p + 'final.contigs.fa').values())))
bub = isin(e, of_seqs(fasta(p + 'bubble_seq.fa').values())) & ~kept
assert (cls != 'false').mean() > .05 and kept.mean() > .05, 'edges do not match the truth or the contigs: wrong decoding?'
for c in ('single', 'major', 'minor', 'shared', 'false'):
    m = cls == c
    if m.any(): print(ref, os.path.basename(run), k, c, m.sum(), kept[m].sum(), bub[m].sum(), f'{kept[m].mean():.4f}', f'{(kept | bub)[m].mean():.4f}', int(np.median(mul[m])), sep='\t')
