#!/usr/bin/env python3
"""are two assemblies the same set of contigs, ignoring order, names, strand and the start of circular contigs?
usage: same_contigs.py a.fa b.fa -> SAME, or DIFFERENT with the lengths of the contigs that differ (exit 1)"""
import collections, sys
T = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(T)[::-1]
def S(f): return collections.Counter(min(s, rc(s)) for s in (x.split('\n', 1)[1].replace('\n', '') for x in open(f).read().split('>')[1:]))
def core(s):  # a circular contig repeats its first k bases at the end
    for k in range(141, 20, -2):
        if len(s) > k and s[:k] == s[-k:]: return s[:-k]
a, b = map(S, sys.argv[1:3]); n, m = sum(a.values()), sum(b.values()); A, B = list((a - b).elements()), list((b - a).elements()); rot = 0
for s in A[:]:
    c = core(s)
    for t in B if c else []:
        d = core(t)
        if d and len(c) == len(d) and (d in c + c or rc(d) in c + c): A.remove(s); B.remove(t); rot += 1; break
print('SAME' if not A and not B else 'DIFFERENT', n, m, f'circular with another start: {rot}', f'only in 1: {sorted(map(len, A))} only in 2: {sorted(map(len, B))}', *sys.argv[1:3]); sys.exit(bool(A or B))
