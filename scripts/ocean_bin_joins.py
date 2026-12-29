#!/usr/bin/env python3
"""ocean_bin_joins.py <master2 per-contig> <all1 per-contig>: did the ocean bins that are lost with the fix have more false joins than those that stay?
Input: files of score_real.py --per-contig (name, length, bases with 3 or more HiFi reads, false joins). Lost and kept as in results/real/ocean_lost_bins.txt"""
import collections, csv, glob, os, random, re, sys
KEPT, LOST = set(), set()
for l in open('results/real/ocean_lost_bins.txt'):
    m = re.match(r'(b\.\d+)\s+\S+/\s*\S+ GOOD \| \S+ \| (.*?)other bins', l)
    if m: (KEPT if 'GOOD' in m[2] else LOST).add(m[1])
assert len(KEPT) == 7 and len(LOST) == 7, (KEPT, LOST)
def load(f, a):
    C = {x[0]: tuple(map(int, x[1:])) for x in csv.reader(open(f), delimiter='\t')}; B = collections.defaultdict(list)
    for g in glob.glob(f'real/ocean.{a}/bins/*.fa'):
        for l in open(g):
            if l[0] == '>': B[os.path.basename(g)[:-3]].append(l[1:].split()[0])
    return C, B
C, B = load(sys.argv[1], 'master2')
def rate(names): t = sum(C[n][1] for n in names); j = sum(C[n][2] for n in names); return t, j, j / t * 1e7 if t else float('nan')
Q = {r['Name']: r for r in csv.DictReader(open('results/real/ocean.master2.bins.tsv'), delimiter='\t')}
print('before the fix (master2)\nbin\tstate\tcomplete\tcontam\tMb\ttestable Mb\tfalse joins\tper 10 Mb')
R = {}
for s, X in (('lost', LOST), ('kept', KEPT)):
    for b in sorted(X):
        t, j, r = rate(B[b]); R[b] = r; print(b, s, Q[b]['Completeness'], Q[b]['Contamination'], f'{sum(C[n][0] for n in B[b])/1e6:.2f}', f'{t/1e6:.2f}', j, f'{r:.0f}', sep='\t')
    t, j, r = rate([n for b in X for n in B[b]]); print(f'all {s}', '', '', '', '', f'{t/1e6:.2f}', j, f'{r:.0f}', sep='\t')
O = [n for b in B if b not in LOST | KEPT for n in B[b]]; t, j, r = rate(O); print('other bins', '', '', '', '', f'{t/1e6:.2f}', j, f'{r:.0f}', sep='\t')
inb = {n for b in B.values() for n in b}; t, j, r = rate([n for n in C if n not in inb]); print('not in a bin', '', '', '', '', f'{t/1e6:.2f}', j, f'{r:.0f}', sep='\t')
mean = lambda x: sum(x) / len(x); d = mean([R[b] for b in LOST]) - mean([R[b] for b in KEPT]); A = sorted(LOST | KEPT); random.seed(1); k = 0
for _ in range(100000): x = set(random.sample(A, 7)); k += abs(mean([R[b] for b in x]) - mean([R[b] for b in A if b not in x])) >= abs(d) - 1e-9
print(f'mean per bin, lost - kept: {d:+.0f} per 10 Mb, permutation p = {k/1e5:.3f}')
C, B = load(sys.argv[2], 'all1'); print('\nafter the fix (all1): in bins %.0f, not in a bin %.0f false joins per 10 Mb' % (rate([n for b in B.values() for n in b])[2], rate([n for n in C if n not in {n for b in B.values() for n in b}])[2]))
