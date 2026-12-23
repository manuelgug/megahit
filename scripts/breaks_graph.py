#!/usr/bin/env python3
"""At each break, find the contigs that meet at the same graph node in the final (k=141) graph of the new version,
and classify the branch that prevents the join.   usage: breaks_graph.py <asm name> <breaks.tsv> <all refs.fa>"""
import collections, os, subprocess, sys
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); name, tsv, refs = sys.argv[1:4]; K = 141
T = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(T)[::-1]
d = f'{E}/asm/{name}/fix/intermediate_contigs/'; C = {}
f = d + f'k{K}.contigs.fa'
fs = [d + f'k{K}.contigs.fa', d + f'k{K}.final.contigs.fa']
for n, f in enumerate(fs):
    for x in open(f).read().split('>')[1:]:
        h, s = x.split('\n', 1); m = dict(t.split('=') for t in h.split()[1:] if '=' in t); C[f'{n}_{h.split()[0]}'] = (s.replace('\n', ''), float(m.get('multi', 0)))
starts = collections.defaultdict(list)            # oriented contigs by their first K-mer
for c, (s, m) in C.items():
    if len(s) >= K: starts[s[:K]].append((c, '+')); starts[rc(s)[:K]].append((c, '-'))
q = f'{E}/case/breaks/{name}.graph.fa'; open(q, 'w').write(''.join(f'>{c}\n{s}\n' for c, (s, m) in C.items() if len(s) >= 150))
A = collections.defaultdict(list)
for l in subprocess.run(['minimap2', '-t', '6', '-cx', 'asm5', '--secondary=yes', '-p', '0.99', '-N', '20', refs, q], capture_output=True, text=True).stdout.splitlines():
    t = l.split('\t'); nm = int([x for x in t if x.startswith('NM:i:')][0][5:])
    A[t[0]].append((t[5], int(t[7]), int(t[8]), t[4], nm, int(t[3]) - int(t[2]), int(t[1])))
B = [l.split('\t') for l in open(tsv)][1:]
print('genome\tpos\tclass\tbranches\tbranch_len\tbranch_mult\tmain_mult')
bygen = collections.defaultdict(list)
for c, L in A.items():
    for a in L: bygen[a[0]].append((a[1], a[2], a[3], c))
for b in B:
    if b[0] != 'break': continue
    g, p = b[1], int(b[2]); hit = None
    # contigs that end at the break, extending to the left or to the right of it
    cand = [(c, st, 'R' if abs(e - p) < 60 else 'L') for s, e, st, c in bygen[g] if (abs(e - p) < 60 or abs(s - p) < 60) and e - s > 500]
    if not cand: print(g, p, 'no contig end found', '', '', '', '', sep='\t'); continue
    cls = 'dead end'; info = ('', '', '', '')
    for c, st, side in cand:
        s = C[c][0]; o = s if (st == '+') == (side == 'R') else rc(s)   # oriented outwards, towards the break
        nx = [x for x in starts.get(o[-K:], []) ]
        nx = [x for x in nx if x[0] != c]
        if len(nx) < 2: 
            if len(nx) == 1 and cls == 'dead end': cls = 'other side branches'
            continue
        good, bad = [], []
        for x, _ in nx:
            al = A.get(x, []); (good if any(a[0] == g and a[4] == 0 and a[5] >= a[6] - 5 and a[1] - 200 < p < a[2] + 200 for a in al) else bad).append(x)
        k = []
        for x in bad:
            al = A.get(x, [])
            if any(a[4] == 0 and a[5] >= a[6] - 5 and a[0].split('|')[0] != g.split('|')[0] for a in al): k.append('exact match in another species')
            elif any(a[4] == 0 and a[5] >= a[6] - 5 for a in al): k.append('exact match elsewhere in the genome (repeat)')
            else: k.append('in no genome (error or unlisted variant)')
        if not k: k = ['both exact here']
        cls = sorted(k)[0] if len(set(k)) == 1 else 'mixed'
        info = (len(nx), max([len(C[x][0]) for x in bad] or [0]), max([C[x][1] for x in bad] or [0]), max([C[x][1] for x in good] or [0])); break
    print(g, p, cls, *info, sep='\t')
