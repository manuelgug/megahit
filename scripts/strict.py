#!/usr/bin/env python3
"""strict.py <arm> <arm> [set...]     contiguity of the parts of contigs that match a genome without any indel of 10 bp or more.
QUAST only splits alignments at gaps of 1 kb or more, so its auNGA and largest alignment include contigs that skip up to 1 kb of a genome.
Writes results/strict.tsv: set, arm, auNGA (length-weighted mean of the parts, by genome size), largest part, number of indels >= 10 bp, skipped bases."""
import re, subprocess, sys, os, glob
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); MIN = 10
REF = {l.split('\t')[0]: l.split('\t')[1].strip() for l in open('setup/sets.tsv') if l.strip()}
TOK = re.compile(r':(\d+)|\*[a-z]([a-z])|\+([a-z]+)|-([a-z]+)')
def one(t):
    s, a = t; r = REF.get(s, s); G = sum(len(l.strip()) for l in open(f'refs/{r}.fa') if l[0] != '>')
    P = subprocess.run(['env/bin/minimap2', '-cx', 'asm5', '--cs', '-r', '2000,20000', '-t', '2', '--secondary=no', f'refs/{r}.fa', f'asm/{s}/{a}/final.contigs.fa'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=True).stdout
    parts, n, skipped = [], 0, 0
    for l in P.splitlines():
        cs = l[l.index('cs:Z:') + 5:].split('\t')[0]; run = 0
        for m in TOK.finditer(cs):
            if m[1]: run += int(m[1])
            elif m[2]: run += 1
            else:
                k = len(m[3] or m[4])
                if k >= MIN: parts.append(run); run = 0; n += 1; skipped += len(m[4] or '')
                elif m[4]: run += k
        parts.append(run)
    return s, a, sum(x * x for x in parts) / G, max(parts), n, skipped
arms = sys.argv[1:3]; S = sys.argv[3:] or sorted(os.path.basename(f)[:-5] for f in glob.glob(f'results/arms/{arms[1]}/*.json'))
with ThreadPoolExecutor(7) as ex: R = list(ex.map(one, [(s, a) for s in S for a in arms]))
D = {(r[0], r[1]): r[2:] for r in R}
with open('results/strict.tsv', 'w') as f:
    print('set\tarm\tstrict_auNGA\tlargest_part\tindels10\tskipped_bases', file=f)
    for r in R: print(*r[:2], round(r[2]), *r[3:], sep='\t', file=f)
c = [[0] * 3 for _ in range(2)]; T = {a: [0, 0] for a in arms}
for s in S:
    x, y = D[s, arms[0]], D[s, arms[1]]; o = []
    for i in (0, 1): c[i][0 if y[i] > x[i] * 1.001 else 2 if y[i] < x[i] * .999 else 1] += 1
    for a, v in zip(arms, (x, y)): T[a][0] += v[2]; T[a][1] += v[3]
    print(f'{s:22} strict auNGA {x[0]/1e3:7.1f} -> {y[0]/1e3:7.1f} kb ({100*(y[0]/x[0]-1):+5.0f}%) | largest part {x[1]/1e3:6.0f} -> {y[1]/1e3:6.0f} kb | indels>=10 {x[2]:4} -> {y[2]:3} | skipped bases {x[3]:6} -> {y[3]:5}')
print('strict auNGA better/equal/worse', c[0], '| largest part', c[1], '| indels, skipped bases', T)
