#!/usr/bin/env python3
"""What is at the places where the new version breaks a contig that the old one had in one piece?
usage: breaks.py <asm name> <ref.fa> <reads.bam> -> TSV: genome pos class best alternative allele"""
import collections, os, random, re, subprocess, sys
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
name, ref, bam = sys.argv[1:4]
def paf(q, *o): return [l.split('\t') for l in subprocess.run(['minimap2', '-t', '4', *o, ref, q], capture_output=True, text=True).stdout.splitlines()]
def blocks(arm): return [(t[5], int(t[7]), int(t[8]), t[0], int(t[1])) for t in paf(f'{E}/asm/{name}/{arm}/ge500.fa', '-cx', 'asm5', '--secondary=no') if int(t[11]) >= 30 or int(t[10]) > 5000]
old, new = blocks(sys.argv[4]), blocks(sys.argv[5])
size = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(ref + '.fai')}
rep = collections.defaultdict(list)  # repeats >=100 bp, >=95% identity
for t in paf(ref, '-DP', '-c', '-k19', '-w10', '-m80'):
    if int(t[10]) >= 100 and int(t[9]) / int(t[10]) >= .95: rep[t[5]].append((int(t[7]), int(t[8]))); rep[t[0]].append((int(t[2]), int(t[3])))
def inrep(g, p, w=150): return any(a - w <= p <= b + w for a, b in rep[g])
def pile(g, p, w):
    """strongest alternative allele within w of p: (alt fraction, alt reads, depth, pos)"""
    best = (0, 0, 0, p)
    for l in subprocess.run(['samtools', 'mpileup', '-Q', '20', '-B', '-r', f'{g}:{max(1, p-w)}-{p+w}', '-f', ref, bam], capture_output=True, text=True).stdout.splitlines():
        t = l.split('\t'); s = re.sub(r'\^.|\$', '', t[4]); c = collections.Counter(); i = 0
        while i < len(s):
            if s[i] in '+-':
                m = re.match(r'[+-](\d+)', s[i:]); k = int(m[1]); c[s[i] + s[i + len(m[0]):i + len(m[0]) + k].upper()] += 1; i += len(m[0]) + k; continue
            if s[i].upper() in 'ACGT': c[s[i].upper()] += 1
            i += 1
        d = int(t[3])
        if c and d >= 8:
            n = c.most_common(1)[0][1]
            if n / d > best[0]: best = (n / d, n, d, int(t[1]))
    return best
seen = []
for g, a, b, q, n in new:
    for p in (a, b):
        if any(o[0] == g and o[1] + 1000 < p < o[2] - 1000 for o in old) and not any(x[0] == g and abs(x[1] - p) < 300 for x in seen): seen.append((g, p))
random.seed(1); ctrl = []
while len(ctrl) < len(seen):
    o = random.choices(old, [x[2] - x[1] for x in old])[0]
    if o[2] - o[1] > 3000: ctrl.append((o[0], random.randrange(o[1] + 1000, o[2] - 1000)))
print('kind\tgenome\tpos\trepeat\talt_frac\talt_reads\tdepth\talt_pos')
for kind, L in (('break', seen), ('random', ctrl)):
    for g, p in L: f, n, d, q = pile(g, p, 160); print(kind, g, p, int(inrep(g, p)), f'{f:.3f}', n, d, q, sep='\t')
