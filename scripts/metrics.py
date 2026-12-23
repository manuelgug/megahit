#!/usr/bin/env python3
"""k-mer and alignment metrics of assemblies against the true genomes.
usage: metrics.py out_prefix asm_name:ref_name:arm ...   -> <prefix>.asm.tsv, <prefix>.genome.tsv

k-mer metrics (k = 31, canonical) need no alignment:
  recall      distinct k-mers of a genome present in the contigs
  diag_recall same, but only k-mers found in no other genome of the community
  false_kmers k-mers in the contigs that are in none of the genomes
  switches    changes of strain along contigs, seen from diagnostic k-mers
"""
import os, subprocess, sys, collections
from concurrent.futures import ProcessPoolExecutor
import numpy as np
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K = 31
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i; LUT[c + 32] = i

def fasta(f):
    n = None; d = collections.OrderedDict()
    for l in open(f):
        if l[0] == '>': n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return collections.OrderedDict((k, ''.join(v)) for k, v in d.items())

def kmers(s):
    a = LUT[np.frombuffer(s.encode(), np.uint8)]; n = len(a) - K + 1
    if n <= 0: return np.empty(0, np.uint64)
    f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64); bad = np.zeros(n, bool)
    for j in range(K):
        x = a[j:j + n]; b = x == 4; bad |= b; x = np.where(b, 0, x).astype(np.uint64)
        f = (f << np.uint64(2)) | x
        r |= (np.uint64(3) - x) << np.uint64(2 * j)
    return np.minimum(f, r)[~bad]

def isin(q, s):
    if not len(s): return np.zeros(len(q), bool)
    i = np.searchsorted(s, q); i[i == len(s)] = 0
    return s[i] == q

def nx(l, total, x=.5):
    c = 0
    for v in sorted(l, reverse=True):
        c += v
        if c >= total * x: return v
    return 0

def one(spec):
    name, ref, arm = spec.split(':')
    work = os.environ.get('WORK') or f'{E}/asm/{name}/{arm}'   # score.py gives a folder with the contigs in their standard form
    asm = f'{work}/final.contigs.fa'
    info = [l.rstrip('\n').split('\t') for l in open(f'{E}/refs/{ref}.tsv')][1:]
    G = collections.defaultdict(list)
    R = fasta(f'{E}/refs/{ref}.fa')
    for k, v in R.items(): G[k.split('|')[0]].append(v)
    gk = {g: np.unique(np.concatenate([kmers(s) for s in v])) for g, v in G.items()}
    al, cnt = np.unique(np.concatenate(list(gk.values())), return_counts=True)
    single = al[cnt == 1]
    diag = {g: k[isin(k, single)] for g, k in gk.items()}
    C = fasta(asm); C5 = {k: v for k, v in C.items() if len(v) >= 500}
    ck_list = {k: kmers(v) for k, v in C.items()}
    ck = np.unique(np.concatenate(list(ck_list.values())))
    false = int((~isin(ck, al)).sum())
    species = {r[0]: r[1] for r in info}
    # strain switches
    bysp = collections.defaultdict(list)
    for g in gk: bysp[species[g]].append(g)
    # k-mers unique to a strain among strains of its species, excluding other species
    lab = [(sp, gs) for sp, gs in bysp.items() if len(gs) > 1]
    sw = mixed = 0
    if lab:
        dk = np.concatenate([diag[g] for g in gk]); dl = np.concatenate([np.full(len(diag[g]), i) for i, g in enumerate(gk)])
        o = np.argsort(dk); dk, dl = dk[o], dl[o]
        for k, v in ck_list.items():
            if len(v) < K: continue
            i = np.searchsorted(dk, v); i[i == len(dk)] = 0
            x = dl[i[dk[i] == v]]
            s = int((np.diff(x) != 0).sum()) if len(x) else 0
            sw += s; mixed += s > 0
    # alignment
    sam = f'{work}/contigs.paf'
    q = f'{work}/ge500.fa'
    with open(q, 'w') as f:
        for k, v in C5.items(): f.write(f'>{k}\n{v}\n')
    subprocess.run(f'minimap2 -cx asm5 -t 2 --secondary=no {E}/refs/{ref}.fa {q} > {sam} 2>/dev/null', shell=True, check=True)
    blk = collections.defaultdict(list); spb = collections.defaultdict(list)
    for l in open(sam):
        t = l.split('\t'); g = t[5].split('|')[0]; n = int(t[8]) - int(t[7])
        blk[g].append(n); spb[species[g]].append(n)
    L = [len(v) for v in C5.values()]
    asmrow = dict(asm=name, ref=ref, arm=arm, contigs=len(L), total=sum(L), largest=max(L), N50=nx(L, sum(L)),
                  ref_kmers=len(al), recall=isin(al, ck).mean(), false_kmers=false, contig_kmers=len(ck), switches=sw, switch_contigs=mixed)
    rows = []
    for r in info:
        g = r[0]; gl = sum(map(len, G[g])); sp = r[1]
        spl = max(sum(map(len, G[x])) for x in bysp[sp])
        rows.append(dict(asm=name, arm=arm, genome=g, species=sp, role=r[2], depth=r[3], length=gl,
                         recall=isin(gk[g], ck).mean(), diag_kmers=len(diag[g]),
                         diag_recall=isin(diag[g], ck).mean() if len(diag[g]) else float('nan'),
                         NGA50=nx(blk[g], gl), species_NGA50=nx(spb[sp], spl), species_blocks=len(spb[sp])))
    return asmrow, rows

if __name__ == '__main__':
    pre, specs = sys.argv[1], sys.argv[2:]
    with ProcessPoolExecutor(6) as ex: res = list(ex.map(one, specs))
    def dump(f, rows):
        with open(f, 'w') as o:
            o.write('\t'.join(rows[0]) + '\n')
            for r in rows: o.write('\t'.join(f'{v:.6f}' if isinstance(v, float) else str(v) for v in r.values()) + '\n')
    dump(pre + '.asm.tsv', [r[0] for r in res]); dump(pre + '.genome.tsv', [x for r in res for x in r[1]])
