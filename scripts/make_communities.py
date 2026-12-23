#!/usr/bin/env python3
"""Simulate communities from real genomes with wgsim.

Controlled set (ctl_*): 1 Mb windows of six real genomes of different species.
Three of them optionally get a second strain, made by random SNPs. The species,
windows, and total depth of each species are the same for all conditions of a
replicate, so conditions are paired.
Natural set (nat_*): complete genomes, with real strain pairs.
Writes reads/<name>_{1,2}.fq.gz, refs/<name>.fa and refs/<name>.tsv
"""
import glob, gzip, os, random, subprocess, sys, zlib
from concurrent.futures import ThreadPoolExecutor
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def load(acc):
    f = glob.glob(f'{E}/refs/ncbi/ncbi_dataset/data/{acc}*/*.fna')[0]
    s = [x.split('\n', 1)[1].replace('\n', '').upper() for x in open(f).read().split('>')[1:]]
    return max(s, key=len)  # chromosome only

G = dict(ecoli_K12='GCF_000005845', ecoli_BL21='GCF_000022665', ecoli_HS='GCF_000017765', ecoli_Sakai='GCF_000008865',
         saureus_8325='GCF_000013425', saureus_Newman='GCF_000010465', saureus_MW2='GCF_000011265',
         bfragilis_9343='GCF_000025985', bfragilis_638R='GCF_000210835', bfragilis_YCH46='GCF_000009925',
         btheta='GCF_000011065', akkermansia='GCF_000020225', blongum_NCC='GCF_000007525', blongum_DJO='GCF_000008945',
         lplantarum='GCF_000203855')

def mutate(s, div, rng):
    b = bytearray(s.encode())
    for p in rng.sample(range(len(b)), round(len(b) * div)):
        b[p] = ord(rng.choice([c for c in 'ACGT' if ord(c) != b[p]]))
    return b.decode()

def write(name, genomes, seed):
    """genomes: (id, species, role, depth, seq)"""
    with open(f'{E}/refs/{name}.fa', 'w') as f:
        for g in genomes: f.write(f'>{g[0]}\n{g[4]}\n')
    with open(f'{E}/refs/{name}.tsv', 'w') as f:
        f.write('genome\tspecies\trole\tdepth\tlength\n')
        for g in genomes: f.write(f'{g[0]}\t{g[1]}\t{g[2]}\t{g[3]:.2f}\t{len(g[4])}\n')
    tmp = f'{E}/reads/tmp_{name}'
    os.makedirs(tmp, exist_ok=True)
    parts = []
    for i, g in enumerate(genomes):
        fa = f'{tmp}/{i}.fa'; open(fa, 'w').write(f'>{g[0]}\n{g[4]}\n')
        n = round(g[3] * len(g[4]) / 300)
        subprocess.run(['wgsim', '-e', '0.004', '-r', '0', '-1', '150', '-2', '150', '-d', '350', '-s', '50', '-N', str(n),
                        '-S', str(seed * 100 + i + 1), fa, f'{tmp}/{i}_1', f'{tmp}/{i}_2'],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    for m in '12':
        subprocess.run(f'cat {" ".join(f"{tmp}/{i}_{m}" for i in range(len(genomes)))} | gzip -1 > {E}/reads/{name}_{m}.fq.gz', shell=True, check=True)
    subprocess.run(['rm', '-r', tmp], check=True)
    print(name, len(genomes), 'genomes', flush=True)

jobs = []
SP = ['ecoli_K12', 'saureus_8325', 'bfragilis_9343', 'btheta', 'akkermansia', 'lplantarum']
S = {k: load(v) for k, v in G.items()}
CONDS = [('none', None, None)] + [(f'ani{a}_r{int(r*100)}', 1 - a / 100, r)
         for a, r in ((99, .3), (99.5, .3), (99.9, .3), (99.5, .1), (99.5, .5))]
for rep in range(1, 5):
    rng = random.Random(1000 + rep)
    win = {}
    for s in SP:
        p = rng.randrange(len(S[s]) - 1000000); win[s] = S[s][p:p + 1000000]
    depth = {s: d for s, d in zip(rng.sample(SP, 6), (10, 15, 20, 30, 45, 70))}
    strained = rng.sample(SP, 3)
    for cname, div, ratio in CONDS:
        gs = []
        for s in SP:
            if div is None or s not in strained:
                gs.append((s, s, 'single', depth[s], win[s]))
            else:
                mrng = random.Random(zlib.crc32(f'{rep}{s}{div:.4f}'.encode()))
                gs.append((s, s, 'major', depth[s] * (1 - ratio), win[s]))
                gs.append((s + '_minor', s, 'minor', depth[s] * ratio, mutate(win[s], div, mrng)))
        jobs.append((f'ctl_{cname}_s{rep}', gs, rep))

def nat(name, items, seed):
    jobs.append((name, [(g, g.split('_')[0], role, d, S[g]) for g, role, d in items], seed))
nat('nat_nostrain', [('ecoli_K12', 'single', 40), ('saureus_8325', 'single', 25), ('bfragilis_9343', 'single', 15),
                     ('btheta', 'single', 20), ('akkermansia', 'single', 30), ('blongum_NCC', 'single', 12), ('lplantarum', 'single', 10)], 21)
nat('nat_strains', [('ecoli_K12', 'major', 28), ('ecoli_BL21', 'minor', 12), ('saureus_8325', 'major', 18), ('saureus_MW2', 'minor', 7),
                    ('bfragilis_9343', 'major', 10), ('bfragilis_638R', 'minor', 5), ('btheta', 'single', 20),
                    ('akkermansia', 'single', 30), ('blongum_NCC', 'major', 8), ('blongum_DJO', 'minor', 4), ('lplantarum', 'single', 10)], 22)
nat('nat_ecolimix', [('ecoli_K12', 'major', 30), ('ecoli_HS', 'minor', 15), ('ecoli_Sakai', 'minor', 8), ('ecoli_BL21', 'minor', 4),
                     ('saureus_Newman', 'major', 25), ('saureus_8325', 'minor', 10), ('saureus_MW2', 'minor', 5), ('akkermansia', 'single', 20)], 23)
only = sys.argv[1:]
with ThreadPoolExecutor(8) as ex:
    for f in [ex.submit(write, *j) for j in jobs if not only or any(j[0].startswith(o) for o in only)]: f.result()
