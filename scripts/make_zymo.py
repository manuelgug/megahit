#!/usr/bin/env python3
"""make_zymo.py refs|real3: references of the real mocks from refs/zymo, and the read subset real3 from zymo_even.
real3 = the read pairs of zymo_even listed in setup/real3_spots.txt.gz (as differences between spot numbers): Bacillus, Listeria and Staphylococcus."""
import glob, gzip, os, subprocess, sys
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E)
R3 = ('Bacillus_subtilis', 'Listeria_monocytogenes', 'Staphylococcus_aureus')
def refs():
    G = {}
    for f in sorted(glob.glob('refs/zymo/ZymoBIOMICS.STD.refseq.v2/Genomes/*.fasta')):
        G['_'.join(os.path.basename(f).split('_')[:2])] = [x.split('\n', 1)[1].replace('\n', '').replace('\r', '').upper() for x in open(f).read().split('>')[1:]]
    for name, sp in (('zymo', G), ('real3', R3)):
        with open(f'refs/{name}.fa', 'w') as o: o.writelines(f'>{g}|{i}\n{s}\n' for g in sp for i, s in enumerate(G[g]))
        with open(f'refs/{name}.tsv', 'w') as o: o.write('genome\tspecies\trole\tdepth\tlength\n'); o.writelines(f'{g}\t{g}\tsingle\tnan\t{sum(map(len, G[g]))}\n' for g in sp)
def real3():
    want = set(); n = 0
    for l in gzip.open('setup/real3_spots.txt.gz', 'rt'): n += int(l); want.add(n)
    for m in '12':
        out = f'reads/real3_{m}.fq.gz'; z = subprocess.Popen(f'gzip -1 > {out}.part', shell=True, stdin=subprocess.PIPE); i = 0
        with gzip.open(f'reads/zymo_even_{m}.fq.gz', 'rb') as f:
            while h := f.readline():
                i += 1; r = h + f.readline() + f.readline() + f.readline()
                if i in want: z.stdin.write(r)
        z.stdin.close()
        if z.wait(): sys.exit('gzip failed')
        os.replace(out + '.part', out)
{'refs': refs, 'real3': real3}[sys.argv[1]]()
