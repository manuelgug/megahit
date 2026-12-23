#!/usr/bin/env python3
"""Paired comparison old (perf = original output) vs fix -> results/paired.tsv and results/summary.md"""
import os, re
import numpy as np, pandas as pd
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/results/'
q = pd.read_csv(E + 'quast.tsv', sep='\t', na_values='-').rename(columns={'Assembly': 'arm'})
k = pd.read_csv(E + 'kmer_assembly.tsv', sep='\t'); i = pd.read_csv(E + 'indels.tsv', sep='\t')
g = pd.read_csv(E + 'kmer_genome.tsv', sep='\t')
for r in ('single', 'major', 'minor'):
    x = g[g.role == r].copy(); x['w'] = x.diag_recall * x.diag_kmers
    x = x.groupby(['asm', 'arm'])[['w', 'diag_kmers']].sum(); k = k.merge((x.w / x.diag_kmers).rename(f'{r}_recall').reset_index(), how='left', on=['asm', 'arm'])
d = q.merge(k, on=['asm', 'arm']).merge(i, on=['asm', 'arm'])
d['errors'] = d['# misassemblies'] + d['# local misassemblies']
d['set'] = d.asm.map(lambda a: re.sub(r'_s\d(?=$|_1pass)', '', a) if a.startswith('ctl') else a)
M = {'N50_x': 'N50', 'NGA50': 'NGA50', 'auNGA': 'auNGA', 'Largest alignment': 'largest alignment', '# contigs': 'contigs', 'Genome fraction (%)': 'genome %', '# misassemblies': 'misassemblies',
     '# local misassemblies': 'local misassemblies', 'indels_ge10bp': 'indels>=10bp', 'deleted_bp': 'deleted bp', '# mismatches per 100 kbp': 'mismatches/100k', '# indels per 100 kbp': 'indels/100k',
     'recall': 'kmer recall', 'false_kmers': 'false kmers', 'single_recall': 'single recall', 'major_recall': 'major recall', 'minor_recall': 'minor recall', 'switches': 'strain switches'}
M = {a: b for a, b in M.items() if a in d}
d = d[['asm', 'set', 'arm'] + list(M)].rename(columns=M); d.to_csv(E + 'all_metrics.tsv', sep='\t', index=False)
A, B = os.environ.get('A', 'perf'), os.environ.get('B', 'fix')
p = d[d.arm == A].merge(d[d.arm == B], on=['asm', 'set'], suffixes=('_old', '_new')); p.to_csv(E + f'paired_{A}_{B}.tsv', sep='\t', index=False)
o = [f'# {A} -> {B}: mean per set (n communities)\n']
cols = list(M.values())
def f(v): return '-' if pd.isna(v) else f'{v:,.0f}' if abs(v) >= 100 else f'{v:.4g}'
s = p.groupby('set'); n = s.size()
o.append('| metric | ' + ' | '.join(f'{x} (n={n[x]})' for x in n.index) + ' |\n|' + '---|' * (len(n) + 1))
for c in cols:
    o.append(f'| {c} | ' + ' | '.join(f'{f(s[c + "_old"].mean()[x])} -> {f(s[c + "_new"].mean()[x])}' for x in n.index) + ' |')
o.append('\n## better / equal / worse with the new version (communities)\n')
up = {'N50', 'NGA50', 'auNGA', 'largest alignment', 'genome %', 'kmer recall', 'single recall', 'major recall', 'minor recall'}
for lab, sub in (('controlled', p[p.asm.str.startswith('ctl')]), ('all', p)):
    o.append(f'\n{lab} (n={len(sub)})\n')
    for c in cols:
        x = (sub[c + '_new'] - sub[c + '_old']).dropna() * (1 if c in up else -1)
        o.append(f'- {c}: {(x > 0).sum()} / {(x == 0).sum()} / {(x < 0).sum()}; total {f(sub[c + "_old"].sum())} -> {f(sub[c + "_new"].sum())}')
open(E + f'summary_{A}_{B}.md', 'w').write('\n'.join(o) + '\n'); print('\n'.join(o))
