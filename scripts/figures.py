#!/usr/bin/env python3
"""Figures for the pull request, from results/*.tsv only -> figures/*.png and *.pdf"""
import os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, pandas as pd
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R = E + '/results/'; F = E + '/figures/'
INK, MUT, GRID = '#191919', '#666666', '#e6e6e6'
ARMS = [('perf', 'current (multiplicity 0)', '#257de0', 'o'), ('fix', 'fixed', '#f47230', 's'), ('v1.1.3', 'v1.1.3, before the regression (where run)', '#00b894', 'D')]
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': GRID, 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .7, 'axes.axisbelow': True,
                     'xtick.major.size': 0, 'ytick.major.size': 0, 'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'pdf.fonttype': 42})
SETS = [('ctl_none', 'no strains'), ('ctl_ani99.9_r30', '99.9% identity, minor 30%'), ('ctl_ani99.5_r10', '99.5% identity, minor 10%'), ('ctl_ani99.5_r30', '99.5% identity, minor 30%'), ('ctl_ani99.5_r50', '99.5% identity, 50:50'), ('ctl_ani99_r30', '99% identity, minor 30%')]

def dots(ax, D, value, sets=SETS, arms=ARMS, fmt=None):
    """rows = sets, small dots = communities, large dot = mean"""
    for y, (s, _) in enumerate(sets):
        for j, (a, _, c, m) in enumerate(arms):
            v = D[(D.set == s) & (D.arm == a)][value].dropna().values
            if not len(v): continue
            yy = y + (j - (len(arms) - 1) / 2) * .24
            ax.scatter(v, np.full(len(v), yy), s=13, color=c, alpha=.4, lw=0, marker=m, zorder=2)
            ax.scatter([v.mean()], [yy], s=52, color=c, marker=m, edgecolor='white', lw=1.2, zorder=3)
    ax.set_yticks(range(len(sets)), [n for _, n in sets]); ax.set_ylim(len(sets) - .5, -.5); ax.grid(axis='y', visible=False)
    if fmt: ax.xaxis.set_major_formatter(fmt)

def legend(fig, arms=ARMS, y=0.0):
    h = [plt.Line2D([], [], color=c, marker=m, lw=0, ms=7, label=n) for _, n, c, m in arms]
    fig.legend(handles=h, loc='lower left', ncol=3, frameon=False, bbox_to_anchor=(.01, y), handletextpad=.3)

def save(fig, n):
    for x in ('png', 'pdf'): fig.savefig(F + f'{n}.{x}', dpi=200, bbox_inches='tight', facecolor='white')
    plt.close(fig)

d = pd.read_csv(R + 'all_metrics.tsv', sep='\t'); c = d[d.asm.str.startswith('ctl') & ~d.asm.str.contains('1pass')]
kb = matplotlib.ticker.FuncFormatter(lambda x, _: f'{x/1000:g} kb'); pct = matplotlib.ticker.PercentFormatter(1, decimals=0)

# 1 mechanism
e = pd.read_csv(R + 'edge_fate.tsv', sep='\t'); e = e[e.k == 29]
fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.5), sharey=True)
names = {'ctl_none_s1': 'no strains, 1', 'ctl_none_s2': 'no strains, 2', 'ctl_ani99.5_r10_s1': '99.5% identity, minor 10%', 'ctl_ani99.5_r30_s1': '99.5% identity, minor 30%, 1', 'ctl_ani99.5_r30_s2': '99.5% identity, minor 30%, 2', 'ctl_ani99_r30_s1': '99% identity, minor 30%', 'nat_strains': 'full genomes with strains'}
for a, b, t in ((ax[0], ('single', 'shared'), 'True sequence thrown away'), (ax[1], ('false',), 'Sequencing errors kept')):
    x = e[e['class'].isin(b)].groupby(['ref', 'arm'])[['edges', 'in_contigs']].sum(); v = x.in_contigs / x.edges
    if 'false' not in b: v = 1 - v
    for y, r in enumerate(names):
        a.plot([v[r, 'perf'], v[r, 'fix']], [y, y], color='#cfcfcf', lw=2, zorder=1)
        for arm, _, col, m in ARMS[:2]: a.scatter(v[r, arm], y, s=52, color=col, marker=m, edgecolor='white', lw=1.2, zorder=3)
    a.set_title(t); a.xaxis.set_major_formatter(pct); a.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(.05)); a.set_xlim(0, .2); a.grid(axis='y', visible=False)
ax[0].set_yticks(range(len(names)), names.values()); ax[0].invert_yaxis()
ax[0].set_xlabel('edges of strain-free or shared sequence missing after k=29'); ax[1].set_xlabel('edges in no genome that remain after k=29')
fig.tight_layout(rect=(0, .07, 1, 1)); legend(fig, ARMS[:2]); save(fig, 'fig1_mechanism')

# 2 who fragments
g = pd.read_csv(R + 'kmer_genome.tsv', sep='\t'); g = g[g.asm.str.startswith('ctl') & ~g.asm.str.contains('1pass')].copy(); g['set'] = g.asm.str.rsplit('_s', n=1).str[0]
st = g[g.role == 'minor'][['asm', 'species']].drop_duplicates().assign(strained=True)
m = g[g.role != 'minor'].merge(st, how='left', on=['asm', 'species']); m['strained'] = m.strained.eq(True)
m = m.groupby(['set', 'asm', 'arm', 'strained']).species_NGA50.median().reset_index()
fig, ax = plt.subplots(1, 2, figsize=(9.2, 4), sharey=True, sharex=True)
for a, s, t in ((ax[0], False, 'Species with one strain'), (ax[1], True, 'Species with two strains')):
    dots(a, m[m.strained == s], 'species_NGA50', fmt=kb); a.set_title(t); a.set_xlabel('NGA50 (median of the species in a community)'); a.set_xlim(0)
ax[1].text(5000, 0, 'none in this set', color=MUT, va='center')
fig.tight_layout(rect=(0, .07, 1, 1)); legend(fig); save(fig, 'fig2_fragmentation_by_strain')

# 3 accuracy
fig, ax = plt.subplots(1, 3, figsize=(11, 4), sharey=True)
c = c.assign(mis=c['misassemblies'] + c['local misassemblies'])
for a, v, t, l in ((ax[0], 'mis', 'Misassemblies', 'per assembly (QUAST, with local ones)'), (ax[1], 'indels>=10bp', 'Large indels', 'indels of 10 bp or more per assembly'), (ax[2], 'mismatches/100k', 'Mismatches', 'per 100 kb (log scale)')):
    dots(a, c, v); a.set_title(t); a.set_xlabel(l)
    if v == 'mismatches/100k': a.set_xscale('log'); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f'{x:g}')); a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    else: a.set_xlim(-.3)
fig.tight_layout(rect=(0, .07, 1, 1)); legend(fig); save(fig, 'fig3_accuracy')

# 4 minor strain
fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.6), sharey=True); s = SETS[1:]
for a, v, t in ((ax[0], 'major recall', 'Major strain'), (ax[1], 'minor recall', 'Minor strain')):
    dots(a, c, v, s, fmt=pct); a.set_title(t); a.set_xlabel('strain-specific 31-mers recovered'); a.set_xlim(-.02, 1.02)
fig.tight_layout(rect=(0, .08, 1, 1)); legend(fig); save(fig, 'fig4_strain_recovery')

# 5 real mock communities
g = pd.read_csv(R + 'kmer_genome.tsv', sep='\t'); q = pd.read_csv(R + 'quast.tsv', sep='\t', na_values='-')
z = g[(g.asm == 'zymo_even') & (g.recall > .9)]; sp = sorted(z.genome.unique())
fig, ax = plt.subplots(1, 3, figsize=(11, 3.9), gridspec_kw={'width_ratios': [1.5, 1, 1]})
for y, s in enumerate(sp):
    v = [z[(z.genome == s) & (z.arm == a)].NGA50.max() for a, *_ in ARMS]
    ax[0].plot([np.nanmin(v), np.nanmax(v)], [y, y], color='#cfcfcf', lw=2, zorder=1)
    for x, (_, _, c_, m_) in zip(v, ARMS): ax[0].scatter(x, y, s=52, color=c_, marker=m_, edgecolor='white', lw=1.2, zorder=3)
ax[0].set_yticks(range(len(sp)), [s.replace('_', ' ') for s in sp]); ax[0].invert_yaxis(); ax[0].xaxis.set_major_formatter(kb); ax[0].xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(50000)); ax[0].set_xlim(0)
ax[0].grid(axis='y', visible=False); ax[0].set_title('Contiguity, even mock'); ax[0].set_xlabel('NGA50')
for a, n, col, t, l in ((ax[1], 'zymo_even', '# mismatches per 100 kbp', 'Mismatches, even mock', 'per 100 kb'), (ax[2], 'zymo_log', 'Duplication ratio', 'Duplicated sequence, log mock', 'aligned bases beyond one copy')):
    for y, (arm, lab, c_, _) in enumerate(ARMS):
        v = q[(q.asm == n) & (q.Assembly == arm)][col]
        if not len(v): continue
        v = v.iloc[0] - (1 if 'Dup' in col else 0)
        a.barh(y, v, height=.42, color=c_); a.text(v, y, f' {v:.1%}' if 'Dup' in col else f' {v:.1f}', va='center', color=INK)
    a.set_yticks([]); a.set_ylim(2.6, -.6); a.set_title(t); a.set_xlabel(l); a.grid(axis='y', visible=False); a.margins(x=.18)
    if 'Dup' in col: a.xaxis.set_major_formatter(pct)
fig.tight_layout(rect=(0, .07, 1, 1)); legend(fig); save(fig, 'fig5_real_mock')
print('figures ok')

# 6 the improved rule: length, chimeras, errors, strains
IMP = [ARMS[0], ('fix', 'first fix (mean)', '#f47230', 's'), ('fix2', 'improved fix (rarest part + read support)', '#00b894', '^')]
ch = pd.read_csv(R + 'chimera.tsv', sep='\t'); d6 = d.merge(ch[['asm', 'arm', 'bp_in_chimeric']], how='left', on=['asm', 'arm']); d6['bp_in_chimeric'] /= 100
S6 = [('zymo_even', 'real mock, even'), ('real3', 'real mock, 3 bacteria only'), ('zymo_log', 'real mock, log'), ('nat_nostrain', 'full genomes, no strains'), ('nat_strains', 'full genomes with strains'), ('nat_ecolimix', 'four E. coli strains'), ('ctl_none', 'simulated, no strains'), ('ctl_ani99_r30', 'simulated, 99% identity')]
fig, ax = plt.subplots(1, 4, figsize=(13, 5), sharey=True)
for a, v, t, l, f_ in ((ax[0], 'N50', 'Contig length', 'N50', kb), (ax[1], 'bp_in_chimeric', 'Chimeric contigs', 'share of assembled bases', pct), (ax[2], 'mismatches/100k', 'Mismatches', 'per 100 kb (log scale)', None), (ax[3], 'minor recall', 'Minor strain', 'strain-specific 31-mers recovered', pct)):
    dots(a, d6, v, S6, IMP, f_); a.set_title(t); a.set_xlabel(l)
    if v == 'mismatches/100k': a.set_xscale('log'); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f'{x:g}')); a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    else: a.set_xlim(0 if v != 'bp_in_chimeric' else -.004)
    if v == 'bp_in_chimeric': a.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(.05))
fig.tight_layout(rect=(0, .06, 1, 1)); legend(fig, IMP); save(fig, 'fig6_improved_fix')
print('fig6 ok')
