#!/usr/bin/env python3
"""pr_tables.py: speed tables of the pull requests, from results/speed_idle.tsv. Medians; only datasets with all repeats of the three versions (gut_hmp: 2 of the 3 planned, the computer froze in the third round).
Versions: BASE (default master3), FAST (speed2 = pull requests 1-3), ALL (all2 = 1-4). They must come from the same session."""
import os, pandas as pd
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B, F, A = (os.environ.get(k, v) for k, v in (('BASE', 'master3'), ('FAST', 'speed2'), ('ALL', 'all2')))
S = [('real3', 'mock-3sp', 3), ('ctl_ani99_r30_s1', 'strains', 3), ('zymo_even', 'mock-even', 3), ('gut', 'gut', 3), ('gut_hmp', 'gut-hmp', 2), ('ocean', 'ocean', 2)]
P = [('1 sorting', ['count', 'seq2sdbg']), ('2 assembly', ['assemble']), ('3 local assembly', ['local'])]
d = pd.read_csv(E + '/results/speed_idle.tsv', sep='\t'); d = d[d.arm.isin([B, F, A])]
n = d[d.stage == 'TOTAL'].groupby(['set', 'arm']).rep.nunique()
ok = [s for s in S if all(n.get((s[0], a), 0) >= s[2] for a in (B, F, A))]
m = d.groupby(['set', 'arm', 'stage'])[['wall', 'cpu', 'rss_kb', 'threads']].median()
pc = lambda x, y: f'{y / x - 1:+.1%}'
print('complete:', ', '.join(s[1] for s in ok), '| waiting:', ', '.join(s[1] for s in S if s not in ok))
for t, G in P:
    print(f'\n## {t}\n| Dataset | Stage | Threads | Wall before (s) | Wall after (s) | CPU before (s) | CPU after (s) | Peak RSS before (MiB) | after |\n|' + '---|' * 9)
    for g in G:
        for s, l, _ in ok:
            x, y = m.loc[(s, B, g)], m.loc[(s, F, g)]
            print(f'| {l} | `{g}` | {x.threads:.0f} | {x.wall:.1f} | {y.wall:.1f} ({pc(x.wall, y.wall)}) | {x.cpu:.0f} | {y.cpu:.0f} ({pc(x.cpu, y.cpu)}) | {x.rss_kb / 1024:.0f} | {y.rss_kb / 1024:.0f} |')
    print('saved, share of the whole run:', ', '.join(f"{l} {sum(m.loc[(s, B, g)].wall - m.loc[(s, F, g)].wall for g in G) / m.loc[(s, B, 'TOTAL')].wall:.1%}" for s, l, _ in ok))
print('\n## whole run\n| Dataset | Threads | Baseline (s) | With the three speedups (s) | With the speedups and this fix (s) | Cost of the fix |\n|' + '---|' * 6)
for s, l, _ in ok:
    x, y, z = (m.loc[(s, a, 'TOTAL')] for a in (B, F, A)); print(f'| {l} | {x.threads:.0f} | {x.wall:.1f} | {y.wall:.1f} ({pc(x.wall, y.wall)}) | {z.wall:.1f} ({pc(x.wall, z.wall)}) | {pc(y.wall, z.wall)} |')
r = d[d.stage == 'TOTAL'].groupby(['set', 'arm']).wall.agg(['min', 'max', 'count']); print('\nrange of the runs\n' + r.to_string())
