#!/usr/bin/env python3
"""speed_table.py [file]: median per stage, and change against master. Default: results/speed.tsv (made on the busy computer)"""
import os, sys, pandas as pd
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); f = sys.argv[1] if len(sys.argv) > 1 else E + '/results/speed.tsv'
C = ['set', 'arm', 'rep', 'stage', 'wall', 'cpu', 'rss_kb', 'threads', 'load_before', 'run']; h = open(f).readline().startswith('set\t')
d = pd.read_csv(f, sep='\t') if h else pd.read_csv(f, sep='\t', names=C[:7])
if 'threads' not in d: d['threads'] = 3
B = os.environ.get('BASE', 'master')   # version to compare with
O = ['master', 'master2', 'v1.1.3', 'perf', 'mulfix', 'fix', 'fix2']; pd.set_option('display.width', 200)
for (s, t), x in d.groupby(['set', 'threads']):
    A = [a for a in O if a in set(x.arm)] + [a for a in x.arm.unique() if a not in O]; print(f'\n== {s}, {t} threads, runs per version: {x[x.stage == "TOTAL"].groupby("arm").size().to_dict()}')
    for k in ('wall', 'cpu'): print(f'-- {k} seconds, median'); print(x.pivot_table(index='stage', columns='arm', values=k, aggfunc='median')[A].round(1).to_string())
    y = x[x.stage == 'TOTAL'].groupby('arm')[['wall', 'cpu']]; m, lo, hi = y.median(), y.min(), y.max()
    for a in A: print(f'{a:8} wall {m.wall[a]:7.1f} [{lo.wall[a]:.1f}-{hi.wall[a]:.1f}]  cpu {m.cpu[a]:7.1f} [{lo.cpu[a]:.1f}-{hi.cpu[a]:.1f}]' + (f'  against {B}: wall {m.wall[a]/m.wall[B]-1:+.1%}, cpu {m.cpu[a]/m.cpu[B]-1:+.1%}' if B in m.index else ''))
