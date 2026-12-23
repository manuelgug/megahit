#!/usr/bin/env python3
"""rows for speed_idle.tsv from one finished run: set arm rep out_dir threads load run_id"""
import collections, re, sys
n, a, r, o, t, load, rid = sys.argv[1:]
w, u, s, m = open(o + '.time').read().split()[-4:]; rows = [('TOTAL', float(w), float(u) + float(s), int(m))]
T = collections.OrderedDict(); st = None
for l in open(o + '/log', errors='replace'):
    x = re.search(r' - command \S+ (\S+)', l)
    if x: st = x[1]
    x = re.search(r'Real: ([\d.]+)\D+([\d.]+)\D+([\d.]+)\D+(\d+)', l)
    if x and st: q = T.setdefault(st, [0, 0, 0]); q[0] += float(x[1]); q[1] += float(x[2]) + float(x[3]); q[2] = max(q[2], int(x[4]))
for k, v in rows and [(x[0], x[1:]) for x in rows] + list(T.items()): print(n, a, r, k, f'{v[0]:.2f}', f'{v[1]:.2f}', v[2], t, load, rid, sep='\t')
