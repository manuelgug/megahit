#!/usr/bin/env python3
"""graph cleaning counts per k from MEGAHIT logs -> TSV on stdout. args: asm/<name>/<arm> dirs"""
import re, sys
PAT = [('tips', r'Tips removed: (\d+)'), ('bubbles', r'Number of bubbles removed: (\d+)'),
       ('complex_bubbles', r'Number of complex bubbles removed: (\d+)'), ('weak_links', r'Number unitigs disconnected: (\d+)'),
       ('excessive_pruned', r'Unitigs removed in excessive pruning: (\d+)'),
       ('local_low_depth', r'Number of local low depth unitigs removed: (\d+)'), ('late_bubbles', r'complex bubbles removed: (\d+), time')]
print('\t'.join(['asm', 'arm', 'k'] + [p[0] for p in PAT] + ['iter_edges']))
for d in sys.argv[1:]:
    name, arm = d.rstrip('/').split('/')[-2:]; k = None; rows = {}
    for l in open(d + '/log', errors='replace'):
        if ' - command ' in l:
            f = l.split(); stage = f[5] if len(f) > 5 else ''
            k = None
            if stage == 'assemble': k = int(re.search(r'-s \S*/k(\d+)/', l)[1]); rows[k] = dict.fromkeys([p[0] for p in PAT] + ['iter_edges'], 0)
            it = stage == 'iterate'; 
            if it: nk = int(re.search(r'-o \S*/k(\d+)/', l)[1])
            continue
        if k:
            for n, p in PAT:
                m = re.search(p, l)
                if m: rows[k][n] += int(m[1])
    for k, r in sorted(rows.items()): print('\t'.join(map(str, [name, arm, k] + list(r.values())))) 
