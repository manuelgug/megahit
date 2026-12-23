#!/usr/bin/env python3
"""CPU seconds per stage from MEGAHIT logs: cpu.py asm/<community>/<arm> ..."""
import re,sys,collections
for d in sys.argv[1:]:
    T=collections.defaultdict(float); st=None
    for l in open(d+'/log',errors='replace'):
        x=re.search(r' - command \S+ (\S+)',l)
        if x: st=x[1]
        x=re.search(r'user: ([\d.]+)\D+([\d.]+)',l)
        if x and st: T[st]+=float(x[1])+float(x[2])
    print(f'{d[4:]:32} total={sum(T.values()):7.1f}',*[f'{k}={v:.0f}' for k,v in T.items()])
