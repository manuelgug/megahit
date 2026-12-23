#!/usr/bin/env python3
"""list indels >= MIN bp inside contig alignments. usage: indels.py ref.fa contigs.fa [min]"""
import re, subprocess, sys
mn = int(sys.argv[3]) if len(sys.argv) > 3 else 5
for l in subprocess.run(['minimap2', '-cx', 'asm5', '--secondary=no', sys.argv[1], sys.argv[2]], capture_output=True, text=True).stdout.splitlines():
    t = l.split('\t'); p = int(t[7]); cg = [x for x in t if x.startswith('cg:Z:')][0][5:]
    for n, o in re.findall(r'(\d+)([MIDNSH=X])', cg):
        n = int(n)
        if o in 'ID' and n >= mn: print(t[5], p, o, n, t[0], t[1], sep='\t')
        if o in 'MDN=X': p += n
