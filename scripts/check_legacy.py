#!/usr/bin/env python3
"""check_legacy.py: do the scores in results/arms agree with the tables of the first evaluation (results/all_metrics.tsv, chimera.tsv)?"""
import csv, glob, json, os, sys
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E)
A = {(r['asm'], r['arm']): r for r in csv.DictReader(open('results/all_metrics.tsv'), delimiter='\t')}; H = {(r['asm'], r['arm']): r for r in csv.DictReader(open('results/chimera.tsv'), delimiter='\t')}
def x(v): return None if v in ('', '-', None) else float(v)
# the first evaluation ran chimera.py with the minimap2 of the system, not the pinned one: one ambiguous 277 bp piece of a yeast repeat (k141_4695) was placed then and is not now
KNOWN = {('zymo_even', 'fix', 'chimeric contigs'): (42, 41)}
n = bad = 0
for f in sorted(glob.glob('results/arms/*/*.json')):
    d = json.load(open(f)); k = d['set'], d['arm']; m = d['metrics']; pairs = []
    if k in A: pairs += [(c, x(A[k][c]), m[c]) for c in m if c in A[k]]
    if k in H: pairs += [('chimeric contigs', x(H[k]['chimeric']), m['chimeric contigs']), ('% bp in chimeric', x(H[k]['bp_in_chimeric']), m['% bp in chimeric'])]
    for c, u, v in pairs:
        n += 1
        if (u is None) != (v is None) or u is not None and abs(u - v) > 2e-6 * max(1, abs(u)): bad += 1; known = KNOWN.get((*k, c)) == (u, v); bad -= known; print(*k, c, 'was', u, 'now', v, '(explained in the script)' if known else '')
print(f'{n} values compared, {bad} differ without explanation'); sys.exit(bool(bad))
