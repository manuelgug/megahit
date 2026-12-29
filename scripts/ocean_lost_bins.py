import csv, glob, os, subprocess, collections, sys
"""ocean_lost_bins.py <tmp folder>: where the sequence of each ocean bin of master2 ends up with the fix (all1). Needs real/ocean.*"""
S = sys.argv[1]; E = 'real/ocean.'
def q(a): return {r['Name']: (float(r['Completeness']), float(r['Contamination'])) for r in csv.DictReader(open(f'results/real/ocean.{a}.bins.tsv'), delimiter='\t')}
def bins(a):
    d = {}
    for f in glob.glob(E + a + '/bins/*.fa'):
        for l in open(f):
            if l[0] == '>': d[l[1:].split()[0]] = os.path.basename(f)[:-3]
    return d
Q, R = q('master2'), q('all1'); BM, BA = bins('master2'), bins('all1')
good = lambda v: v[0] >= 70 and v[1] <= 5
sel = {k for k, v in Q.items() if v[0] >= 50 and v[1] <= 10}
with open(S + '/q.fa', 'w') as o:
    k = 0
    for l in open(E + 'master2/c.fa'):
        if l[0] == '>': k = BM.get(l[1:].split()[0]) in sel
        if k: o.write(l)
if not os.path.exists(S + '/o.paf'):
    subprocess.run(f'set -o pipefail; env/bin/minimap2 -x asm10 -c --secondary=no -t 1 {E}all1/c.fa {S}/q.fa 2>/dev/null > {S}/o.tmp && mv {S}/o.tmp {S}/o.paf', shell=True, check=True, executable='/bin/bash')
cov = collections.defaultdict(collections.Counter); used = collections.defaultdict(list); tot = collections.Counter(); ql = {}
P = sorted((l.split('\t') for l in open(S + '/o.paf')), key=lambda x: -int(x[9]))
for x in P:
    a, b = int(x[2]), int(x[3]); u = used[x[0]]
    f = (b - a) - sum(max(0, min(b, d) - max(a, c)) for c, d in u)
    if f <= 0: continue
    u.append((a, b)); L = int(x[6]); t = BA.get(x[5]); cov[BM[x[0]]]['bin ' + t if t else ('<1.5kb' if L < 1500 else '1.5-2.5kb' if L < 2500 else 'unbinned>=2.5kb')] += f
n = None; lens = collections.defaultdict(list)
for l in open(S + '/q.fa'):
    if l[0] == '>': n = l[1:].split()[0]
    else: tot[BM[n]] += len(l) - 1; ql[n] = ql.get(n, 0) + len(l) - 1
print('bin: before comp/cont | Mb | where its bases are with the fix (largest target bin: share, its comp/cont) | in contigs <2.5kb | unbinned>=2.5kb | not aligned')
for b in sorted(sel, key=lambda b: -Q[b][0]):
    c = cov[b]; T = tot[b]; t = [(v, k[4:]) for k, v in c.items() if k.startswith('bin ')]; t.sort(reverse=True)
    v, k = t[0] if t else (0, '-'); r = R.get(k, (0, 0)); s = (c['<1.5kb'] + c['1.5-2.5kb']) / T
    print(f"{b:7} {Q[b][0]:5.1f}/{Q[b][1]:4.1f} {'GOOD' if good(Q[b]) else '    '} | {T/1e6:.2f} | {k:7} {v/T:4.0%} {r[0]:5.1f}/{r[1]:4.1f} {'GOOD' if good(r) else '    '} other bins {(sum(x for x, _ in t) - v)/T:4.0%} | {s:4.0%} | {c['unbinned>=2.5kb']/T:4.0%} | {1 - sum(c.values())/T:4.0%}")
print('good bins', sum(map(good, Q.values())), '->', sum(map(good, R.values())))
