#!/usr/bin/env python3
"""compare.py <base arm> <new arm> [--sets a,b,..] [--expect-same]: report from results/arms/ -> results/reports/<new>_vs_<base>.md
--expect-same: exit 1 unless every assembly has the same contigs (for changes that must not alter the output)."""
import argparse, csv, glob, json, os, re, sys
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E)
p = argparse.ArgumentParser(); p.add_argument('base'); p.add_argument('new'); p.add_argument('--sets'); p.add_argument('--expect-same', action='store_true'); a = p.parse_args()
def load(x): return {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(f'results/arms/{x}/*.json')}
O, N = load(a.base), load(a.new); order = [r['set'] for r in csv.DictReader(open('setup/sets.tsv'), delimiter='\t')]
S = [s for s in order if s in O and s in N and (not a.sets or s in a.sets.split(','))]
if a.sets and len(S) != len(a.sets.split(',')): sys.exit(f'scores missing for: {" ".join(sorted(set(a.sets.split(",")) - set(S)))}')
if not S: sys.exit('no common sets')
gap = [s for s in (a.sets.split(',') if a.sets else order) if s not in S]
bad = [s for s in S if O[s]['key'] != N[s]['key']]
if bad: sys.exit(f'scored in different ways, score again: {" ".join(bad)}')
UP = {'N50', 'NGA50', 'auNGA', 'largest alignment', 'genome %', 'kmer recall', 'single recall', 'major recall', 'minor recall'}
M = list(O[S[0]]['metrics']); v = lambda D, s, m: D[s]['metrics'].get(m)
def f(x): return '-' if x is None else f'{x:,.0f}' if abs(x) >= 100 else f'{x:.4g}'
def mean(l): l = [x for x in l if x is not None]; return sum(l) / len(l) if l else None
same = [s for s in S if O[s]['contigs_digest'] == N[s]['contigs_digest']]
G = {}
for s in S: G.setdefault(re.sub(r'_s\d$', '', s), []).append(s)
o = [f'# {a.new} ({N[S[0]]["commit"]}) against {a.base} ({O[S[0]]["commit"]})', '', f'{len(S)} communities; same contigs in {len(same)}.' + (f' **Not compared, no score in one of the versions: {", ".join(gap)}.**' if gap else ''), '']
A = lambda D, m: sum(v(D, s, m) or 0 for s in S)
o += ['## Read this first', '', f'- Chimeric contigs: {A(O, "chimeric contigs")} -> {A(N, "chimeric contigs")}. Misassemblies: {A(O, "misassemblies")} -> {A(N, "misassemblies")}. Indels of 10 bp or more: {A(O, "indels>=10bp")} -> {A(N, "indels>=10bp")}.']
w = [s for s in S if v(N, s, 'N50') > v(O, s, 'N50') and v(N, s, '% bp in chimeric') > v(O, s, '% bp in chimeric')]
o += [f'- **Longer contigs, but more of them chimeric:** {", ".join(w)}' if w else '- No community got longer contigs together with more chimeric sequence.', '']
o += ['## Communities better / equal / worse', '', '| metric | better | equal | worse |', '|---|---|---|---|']
for m in M:
    d = [(v(N, s, m) - v(O, s, m)) * (1 if m in UP else -1) for s in S if v(N, s, m) is not None and v(O, s, m) is not None]
    if d: o.append(f'| {m} | {sum(x > 0 for x in d)} | {sum(x == 0 for x in d)} | {sum(x < 0 for x in d)} |')
o += ['', 'Fewer contigs, false k-mers and strain switches count as better. The ctl_* replicates share genomes between conditions, so they are not independent.', '', '## Mean per group', '', '| metric | ' + ' | '.join(f'{g} (n={len(l)})' for g, l in G.items()) + ' |', '|---' * (len(G) + 1) + '|']
for m in M: o.append(f'| {m} | ' + ' | '.join(f'{f(mean([v(O, s, m) for s in l]))} -> {f(mean([v(N, s, m) for s in l]))}' for l in G.values()) + ' |')
t = '\n'.join(o) + '\n'; os.makedirs('results/reports', exist_ok=True); r = f'results/reports/{a.new}_vs_{a.base}.md'; open(r, 'w').write(t)
print('\n'.join(o[:o.index('## Mean per group')])); print('full table:', r)
if a.expect_same:
    d = [s for s in S if s not in same]; print('EXPECT-SAME: ' + ('ok' if not d else 'FAILED, different contigs in ' + ' '.join(d))); sys.exit(bool(d))
