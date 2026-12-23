#!/usr/bin/env python3
"""score.py <set> <arm>: every quality metric of one assembly -> results/arms/<arm>/<set>.json
score.py --key <set>: identifies how a score is made (scoring code, assembly command, tools, input data). A stored score with another key is stale.
Run it with env/bin/python3 and env/bin first in PATH, so that the tools are the pinned ones; eval.sh does that."""
import csv, hashlib, json, os, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E)
CODE = ['scripts/score.py', 'scripts/metrics.py', 'scripts/indels.py', 'scripts/chimera.py', 'scripts/run_asm.sh', 'setup/env_quast.explicit.txt']
def rows(f): return list(csv.DictReader(open(f), delimiter='\t'))
def ref_of(s): return next(r['ref'] for r in rows('setup/sets.tsv') if r['set'] == s)
def key(s):
    h = hashlib.sha256(); r = ref_of(s)
    for f in CODE: h.update(open(f, 'rb').read())
    want = {f'reads/{s}_1.fq.gz', f'reads/{s}_2.fq.gz', f'refs/{r}.fa', f'refs/{r}.tsv'}; d = sorted((x['file'], x['md5']) for x in rows('setup/data.tsv') if x['file'] in want)
    if len(d) != 4: sys.exit(f'setup/data.tsv has no checksums for {s}')
    h.update(repr(d).encode()); return h.hexdigest()[:12]
def standard(f, out):
    """Write the contigs in a form that depends only on their content, and return its checksum. Order, names and strand vary between runs, and
    so does the start of circular contigs (flag=3; their first k bases are repeated at the end). Where a circle is cut changes QUAST and
    chimera counts, so all are cut at the smallest rotation."""
    T = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(T)[::-1]; L = []
    for x in open(f).read().split('>')[1:]:
        h, s = x.split('\n', 1); s = s.replace('\n', ''); k = int(h[1:h.index('_')])
        if 'flag=3' in h and len(s) > k and s[:k] == s[-k:]:
            c = min(least(s[:-k]), least(rc(s[:-k]))); s = c + (c * (k // len(c) + 1))[:k]
        else: s = min(s, rc(s))
        L.append(s)
    L.sort(key=lambda s: (-len(s), s)); t = ''.join(f'>c{i}\n{s}\n' for i, s in enumerate(L, 1)); open(out, 'w').write(t); return hashlib.md5(t.encode()).hexdigest()
def least(s):
    """lexicographically smallest rotation"""
    d = s + s; n = len(s); i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a, b = d[i + k], d[j + k]
        if a == b: k += 1; continue
        if a > b: i += k + 1
        else: j += k + 1
        if i == j: j += 1
        k = 0
    i = min(i, j); return d[i:i + n]
def num(v):
    try: x = float(v); return int(x) if x.is_integer() else x
    except ValueError: return None
def run(*c): return subprocess.run(c, check=True, capture_output=True, text=True).stdout

def score(s, arm):
    r = ref_of(s); d = f'asm/{s}/{arm}'
    if not os.path.exists(d + '/done') and 'ALL DONE' not in open(d + '/log', errors='replace').read(): sys.exit(f'{d} is not finished')
    t = tempfile.mkdtemp(prefix='score_'); P = sys.executable
    try:
        c = t + '/final.contigs.fa'; dg = standard(f'{d}/final.contigs.fa', c); os.environ['WORK'] = t
        with ThreadPoolExecutor(3) as ex:
            ch = ex.submit(run, P, 'scripts/chimera.py', f'refs/{r}.fa', f'refs/{r}.tsv', c)
            qu = ex.submit(run, P, '-W', 'ignore', 'env/bin/quast.py', '--fast', '-t', '2', '-m', '500', '--ambiguity-usage', 'one', '-r', f'refs/{r}.fa', '-o', t + '/q', '-l', arm, c)
            run(P, 'scripts/metrics.py', t + '/m', f'{s}:{r}:{arm}'); ch = ch.result().split('\t')[1:]; qu.result()
        a = rows(t + '/m.asm.tsv')[0]; g = rows(t + '/m.genome.tsv')
        ind = [l.split('\t') for l in run(P, 'scripts/indels.py', f'refs/{r}.fa', t + '/ge500.fa', '10').splitlines()]
        ch = {k: num(v.rstrip('%\n')) for x in ch for k, v in [x.split('=') for x in x.split()]}
        q = list(csv.reader(open(t + '/q/transposed_report.tsv'), delimiter='\t')); q = {k: num(v) for k, v in zip(*q)}
    finally: shutil.rmtree(t)
    m = {'N50': q['N50'], 'NGA50': q.get('NGA50'), 'auNGA': q.get('auNGA'), 'largest alignment': q['Largest alignment'], 'contigs': q['# contigs'], 'genome %': q['Genome fraction (%)'], 'duplication ratio': q['Duplication ratio'],
         'misassemblies': q['# misassemblies'], 'local misassemblies': q['# local misassemblies'], 'chimeric contigs': ch['chimeric'], '% bp in chimeric': ch['bp_in_chimeric'],
         'indels>=10bp': len(ind), 'deleted bp': sum(int(x[3]) for x in ind if x[2] == 'D'), 'mismatches/100k': q['# mismatches per 100 kbp'], 'indels/100k': q['# indels per 100 kbp'],
         'kmer recall': float(a['recall']), 'false kmers': int(a['false_kmers']), 'strain switches': int(a['switches'])}
    for role in ('single', 'major', 'minor'):
        x = [(float(y['diag_recall']), int(y['diag_kmers'])) for y in g if y['role'] == role and int(y['diag_kmers'])]
        m[role + ' recall'] = round(sum(u * v for u, v in x) / sum(v for _, v in x), 6) if x else None
    commit = next((x['commit'] for x in rows('bin/ARMS.tsv') if x['arm'] == arm), None)
    o = {'set': s, 'arm': arm, 'commit': commit, 'key': key(s), 'contigs_digest': dg, 'metrics': m, 'chimera_kinds': {k: v for k, v in ch.items() if k in ('species', 'strain', 'replicon', 'relocation', 'inversion')}}
    os.makedirs(f'results/arms/{arm}', exist_ok=True); f = f'results/arms/{arm}/{s}.json'
    with open(f + '.tmp', 'w') as h: json.dump(o, h, indent=1); h.write('\n')
    os.replace(f + '.tmp', f)

if __name__ == '__main__':
    if sys.argv[1] == '--key': print(key(sys.argv[2]))
    elif sys.argv[1] == '--stale':  # sets of an arm without an up-to-date score
        for s in sys.argv[3:]:
            f = f'results/arms/{sys.argv[2]}/{s}.json'
            if not os.path.exists(f) or json.load(open(f))['key'] != key(s): print(s)
    else: score(*sys.argv[1:])
