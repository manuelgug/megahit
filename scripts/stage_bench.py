#!/usr/bin/env python3
"""stage_bench.py <base> <tip> [-s "sets"] [-t threads] [-r repeats] [--list]: what does each commit of base..tip gain?

MEGAHIT runs as a chain of stages. One assembly is made with the base revision and all its intermediate files are kept. Then every stage is
run again from those same files with the binary of each commit, so commits are compared on the same input, and only on the stages whose code
they touch (STAGES). For every command the versions run one after the other, in another order each time. Needs an idle computer.
Raw times are appended to results/stages.tsv and the table goes to results/reports/stages_<base>_<tip>.md. Output is written to memory (/dev/shm)."""
import argparse, collections, csv, filecmp, os, re, shutil, statistics as st, subprocess, sys, time
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E); REPO = os.environ.get('MEGAHIT_REPO', E + '/../megahit')
p = argparse.ArgumentParser(); p.add_argument('base'); p.add_argument('tip'); p.add_argument('-s', default='real3 ctl_ani99_r30_s1'); p.add_argument('-t', type=int, default=8); p.add_argument('-r', type=int, default=5)
p.add_argument('-f', action='store_true', help='run on a busy computer'); p.add_argument('--list', action='store_true', help='only show what would be measured'); a = p.parse_args()
ALL = ['buildlib', 'count', 'seq2sdbg', 'assemble', 'local', 'iterate']
STAGES = [('src/megahit', []), ('src/kmlib/kmbitvector', ['assemble']), ('src/sorting/kmer_counter', ['count']), ('src/sorting/seq_to_sdbg', ['seq2sdbg']), ('src/sorting/read_to_sdbg', []), ('src/sorting/', ['count', 'seq2sdbg']), ('src/assembly/', ['assemble']), ('src/main_assemble', ['assemble']),
          ('src/sdbg/', ['assemble', 'seq2sdbg']), ('src/localasm/', ['local']), ('src/idba/', ['local']), ('src/main_local', ['local']), ('src/iterate/', ['iterate']), ('src/main_iterate', ['iterate']), ('src/', ALL)]   # read2sdbg only runs with --kmin-1pass
def git(*c): return subprocess.run(['git', '-C', REPO, *c], check=True, capture_output=True, text=True).stdout.strip()
def touched(c):
    S = set()
    for f in git('diff-tree', '--no-commit-id', '--name-only', '-r', c).split('\n'): S |= set(next((s for q, s in STAGES if f.startswith(q)), []))
    return S
def build(c):
    b = f'bin/c_{c[:10]}/megahit_core'
    if os.path.exists(b): return b
    s = f'src/c_{c[:10]}'; o = s + '/build_eval'; os.makedirs(o, exist_ok=True); os.makedirs(os.path.dirname(b), exist_ok=True)
    subprocess.run(f'git -C "{REPO}" archive {c} | tar x -C {s} && cd {o} && cmake .. -DCMAKE_BUILD_TYPE=Release > cmake.log 2>&1 && make -j4 megahit_core > make.log 2>&1 && cd {E} && cp {s}/src/megahit {o}/megahit_core bin/c_{c[:10]}/', shell=True, check=True, executable='/bin/bash')
    for v in ('popcnt', 'no_hw_accel'):
        if not os.path.lexists(f'bin/c_{c[:10]}/megahit_core_{v}'): os.symlink('megahit_core', f'bin/c_{c[:10]}/megahit_core_{v}')
    return b
base = git('rev-parse', a.base + '^{commit}'); C = git('rev-list', '--reverse', '--first-parent', f'{base}..{a.tip}').split('\n'); names = {c: git('log', '-1', '--format=%s', c) for c in [base] + C}
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as ex: B = dict(zip([base] + C, ex.map(build, [base] + C)))
# stage -> versions in order. A commit with the same binary as its parent has nothing to measure
V = {s: [base] for s in ALL}; todo = []
prev = base
for c in C:
    same = filecmp.cmp(B[c], B[prev], shallow=False); S = set() if same else touched(c); todo.append((c, prev, S)); prev = c
    for s in S: V[s].append(c)
for c, _, S in todo: print(c[:9], names[c][:75], '->', ' '.join(s for s in ALL if s in S) or 'does not change a stage: not measured here')
if a.list: sys.exit()
load = float(open('/proc/loadavg').read().split()[0])
if load > 1 and not a.f: sys.exit(f'load average is {load}: wait, or use -f')
def commands(n):
    o = f'stage/{base[:10]}/{n}'
    if not os.path.exists(o + '/done'):
        shutil.rmtree(o, ignore_errors=True); os.makedirs(os.path.dirname(o), exist_ok=True)
        subprocess.run([os.path.dirname(B[base]) + '/megahit', '-1', f'reads/{n}_1.fq.gz', '-2', f'reads/{n}_2.fq.gz', '-t', str(a.t), '-m', '8e9', '--keep-tmp-files', '-o', o], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return [l.split(' - command ')[1].split() for l in open(o + '/log', errors='replace') if ' - command ' in l]
T = '/dev/shm/stage_bench'; run_id = time.strftime('%Y%m%d_%H%M%S'); R = []
def once(cmd, b):
    shutil.rmtree(T, ignore_errors=True); os.makedirs(T); cmd = list(cmd); cmd[0] = b
    for i, x in enumerate(cmd):
        if x in ('-o', '--output_prefix'): cmd[i + 1] = T + '/out'
        if x in ('-t', '--num_cpu_threads'): cmd[i + 1] = str(a.t)
    e = open(T + '/err', 'w'); t = time.perf_counter(); q = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=e); _, rc, u = os.wait4(q.pid, 0); w = time.perf_counter() - t
    if rc: sys.exit(f'FAILED {" ".join(cmd)}: {open(T + "/err").read()[-500:]}')
    return w, u.ru_utime + u.ru_stime, u.ru_maxrss
for n in a.s.split():
    L = commands(n)
    for r in range(a.r + 1):                        # round 0 warms up the page cache and is not used
        for i, cmd in enumerate(L):
            v = V.get(cmd[1], [])
            if len(v) < 2 or cmd[1] == 'buildlib': continue
            k = (r + i) % len(v)
            for c in (v[k:] + v[:k]) if r else v[:1]: x = once(cmd, B[c]); r and R.append((n, cmd[1], i, r, c, *x))
        print(f'{n}: round {r} of {a.r}', flush=True)
shutil.rmtree(T, ignore_errors=True)
f = 'results/stages.tsv'; new = not os.path.exists(f)
with open(f, 'a') as o:
    if new: o.write('run\tthreads\tset\tstage\tcommand\trep\tcommit\twall\tcpu\trss_kb\n')
    for n, s, i, r, c, w, u, m in R: o.write(f'{run_id}\t{a.t}\t{n}\t{s}\t{i}\t{r}\t{c[:10]}\t{w:.3f}\t{u:.3f}\t{m}\n')
S = collections.defaultdict(float); M = collections.defaultdict(int)
for n, s, i, r, c, w, u, m in R: S[n, s, c, r, 'wall'] += w; S[n, s, c, r, 'cpu'] += u; M[n, s, c] = max(M[n, s, c], m)
def cell(n, s, c, q, x):
    d = [100 * (S[n, s, c, r, x] / S[n, s, q, r, x] - 1) for r in range(1, a.r + 1)]; return f'{st.median(d):+.1f}% [{min(d):+.1f}, {max(d):+.1f}]'
o = [f'# Gain of each commit, {base[:9]}..{git("rev-parse", "--short", a.tip)}', '', f'{a.t} threads, {a.r} repeats, {time.strftime("%Y-%m-%d")}, {re.search("model name.*: (.*)", open("/proc/cpuinfo").read())[1]}. Every stage is summed over all k.', 'Change against the previous version that touched the stage: median of the repeats [lowest, highest]. Negative is faster. If the range includes 0, no gain is shown.', '',
     '| commit | stage | set | time before (s) | wall | CPU | peak memory (MB) |', '|---|---|---|---|---|---|---|']
def row(l, s, n, c, q): return f'| {l} | {s} | {n} | {st.median(S[n, s, q, r, "wall"] for r in range(1, a.r + 1)):.1f} | {cell(n, s, c, q, "wall")} | {cell(n, s, c, q, "cpu")} | {M[n, s, q] // 1024} -> {M[n, s, c] // 1024} |'
for c, _, Z in todo:
    for s in ALL:
        if s in Z and s != 'buildlib':
            q = V[s][V[s].index(c) - 1]; o += [row(f'{c[:9]} {names[c]}', s, n, c, q) for n in a.s.split()]
o += ['', '## All commits together', '', *o[5:7]] + [row('all', s, n, V[s][-1], base) for s in ALL if len(V[s]) > 1 and s != 'buildlib' for n in a.s.split()]
t = '\n'.join(o) + '\n'; os.makedirs('results/reports', exist_ok=True); r = f'results/reports/stages_{base[:9]}_{git("rev-parse", "--short=9", a.tip)}.md'; open(r, 'w').write(t); print(t); print(r)
