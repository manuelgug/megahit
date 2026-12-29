# CPU and wall of `assemble` per commit of pr/assembly, 1 thread, same input files; waits until the CPU is cool before each command
import glob, os, re, resource, statistics as st, subprocess, sys, time, hashlib
S, W = sys.argv[1:]; Z = [os.path.dirname(f) + '/temp' for f in glob.glob('/sys/class/thermal/thermal_zone*/type') if 'x86_pkg' in open(f).read()][0]
TH = '/sys/devices/system/cpu/cpu0/thermal_throttle/package_throttle_total_time_ms'
A = {'upstream': 'bin/master3/megahit_core', '+1 out-degree': S + '/core_a', '+2 paths once': S + '/core_b', '+3 tips by node': S + '/core_c', '+4 chunks': 'bin/p2/megahit_core'}
def cool():
    t = time.time()
    while int(open(Z).read()) > 64000 and time.time() - t < 90: time.sleep(1)
out = open(W + '/pr2_commits.tsv', 'a')
for n in ('ctl_ani99_r30_s1', 'real3'):
    D = f'{S}/base_{n}'
    if not os.path.exists(D + '/done'):
        cool(); subprocess.run([S + '/cool.sh', 'bin/master3/megahit', '-1', f'reads/{n}_1.fq.gz', '-2', f'reads/{n}_2.fq.gz', '-t', '2', '-m', '8e9', '--keep-tmp-files', '-o', D], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    L = [l.split(' - command ')[1].split() for l in open(D + '/log') if ' - command ' in l and ' assemble ' in l]; names = list(A); T = {}
    print(n, len(L), 'assemble commands', flush=True)
    for r in range(3):
        for i, c in enumerate(L):
            k = (r + i) % len(A)
            for a in names[k:] + names[:k]:
                x = c[:]; x[0] = A[a]; o = '/dev/shm/pr2_out'; x[x.index('-o') + 1] = o; x[x.index('-t') + 1] = '1'; cool(); h = int(open(TH).read())
                u0 = resource.getrusage(resource.RUSAGE_CHILDREN); t = time.time(); subprocess.run(x, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); w = time.time() - t; u1 = resource.getrusage(resource.RUSAGE_CHILDREN)
                cpu = u1.ru_utime + u1.ru_stime - u0.ru_utime - u0.ru_stime; h = int(open(TH).read()) - h; T.setdefault((a, i), []).append((w, cpu)); print(n, a, r, i, f'{w:.3f}', f'{cpu:.3f}', h, sep='\t', file=out, flush=True)
                for f in glob.glob(o + '*'): os.remove(f)
    b = None
    for a in names:
        w, c = (sum(st.median(v[j] for v in T[a, i]) for i in range(len(L))) for j in (0, 1)); b = b or (w, c); print(f'{n:18} {a:16} wall {w:7.2f} ({w/b[0]-1:+.1%})  cpu {c:7.2f} ({c/b[1]-1:+.1%})', flush=True)
