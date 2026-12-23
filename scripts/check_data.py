#!/usr/bin/env python3
"""check_data.py [--write] [sets...]: compare reads and references with setup/data.tsv (default: all sets).
Reads are compared by their bases only: names and compression depend on where and how they were downloaded.
A file that was already checked and has not changed since is not read again (cache in logs/data_checked.json)."""
import csv, hashlib, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(E); arg = sys.argv[1:]; W = '--write' in arg; want = [x for x in arg if x != '--write']
T = [r for r in csv.DictReader(open('setup/sets.tsv'), delimiter='\t') if not want or r['set'] in want]; F = sorted({f for r in T for f in (f'reads/{r["set"]}_1.fq.gz', f'reads/{r["set"]}_2.fq.gz', f'refs/{r["ref"]}.fa', f'refs/{r["ref"]}.tsv')})
C = 'logs/data_checked.json'; cache = json.load(open(C)) if os.path.exists(C) else {}
def md5(f):
    st = os.stat(f); k = [st.st_size, st.st_mtime_ns]
    if cache.get(f, [0])[0] == k: return cache[f][1]
    if f.endswith('.gz'): r = subprocess.run(['bash', '-o', 'pipefail', '-c', '{ if command -v igzip >/dev/null; then igzip -dc "$1"; else gzip -dc "$1"; fi; } | awk "NR%4==2" | md5sum', '_', f], check=True, capture_output=True, text=True).stdout.split()[0]
    else: r = hashlib.md5(open(f, 'rb').read()).hexdigest()
    cache[f] = [k, r]; return r
miss = [f for f in F if not os.path.exists(f)]
if miss: print('missing:', *miss); sys.exit(1)
with ThreadPoolExecutor(min(8, os.cpu_count() // 2 or 1)) as ex: R = dict(zip(F, ex.map(md5, F)))
os.makedirs('logs', exist_ok=True); json.dump(cache, open(C, 'w'))
if W: open('setup/data.tsv', 'w').write('file\tmd5\n' + ''.join(f'{f}\t{R[f]}\n' for f in F)); print(f'wrote {len(F)} checksums'); sys.exit()
D = {r['file']: r['md5'] for r in csv.DictReader(open('setup/data.tsv'), delimiter='\t')}; bad = [f for f in F if D.get(f) != R[f]]
print('data differ:' if bad else f'data ok: {len(F)} files', *bad); sys.exit(bool(bad))
