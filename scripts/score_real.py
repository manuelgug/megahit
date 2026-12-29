#!/usr/bin/env python3
"""score_real.py <contigs.fa> <hifi.fq.gz> <out.json> [--threads 16] [--control 200]
Judges contigs of a real sample with HiFi reads of the same sample. The metrics are defined in REAL_DATA.md.
--control n   first joins the halves of 2n testable contigs at random into n false contigs, and reports how many are found."""
import argparse, json, random, re, subprocess, sys, collections
import numpy as np
END, LEFT, MINBREAK, MINQ, BIN = 200, 500, 3, 5, 100
p = argparse.ArgumentParser(); p.add_argument('contigs'); p.add_argument('hifi'); p.add_argument('out')
p.add_argument('--threads', type=int, default=16); p.add_argument('--control', type=int, default=0); p.add_argument('--minimap2', default='minimap2')
p.add_argument('--per-contig', help='also write name, length, testable bases and false joins of every contig to this file')
A = p.parse_args()

def fasta(f):
    n, s, O = None, [], {}
    for l in open(f):
        if l[0] == '>':
            if n: O[n] = ''.join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: O[n] = ''.join(s)
    return O

def auN(L): L = np.array(L, float); return float((L * L).sum() / L.sum()) if len(L) else 0
def N50(L):
    L = sorted(L, reverse=True); t = sum(L) / 2; c = 0
    for x in L:
        c += x
        if c >= t: return x
    return 0

CS = re.compile(r':(\d+)|\*[a-z][a-z]|\+([a-z]+)|-([a-z]+)')
def score(seqs, fa):
    names = list(seqs); L = {n: len(seqs[n]) for n in names}
    off = dict(zip(names, np.cumsum([0] + [L[n] for n in names])[:-1])); tot = sum(L.values())
    depth = np.zeros(tot + 1, np.int32); bad = np.zeros(tot + 1, np.int32); span = np.zeros(tot + 1, np.int32)
    breaks = collections.defaultdict(list); indel = collections.defaultdict(int); rec99 = rec999 = 0; reads = {}
    P = subprocess.Popen([A.minimap2, '-cx', 'map-hifi', '--cs', '--secondary=no', '-t', str(A.threads), fa, A.hifi], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for l in P.stdout:
        f = l.rstrip('\n').split('\t'); q, ql, qs, qe, st, t, tl, ts, te, mat, bl, mq = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[10]), int(f[11])
        o = off[t]; ident = mat / bl; rec99 += (qe - qs) * (ident >= .99); rec999 += (qe - qs) * (ident >= .999)
        depth[o + ts] += 1; depth[o + te] -= 1
        if te - ts > 2 * END: span[o + ts + END] += 1; span[o + te - END] -= 1
        if mq >= MINQ:
            left, right = (qs, ql - qe) if st == '+' else (ql - qe, qs)
            if left >= LEFT and ts >= END: breaks[t].append(ts)
            if right >= LEFT and tl - te >= END: breaks[t].append(te)
        pos = ts
        for m in CS.finditer(f[-1] if f[-1].startswith('cs:') else next(x for x in f if x.startswith('cs:Z:'))[0:], 5):
            if m[1]: pos += int(m[1])
            elif m[2]:
                if len(m[2]) >= 10: indel[t, pos // BIN, 1] += 1
            elif m[3]:
                n = len(m[3])
                if n >= 10: indel[t, pos // BIN, -1] += 1
                bad[o + pos:o + pos + n] += 1; pos += n
            else: bad[o + pos] += 1; pos += 1
    if P.wait(): sys.exit('minimap2 failed')
    depth = np.cumsum(depth)[:-1]; span = np.cumsum(span)[:-1]; bad = bad[:-1]
    inner = np.zeros(tot, bool)
    for n in names:
        if L[n] > 2 * END: inner[off[n] + END:off[n] + L[n] - END] = True
    test = int((inner & (depth >= 3)).sum()); cuts = collections.defaultdict(list)
    for t, b in breaks.items():
        b.sort(); i = 0
        while i < len(b):
            j = i
            while j + 1 < len(b) and b[j + 1] - b[i] <= BIN: j += 1
            k = j - i + 1; m = b[(i + j) // 2]
            if k >= MINBREAK and span[off[t] + min(m, L[t] - 1)] <= k / 10: cuts[t].append(m)
            i = j + 1
    big = sum(1 for (t, b, s), k in indel.items() if k >= 3 and k >= .8 * max(1, depth[off[t] + min(b * BIN + BIN // 2, L[t] - 1)]))
    d5 = depth >= 5; pieces = []
    for n in names:
        e = [0] + sorted(cuts.get(n, [])) + [L[n]]; pieces += [y - x for x, y in zip(e, e[1:]) if y > x]
    V = list(L.values()); nc = sum(map(len, cuts.values()))
    return dict(contigs=len(V), total=sum(V), N50=N50(V), auN=auN(V), largest=max(V), testable=test, false_joins=nc, false_joins_per_10Mb=nc / test * 1e7 if test else None,
                contigs_with_false_join=len(cuts), large_indels=big, large_indels_per_10Mb=big / test * 1e7 if test else None, wrong_bases_per_100kb=float((bad[d5] >= depth[d5]).sum() / max(1, d5.sum()) * 1e5),
                bases_depth5=int(d5.sum()), corrected_auN=auN(pieces), corrected_N50=N50(pieces), hifi_bases_99=rec99, hifi_bases_999=rec999), cuts, depth, off, L

seqs = {n: s for n, s in fasta(A.contigs).items() if len(s) >= 1000}
fa = A.out + '.ge1000.fa'; open(fa, 'w').writelines(f'>{n}\n{s}\n' for n, s in seqs.items())
R, cuts, depth, off, L = score(seqs, fa)
if A.per_contig:
    with open(A.per_contig, 'w') as o:
        for n in seqs: o.write(f'{n}\t{L[n]}\t{int((depth[off[n] + END:off[n] + L[n] - END] >= 3).sum())}\t{len(cuts.get(n, []))}\n')
if A.control:
    random.seed(1); ok = [n for n in seqs if n not in cuts and L[n] >= 5000 and depth[off[n] + 1000:off[n] + L[n] - 1000].min() >= 5]
    random.shuffle(ok); ok = ok[:2 * A.control]; C = {n: s for n, s in seqs.items() if n not in set(ok)}; true = {}
    for a, b in zip(ok[::2], ok[1::2]):
        x, y = seqs[a][:L[a] // 2], seqs[b][L[b] // 2:]; C['ctl_' + a] = x + y; true['ctl_' + a] = len(x)
        C['rest_a_' + a] = seqs[a][L[a] // 2:]; C['rest_b_' + b] = seqs[b][:L[b] // 2]
    open(fa, 'w').writelines(f'>{n}\n{s}\n' for n, s in C.items()); _, c2, *_ = score(C, fa)
    R['control'] = dict(joins=len(true), found=sum(any(abs(x - t) <= 200 for x in c2.get(n, [])) for n, t in true.items()), extra=sum(len(v) for n, v in c2.items() if n in true) - sum(any(abs(x - t) <= 200 for x in c2.get(n, [])) for n, t in true.items()))
subprocess.run(['rm', '-f', fa]); json.dump(R, open(A.out, 'w'), indent=1); print(json.dumps(R))
