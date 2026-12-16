"""Cross-check the compiled sieve kernel against a slow, obvious reference.

For a slice of the wheel and several k-windows (near 0, near 10^19, and beyond 2^64 near
10^20) compute with exact Python integers the set of candidates n = r + k*G that are
 - not perfect squares, and
 - in no filter class (any modulus not already inside the wheel),
and require that it equals the kernel's survivor set exactly.

Usage: py -3 test_sieve.py filters2_5100.npz
"""
import sys, os
from math import isqrt
import numpy as np
import sieve
from numba import get_num_threads

fpath = sys.argv[1]
S = sieve.load_filters(fpath)
base = os.path.splitext(os.path.basename(fpath))[0]
Rfull = sieve.build_wheel(S, f"wheel_{base}.npy")
T = sieve.build_tables(S, 700, 48)
G = sieve.G
mods = [m for m in sorted(S) if (G // 24) % m != 0]
tabs = {}
for m in mods:
    t = np.zeros(m, dtype=bool)
    t[list(S[m])] = True
    tabs[m] = t

rng = np.random.default_rng(7)
ok = True
for (k0, K) in ((0, 128), (386_417_000, 128), (3_864_170_000, 128), (4_100_000_000, 64)):
    sel = np.sort(rng.choice(len(Rfull), size=30000, replace=False))
    R = np.ascontiguousarray(Rfull[sel])
    nblocks = 4 * get_num_threads()
    cap = 200000
    out_r = np.zeros((nblocks, cap), dtype=np.int64)
    out_k = np.zeros((nblocks, cap), dtype=np.int64)
    out_cnt = np.zeros(nblocks, dtype=np.int64)
    stats = np.zeros((nblocks, 2), dtype=np.int64)
    hits = np.zeros((nblocks, len(T[4])), dtype=np.int64)
    klim = k0 + K
    sieve.run_chunk(R, k0, K, klim, np.uint64(G), float(G), *T, nblocks, cap,
                    out_r, out_k, out_cnt, stats, hits)
    got = set()
    for b in range(nblocks):
        for i in range(int(out_cnt[b])):
            got.add(int(out_r[b, i]) + int(out_k[b, i]) * G)
    # reference
    alive = np.ones((len(R), K), dtype=bool)
    ks = np.arange(k0, k0 + K, dtype=np.int64)
    s1set = set(T[0].tolist())
    alive1 = np.ones((len(R), K), dtype=bool)   # after stage-1 moduli only
    for m in mods:
        res = (R[:, None] % m + (ks[None, :] % m) * (G % m)) % m
        alive &= ~tabs[m][res]
        if m in s1set:
            alive1 &= ~tabs[m][res]
    want = set()
    nsq = 0
    for i, j in zip(*np.nonzero(alive1)):       # kernel counts squares at this point
        n = int(R[i]) + (k0 + int(j)) * G
        s = isqrt(n)
        if s * s == n:
            nsq += 1
    for i, j in zip(*np.nonzero(alive)):
        n = int(R[i]) + (k0 + int(j)) * G
        s = isqrt(n)
        if s * s != n:
            want.add(n)
    same = got == want
    ok &= same and nsq == int(stats[:, 1].sum())
    print(f"k0={k0}: candidates={len(R) * K} reference survivors={len(want)} kernel survivors={len(got)} "
          f"squares ref/kernel={nsq}/{int(stats[:, 1].sum())}  match={same}", flush=True)
print("ALL MATCH" if ok else "MISMATCH")
