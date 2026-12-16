"""Kernel-vs-reference test on windows that are known to CONTAIN survivors.

test_sieve.py uses random wheel residues, where survivors are so rare that the expected
count per window is ~0; it therefore says little about whether the kernel could wrongly
discard a number.  This test picks k-windows of a finished run, takes the wheel residues
of every survivor that run reported there plus random residues, and requires the kernel's
survivor set to equal the slow exact reference on all of them.

Usage: py -3 test_sieve_survivors.py <filters.npz> <tag>_survivors.txt [--s1cap 700] [--s1max 48]
"""
import sys, os
from math import isqrt
import numpy as np
import sieve
from numba import get_num_threads

args = sys.argv[1:]
fpath, spath = args[0], args[1]
s1cap = int(args[args.index("--s1cap") + 1]) if "--s1cap" in args else 700
s1max = int(args[args.index("--s1max") + 1]) if "--s1max" in args else 48
S = sieve.load_filters(fpath)
base = os.path.splitext(os.path.basename(fpath))[0]
Rfull = sieve.build_wheel(S, f"wheel_{base}.npy")
T = sieve.build_tables(S, s1cap, s1max)
G = sieve.G
mods = [m for m in sorted(S) if (G // 24) % m != 0]
tabs = {}
for m in mods:
    t = np.zeros(m, dtype=bool)
    t[list(S[m])] = True
    tabs[m] = t

K = 4096
surv = []
with open(spath) as f:
    for line in f:
        line = line.strip()
        if line:
            surv.append(int(line.split()[0]))
kmax = max(surv) // G
kmin = (min(surv) // G // 65536) * 65536          # start of the first chunk of this run
span = kmax - kmin
windows = [kmin, ((kmin + span // 3) // K) * K, ((kmin + 2 * span // 3) // K) * K, (kmax // K - 1) * K]
rng = np.random.default_rng(11)
Rset = set(Rfull.tolist())
ok = True
total = 0
for k0 in windows:
    here = [n for n in surv if k0 <= n // G < k0 + K]
    rs = {n % G for n in here}
    assert rs <= Rset
    extra = rng.choice(len(Rfull), size=3000, replace=False)
    R = np.array(sorted(rs | {int(Rfull[i]) for i in extra}), dtype=Rfull.dtype)
    R = np.ascontiguousarray(R)
    nblocks = 4 * get_num_threads()
    cap = 200000
    out_r = np.zeros((nblocks, cap), dtype=np.int64)
    out_k = np.zeros((nblocks, cap), dtype=np.int64)
    out_cnt = np.zeros(nblocks, dtype=np.int64)
    stats = np.zeros((nblocks, 2), dtype=np.int64)
    hits = np.zeros((nblocks, len(T[4])), dtype=np.int64)
    sieve.run_chunk(R, k0, K, k0 + K, np.uint64(G), float(G), *T, nblocks, cap,
                    out_r, out_k, out_cnt, stats, hits)
    got = set()
    for b in range(nblocks):
        for i in range(int(out_cnt[b])):
            got.add(int(out_r[b, i]) + int(out_k[b, i]) * G)
    alive = np.ones((len(R), K), dtype=bool)
    ks = np.arange(k0, k0 + K, dtype=np.int64)
    Rl = R.astype(np.int64)
    for m in mods:
        res = (Rl[:, None] % m + (ks[None, :] % m) * (G % m)) % m
        alive &= ~tabs[m][res]
    want = set()
    for i, j in zip(*np.nonzero(alive)):
        n = int(R[i]) + (k0 + int(j)) * G
        s = isqrt(n)
        if s * s != n:
            want.add(n)
    same = got == want
    covers = set(here) <= want
    ok &= same and covers and len(here) > 0
    total += len(want)
    print(f"k0={k0}: residues={len(R)} candidates={len(R) * K} run's survivors in window={len(here)} "
          f"reference={len(want)} kernel={len(got)} match={same} run's survivors all in reference={covers}",
          flush=True)
print(f"total reference survivors exercised: {total}")
print("ALL MATCH" if ok else "MISMATCH")
