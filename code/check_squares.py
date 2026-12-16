"""Independent check of the per-chunk "squares" and wheel bookkeeping of the sieve.

The sieve kernel (sieve.py) reports, for every chunk of k, how many candidates
n = r + k*G that passed stage 1 were perfect squares.  This script recomputes that
number a completely different way: it walks the integers s directly, and counts the
s whose square s*s
  - is 1 mod 24,
  - lies in no filter class whose modulus divides G/24 (i.e. is a wheel candidate),
  - lies in no filter class of a stage-1 modulus,
  - falls in the chunk (k = s*s // G in [k0, k0+K)).
It never builds the wheel, never uses bit masks and never looks at k-indexed residues,
so agreement on every chunk is evidence that the kernel visited exactly the candidates
it should have (a dropped or shifted block of candidates changes the count).

Usage: py -3 check_squares.py <filters.npz> <tag>_progress.jsonl [more progress files]
       [--s1cap 700] [--s1max 48]     (must match the sieve run; these are the defaults)
Exit code 0 and "SQUARES: ALL CHUNKS MATCH" on success.
"""
import sys, json, math, time
import numpy as np
from numba import njit, prange

WHEEL_PRIMES = (5, 7, 11, 13, 17, 19, 23, 29)
G = 24
for _q in WHEEL_PRIMES:
    G *= _q


@njit(parallel=True, cache=True)
def count(lo, hi, mods, offs, dead, out):
    for c in prange(lo.shape[0]):
        cnt = 0
        nm = mods.shape[0]
        for s in range(lo[c], hi[c] + 1):
            if s % 2 == 0 or s % 3 == 0:
                continue
            ok = True
            for j in range(nm):
                if dead[offs[j] + s % mods[j]] != 0:
                    ok = False
                    break
            if ok:
                cnt += 1
        out[c] = cnt


def main():
    args = sys.argv[1:]
    s1cap = int(args[args.index("--s1cap") + 1]) if "--s1cap" in args else 700
    s1max = int(args[args.index("--s1max") + 1]) if "--s1max" in args else 48
    fpath = args[0]
    progs = [a for a in args[1:] if a.endswith(".jsonl")]

    arr = np.load(fpath)["data"]
    S = {}
    for m, r in arr[:, :2].tolist():
        S.setdefault(int(m), set()).add(int(r))
    wheel_m = G // 24
    wheel_mods = [m for m in sorted(S) if wheel_m % m == 0]
    s1 = [m for m in sorted(S) if wheel_m % m != 0 and math.gcd(m, wheel_m) == 1 and m <= s1cap]
    s1.sort(key=lambda m: -len(S[m]) / m)
    s1 = s1[:s1max]
    use = wheel_mods + s1
    # dead-by-s tables: s mod m -> is s*s mod m a filtered residue
    use.sort(key=lambda m: m)
    offs = np.zeros(len(use) + 1, dtype=np.int64)
    for j, m in enumerate(use):
        offs[j + 1] = offs[j] + m
    dead = np.zeros(int(offs[-1]), dtype=np.uint8)
    for j, m in enumerate(use):
        for s in range(m):
            if (s * s) % m in S[m]:
                dead[offs[j] + s] = 1
    print(f"moduli used: {len(wheel_mods)} wheel + {len(s1)} stage-1", flush=True)

    recs = {}
    for p in progs:
        for line in open(p):
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            key = (d["k0"], d["K"])
            if key in recs and recs[key] != d["squares"]:
                print(f"CONFLICT between progress files at k0={d['k0']}")
                sys.exit(1)
            recs[key] = d["squares"]
    keys = sorted(recs)
    lo = np.zeros(len(keys), dtype=np.int64)
    hi = np.zeros(len(keys), dtype=np.int64)
    for i, (k0, K) in enumerate(keys):
        a = k0 * G                 # smallest n value in chunk is >= a + 1
        b = (k0 + K) * G - 1       # largest possible n in chunk
        s_lo = math.isqrt(a)
        if s_lo * s_lo < a or s_lo == 0:
            s_lo += 1
        lo[i] = s_lo
        hi[i] = math.isqrt(b)
    out = np.zeros(len(keys), dtype=np.int64)
    t0 = time.time()
    count(lo, hi, np.array(use, dtype=np.int64), offs, dead, out)
    bad = 0
    for i, key in enumerate(keys):
        if int(out[i]) != recs[key]:
            bad += 1
            if bad <= 20:
                print(f"MISMATCH k0={key[0]} K={key[1]}: sieve {recs[key]}, independent {int(out[i])}")
    print(f"chunks checked: {len(keys)}  total squares: {int(out.sum())}  mismatches: {bad}  [{time.time() - t0:.1f}s]")
    if bad:
        print("SQUARES: FAILED")
        sys.exit(1)
    print("SQUARES: ALL CHUNKS MATCH")


if __name__ == "__main__":
    main()
