"""Exact least shifts for EVERY prime p = 1 (mod 24) up to B (not only sieve survivors).

For each such prime: tII(p) = least t = 3 (mod 4) such that x = (p+t)/4 has divisors
d1, d2 with t | d1 + d2 giving a Type II solution, and tany(p) = least t for which
Lemma 1 gives any solution (divisors of p*x).  Uses resolve_survivors.find_solution.

Output: least_shift_<B>.txt with the histogram of both quantities, the running records
(primes where a new maximum occurs), and the maximum over dyadic-style ranges.

Usage: py -3 least_shift_all.py 1e9 [--procs 20]
"""
import sys, time
import numpy as np


def prime_segments(B):
    """Yield arrays of the primes p = 1 (mod 24), p <= B, in increasing order."""
    lim = int(B ** 0.5) + 1
    sv = np.ones(lim + 1, dtype=bool)
    sv[:2] = False
    for i in range(2, int(lim ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    small = np.nonzero(sv)[0]
    small = small[small > 3].tolist()
    inv24 = [pow(24, -1, q) for q in small]
    SEG = 24 * 4_000_000
    for lo in range(1, B + 1, SEG):
        n = np.arange(lo, min(B, lo + SEG - 24) + 1, 24, dtype=np.int64)   # n = 1 mod 24
        alive = np.ones(len(n), dtype=bool)
        hi = int(n[-1])
        for q, iv in zip(small, inv24):
            if q * q > hi:
                break
            j0 = (-lo * iv) % q
            alive[j0::q] = False
            if lo <= q <= hi and (q - lo) % 24 == 0:
                alive[(q - lo) // 24] = True
        if lo == 1:
            alive[0] = False
        yield n[alive]


def divisors(x):
    from sympy import factorint
    ds = [1]
    for q, e in factorint(x).items():
        cur = list(ds)
        qe = 1
        for _ in range(e):
            qe *= q
            ds += [d * qe for d in cur]
    return ds


def work(p, tmax=200000):
    """(p, tany, tII, tI): least shifts t = 3 (mod 4), x = (p+t)/4, with
    Type II: d1, d2 | x,  t | d1 + d2;   Type I: d1, d2 | x,  t | d1 + p*d2.
    Every solution of 4/p has a denominator x prime to p and arises this way."""
    tI = tII = 0
    t = 3
    while t <= tmax and (tI == 0 or tII == 0):
        if t % p:
            A = {d % t for d in divisors((p + t) // 4)}
            if tII == 0 and any(((-r) % t) in A for r in A):
                tII = t
            if tI == 0:
                pm = p % t
                if any(((-pm * r) % t) in A for r in A):
                    tI = t
        t += 4
    return p, min(v for v in (tI, tII) if v), tII, tI


if __name__ == "__main__":
    from multiprocessing import Pool
    B = int(float(sys.argv[1]))
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 20
    t0 = time.time()
    h1, h2, h3 = {}, {}, {}
    rec1, rec2, rec3 = [], [], []
    m1 = m2 = m3 = 0
    noI, big = [], []
    dec = {}                       # decade -> [max tany, max tII, max tI, count]
    typeI_needed = 0               # primes whose least any-type shift is below the Type II one
    total = 0
    nseg = 0
    with Pool(procs) as pool:
        for seg in prime_segments(B):
            ps = seg.tolist()
            total += len(ps)
            nseg += 1
            for p, a, b, c in pool.map(work, ps, chunksize=max(1, len(ps) // (4 * procs))):
                h1[a] = h1.get(a, 0) + 1
                h2[b] = h2.get(b, 0) + 1
                h3[c] = h3.get(c, 0) + 1
                d = dec.setdefault(len(str(p)) - 1, [0, 0, 0, 0])
                d[0] = max(d[0], a); d[1] = max(d[1], b); d[2] = max(d[2], c); d[3] += 1
                if c == 0 or b == 0:
                    noI.append(p)
                if a < b:
                    typeI_needed += 1
                if a >= 83 or b >= 123 or c >= 111:
                    big.append((p, a, b, c))
                if a > m1:
                    m1 = a; rec1.append((p, a))
                if b > m2:
                    m2 = b; rec2.append((p, b))
                if c > m3:
                    m3 = c; rec3.append((p, c))
            if nseg % 200 == 0:
                print(f"reached {int(seg[-1])}  primes {total}  [{time.time() - t0:.0f}s]", flush=True)
    with open(f"least_shift_{B}.txt", "w") as f:
        f.write(f"B = {B}  primes = 1 (mod 24): {total}  seconds: {time.time() - t0:.1f}\n")
        f.write(f"primes with tany < tII: {typeI_needed}\n")
        f.write("histogram tany: " + " ".join(f"{t}:{c}" for t, c in sorted(h1.items())) + "\n")
        f.write("histogram tII:  " + " ".join(f"{t}:{c}" for t, c in sorted(h2.items())) + "\n")
        f.write("histogram tI:   " + " ".join(f"{t}:{c}" for t, c in sorted(h3.items())) + "\n")
        f.write("records tany (p, t): " + " ".join(f"({p},{t})" for p, t in rec1) + "\n")
        f.write("records tII  (p, t): " + " ".join(f"({p},{t})" for p, t in rec2) + "\n")
        f.write("records tI   (p, t): " + " ".join(f"({p},{t})" for p, t in rec3) + "\n")
        f.write("per decade [10^d, 10^(d+1)): d: max tany, max tII, max tI, primes: "
                + " ".join(f"{d}:{v}" for d, v in sorted(dec.items())) + "\n")
        f.write(f"primes with a missing Type I or Type II shift up to 200000: {noI[:50]} (count {len(noI)})\n")
        f.write("primes with tany>=83 or tII>=123 or tI>=111 (p, tany, tII, tI): " + " ".join(str(v) for v in big) + "\n")
    print(open(f"least_shift_{B}.txt").read())
