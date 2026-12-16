"""Exact treatment of sieve survivors.

For each surviving n (not a square, in no filter class) produce a rigorous certificate:
  COMPOSITE n f        f is a nontrivial factor (4/n then follows from 4/f, f < n), or
  SOLUTION  n x y z    with 4xyz = n(xy+yz+zx) checked in exact integer arithmetic.
Primality tests are used only to choose which branch to try; neither certificate depends
on them.  Anything left over is written as UNRESOLVED (that would be a counterexample
candidate and gets investigated by hand).

Usage: py -3 resolve_survivors.py <tag>_survivors.txt
"""
import sys, time
from math import gcd
import gmpy2
from sympy import factorint


def small_factor(n, bound=100000):
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        if n % p == 0 and n != p:
            return p
    f = 53
    # n = 1 mod 24 so 2, 3 never divide
    while f <= bound and f * f <= n:
        if n % f == 0:
            return f
        f += 2
    return None


def rho(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        x = y = 2
        d = 1
        f = lambda v: (v * v + c) % n
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = gcd(abs(x - y), n)
        if d != n:
            return d
        c += 1


def divisors_from(fac):
    ds = [1]
    for p, e in fac.items():
        cur = list(ds)
        pe = 1
        for _ in range(e):
            pe *= p
            ds += [d * pe for d in cur]
    return ds


def find_solution(n, tmax=100000, type2=False):
    """Least shift t = 3 (mod 4) with divisors d1, d2 of n*x, t | d1 + d2.
    type2=True: only d1, d2 | x (a Type II solution: n divides y and z but not x)."""
    t = 3
    while t <= tmax:
        x = (n + t) // 4
        ds = divisors_from(factorint(x))
        N = n * x
        first = {}
        for d in ds:
            first.setdefault(d % t, d)
        if not type2:
            for d in ds:
                first.setdefault((n * d) % t, n * d)
        for r, d1 in first.items():
            d2 = first.get((-r) % t)
            if d2 is not None:
                y, ry = divmod(N * (d1 + d2), t * d1)
                z, rz = divmod(N * (d1 + d2), t * d2)
                if ry == 0 and rz == 0 and 4 * x * y * z == n * (x * y + y * z + z * x):
                    if type2 and not (x % n != 0 and y % n == 0 and z % n == 0):
                        continue
                    return t, x, y, z
        t += 4
    return None


TYPE2 = False


def work(n):
    f = small_factor(n)
    if f is None and not gmpy2.is_prime(n):
        f = rho(n)
    if f is not None:
        assert 1 < f < n and n % f == 0
        return ("COMPOSITE", n, f)
    sol = find_solution(n, type2=TYPE2)
    if sol is None:
        return ("UNRESOLVED", n)
    return ("SOLUTION", n) + sol


def init(t2):
    global TYPE2
    TYPE2 = t2


def main():
    from multiprocessing import Pool
    path = sys.argv[1]
    t2 = "--type2" in sys.argv
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 8
    ns = [int(l) for l in open(path) if l.strip()]
    ns = sorted(set(ns))
    out = open(path.replace("_survivors.txt", "_resolved.txt"), "w")
    ncomp = nsol = nun = 0
    maxt = (0, 0)
    hist = {}
    t0 = time.time()
    with Pool(procs, initializer=init, initargs=(t2,)) as pool:
        for res in pool.imap(work, ns, chunksize=2000):
            if res[0] == "COMPOSITE":
                out.write(f"COMPOSITE {res[1]} {res[2]}\n")
                ncomp += 1
            elif res[0] == "UNRESOLVED":
                out.write(f"UNRESOLVED {res[1]}\n")
                nun += 1
                print("UNRESOLVED", res[1], flush=True)
            else:
                _, n, t, x, y, z = res
                out.write(f"SOLUTION {n} {x} {y} {z}\n")
                nsol += 1
                hist[t] = hist.get(t, 0) + 1
                if t > maxt[0]:
                    maxt = (t, n)
    out.close()
    print(f"{'TYPE II mode. ' if t2 else ''}distinct survivors: {len(ns)}  composite: {ncomp}  solved primes: {nsol}  "
          f"unresolved: {nun}  largest shift t used: {maxt[0]} (n = {maxt[1]})  [{time.time() - t0:.1f}s]")
    print("shift histogram (t: count):", " ".join(f"{t}:{c}" for t, c in sorted(hist.items())))


if __name__ == "__main__":
    main()
