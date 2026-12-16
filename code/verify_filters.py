"""Exhaustive, generator-independent check of a filter file.

For a filter (m, r, case, t, a, b) the certificate conditions depend only on
n mod P, P = 4*lcm(a,b)*t.  So it is enough to check every residue class of n modulo
lcm(24 m, P) that satisfies n = 1 (mod 24) and n = r (mod m); for one positive
representative of each class we build (x, y, z) and test 4xyz = n(xy+yz+zx) exactly.

Also prints the wheel table (classes left modulo 24*5*7*...): compare with Salez (2014):
2, 6, 34, 192, 1507, 13380, 147348.

Usage: py -3 verify_filters.py filters2_5000.npz
"""
import sys
from math import gcd
import numpy as np
from gen_filters2 import solve_with


def lcm(a, b):
    return a // gcd(a, b) * b


def crt(r1, m1, r2, m2):
    g = gcd(m1, m2)
    if (r2 - r1) % g:
        return None
    l = m1 // g * m2
    k = ((r2 - r1) // g * pow(m1 // g, -1, m2 // g)) % (m2 // g) if m2 // g > 1 else 0
    return (r1 + m1 * k) % l, l


def verify(arr):
    bad = 0
    checked = 0
    for (m, r, case, t, a, b) in arr.tolist():
        base = crt(1, 24, r, m)
        assert base is not None
        n0, M = base
        P = 4 * lcm(a, b) * t
        full = lcm(M, P)
        for j in range(full // M):
            n = n0 + M * j + full  # positive representative, > t
            checked += 1
            if solve_with(n, (case, t, a, b)) is None:
                bad += 1
                if bad < 10:
                    print("FAIL", (m, r, case, t, a, b), "n =", n)
                break
    return bad, checked


if __name__ == "__main__":
    arr = np.load(sys.argv[1])["data"]
    bad, checked = verify(arr)
    print(f"filters: {len(arr)}  residue classes checked: {checked}  failures: {bad}")
    moduli = sorted(set(arr[:, 0].tolist()))
    S = {}
    for m, r in arr[:, :2].tolist():
        S.setdefault(m, []).append(r)
    G = 24
    alive = np.ones(1, dtype=bool)
    for q in (5, 7, 11, 13, 17, 19, 23, 29):
        G *= q
        size = G // 24
        if size > 2 * 10**9:
            break
        alive = np.tile(alive, q)
        n = 1 + 24 * np.arange(size, dtype=np.int64)
        for m in moduli:
            if size % m == 0 and m % q == 0:
                tab = np.zeros(m, dtype=bool)
                tab[S[m]] = True
                alive &= ~tab[n % m]
        print(f"G = {G:>14}  remaining classes = {int(alive.sum())}", flush=True)
