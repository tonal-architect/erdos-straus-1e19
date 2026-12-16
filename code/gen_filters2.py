"""Filter generator v2 for the Erdos-Straus equation, n = 1 (mod 24).

x = (n + t)/4, t = 3 (mod 4), N = n*x.  If d1, d2 | N and t | d1 + d2 then
  y = N (d1+d2)/(t d1), z = N (d1+d2)/(t d2)  solve 4/n = 1/x + 1/y + 1/z.

Certificate (case, t, a, b) with a | x and b | x required, and
  case 1: d1 = a,   d2 = b
  case 2: d1 = a,   d2 = n b
  case 3: d1 = a,   d2 = x / b
  case 4: d1 = a,   d2 = n x / b
  case 5: d1 = n a, d2 = x / b
A filter (m, r, cert): every n = 1 (mod 24), n = r (mod m) satisfies the cert conditions.
The generator is heuristic about WHICH filters it finds; correctness of each filter is
established separately and exhaustively by verify_filters.py.

Usage: py -3 gen_filters2.py 5000 [--type2]   (--type2: only certificates with d1, d2 | x)
"""
import sys
from math import gcd
import numpy as np


def lcm(a, b):
    return a // gcd(a, b) * b


def strip23(v):
    w = 1
    while v % 2 == 0:
        v //= 2
        w *= 2
    while v % 3 == 0:
        v //= 3
        w *= 3
    return v, w


def generate(Mcap, quad_tcap=None, verbose=True, cases=(1, 2, 3, 4, 5)):
    LIM = 6 * Mcap
    divs = [[] for _ in range(2 * LIM + 1)]
    for d in range(1, 2 * LIM + 1):
        for k in range(d, 2 * LIM + 1, d):
            divs[k].append(d)
    found = {}

    def add_class(n0, Q, cert):
        """n = n0 (mod Q) is covered by cert.  Record if it is a full class mod m | Q."""
        if cert[0] not in cases:
            return
        m, w = strip23(Q)
        if m > Mcap or m < 5:
            return
        if 24 % w != 0 or (n0 - 1) % w != 0:
            return
        key = (m, n0 % m)
        if key not in found:
            found[key] = cert

    def lin(alpha, beta, t):
        g = gcd(alpha % t, t)
        if beta % g:
            return None
        P = t // g
        if P == 1:
            return 0, 1
        return (beta // g) * pow((alpha // g) % P, -1, P) % P, P

    for Lp in range(1, Mcap + 1):
        if Lp % 2 == 0 or Lp % 3 == 0:
            continue
        tlim = max(64, (12 * Mcap) // Lp)
        qlim = max(32, (3 * Mcap) // Lp) if quad_tcap is None else quad_tcap
        for c in (1, 2, 3, 6):
            L = c * Lp
            dl = divs[L]
            for a in dl:
                for b in dl:
                    if lcm(a, b) != L:
                        continue
                    ap = L // b
                    if a <= b:
                        for t in divs[a + b]:
                            if t % 4 == 3:
                                add_class((-t) % (4 * L), 4 * L, (1, t, a, b))
                    k5 = 4 * a * b + 1
                    for t in range(3, tlim + 1, 4):
                        # case 2: a + 4 L b u = 0 (mod t)
                        s = lin(4 * L * b, -a, t)
                        if s:
                            add_class((4 * L * s[0] - t) % (4 * L * s[1]), 4 * L * s[1], (2, t, a, b))
                        # case 3: a + a' u = 0
                        s = lin(ap, -a, t)
                        if s:
                            add_class((4 * L * s[0] - t) % (4 * L * s[1]), 4 * L * s[1], (3, t, a, b))
                        # case 5: (4ab+1) a' u = 0
                        s = lin(k5 * ap, 0, t)
                        if s:
                            add_class((4 * L * s[0] - t) % (4 * L * s[1]), 4 * L * s[1], (5, t, a, b))
                        # case 4: a + 4 b a'^2 u^2 = 0 (mod t)
                        if t <= qlim:
                            coef = (4 * b * ap * ap) % t
                            for u in range(t):
                                if (a + coef * u * u) % t == 0:
                                    add_class((4 * L * u - t) % (4 * L * t), 4 * L * t, (4, t, a, b))
        if verbose and Lp % 500 == 1:
            print("  L' =", Lp, "filters so far:", len(found), flush=True)
    return found


def cert_divisors(n, cert):
    case, t, a, b = cert
    x = (n + t) // 4
    if (n + t) % 4 or x % a or x % b:
        return None
    if case == 1:
        d1, d2 = a, b
    elif case == 2:
        d1, d2 = a, n * b
    elif case == 3:
        d1, d2 = a, x // b
    elif case == 4:
        d1, d2 = a, n * x // b
    else:
        d1, d2 = n * a, x // b
    if (d1 + d2) % t:
        return None
    return x, d1, d2


def solve_with(n, cert):
    r = cert_divisors(n, cert)
    if r is None:
        return None
    x, d1, d2 = r
    t = cert[1]
    N = n * x
    y, ry = divmod(N * (d1 + d2), t * d1)
    z, rz = divmod(N * (d1 + d2), t * d2)
    if ry or rz or 4 * x * y * z != n * (x * y + y * z + z * x):
        return None
    return x, y, z


if __name__ == "__main__":
    Mcap = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    t2 = "--type2" in sys.argv
    found = generate(Mcap, cases=(1, 3)) if t2 else generate(Mcap)
    keys = sorted(found)
    arr = np.array([(m, r) + found[(m, r)] for (m, r) in keys], dtype=np.int64)
    np.savez_compressed(f"filters2_T2_{Mcap}.npz" if t2 else f"filters2_{Mcap}.npz", data=arr)
    print("filters:", len(keys), "distinct moduli:", len(set(k[0] for k in keys)))
    for m in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        if m <= Mcap:
            print(f"S_{m} =", sorted(r for (mm, r) in keys if mm == m))
