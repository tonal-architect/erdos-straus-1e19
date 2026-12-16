"""Type II solutions for the primes the sieve argument does not cover.

(a) Primes p not = 1 (mod 24): closed-form Type II solutions, checked exactly for every
    such prime up to B.
      p = 2:               (1, 2, 2)
      p = 3 (mod 4):       x = (p+1)/4,  y = z = 2px
      p = 5 (mod 8):       x = (p+3)/4,  y = px,          z = px/2
      p = 17 (mod 24):     x = (p+3)/4,  y = px(x+1)/3,   z = p(x+1)/3
(b) Primes p = 1 (mod 24), p <= B: a filter with shift t yields a Type II solution only when
    p does not divide t, so primes up to the largest shift in the filter file are not covered
    by the sieve argument.  They are written to T2small_survivors.txt to be solved directly
    (resolve_survivors.py --type2) and checked (verify_certs.py --type2).

Usage: py -3 small_primes_T2.py <type-II filters.npz> [B=10000000]
"""
import sys
import numpy as np

B = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10_000_000
arr = np.load(sys.argv[1])["data"]
tmax = int(arr[:, 3].max())
cases = sorted(set(arr[:, 2].tolist()))
print(f"filters: {len(arr)}  cases present: {cases}  largest shift t: {tmax}  largest modulus: {int(arr[:, 0].max())}")
assert cases == [1, 3] or set(cases) <= {1, 3}, "not a Type-II-only filter file"
assert B > tmax, "B must exceed the largest shift"

sv = np.ones(B + 1, dtype=bool)
sv[:2] = False
for i in range(2, int(B ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
primes = np.nonzero(sv)[0].tolist()


def ok(p, x, y, z):
    return (x > 0 and y > 0 and z > 0 and 4 * x * y * z == p * (x * y + y * z + z * x)
            and x % p != 0 and y % p == 0 and z % p == 0)


bad = 0
counts = {"p=2": 0, "3 mod 4": 0, "5 mod 8": 0, "17 mod 24": 0, "1 mod 24": 0}
hard = []
for p in primes:
    if p == 2:
        sol = (1, 2, 2); counts["p=2"] += 1
    elif p % 4 == 3:
        x = (p + 1) // 4
        sol = (x, 2 * p * x, 2 * p * x); counts["3 mod 4"] += 1
    elif p % 8 == 5:
        x = (p + 3) // 4
        sol = (x, p * x, p * x // 2); counts["5 mod 8"] += 1
    elif p % 24 == 17:
        x = (p + 3) // 4
        sol = (x, p * x * (x + 1) // 3, p * (x + 1) // 3); counts["17 mod 24"] += 1
    else:
        assert p % 24 == 1
        hard.append(p); counts["1 mod 24"] += 1
        continue
    if not ok(p, *sol):
        bad += 1
        print("IDENTITY FAILS for p =", p)
print(f"primes up to {B}: {len(primes)}  by class: {counts}  identity failures: {bad}")
with open("T2small_survivors.txt", "w") as f:
    for p in hard:
        f.write(f"{p}\n")
print(f"wrote {len(hard)} primes = 1 (mod 24) to T2small_survivors.txt")
print("IDENTITIES: ALL VALID" if bad == 0 else "IDENTITIES: FAILED")
