"""Independent recomputation of the wheel used by sieve.py.

The sieve only ever looks at candidates n = r + k*G with r in the cached wheel file.  The
other tests take that file as given, so this script rebuilds the set from the filter file
alone, by direct enumeration, and requires equality:

  wheel = { r in [0, G) : r = 1 (mod 24), and for every filter (m, s, ...) with
            m | G/24 we have r != s (mod m) }

It does not import sieve.py.  Usage: py -3 check_wheel.py <filters.npz> <wheel.npy>
"""
import sys
import numpy as np

G = 24 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29
arr = np.load(sys.argv[1])["data"]
S = {}
for m, r in arr[:, :2].tolist():
    S.setdefault(m, set()).add(r)
mods = sorted(m for m in S if (G // 24) % m == 0)
tabs = []
for m in mods:
    t = np.zeros(m, dtype=bool)
    t[list(S[m])] = True
    tabs.append((m, t))
size = G // 24
STEP = 20_000_000
out = []
for j0 in range(0, size, STEP):
    j = np.arange(j0, min(size, j0 + STEP), dtype=np.int64)
    n = 1 + 24 * j
    alive = np.ones(len(j), dtype=bool)
    for m, t in tabs:
        alive &= ~t[n % m]
    out.append(n[alive])
mine = np.sort(np.concatenate(out))
cached = np.sort(np.load(sys.argv[2]).astype(np.int64).ravel())
print(f"wheel moduli (dividing G/24): {len(mods)}  recomputed classes: {len(mine)}  cached classes: {len(cached)}")
if len(mine) == len(cached) and bool(np.array_equal(mine, cached)):
    print("WHEEL: IDENTICAL")
else:
    print("WHEEL: DIFFERENT")
    sys.exit(1)
