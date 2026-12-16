"""Erdos-Straus verification sieve (native 64-bit, bit-parallel, multi-core).

Candidates: n = r + k*G, r in wheel R (classes mod G = 24*5*7*...*29 not removed by the
filters whose modulus divides G/24), k in [k_lo, k_hi).

Stage 1: for each r, a bit array over k; each small filter modulus m (coprime to G) is a
         periodic bit pattern, AND-ed in 64 candidates at a time.
Stage 2: surviving bits: drop perfect squares (composite), then test the remaining filters
         one by one (table lookups on n mod m).
Output:  every candidate that is neither a square nor inside any filter class is written
         to the survivors file for exact treatment by resolve_survivors.py.

Every filter used is exhaustively certified by verify_filters.py, so a candidate removed
here has an explicit solution of 4/n = 1/x + 1/y + 1/z.

Usage: py -3 sieve.py <filters.npz> <N_limit> [--kchunk 65536] [--tag name] [--test]
"""
import sys, os, time, json, math
import numpy as np
from numba import njit, prange, get_num_threads

WHEEL_PRIMES = (5, 7, 11, 13, 17, 19, 23, 29)
G = 24
for _q in WHEEL_PRIMES:
    G *= _q


def load_filters(path):
    arr = np.load(path)["data"]
    S = {}
    for m, r in arr[:, :2].tolist():
        S.setdefault(m, set()).add(r)
    return S


def build_wheel(S, cache):
    if os.path.exists(cache):
        return np.load(cache)
    res = np.array([1], dtype=np.int64)  # residues n mod g
    g = 24
    for q in WHEEL_PRIMES:
        res = (res[None, :] + g * np.arange(q, dtype=np.int64)[:, None]).ravel()
        g *= q
        for m in sorted(S):
            if (g // 24) % m == 0 and m % q == 0:
                tab = np.zeros(m, dtype=bool)
                tab[list(S[m])] = True
                res = res[~tab[res % m]]
        print(f"  wheel mod {g}: {len(res)} classes", flush=True)
    res.sort()
    np.save(cache, res)
    return res


def build_tables(S, s1cap, s1max):
    wheel_m = G // 24
    s1, s2 = [], []
    for m in sorted(S):
        if wheel_m % m == 0:
            continue  # already used in the wheel
        if math.gcd(m, wheel_m) == 1 and m <= s1cap:
            s1.append(m)
        else:
            s2.append(m)
    # most productive stage-1 moduli first; overflow goes to stage 2
    s1.sort(key=lambda m: -len(S[m]) / m)
    s2 += s1[s1max:]
    s1 = s1[:s1max]
    s2.sort(key=lambda m: -len(S[m]) / m)
    # stage 1 masks: A[off + rho] bit i set <=> (rho + i*g) mod m not in S_m
    s1_mod = np.array(s1, dtype=np.int64)
    s1_g = np.array([G % m for m in s1], dtype=np.int64)
    s1_off = np.zeros(len(s1) + 1, dtype=np.int64)
    for j, m in enumerate(s1):
        s1_off[j + 1] = s1_off[j] + m
    s1_A = np.zeros(int(s1_off[-1]), dtype=np.uint64)
    for j, m in enumerate(s1):
        tab = np.zeros(m, dtype=bool)
        tab[list(S[m])] = True
        rho = np.arange(m, dtype=np.int64)[:, None]
        i = np.arange(64, dtype=np.int64)[None, :]
        alive = ~tab[(rho + i * (G % m)) % m]
        words = (alive.astype(np.uint64) << np.arange(64, dtype=np.uint64)[None, :]).sum(axis=1, dtype=np.uint64)
        s1_A[s1_off[j]:s1_off[j + 1]] = words
    s2_mod = np.array(s2, dtype=np.int64)
    s2_g = np.array([G % m for m in s2], dtype=np.int64)
    s2_off = np.zeros(len(s2) + 1, dtype=np.int64)
    for j, m in enumerate(s2):
        s2_off[j + 1] = s2_off[j] + m
    s2_tab = np.zeros(int(s2_off[-1]), dtype=np.uint8)
    for j, m in enumerate(s2):
        s2_tab[s2_off[j] + np.array(sorted(S[m]), dtype=np.int64)] = 1
    return s1_mod, s1_g, s1_off, s1_A, s2_mod, s2_g, s2_off, s2_tab


@njit(parallel=True, cache=True)
def run_chunk(R, k0, K, klim, Gu, Gf, s1_mod, s1_g, s1_off, s1_A,
              s2_mod, s2_g, s2_off, s2_tab, nblocks, cap, out_r, out_k, out_cnt, stats, s2_hits):
    """Process k in [k0, min(k0+K, klim)) for all r.  K multiple of 64."""
    nR = R.shape[0]
    Wn = K // 64
    n1 = s1_mod.shape[0]
    n2 = s2_mod.shape[0]
    ALL = np.uint64(0xFFFFFFFFFFFFFFFF)
    s2_m32 = s2_mod.astype(np.uint32)
    s2_g32 = s2_g.astype(np.uint32)
    assert K <= 65536
    ONE = np.uint64(1)
    for b in prange(nblocks):
        lo = nR * b // nblocks
        hi = nR * (b + 1) // nblocks
        alive = np.empty(Wn, dtype=np.uint64)
        base2 = np.empty(n2, dtype=np.uint32)
        cnt = 0
        st1 = 0
        sq = 0
        for idx in range(lo, hi):
            r = R[idx]
            for w in range(Wn):
                alive[w] = ALL
            for j in range(n1):
                m = s1_mod[j]
                g = s1_g[j]
                rho = (r % m + (k0 % m) * g) % m
                step = (64 * g) % m
                off = s1_off[j]
                for w in range(Wn):
                    alive[w] &= s1_A[off + rho]
                    rho += step
                    if rho >= m:
                        rho -= m
            have2 = False
            for w in range(Wn):
                word = alive[w]
                if word == 0:
                    continue
                if not have2:
                    for j in range(n2):
                        m = s2_mod[j]
                        base2[j] = (r % m + (k0 % m) * s2_g[j]) % m
                    have2 = True
                for i in range(64):
                    if (word >> np.uint64(i)) & ONE == 0:
                        continue
                    k = k0 + 64 * w + i
                    if k >= klim:
                        continue
                    st1 += 1
                    # perfect square test (exact: float estimate + wrapping 64-bit check)
                    nw = np.uint64(r) + np.uint64(k) * Gu
                    s = np.int64(math.sqrt(float(r) + float(k) * Gf))
                    issq = False
                    for ds in range(-2, 3):
                        sc = np.uint64(s + ds)
                        if sc * sc == nw:
                            issq = True
                    if issq:
                        sq += 1
                        continue
                    dead = False
                    ii = np.uint32(64 * w + i)
                    for j in range(n2):
                        res = (base2[j] + ii * s2_g32[j]) % s2_m32[j]
                        if s2_tab[s2_off[j] + np.int64(res)] != 0:
                            dead = True
                            s2_hits[b, j] += 1
                            break
                    if not dead:
                        if cnt < cap:
                            out_r[b, cnt] = r
                            out_k[b, cnt] = k
                        cnt += 1
        out_cnt[b] = cnt
        stats[b, 0] = st1
        stats[b, 1] = sq


def main():
    args = sys.argv[1:]
    fpath = args[0]
    N = int(float(args[1])) if "e" in args[1] else int(args[1])
    kchunk = 65536
    tag = "run"
    s1cap, s1max = 700, 48
    kstart = 0
    if "--kchunk" in args:
        kchunk = int(args[args.index("--kchunk") + 1])
    if "--tag" in args:
        tag = args[args.index("--tag") + 1]
    if "--s1max" in args:
        s1max = int(args[args.index("--s1max") + 1])
    if "--s1cap" in args:
        s1cap = int(args[args.index("--s1cap") + 1])
    if "--kstart" in args:
        kstart = int(args[args.index("--kstart") + 1])
    kmaxchunks = int(args[args.index("--maxchunks") + 1]) if "--maxchunks" in args else None
    kend = int(args[args.index("--kend") + 1]) if "--kend" in args else None  # stop before this k (multiple of kchunk)

    S = load_filters(fpath)
    base = os.path.splitext(os.path.basename(fpath))[0]
    R = build_wheel(S, f"wheel_{base}.npy")
    T = build_tables(S, s1cap, s1max)
    klim = N // G + 1  # covers every n <= N
    print(f"G = {G}, wheel classes = {len(R)}, k limit = {klim}, candidates = {len(R) * klim:.3e}")
    print(f"stage-1 moduli = {len(T[0])}, stage-2 moduli = {len(T[4])}, threads = {get_num_threads()}", flush=True)

    nblocks = 4 * get_num_threads()
    cap = int(args[args.index("--cap") + 1]) if "--cap" in args else 4096
    out_r = np.zeros((nblocks, cap), dtype=np.int64)
    out_k = np.zeros((nblocks, cap), dtype=np.int64)
    out_cnt = np.zeros(nblocks, dtype=np.int64)
    stats = np.zeros((nblocks, 2), dtype=np.int64)
    s2_hits = np.zeros((nblocks, len(T[4])), dtype=np.int64)

    prog = f"{tag}_progress.jsonl"
    surv = f"{tag}_survivors.txt"
    done = set()
    if os.path.exists(prog):
        for line in open(prog):
            try:
                done.add(json.loads(line)["k0"])
            except Exception:
                pass
    t0 = time.time()
    processed = 0
    k0 = kstart
    nch = 0
    kstop = klim if kend is None else min(klim, kend)
    assert kstart % kchunk == 0 and (kend is None or kend % kchunk == 0)
    while k0 < kstop:
        if k0 not in done:
            tc = time.time()
            run_chunk(R, k0, kchunk, klim, np.uint64(G), float(G), *T, nblocks, cap,
                      out_r, out_k, out_cnt, stats, s2_hits)
            if out_cnt.max() > cap:
                raise RuntimeError("survivor buffer overflow; raise cap")
            with open(surv, "a") as f:
                for b in range(nblocks):
                    for i in range(int(out_cnt[b])):
                        f.write(f"{int(out_r[b, i]) + int(out_k[b, i]) * G}\n")
                f.flush()
                os.fsync(f.fileno())
            kk = min(kchunk, klim - k0)
            rec = {"k0": k0, "K": kk, "cand": int(len(R)) * kk, "stage1_surv": int(stats[:, 0].sum()),
                   "squares": int(stats[:, 1].sum()), "survivors": int(out_cnt.sum()),
                   "sec": round(time.time() - tc, 2)}
            with open(prog, "a") as f:
                f.write(json.dumps(rec) + "\n")
                f.flush()
                os.fsync(f.fileno())
            processed += rec["cand"]
            nch += 1
            if nch <= 3 or nch % 20 == 0:
                el = time.time() - t0
                print(f"k0={k0} {rec}  rate={processed / el:.3e} cand/s  n reached {min((k0 + kk) * G, N):.4e}", flush=True)
            if kmaxchunks and nch >= kmaxchunks:
                break
        k0 += kchunk
    np.save(f"{tag}_s2hits.npy", np.vstack([T[4], s2_hits.sum(axis=0)]))
    print("done. elapsed", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
