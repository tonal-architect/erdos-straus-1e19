"""Cross-machine comparison and coverage audit.  Pure Python, no third-party modules.

compare:  py -3 compare_runs.py compare <tagA> <tagB>
    For every chunk (k0, K) present in BOTH <tagA>_progress.jsonl and <tagB>_progress.jsonl
    the counts cand / stage1_surv / squares / survivors must be identical, and the survivor
    numbers falling in the common chunks must be the same set.  Two runs of the same range
    on two different machines agreeing here is the guard against silent hardware errors.

coverage: py -3 compare_runs.py coverage <N> <tag1> [<tag2> ...]
    The union of the chunks of the given tags must cover k = 0 .. N//G with no gap, so that
    every n <= N congruent to 1 mod 24 was examined.  Prints the bound actually covered.
"""
import sys, json

G = 24 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29
FIELDS = ("cand", "stage1_surv", "squares", "survivors")


def load_prog(tag):
    recs = {}
    for line in open(f"{tag}_progress.jsonl"):
        line = line.strip()
        if not line:
            continue
        d = json.loads(line)
        key = (d["k0"], d["K"])
        if key in recs and any(recs[key][f] != d[f] for f in FIELDS):
            print(f"INTERNAL CONFLICT in {tag} at k0={d['k0']}")
            sys.exit(1)
        recs[key] = d
    return recs


def load_surv(tag):
    s = set()
    for line in open(f"{tag}_survivors.txt"):
        line = line.strip()
        if line:
            s.add(int(line))
    return s


def compare(a, b):
    pa, pb = load_prog(a), load_prog(b)
    common = sorted(set(pa) & set(pb))
    if not common:
        print("no common chunks")
        sys.exit(1)
    bad = 0
    for key in common:
        for f in FIELDS:
            if pa[key][f] != pb[key][f]:
                bad += 1
                if bad <= 20:
                    print(f"COUNT MISMATCH k0={key[0]} {f}: {a}={pa[key][f]} {b}={pb[key][f]}")
    starts = {k0: K for k0, K in common}
    import bisect
    ks = sorted(starts)

    def in_common(n):
        k = n // G
        i = bisect.bisect_right(ks, k) - 1
        return i >= 0 and k < ks[i] + starts[ks[i]]

    sa = {n for n in load_surv(a) if in_common(n)}
    sb = {n for n in load_surv(b) if in_common(n)}
    expect = sum(pa[key]["survivors"] for key in common)
    if sa != sb:
        bad += 1
        print(f"SURVIVOR SETS DIFFER: only in {a}: {len(sa - sb)}, only in {b}: {len(sb - sa)}")
    if len(sa) != expect:
        bad += 1
        print(f"survivor file of {a} has {len(sa)} numbers in the common chunks, progress file says {expect}")
    print(f"common chunks: {len(common)}  (k {common[0][0]} .. {common[-1][0] + common[-1][1]})  "
          f"survivors compared: {len(sa)}  problems: {bad}")
    if bad:
        print("COMPARE: FAILED")
        sys.exit(1)
    print("COMPARE: IDENTICAL")


def coverage(N, tags):
    recs = {}
    for t in tags:
        recs.update(load_prog(t))
    klim = N // G + 1
    k = 0
    for k0, K in sorted(recs):
        if k0 > k:
            break
        k = max(k, k0 + K)
    covered_n = k * G  # every n < k*G was examined
    print(f"chunks: {len(recs)}  contiguous from k=0 to k={k}  -> every n < {covered_n} ({covered_n:.6e}) examined")
    print(f"total candidates: {sum(d['cand'] for d in recs.values())}  squares: {sum(d['squares'] for d in recs.values())}"
          f"  survivors: {sum(d['survivors'] for d in recs.values())}")
    if k < klim:
        print(f"COVERAGE: INCOMPLETE for N = {N} (need k up to {klim}; first gap at k = {k})")
        sys.exit(1)
    print(f"COVERAGE: COMPLETE for N = {N}")


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "coverage":
        a = sys.argv[2]
        coverage(int(float(a)) if "e" in a else int(a), sys.argv[3:])
    else:
        print(__doc__)
