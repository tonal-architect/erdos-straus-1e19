"""Random 10% cross-check sample for the Type II run above 10^18.

The Type II range 10^18..10^19 is chunks 590..5896 (chunk = 65536 k-values).  First pass:
  laptop  share: chunks  590..3773  (tag T2main)
  desktop share: chunks 3774..5896  (tag deskT2B)
Each machine re-runs a random sample of about 10% of the OTHER machine's chunks.  The sample
is stratified: the share is cut into consecutive strata of 80 chunks and one block of 8
consecutive chunks is drawn uniformly at random inside each stratum (a short last stratum
gets a proportionally shorter block).  The seed is fixed, so the list is reproducible and
was fixed before the sampled results existed.

Usage:
  py -3 run_T2_sample.py list  laptop|desktop        print the blocks drawn from that share
  py -3 run_T2_sample.py run   laptop|desktop <tag>  re-run them (resumable), tag e.g. deskT2S
Run `run laptop <tag>` ON THE DESKTOP and `run desktop <tag>` ON THE LAPTOP.
"""
import sys, random, subprocess

KCH = 65536
SHARES = {"laptop": (590, 3774), "desktop": (3774, 5897)}   # [first chunk, end chunk)
SEED = {"laptop": 2026121301, "desktop": 2026121302}
STRATUM, BLOCK = 80, 8
FILTERS = "filters2_T2_12000.npz"


def blocks(share):
    lo, hi = SHARES[share]
    rng = random.Random(SEED[share])
    out = []
    c = lo
    while c < hi:
        size = min(STRATUM, hi - c)
        b = max(1, round(size * BLOCK / STRATUM))
        start = c + rng.randrange(size - b + 1)
        out.append((start, start + b))
        c += size
    return out


if __name__ == "__main__":
    mode, share = sys.argv[1], sys.argv[2]
    bl = blocks(share)
    n = sum(b - a for a, b in bl)
    lo, hi = SHARES[share]
    print(f"{share} share: chunks {lo}..{hi - 1} ({hi - lo}); sample: {len(bl)} blocks, {n} chunks "
          f"({100.0 * n / (hi - lo):.2f}%)", flush=True)
    if mode == "list":
        for a, b in bl:
            print(f"chunks {a}..{b - 1}   --kstart {a * KCH} --kend {b * KCH}")
    elif mode == "run":
        tag = sys.argv[3]
        for a, b in bl:
            cmd = [sys.executable, "sieve.py", FILTERS, "1e19", "--tag", tag, "--kchunk", str(KCH),
                   "--cap", "400000", "--kstart", str(a * KCH), "--kend", str(b * KCH),
                   "--s1max", "96", "--s1cap", "1500"]
            print("block", a, b, flush=True)
            r = subprocess.run(cmd)
            if r.returncode != 0:
                print("SIEVE FAILED on block", a, b)
                sys.exit(1)
        print("SAMPLE RUN COMPLETE")
