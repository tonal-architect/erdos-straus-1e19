"""Assemble the public record into release/ (rerunnable; copies only files that changed).

release/code   -> the GitHub repository (small files only)
release/data   -> goes to Zenodo together with a copy of release/code
Writes release/SHA256SUMS.txt and release/MANIFEST.txt and lists anything still missing.

Usage: py -3 build_release.py
"""
import os, shutil, hashlib, sys

ROOT = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(ROOT, "release")
FD = "FromDesktop-2026-12-14"
FF = "FromDesktop-final"          # last desktop batch, 2026-12-15 (deskT2S, deskT2)

CODE = ["sieve.py", "gen_filters2.py", "verify_filters.py", "resolve_survivors.py", "verify_certs.py",
        "check_squares.py", "check_wheel.py", "compare_runs.py", "test_sieve.py", "test_sieve_survivors.py",
        "run_T2_sample.py", "small_primes_T2.py", "least_shift_all.py", "build_release.py",
        "filters2_5100.npz", "filters2_T2_12000.npz", "run_T2_1e18.cmd", "run_T2_part2.cmd"]
PAPER = ["paper/paper.tex", "paper/sec_pw.tex", "paper/pw_macros.tex", "paper/tab_records.tex",
         "paper/tab_pred.tex", "paper/tab_tail.tex", "paper/make_pw_tables.py", "paper/paper.pdf"]

# (source, destination under release/data, required)
DATA = [
    # Theorem 1: all solution types, n <= 10^19
    ("main_progress.jsonl", "thm1/laptop/main_progress.jsonl", True),
    ("main_survivors.txt", "thm1/laptop/main_survivors.txt", True),
    ("main_resolved.txt", "thm1/laptop/main_resolved.txt", True),
    ("lapX_progress.jsonl", "thm1/laptop/lapX_progress.jsonl", True),
    ("lapX_survivors.txt", "thm1/laptop/lapX_survivors.txt", True),
    ("lapX_resolved.txt", "thm1/laptop/lapX_resolved.txt", True),
    (f"{FD}/deskX_progress.jsonl", "thm1/desktop/deskX_progress.jsonl", True),
    ("DesktopSieve/deskB_progress.jsonl", "thm1/desktop/deskB_progress.jsonl", True),
    (f"{FD}/deskX_survivors.txt", "thm1/desktop/deskX_survivors.txt", True),
    ("DesktopSieve/deskB_survivors.txt", "thm1/desktop/deskB_survivors.txt", True),
    # Theorem 2: Type II
    ("T2main_progress.jsonl", "thm2/laptop/T2main_progress.jsonl", True),
    ("T2main_survivors.txt", "thm2/laptop/T2main_survivors.txt", True),
    ("T2main_resolved.txt", "thm2/laptop/T2main_resolved.txt", True),
    (f"{FD}/deskT2B_progress.jsonl", "thm2/desktop/deskT2B_progress.jsonl", True),
    (f"{FD}/deskT2B_survivors.txt", "thm2/desktop/deskT2B_survivors.txt", True),
    (f"{FD}/deskT2B_resolved.txt", "thm2/desktop/deskT2B_resolved.txt", True),
    ("lapT2S_progress.jsonl", "thm2/samples/lapT2S_progress.jsonl", True),
    ("lapT2S_survivors.txt", "thm2/samples/lapT2S_survivors.txt", True),
    ("deskT2S_progress.jsonl", "thm2/samples/deskT2S_progress.jsonl", True),
    ("deskT2S_survivors.txt", "thm2/samples/deskT2S_survivors.txt", True),
    ("deskT2_progress.jsonl", "thm2/repeat_to_1e18/deskT2_progress.jsonl", True),
    ("deskT2_survivors.txt", "thm2/repeat_to_1e18/deskT2_survivors.txt", True),
    ("T2small_survivors.txt", "thm2/small_primes/T2small_survivors.txt", True),
    ("T2small_resolved.txt", "thm2/small_primes/T2small_resolved.txt", True),
    # Section 6
    ("least_shift_1000000000.txt", "least_shift/least_shift_1000000000.txt", True),
    ("least_shift_10000000000.txt", "least_shift/least_shift_10000000000.txt", True),
    ("least_shift_100000000000.txt", "least_shift/least_shift_100000000000.txt", True),
    # wheel tables (can be rebuilt from the filter files; check_wheel.py does so)
    ("wheel_filters2_5100.npy", "wheels/wheel_filters2_5100.npy", True),
    ("wheel_filters2_T2_12000.npy", "wheels/wheel_filters2_T2_12000.npy", True),
]
LOGS = ["verify_5100.log", "verify_T2_12000.log", "check_wheel.log", "main_part1.log", "main_part2.log",
        "main_resolve2.log", "lapX.log", "lapX_resolve.log", "main_test_survivors.log", "lapX_test_survivors.log",
        "T2main.log", "T2main_part2.log", "T2main_chain.log", "T2main_test_sieve.log", "T2main_test_survivors.log",
        "T2main_resolve2.log", "lapT2S.log", "T2small.log", "least_shift_1e11.log",
        f"{FD}/verify_5100_desktop.log", f"{FD}/test_sieve_desktop.log", f"{FD}/d16.log", f"{FD}/deskX.log",
        f"{FD}/check_squares_deskX.log", f"{FD}/verify_T2_12000_desktop.log", f"{FD}/test_sieve_T2_desktop.log",
        f"{FD}/deskT2B.log", f"{FD}/deskT2B_resolve.log", f"{FD}/check_squares_deskT2B.log",
        f"{FD}/verify_certs_deskT2B.log", f"{FD}/SHA256SUMS.txt", "DesktopSieve/deskB_resolve.log",
        f"{FF}/deskT2S.log", f"{FF}/deskT2.log", f"{FF}/deskT2_resolve.log", f"{FF}/coverage_deskT2.log",
        f"{FF}/check_squares_deskT2.log", f"{FF}/verify_certs_deskT2.log", f"{FF}/SHA256SUMS.txt",
        "compare_T2main_deskT2S.log", "compare_T2main_deskT2.log"]


def find(src):
    for cand in (src, os.path.join(FD, src), os.path.join(FF, src)):
        if os.path.exists(os.path.join(ROOT, cand)):
            return os.path.join(ROOT, cand)
    return None


def put(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst) and os.path.getsize(dst) == os.path.getsize(src) and \
            os.path.getmtime(dst) >= os.path.getmtime(src):
        return
    shutil.copy2(src, dst)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


missing = []
for f in CODE:
    s = find(f)
    put(s, os.path.join(REL, "code", f)) if s else missing.append(f)
for f in PAPER:
    s = find(f)
    put(s, os.path.join(REL, "code", f)) if s else missing.append(f)
for src, dst, req in DATA:
    s = find(src)
    if s:
        put(s, os.path.join(REL, "data", dst))
    elif req:
        missing.append(src)
for f in LOGS:
    s = find(f)
    if s:
        sub = "desktop" if (FD in f or FF in f or "DesktopSieve" in f) else "laptop"
        name = os.path.basename(f)
        if name == "SHA256SUMS.txt":
            name = "SHA256SUMS_desktop_transfer_2.txt" if FF in f else "SHA256SUMS_desktop_transfer.txt"
        put(s, os.path.join(REL, "data", "logs", sub, name))
    else:
        missing.append(f)
for extra in ("README-RELEASE.md",):
    s = find(extra)
    put(s, os.path.join(REL, "README.md")) if s else missing.append(extra)
    if s:
        put(s, os.path.join(REL, "code", "README.md"))

for lic in ("LICENSE", "LICENSE-CC-BY-4.0.txt"):      # both roots: Zenodo record and GitHub repository
    s = find(lic)
    if s:
        put(s, os.path.join(REL, lic))
        put(s, os.path.join(REL, "code", lic))
    else:
        missing.append(lic)

rows = []
for d, _, fs in os.walk(REL):
    for f in sorted(fs):
        if f in ("SHA256SUMS.txt", "MANIFEST.txt"):
            continue
        p = os.path.join(d, f)
        rows.append((os.path.relpath(p, REL).replace("\\", "/"), os.path.getsize(p), sha(p)))
rows.sort()
with open(os.path.join(REL, "SHA256SUMS.txt"), "w", newline="\n") as f:
    for name, size, h in rows:
        f.write(f"{h}  {name}\n")
with open(os.path.join(REL, "MANIFEST.txt"), "w", newline="\n") as f:
    for name, size, h in rows:
        f.write(f"{size:>14,}  {name}\n")
    f.write(f"\n{len(rows)} files, {sum(r[1] for r in rows):,} bytes\n")
print(f"{len(rows)} files, {sum(r[1] for r in rows) / 1e9:.2f} GB in release/")
print("STILL MISSING:" if missing else "nothing missing")
for m in missing:
    print("  ", m)
