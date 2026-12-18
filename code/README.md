# Type II solutions of the Erdős–Straus equation for primes below 10^19

Michael Bushko · Version 1.1 · 18 December 2026

Start with paper.pdf. The source is in code/paper/. The all-types search independently confirms the conjecture up to 10^19. The main contribution is the stronger Type II requirement for primes.

What is claimed:

1. 4/n = 1/x + 1/y + 1/z has a solution in positive integers for every 2 ≤ n ≤ 10^19
   (Theorem 1 of the paper).
2. Every prime p < 10^19 has a Type II solution, one in which p divides y and z but not x
   (Theorem 2, the main result). The previously published bound was 10^13.

This is a verification up to a bound. It is not a proof of the conjecture.

Theorem 1 does not extend the verified range: an anonymous preprint posted in August 2026
(https://github.com/Attitude-Adjuster/erdos-strauss, file es_paper.pdf) reports a GPU
verification to 1.8446744065 × 10^19.
Theorem 1 confirms that result independently up to 10^19, with different software on
different hardware, and keeps an explicit certificate for every number the sieve does not
eliminate.

- Code: https://github.com/tonal-architect/erdos-straus-1e19
- Code and all data: https://doi.org/10.5281/zenodo.25268224 (Zenodo, all versions)

## Reconstruct the Zenodo download

If you already have the unpacked `code/` folder from GitHub, skip the join step.
For the Zenodo download, put `code.zip.001`, `code.zip.002` and `code.zip.003`
in the same folder. Open a terminal in that folder and run **one** of the
following commands. The parts must be joined in numerical order.

**Windows Command Prompt (cmd.exe)**

    copy /b code.zip.001+code.zip.002+code.zip.003 code.zip

**macOS or Linux**

    cat code.zip.001 code.zip.002 code.zip.003 > code.zip

Extract the resulting `code.zip` and the three archives `data-thm1.zip`,
`data-thm2.zip` and `data-other.zip` into the same folder. Merge the data
folders when prompted. You should see `code/` and `data/` side by side,
with `code/paper/paper.pdf` and `data/thm1/` directly beneath this root.

Keep the top-level `README.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`,
`MANIFEST.txt` and `SHA256SUMS.txt` in that folder. To verify the unpacked
files, run `sha256sum -c SHA256SUMS.txt` on Linux or
`shasum -a 256 -c SHA256SUMS.txt` on macOS. The checksums apply to the
unpacked files. Keep the three numbered parts until verification succeeds.

## Changes in 1.1

The paper distinguishes the two survivor counts and the extent of replication. The prediction caption now describes a prime-density approximation, with the numerical procedure documented in Section 6. The data, production sieve, filters, certificates and numerical table entries are unchanged. OpenAI Codex (GPT-6) checked the archived certificates and identities, sampled the sieve, corrected the table generator and revised the text.

To rebuild the four table and macro files from the archived summaries, run from the unpacked root with Python and NumPy. This command writes the generated TeX files in code/paper/.

    python code/paper/make_pw_tables.py 1000000000 10000000000 100000000000

The individual minima are recomputable with least_shift_all.py. They are not stored as one row per prime. The standalone PDF duplicates code/paper/paper.pdf. The manifest and checksum file cover the unpacked tree, excluding themselves and this duplicate. The original packaging utility build_release.py records the production workflow and is unnecessary for rebuilding the paper.

## Check it yourself

Everything below needs only Python 3 (no extra packages) and the files in `data/`.

**Every number the sieve could not eliminate has a valid certificate** (a factor, or an
exact solution):

    python code/verify_certs.py data/thm1/laptop/main_survivors.txt data/thm1/laptop/main_resolved.txt
    python code/verify_certs.py data/thm1/laptop/lapX_survivors.txt data/thm1/laptop/lapX_resolved.txt
    python code/verify_certs.py data/thm2/laptop/T2main_survivors.txt data/thm2/laptop/T2main_resolved.txt --type2
    python code/verify_certs.py data/thm2/desktop/deskT2B_survivors.txt data/thm2/desktop/deskT2B_resolved.txt --type2
    python code/verify_certs.py data/thm2/small_primes/T2small_survivors.txt data/thm2/small_primes/T2small_resolved.txt --type2

Each prints `CERTIFICATES: ALL VALID`. `verify_certs.py` is about 80 lines, uses only
built-in integers, and shares no code with the rest.

**The whole range was covered, with no gap** (run inside the folder holding the files):

    python code/compare_runs.py coverage 1e19 main lapX          (thm1/laptop)
    python code/compare_runs.py coverage 1e19 T2main deskT2B     (copy both into one folder)

**Two machines agree** (per-chunk counts and survivor lists):

    python code/compare_runs.py compare main deskX
    python code/compare_runs.py compare lapX deskB
    python code/compare_runs.py compare T2main deskT2        (Type II up to 10^18, all 590 chunks)
    python code/compare_runs.py compare T2main deskT2S       (Type II above 10^18, desktop's 10% sample)
    python code/compare_runs.py compare lapT2S deskT2B       (Type II above 10^18, laptop's 10% sample)

(copy the files being compared into one folder first). Each prints `COMPARE: IDENTICAL`.
Two certificate files that the desktop also produced, for the upper half of Theorem 1 and for
the Type II repeat up to 10^18, are byte-identical to the laptop's and are not duplicated.

The remaining checks need numpy and numba (and sympy, gmpy2 for the resolver):

| Command | What it establishes |
|---|---|
| `verify_filters.py <filters.npz>` | every modular identity (filter) is valid, by exhaustive check |
| `check_wheel.py <filters.npz> <wheel.npy>` | the sieve's starting table, rebuilt independently |
| `test_sieve.py`, `test_sieve_survivors.py` | compiled sieve equals a slow exact reference |
| `check_squares.py` | per-chunk square counts, recomputed by a different method |
| `sieve.py ... --kstart K --kend K+65536` | rerun any single chunk (about 30 s on a 24-core machine) |

## Commands of the production runs

Run inside `code/`. All runs are resumable: the same command continues where it stopped. A
chunk's output does not depend on `--kstart`/`--kend` or on where a run was interrupted.

| Tag | Machine | Command |
|---|---|---|
| `main` | laptop | `sieve.py filters2_5100.npz 1e19 --tag main --kchunk 65536 --cap 200000 --kend 212533248` (done in two pieces: up to 10^18 first, then the rest) |
| `lapX`, `deskB` | laptop, desktop | `sieve.py filters2_5100.npz 1e19 --tag TAG --kchunk 65536 --cap 200000 --kstart 212533248` |
| `deskX` | desktop | `sieve.py filters2_5100.npz 1e19 --tag deskX --kchunk 65536 --cap 200000 --kend 212533248` |
| `T2main` | laptop | `run_T2_1e18.cmd` (up to 10^18), then `run_T2_part2.cmd` (chunks 590-3773) |
| `deskT2B` | desktop | `sieve.py filters2_T2_12000.npz 1e19 --tag deskT2B --kchunk 65536 --cap 400000 --kstart 247332864 --s1max 96 --s1cap 1500` |
| `deskT2` | desktop | `sieve.py filters2_T2_12000.npz 1e19 --tag deskT2 --kchunk 65536 --cap 400000 --kend 38666240 --s1max 96 --s1cap 1500` |
| `lapT2S` | laptop | `run_T2_sample.py run desktop lapT2S` |
| `deskT2S` | desktop | `run_T2_sample.py run laptop deskT2S` |

After each sieve run: `resolve_survivors.py TAG_survivors.txt --procs 20` (with `--type2` for
the Type II runs), then the checks above. Small primes: `small_primes_T2.py
filters2_T2_12000.npz`, then the resolver. Section 6: `least_shift_all.py 1e11`, then
`paper/make_pw_tables.py 1000000000 10000000000 100000000000`.

## Layout

    code/                 programs, the two filter files, the paper source and PDF
    data/thm1/            all-types run: per-chunk records, survivors, certificates
    data/thm2/            Type II run, the 10% cross-check samples, the repeat to 10^18, small primes
    data/least_shift/     histograms, records and selected exceptional cases through 10^11 (Section 6)
    data/wheels/          wheel tables (rebuildable from the filter files)
    data/logs/            logs of every run and check, per machine
    LICENSE               MIT, for the code
    LICENSE-CC-BY-4.0.txt CC BY 4.0, for the data and the paper
    SHA256SUMS.txt        checksums of every file here
    MANIFEST.txt          sizes

File formats: `*_progress.jsonl` has one JSON record per chunk of 65,536 values of k
(candidates n = r + k·G, G = 25,878,772,920): first k, candidates, candidates left after
stage 1, perfect squares, survivors. `*_survivors.txt` has one n per line.
`*_resolved.txt` has `COMPOSITE n f` (f divides n) or `SOLUTION n x y z`.

## Hardware and software

Laptop: Intel Core Ultra 9 275HX (24 threads). Desktop: Intel Core i9-13900K (32 threads).
Python 3.12, numba 0.68, numpy 2.5, sympy 1.14, gmpy2 2.3. Neither machine has ECC memory;
see the paper, Section 4, for what was run twice and what was sampled.

## Research motivation and use of AI

Michael Bushko sought out open problems in which AI-assisted searches might reveal mathematical patterns that had escaped notice. He selected the Erdős–Straus conjecture to explore this possibility in number theory. The focus here is on patterns in how a prime divides the denominators of a three-term unit fraction expansion.

Claude (Anthropic) wrote the original software and manuscript under the author’s direction. OpenAI Codex (GPT-6) checked the mathematical identities and published certificates, sampled the sieve and revised the paper and table generator. This additional check did not repeat the full search. The prediction in Section 6 has not been reviewed by an outside mathematician. The author takes responsibility for the content.

## License

Copyright (c) 2026 Michael Bushko.

| What | License | File |
|---|---|---|
| Code: everything in `code/` except `code/paper/`, including the two filter files | MIT | `LICENSE` |
| Data: everything in `data/` | CC BY 4.0 | `LICENSE-CC-BY-4.0.txt` |
| Paper: the text, tables and PDF in `code/paper/` (its script `make_pw_tables.py` is MIT) | CC BY 4.0 | `LICENSE-CC-BY-4.0.txt` |

Please cite Michael Bushko, “Type II solutions of the Erdős–Straus equation for primes below 10^19”, version 1.1, 2026, with the DOI of the version used.
