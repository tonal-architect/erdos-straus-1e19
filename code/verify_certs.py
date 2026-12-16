"""Standalone certificate checker.  Shares no code with the rest of the pipeline and
uses only Python's built-in integers (no numpy, numba, sympy or gmpy2).

Input:  <tag>_survivors.txt  (one n per line, as written by the sieve)
        <tag>_resolved.txt   (one certificate per line, as written by the resolver)
Checks: every survivor n has exactly one certificate, and each certificate is valid:
          COMPOSITE n f       1 < f < n and f divides n
          SOLUTION n x y z    x, y, z > 0 and 4*x*y*z == n*(x*y + y*z + z*x)
        any UNRESOLVED line, malformed line, missing or extra n is a failure.
With --type2 each solution must also be of Type II: n divides y and z but not x.

Usage: py -3 verify_certs.py <tag>_survivors.txt <tag>_resolved.txt [--type2]
Exit code 0 and "CERTIFICATES: ALL VALID" on success.
"""
import sys


def main():
    surv_path, res_path = sys.argv[1], sys.argv[2]
    type2 = "--type2" in sys.argv
    need = set()
    with open(surv_path) as f:
        for line in f:
            line = line.strip()
            if line:
                need.add(int(line))
    seen = set()
    bad = 0
    ncomp = nsol = 0

    def fail(msg):
        nonlocal bad
        bad += 1
        if bad <= 20:
            print("FAIL:", msg)

    with open(res_path) as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            kind = p[0]
            try:
                vals = [int(v) for v in p[1:]]
            except ValueError:
                fail("malformed line: " + line.strip())
                continue
            if kind == "COMPOSITE" and len(vals) == 2:
                n, fct = vals
                if not (1 < fct < n and n % fct == 0):
                    fail(f"bad factor for {n}")
                ncomp += 1
            elif kind == "SOLUTION" and len(vals) == 4:
                n, x, y, z = vals
                if not (x > 0 and y > 0 and z > 0 and 4 * x * y * z == n * (x * y + y * z + z * x)):
                    fail(f"bad solution for {n}")
                if type2 and not (x % n != 0 and y % n == 0 and z % n == 0):
                    fail(f"solution for {n} is not Type II")
                nsol += 1
            else:
                fail("unresolved or malformed line: " + line.strip())
                continue
            if n in seen:
                fail(f"duplicate certificate for {n}")
            seen.add(n)
    missing = need - seen
    extra = seen - need
    if missing:
        fail(f"{len(missing)} survivors have no certificate, e.g. {min(missing)}")
    if extra:
        fail(f"{len(extra)} certificates are for numbers not in the survivor file, e.g. {min(extra)}")
    print(f"survivors: {len(need)}  certificates: {len(seen)}  composite: {ncomp}  solutions: {nsol}  failures: {bad}")
    if bad:
        print("CERTIFICATES: FAILED")
        sys.exit(1)
    print("CERTIFICATES: ALL VALID" + (" (Type II)" if type2 else ""))


if __name__ == "__main__":
    main()
