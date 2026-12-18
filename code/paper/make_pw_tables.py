"""Build the tables and macros of Section 'Least shifts' from least_shift_<B>.txt files.
Run this script after extracting code/ and data/ side by side.
Arguments: 1000000000 10000000000 100000000000. The last bound is the headline bound."""
import sys, re, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent.parent / "data" / "least_shift"

def load(B):
    d = {}
    for line in open(DATA / f"least_shift_{B}.txt"):
        k, _, v = line.partition(":")
        d[k.strip()] = v.strip()
    head = open(DATA / f"least_shift_{B}.txt").readline()
    out = {"n": int(re.search(r"mod 24\): (\d+)", head).group(1))}
    for key, name in (("histogram tany", "hany"), ("histogram tII", "hII"), ("histogram tI", "hI")):
        out[name] = {int(a): int(b) for a, b in re.findall(r"(\d+):(\d+)", d[key])}
    for key, name in (("records tany (p, t)", "rany"), ("records tII  (p, t)", "rII"), ("records tI   (p, t)", "rI")):
        out[name] = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),(\d+)\)", d[key])]
    out["diff"] = int(d["primes with tany < tII"])
    return out

def fmt(v):
    return f"{v:,}".replace(",", "{,}")

def pow10(B):
    return f"$10^{{{len(str(B)) - 1}}}$"

Bs = [int(a) for a in sys.argv[1:]]
D = {B: load(B) for B in Bs}
B = Bs[-1]; top = D[B]
mI, mII, mA = max(top["hI"]), max(top["hII"]), max(top["hany"])
pA = [p for p, t in top["rany"] if t == mA][0]
with open(HERE / "pw_macros.tex", "w") as f:
    f.write(f"\\newcommand{{\\BOUND}}{{{pow10(B)}}}\n\\newcommand{{\\NPRIMES}}{{${fmt(top['n'])}$}}\n")
    f.write(f"\\newcommand{{\\MAXI}}{{{mI}}}\n\\newcommand{{\\MAXII}}{{{mII}}}\n\\newcommand{{\\MAXANY}}{{{mA}}}\n")
    f.write(f"\\newcommand{{\\NDIFF}}{{${fmt(top['diff'])}$}}\n\\newcommand{{\\PDIFF}}{{${100.0 * top['diff'] / top['n']:.2f}\\%$}}\n")
    cnt = top["hany"][mA]
    f.write("\\newcommand{\\RECNOTE}{" + (f"Equality holds only for $p = {fmt(pA)}$." if cnt == 1
            else f"Equality holds for {cnt} primes, the least being $p = {fmt(pA)}$.") + "}\n")

# records table: Type II and Type I records side by side
r2, r1 = top["rII"], top["rI"]
rows = max(len(r2), len(r1))
with open(HERE / "tab_records.tex", "w") as f:
    f.write("\\begin{table}[h]\n\\caption{Record values of the least Type~II shift (left) and the least Type~I "
            f"shift (right) over all primes $p \\equiv 1 \\pmod{{24}}$, $p <$ {pow10(B)}.}}\\label{{tab:rec}}\n"
            "\\begin{tabular}{rrr@{\\qquad\\qquad}rr}\n\\toprule\n"
            "$p$ & $t_{\\mathrm{II}}(p)$ & $t_{\\mathrm{II}}/\\log^2 p$ & $p$ & $t_{\\mathrm{I}}(p)$\\\\\n\\midrule\n")
    for i in range(rows):
        a = f"{fmt(r2[i][0])} & {r2[i][1]} & {r2[i][1] / math.log(r2[i][0]) ** 2:.2f}" if i < len(r2) else " & & "
        b = f"{fmt(r1[i][0])} & {r1[i][1]}" if i < len(r1) else " & "
        f.write(a + " & " + b + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

# prediction for t = 3
Y = 2 * 10 ** 8
sv = np.ones(Y + 1, dtype=bool); sv[:2] = False
for i in range(2, int(Y ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
pr = np.nonzero(sv)[0]
q = pr[(pr % 3 == 2) & (pr >= 5)].astype(np.float64)
cum = np.cumsum(np.log1p(-1.0 / (q - 1)))
def P(X):
    if X <= Y:
        return math.exp(cum[np.searchsorted(q, X, side="right") - 1])
    return math.exp(cum[-1]) * math.sqrt(math.log(Y) / math.log(X))
c = 2 * math.exp(0.5772156649015329 / 2) / math.sqrt(math.pi)
def avg(a, b, n=4000):
    us = np.linspace(math.log(a), math.log(b), n); num = den = 0.0
    for u in us:
        p = math.exp(u); w = p / u
        num += w * c * P(p / 4); den += w
    return num / den
fail = {b: D[b]["n"] - D[b]["hII"][3] for b in Bs}
with open(HERE / "tab_pred.tex", "w") as f:
    f.write("\\begin{table}[h]\n\\caption{Proportion of primes $p \\equiv 1 \\pmod{24}$ with "
            "$t_{\\mathrm{II}}(p) > 3$: observations and numerical averages of \\eqref{eq:pred} "
            "using the prime-density approximation. The ratio is observed divided by predicted.}\\label{tab:pred}\n\\begin{tabular}{lrrrr}\n\\toprule\n"
            "range of $p$ & primes & observed & predicted & ratio\\\\\n\\midrule\n")
    prev = None
    for b in Bs:
        if prev is None:
            n, fl, lo, lab = D[b]["n"], fail[b], 1e3, f"$p <$ {pow10(b)}"
        else:
            n, fl, lo, lab = D[b]["n"] - D[prev]["n"], fail[b] - fail[prev], prev, f"{pow10(prev)} $< p <$ {pow10(b)}"
        obs = fl / n; pred = avg(lo, b)
        f.write(f"{lab} & ${fmt(n)}$ & {obs:.4f} & {pred:.4f} & {obs / pred:.3f}\\\\\n")
        print(lab, n, round(obs, 4), round(pred, 4), round(obs / pred, 3))
        prev = b
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

Ts = [3, 7, 11, 19, 31, 47, 71, 103]
# measured exponent e: proportion(t_II > T, p < B) ~ (log B)^(-e), from the first and last bound;
# compared with (T+1)/8, one half per shift.  Omitted when the first bound has < 300 primes.
def share(b, T):
    k = sum(v for t, v in D[b]["hII"].items() if t > T)
    return k, k / D[b]["n"]
def expo(T):
    (k0, x0), (k1, x1) = share(Bs[0], T), share(Bs[-1], T)
    if k0 < 300:
        return "--"
    return f"{-math.log(x1 / x0) / math.log(math.log(Bs[-1]) / math.log(Bs[0])):.2f}"
def half(T):
    return f"{(T + 1) / 8:g}"
with open(HERE / "tab_tail.tex", "w") as f:
    f.write("\\begin{table}[h]\n\\caption{Proportion of primes $p \\equiv 1 \\pmod{24}$ below the bound with "
            "$t_{\\mathrm{II}}(p) > T$. The exponent is the $e$ for which the proportion changes like "
            f"$(\\log N)^{{-e}}$ between $N =$ {pow10(Bs[0])} and $N =$ {pow10(Bs[-1])}; it is omitted where "
            f"fewer than $300$ primes below {pow10(Bs[0])} qualify.}}\\label{{tab:tail}}\n"
            "\\begin{tabular}{r" + "r" * len(Bs) + "@{\\qquad}rr}\n\\toprule\n"
            "$T$ & " + " & ".join(f"$p <$ {pow10(b)}" for b in Bs) + " & exponent & $(T+1)/8$\\\\\n\\midrule\n")
    for T in Ts:
        cells = []
        for b in Bs:
            k = sum(v for t, v in D[b]["hII"].items() if t > T)
            x = k / D[b]["n"]
            cells.append("0" if k == 0 else (f"{x:.4f}" if x >= 1e-3 else f"${x:.1e}".replace("e-0", "\\cdot 10^{-").replace("e-", "\\cdot 10^{-") + "}$"))
        f.write(f"{T} & " + " & ".join(cells) + f" & {expo(T)} & {half(T)}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
print("tables written; headline bound", B)
