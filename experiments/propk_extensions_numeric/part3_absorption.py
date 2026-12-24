"""Part 3: the next order in absorption cases (Lemma A).

Lemma A (docs/FORMAL_LOSS_ABSORPTION.md): D has nonnegative coefficients and every positive monomial
of R is divisible by a positive monomial of D; then Delta = 0 for s <= s0 = min_beta d_beta/T_beta.

Claims tested here (see the write-up for proofs):
  1. Lemma A forces q_all >= 1; q_all = 1 only if R and D share a monomial (R's coefficient > 0).
  2. Strict absorption (no shared monomial with positive R coefficient): q_all > 1, and the next
     order is the rho law rho ~ B t^{q_all} (Prop K above 1, part 2). No local threshold.
  3. Shared absorption: q_all = 1, the local threshold is s* = 1/B >= s0 (often > s0), and the next
     order is the onset law Delta(s* + e) ~ C' e^{g'} from Prop K on the renormalised pair
     (D - s* R, R): a law of the same shape, one level up.
For each case: Lemma A's best s0 (over all assignments), s* from Prop K, the box threshold
1/sup_{[0,L]^n} R/D found by direct search (no theory), and the onset compared with direct
maximization of s R - D.

Usage: python part3_absorption.py  -> outputs/part3.json, outputs/part3.txt
"""
import itertools
import json
import math
import os
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(__file__))
from newtonk import analyse, parse, sub, to_str  # noqa: E402
from direct import delta_orthant, rho_orthant, np_eval, evalf  # noqa: E402
from part2_qge1 import rational_B  # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
mp.mp.dps = 60


def lemmaA(D, R):
    """None if Lemma A's conditions fail, else (best s0, shared monomials)."""
    if any(c < 0 for c in D.values()):
        return None
    pos = [(m, c) for m, c in R.items() if c > 0]
    choices = []
    for m, c in pos:
        divs = [b for b, d in D.items() if d > 0 and all(x <= y for x, y in zip(b, m))]
        if not divs:
            return None
        choices.append(divs)
    best = Fr(0) if pos else None
    for assign in itertools.product(*choices) if pos else []:
        T = {}
        for (m, c), b in zip(pos, assign):
            T[b] = T.get(b, Fr(0)) + c
        s0 = min(D[b] / t for b, t in T.items())
        best = max(best, s0)
    shared = [m for m, c in pos if m in D]
    return best, shared


def sup_ratio_box(D, R, n, L):
    """theory-free sup of R/D over (0, L]^n (every support)."""
    best = 0.0
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            g = np.linspace(-40, math.log(L), {1: 3000, 2: 300, 3: 70}[k])
            mesh = np.meshgrid(*([g] * k), indexing="ij")
            U = np.stack([m.ravel() for m in mesh])
            X = np.zeros((n, U.shape[1])); X[list(S)] = np.exp(U)
            with np.errstate(all="ignore"):
                v = np_eval(R, X) / np_eval(D, X)
            v = np.nan_to_num(v, nan=-np.inf)

            def neg(u):
                x = np.zeros((n, 1)); x[list(S), 0] = np.exp(np.minimum(u, math.log(L)))
                dv = np_eval(D, x)[0]
                return -np_eval(R, x)[0] / dv if dv > 0 else 1e300
            for idx in np.argsort(-v)[:6]:
                r = minimize(neg, U[:, idx], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-16, "maxiter": 5000})
                best = max(best, -r.fun, v[idx])
    return best


CASES = [
    ("A1-loss-absorption", "c0^4+c1^4+c0*c1", "c0*c1", 2),
    ("A2-shared+extra", "c0^4+c1^4+c0*c1", "c0*c1 + c0^2*c1", 2),
    ("A3-shared-minus", "c0^4+c1^4+c0*c1", "c0*c1 - c0^2*c1", 2),
    ("A4-3d-shared", "c0^4+c1^4+c2^4+c0*c1*c2", "c0*c1*c2", 3),
    ("A5-strict", "c0^4+c1^4+c0*c1", "c0^2*c1", 2),
    ("A6-strict-signed", "c0^4+c1^4+c0*c1", "c0*c1^2 - c0^3 + c0^2*c1^3", 2),
    ("A7-half-coefficient", "c0^4+c1^4+2*c0*c1", "c0*c1 - c1^3", 2),
    ("A8-two-shared", "c0^6+c1^6+c0^2*c1+c0*c1^3", "c0^2*c1 + 2*c0*c1^3 - c0^3*c1^2", 2),
]


def random_cases(k, seed):
    rnd = random.Random(seed)
    out = []
    while len(out) < k:
        a, b = rnd.choice([3, 4, 6]), rnd.choice([3, 4, 6])
        mixed = set()
        while len(mixed) < rnd.choice([1, 2]):
            i, j = rnd.randint(1, a - 1), rnd.randint(1, b - 1)
            if i / a + j / b < 1:
                mixed.add((i, j))
        Dd = {(a, 0): 1, (0, b): 1}
        for m in mixed:
            Dd[m] = rnd.choice([1, 2, Fr(1, 2)])
        Rterms = []
        for m in list(mixed)[:rnd.choice([1, 2])]:          # shared monomials, positive in R
            if rnd.random() < 0.8:
                Rterms.append((m, rnd.choice([1, 2, Fr(1, 2)])))
        for _ in range(rnd.choice([0, 1, 2])):               # strictly divisible positive terms
            base = rnd.choice(list(Dd))
            Rterms.append(((base[0] + rnd.randint(0, 2), base[1] + rnd.randint(1, 2)), rnd.choice([1, Fr(1, 2)])))
        for _ in range(rnd.choice([0, 1, 2])):               # negative terms
            Rterms.append(((rnd.randint(0, 3), rnd.randint(0, 3)), -rnd.choice([1, 2, Fr(1, 2)])))
        Rd = {}
        for m, c in Rterms:
            if sum(m) == 0:
                continue
            Rd[m] = Rd.get(m, Fr(0)) + Fr(c)
        Rd = {m: c for m, c in Rd.items() if c != 0}
        if not Rd or not any(c > 0 for c in Rd.values()):
            continue
        D = {m: Fr(c) for m, c in Dd.items()}
        if lemmaA(D, Rd) is None:
            continue
        A = analyse(D, Rd, 2)
        if A["q_all"] is None or not (A["N1"] and A["N2p"]):
            continue
        out.append((f"rndA-{seed}-{len(out):02d}", D, Rd, 2))
    return out


def run(cases, L=0.5):
    rows, lines = [], []
    for name, d, r, n in cases:
        D = parse(d, n) if isinstance(d, str) else d
        R = parse(r, n) if isinstance(r, str) else r
        la = lemmaA(D, R)
        A = analyse(D, R, n)
        q, B = A["q_all"], A["B"]
        row = dict(name=name, D=to_str(D), R=to_str(R), n=n, lemmaA_s0=str(la[0]) if la else None,
                   shared=[str(m) for m in (la[1] if la else [])], q_all=str(q), N1=A["N1"], N2p=A["N2p"],
                   B=mp.nstr(B, 20) if B is not None else None)
        boxes = {}
        for Lb in (0.5, 0.1, 0.01):
            boxes[Lb] = sup_ratio_box(D, R, n, Lb)
        row["box_threshold"] = {str(k): (1 / v if v > 0 else math.inf) for k, v in boxes.items()}
        line = (f"{name}: D = {to_str(D)}, R = {to_str(R)}: Lemma A s0 = {row['lemmaA_s0']}, shared {row['shared']}; "
                f"q_all = {q}, B = {mp.nstr(B, 12) if B is not None else None}; box thresholds 1/sup R/D on "
                f"[0,L]^n, L = 0.5, 0.1, 0.01: {[round(row['box_threshold'][str(k)], 6) for k in (0.5, 0.1, 0.01)]}")
        if q is not None and q > 1:
            ratios = []
            for t in (1e-4, 1e-6, 1e-8, 1e-10):
                v, _ = rho_orthant(D, R, n, t)
                ratios.append(float(v / (B * mp.mpf(t) ** (mp.mpf(q.numerator) / q.denominator))))
            row["rho_over_Btq"] = ratios
            line += f"; strict: rho/(B t^q) at t = 1e-4..1e-10 = {[round(x, 7) for x in ratios]}"
        elif q == 1:
            Bq = rational_B(B)
            if Bq is None:
                line += "; B irrational, onset not run"
            else:
                sstar = 1 / Bq
                Dst = sub(D, R, sstar)
                AD = analyse(Dst, R, n)
                row.update(s_star=str(sstar), D_star=to_str(Dst), D_star_q=str(AD["q_all"]), D_star_N1=AD["N1"],
                           D_star_N2=AD["N2"])
                line += f"; s* = {sstar} (s0 = {row['lemmaA_s0']}); D* = {to_str(Dst)}, q' = {AD['q_all']}"
                if AD["D_convenient"] and AD["D_faces_nonneg"] and \
                        AD["q_all"] is not None and AD["q_all"] < 1 and AD["N1"] and AD["N2"] and \
                        abs(row["box_threshold"]["0.1"] - float(sstar)) < 1e-6 * float(sstar):
                    g, C = AD["gamma"], AD["C"]
                    gm = mp.mpf(g.numerator) / g.denominator
                    ss = mp.mpf(sstar.numerator) / sstar.denominator
                    vals = []
                    for k in (2, 3, 4, 5, 6):
                        e = mp.mpf(10) ** -k
                        v, _ = delta_orthant(D, R, n, ss + e, L=0.1)
                        vals.append(float(v / (C * e ** gm)))
                    below = delta_orthant(D, R, n, ss * (1 - mp.mpf("1e-3")), L=0.1)[0]
                    row.update(onset_gamma=str(g), onset_C=mp.nstr(C, 15), onset_ratio=vals, Delta_below=mp.nstr(below, 5))
                    line += (f"; onset gamma' = {g}, C' = {mp.nstr(C, 12)}; Delta(s*(1-1e-3)) on [0,0.1]^n = {mp.nstr(below, 3)}; "
                             f"Delta/(C' e^g') at e = 1e-2..1e-6 = {[round(x, 6) for x in vals]}")
                else:
                    line += "; no local onset law (box threshold below s*, D* not strict, or (D*, R) undecided)"
        rows.append(row); lines.append(line); print(line, flush=True)
    return rows, lines


def main():
    cases = CASES + random_cases(12, 31)
    rows, lines = run(cases)
    json.dump(rows, open(os.path.join(OUT, "part3.json"), "w"), indent=1, default=str)
    open(os.path.join(OUT, "part3.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
