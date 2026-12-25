"""The two sufficient conditions of docs/RESEARCH_NEGATIVE_D.md, checked chart by chart in exact arithmetic.

* Theorem RZ- ((N1) holds, D has negative coefficients): R o phi's lowest pure-L part is -h L^{2k}; every
  NEGATIVE monomial -b L^j y^beta (j >= 1) of D o phi needs q_beta + j q_Z / (2k) > 1, and every positive
  monomial a L^j y^beta (1 <= j < 2k) of R o phi needs Theorem RZ's ridge condition q_mu > q_Z,
  mu = 2k beta / (2k - j).
* Theorem V ((N1) fails, valley charts): D o phi has nonnegative coefficients with a pure power h L^e; every
  POSITIVE monomial a L^j y^beta (1 <= j < e) of R o phi needs q_mu >= 1 or p / (1 - q_mu) > gamma_V,
  p = e / (e - j), mu = p beta.
Here L = x0 is the transverse chart coordinate, y the others, q_beta = min_w <w, beta> / ord_w(D_F), and q_Z
is Theorem 3's q_all for the restricted pair (D_F, R_F). Minima over w run over primitive positive integer
weights with entries <= 30, which contain the rays of D_F's normal fan in these cases.
"""
from __future__ import annotations

import importlib.util
import itertools
import math
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("fgc_conditions", ROOT / "experiments" / "feasible_germ_check.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)

C = sp.symbols("c0:4")
X = sp.symbols("x0:4")


def pull(expr, sub, n):
    loc = {f"c{i}": C[i] for i in range(4)} | {f"x{i}": X[i] for i in range(4)}
    e = sp.expand(sp.sympify(expr.replace("^", "**"), locals=loc))
    e = sp.expand(e.subs({C[i]: sp.sympify(v, locals=loc) for i, v in sub.items()}, simultaneous=True))
    return sp.Poly(e.subs({X[i]: C[i] for i in range(n)}, simultaneous=True), *C[:n])


def weights(m, top=30):
    if m == 1:
        return [(1,)]
    return [w for w in itertools.product(range(1, top + 1), repeat=m) if math.gcd(*w) == 1]


def ordw(P, w):
    return min(sum(a * b for a, b in zip(w, mm)) for mm in P)


def qmin(beta, DF):
    if all(b == 0 for b in beta):
        return Fr(0)
    return min(Fr(sum(Fr(b) * a for a, b in zip(w, beta))) / ordw(DF, w) for w in weights(len(beta)))


def q_all(DF, RF):
    """Theorem 3's q_all for a pair in one or two variables (positivity of face parts decided exactly)."""
    best = None
    for w in weights(len(next(iter(DF)))):
        oR = ordw(RF, w)
        part = {m: c for m, c in RF.items() if sum(a * b for a, b in zip(w, m)) == oR}
        pos = next(iter(part.values())) > 0 if len(part) == 1 else fgc.face_signs_2d(part)[0]
        if pos:
            r = Fr(oR, ordw(DF, w))
            best = r if best is None or r < best else best
    return best


def check(case, mode):
    """True when the condition (RZ- for mode 'RZ', Theorem V for mode 'V') holds in every chart."""
    n = case["n"]
    for _, sub in case["charts"]:
        Dp, Rp = pull(case["D"], sub, n), pull(case["R"], sub, n)
        DF = {mm[1:]: Fr(str(c)) for mm, c in Dp.terms() if mm[0] == 0}
        RF = {mm[1:]: Fr(str(c)) for mm, c in Rp.terms() if mm[0] == 0}
        qZ = q_all(DF, RF)
        if mode == "RZ":
            k2 = min(mm[0] for mm, c in Rp.terms() if all(e == 0 for e in mm[1:]))
            pure = Fr(str(Rp.coeff_monomial(C[0] ** k2)))
            if pure >= 0:                      # Theorem RZ's (b) fails in this chart
                return False
            for mm, c in Dp.terms():
                if c < 0 and mm[0] >= 1 and not qmin(mm[1:], DF) + Fr(mm[0]) * qZ / k2 > 1:
                    return False
            for mm, c in Rp.terms():
                if c > 0 and 1 <= mm[0] < k2:
                    mu = [Fr(k2) * b / (k2 - mm[0]) for b in mm[1:]]
                    if not qmin(mu, DF) > qZ:
                        return False
        else:
            if any(c < 0 for _, c in Dp.terms()):
                return False
            e = min(mm[0] for mm, c in Dp.terms() if mm[0] > 0 and all(x == 0 for x in mm[1:]))
            gV = 1 / (1 - qZ)
            for mm, c in Rp.terms():
                if c > 0 and 1 <= mm[0] < e:
                    p = Fr(e, e - mm[0])
                    qm = qmin([p * b for b in mm[1:]], DF)
                    if qm < 1 and not p / (1 - qm) > gV:
                        return False
    return True
