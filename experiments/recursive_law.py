"""The chart law, Theorem RZ's ridge test, the counterexample curves and the 2D recursive law.

Run from the repository root: python experiments/recursive_law.py

Companion to docs/RESEARCH_RECURSIVE_LAW.md. Standard library only. Every
polynomial step is exact rational arithmetic: chart substitutions, restriction
to a zero set, the ridge test, the leading terms along the curves, and the 2D
recursion. Theorem 3 and Proposition K are the calculator's own:
``experiments/feasible_germ_check.decide`` (exact, with its three-variable sign
test) and ``gitcalculator.propk.constant`` (exact in two variables at a rational
maximizer, a numeric lower estimate in three). Nothing here uses floating point
except Proposition K's own three-variable search.

None of this is independently reviewed. See the note for what each check does
and does not establish.
"""

from __future__ import annotations

import argparse
import importlib.util
import math
import sys
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from gitcalculator.propk import _roots, constant  # noqa: E402

_spec = importlib.util.spec_from_file_location("recursive_law_fgc", ROOT / "experiments" / "feasible_germ_check.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)

MARKER = "All recursive-law checks passed."


class CheckFailed(AssertionError):
    """Raised explicitly, so every check also runs under python -O."""


def require(condition, message):
    if not condition:
        raise CheckFailed(message)


# --------------------------------------------------------------- polynomials

class P:
    """A polynomial in n variables, {exponent tuple: Fraction}, with exact arithmetic."""

    def __init__(self, terms: dict, n: int):
        self.n = n
        self.t = {m: Q(c) for m, c in terms.items() if c}

    @staticmethod
    def var(i: int, n: int) -> "P":
        return P({tuple(int(j == i) for j in range(n)): 1}, n)

    @staticmethod
    def const(c, n: int) -> "P":
        return P({(0,) * n: c}, n)

    def _lift(self, other) -> "P":
        return other if isinstance(other, P) else P.const(other, self.n)

    def __add__(self, other):
        other = self._lift(other)
        out = dict(self.t)
        for m, c in other.t.items():
            out[m] = out.get(m, 0) + c
        return P(out, self.n)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.t.items()}, self.n)

    def __sub__(self, other):
        return self + (-self._lift(other))

    def __rsub__(self, other):
        return self._lift(other) - self

    def __mul__(self, other):
        other = self._lift(other)
        out: dict = {}
        for m, c in self.t.items():
            for k, d in other.t.items():
                e = tuple(a + b for a, b in zip(m, k))
                out[e] = out.get(e, 0) + c * d
        return P(out, self.n)

    __rmul__ = __mul__

    def __truediv__(self, c):
        return P({m: v / Q(c) for m, v in self.t.items()}, self.n)

    def __pow__(self, k: int):
        out = P.const(1, self.n)
        base = self
        while k:
            if k & 1:
                out = out * base
            base = base * base
            k >>= 1
        return out

    def compose(self, subs: list["P"]) -> "P":
        """self(subs[0], ..., subs[n-1]); every subs[i] is a polynomial in the same m variables."""
        require(len(subs) == self.n, "one substitution per variable")
        m = subs[0].n
        cache: dict = {}

        def power(i, k):
            if (i, k) not in cache:
                cache[(i, k)] = subs[i] ** k
            return cache[(i, k)]

        out = P({}, m)
        for e, c in self.t.items():
            term = P.const(c, m)
            for i, k in enumerate(e):
                if k:
                    term = term * power(i, k)
            out = out + term
        return out

    def drop(self, keep: list[int]) -> "P":
        """Set every variable outside keep to 0 and renumber the rest."""
        out: dict = {}
        for e, c in self.t.items():
            if all(e[i] == 0 for i in range(self.n) if i not in keep):
                k = tuple(e[i] for i in keep)
                out[k] = out.get(k, 0) + c
        return P(out, len(keep))

    def text(self) -> str:
        def mono(e):
            return "*".join(f"c{i}" + (f"^{k}" if k > 1 else "") for i, k in enumerate(e) if k) or "1"
        return " + ".join(f"({c})*{mono(e)}" for e, c in sorted(self.t.items())) or "0"


def variables(n: int) -> list[P]:
    return [P.var(i, n) for i in range(n)]


# --------------------------------------------------- Theorem 3 and Prop K

def law(D: P, R: P) -> dict[str, Any]:
    """The calculator's Theorem 3, then Proposition K's constant where it gives a law."""
    status, q_all = fgc.decide(D.t, R.t)
    out = {"status": status, "q": q_all, "gamma": None, "C": None, "value": None, "precision": None}
    if status == "law":
        k = constant(D.t, R.t, q_all, fgc)
        out.update(gamma=1 / (1 - q_all), C=k["C"], value=k["value"], precision=k["precision"],
                   C_power=k["C_power"], weights=k["weights"])
    return out


def one_variable(D: P, R: P) -> dict[str, Any]:
    """Theorem 3 and Prop K in one variable: D ~ d t^k, R ~ r t^m."""
    k, d = min(D.t.items())
    m, r = min(R.t.items())
    q = Q(m[0], k[0])
    if r <= 0 or q >= 1:
        return {"status": "zero", "q": q, "gamma": None, "C": None, "value": None}
    a, b = q.numerator, q.denominator
    power = Q(b - a, b) ** (b - a) * q ** a * r ** b / d ** a  # C^(b-a)
    return {"status": "law", "q": q, "gamma": 1 / (1 - q), "C_power": {"k": b - a, "value": str(power)},
            "value": format(float(power) ** (1 / (b - a)), ".12g"), "precision": "exact"}


def answer(D: P, R: P) -> dict[str, Any]:
    return one_variable(D, R) if D.n == 1 else law(D, R)


def C_float(res: dict[str, Any]) -> float | None:
    if res.get("C_power"):
        cp = res["C_power"]
        return float(Q(cp["value"])) ** (1 / cp["k"])
    return float(res["value"]) if res.get("value") else None


def chart_law(D: P, R: P, charts) -> dict[str, Any]:
    """Lemma 1: Delta = max over charts. gamma = min, C = max at that gamma, if every chart is decided."""
    rows = []
    for name, subs, T in charts:
        Dc, Rc = D.compose(subs), R.compose(subs)
        rows.append({"chart": name, "T": T, "D": Dc, "R": Rc, **law(Dc, Rc)})
    undecided = [r["chart"] for r in rows if r["status"] not in ("law", "zero")]
    laws = [r for r in rows if r["status"] == "law"]
    out = {"rows": rows, "undecided": undecided, "gamma": None, "C": None, "value": None}
    if not undecided and laws:
        g = min(r["gamma"] for r in laws)
        best = max((r for r in laws if r["gamma"] == g), key=C_float)
        out.update(gamma=g, value=C_float(best), C_power=best.get("C_power"), precision=best["precision"])
    elif not undecided:
        out["zero"] = True
    return out


# ------------------------------------------------------- Theorem RZ's test

def ridge_test(Rc: P, Dc: P, T: list[int], qZ: Q) -> dict[str, Any]:
    """Condition (b) and the ridge condition (c) of Theorem RZ in one chart, exactly.

    (b): the lowest-degree pure-x_T part of Rc has only negative coefficients
         (we also require it to be a sum of pure powers or a negative power of a
         sum, checked here as: all its coefficients negative).
    (c): every positive monomial x_T^j y^beta with 1 <= |j| < 2k gives a ridge
         exponent mu = 2k beta / (2k - |j|); the infimum over weights w > 0 of
         <w, mu> / ord_w(D_F) must exceed q_Z. The ratio is linear-fractional on
         each cone of D_F's normal fan, so the infimum is a minimum over that
         fan's rays with ord_w(D_F) > 0, which fgc.candidate_rays contains.
    """
    n = Rc.n
    Y = [i for i in range(n) if i not in T]
    pure = {e: c for e, c in Rc.t.items() if all(e[i] == 0 for i in Y) and sum(e)}
    if not pure:
        return {"ok": False, "why": "no pure transverse term"}
    k2 = min(sum(e) for e in pure)
    if any(c > 0 for e, c in pure.items() if sum(e) == k2):
        return {"ok": False, "why": f"a positive pure transverse term of degree {k2}"}
    ridge = []
    for e, c in Rc.t.items():
        j = sum(e[i] for i in T)
        beta = tuple(e[i] for i in Y)
        if c > 0 and 1 <= j < k2:
            if not any(beta):
                return {"ok": False, "why": "a positive pure transverse term below the square"}
            ridge.append(tuple(Q(k2 * b, k2 - j) for b in beta))
    if not ridge:
        return {"ok": True, "ridge": [], "min_ratio": None, "k2": k2}
    DF = Dc.drop(Y)
    if DF.n == 1:
        rays = [(1,)]
    else:
        rays = sorted(fgc.candidate_rays(DF.t, DF.t))
    worst = None
    for w in rays:
        od = min(sum(a * b for a, b in zip(w, m)) for m in DF.t)
        if od <= 0:
            continue
        for mu in ridge:
            r = sum(Q(a) * b for a, b in zip(w, mu)) / od
            if worst is None or r < worst[0]:
                worst = (r, w, mu)
    return {"ok": worst[0] > qZ, "ridge": ridge, "min_ratio": worst[0], "at": worst[1], "k2": k2}


# ------------------------------------------------------------------ charts

def plane_charts(n: int, i: int, j: int, lam) -> list:
    """The two linear charts of the hyperplane c_i = lam c_j (lam > 0)."""
    x = variables(n)
    lam = Q(lam)
    up = [x[k] for k in range(n)]
    up[i] = x[i] + lam * x[j]
    down = [x[k] for k in range(n)]
    down[j] = (x[i] + x[j]) / lam
    return [(f"c{i} >= {lam} c{j}", up, [i]), (f"c{i} <= {lam} c{j}", down, [j])]


def chamber_charts(n: int) -> list:
    """The n! chambers c_p0 >= c_p1 >= ...; transverse block = all but the smallest coordinate."""
    x = variables(n)
    out = []
    for p in permutations(range(n)):
        subs = [None] * n
        for k in range(n):
            subs[p[k]] = sum((x[j] for j in range(n - k)), P.const(0, n))
        out.append((">=".join(f"c{i}" for i in p), subs, list(range(1, n))))
    return out


def cone_charts(rays_per_cone: list[list[tuple]], transverse: list[list[int]]) -> list:
    out = []
    for rays, T in zip(rays_per_cone, transverse):
        n = len(rays)
        x = variables(n)
        subs = [sum((Q(rays[j][i]) * x[j] for j in range(n)), P.const(0, n)) for i in range(n)]
        out.append(("cone " + ",".join(map(str, rays)), subs, T))
    return out


def graph_charts() -> list:
    """Charts along the curved graph c0 = c1 + c2^2 in 3D (a power substitution, depth 2)."""
    x0, x1, x2 = variables(3)
    return [("c0 = c1 + (c2 + x0)^2", [x1 + (x2 + x0) ** 2, x1, x2], []),
            ("c0 = c1 + x0^2, c2 = x0 + x2", [x1 + x0 ** 2, x1, x0 + x2], []),
            ("c1 = c0 + x1", [x0, x0 + x1, x2], [])]


# ------------------------------------------------------------------ cases

def _cases():
    c0, c1, c2 = variables(3)
    u, v = variables(2)
    t, = variables(1)
    on_plane = [u, u, v]
    S = lambda e: e ** 2  # noqa: E731
    G = [[(1, 0, 0), (0, 1, 0), (2, 0, 1)], [(0, 1, 0), (2, 0, 1), (0, 2, 1)], [(0, 0, 1), (2, 0, 1), (0, 2, 1)]]
    GT = [[0, 1], [0], [0]]
    ell = c0 + c1 - 2 * c2
    F = c0 - c1 - c2 ** 2
    quartic = c0 ** 4 + c1 ** 4 + c2 ** 4
    sextic = c0 ** 6 + c1 ** 6 + c2 ** 6
    octic = c0 ** 8 + c1 ** 8 + c2 ** 8
    return {
        # name: (D, R, charts, Z parametrization, Conjecture R holds?)
        "Z1": (quartic, -S(c0 - c1) + c0 ** 2 * c2, plane_charts(3, 0, 1, 1), on_plane, True),
        "Z1b": (quartic, -S(c0 - c1) + c0 * c1 * c2, plane_charts(3, 0, 1, 1), on_plane, True),
        "Z5": (quartic, -S(c0 - c1) + c2 ** 3, plane_charts(3, 0, 1, 1), on_plane, True),
        "Z8": (quartic, -S(c0 - c1) - S(c1 - c2) + c0 ** 3, chamber_charts(3), [t, t, t], True),
        "Z9": (c0 ** 4 + c1 ** 4 + c2 ** 6, -S(c0 - 2 * c1) + c0 * c1 * c2, plane_charts(3, 0, 1, 2),
               [2 * u, u, v], True),
        "G1": (quartic, -S(ell) + c0 * c1 * c2, cone_charts(G, GT), [2 * u, 2 * v, u + v], True),
        "Q2": (octic, -(c0 - c1) ** 4 + c0 ** 2 * c2 ** 4, plane_charts(3, 0, 1, 1), on_plane, True),
        "S1": (c0 ** 10 + c1 ** 10 + c2 ** 10, -(c0 - c1) ** 6 + c0 * c2 ** 6, plane_charts(3, 0, 1, 1),
               on_plane, True),
        "H0": (sextic, -S(F) + c2 ** 5, graph_charts(), [u + v ** 2, u, v], True),
        "K1": (c0 ** 4 + c1 ** 4 + c2 ** 6, -S(c0 - c1) + (c0 - c1) * c2 ** 2 + c0 ** 3,
               plane_charts(3, 0, 1, 1), on_plane, False),
        "T1": (sextic, -S(c0 - c1) + (c0 - c1) * c2 ** 2 + c2 ** 4, plane_charts(3, 0, 1, 1), on_plane, False),
        "T2": (sextic, -S(c0 - c1) - (c0 - c1) * c2 ** 2 + c2 ** 4, plane_charts(3, 0, 1, 1), on_plane, False),
        "Q1": (octic, -(c0 - c1) ** 4 + (c0 - c1) * c2 ** 4 + c2 ** 6, plane_charts(3, 0, 1, 1), on_plane, False),
        "N1": (sextic, -S(c0 - c1) - S(c1 - c2) + (c1 - c2) * c0 ** 2 + c0 ** 4, chamber_charts(3),
               [t, t, t], False),
        "G2": (sextic, -S(ell) + ell * c2 ** 2 + c0 * c1 * c2 ** 2, cone_charts(G, GT), [2 * u, 2 * v, u + v], False),
        "H1": (octic, -S(F) + F * c2 ** 3 + c2 ** 7, graph_charts(), [u + v ** 2, u, v], False),
    }


def _cases_4d():
    c0, c1, c2, c3 = variables(4)
    u, v, w = variables(3)
    return {
        "P4a": (c0 ** 4 + c1 ** 4 + c2 ** 4 + c3 ** 4, -(c0 - c1) ** 2 + c0 * c2 * c3, plane_charts(4, 0, 1, 1),
                [u, u, v, w], True),
        "P4b": (c0 ** 4 + c1 ** 4 + c2 ** 6 + c3 ** 6, -(c0 - c1) ** 2 + (c0 - c1) * c2 * c3 + c0 ** 3,
                plane_charts(4, 0, 1, 1), [u, u, v, w], False),
    }


CASES = _cases()
CASES_4D = _cases_4d()

# Closed forms of the note (C exactly; '?' marks values known only to 12 digits).
EXPECTED = {
    "Z1": (Q(4), "1/256"), "Z1b": (Q(4), "1/256"), "Z5": (Q(4), "27/256"), "Z8": (Q(4), "1/256"),
    "Z9": (Q(3), "2*sqrt(51)/2601"), "G1": (Q(4), "1/256"), "Q2": (Q(4), "1/128"),
    "S1": (Q(10, 3), "?0.0397875401853"), "H0": (Q(6), "3125/46656"),
    "K1": (Q(3), "1/432"), "T1": (Q(3), "125/432"), "T2": (Q(3), "125/432"), "Q1": (Q(3), "1/64"),
    "N1": (Q(3), "125/3888"), "G2": (Q(3), "125/3888"), "H1": (Q(4), "27/65536"),
    "P4a": (Q(4), "1/512"), "P4b": (Q(3), "1/1728"),
}
CONJ_R = {"K1": (Q(4), "27/2048"), "T1": (Q(3), "4/27"), "T2": (Q(3), "4/27"), "Q1": (Q(4), "27/256"),
          "N1": (Q(3), "4/243"), "G2": (Q(3), "4/243"), "H1": (Q(8), "?0.0490869879722595"),
          "P4b": (Q(4), "27/2048"), "E2": (Q(6), "3125/1492992")}


def value_of(text: str) -> float:
    if text.startswith("?"):
        return float(text[1:])
    if text == "2*sqrt(51)/2601":
        return 2 * math.sqrt(51) / 2601
    return float(Q(text))


def restricted(D: P, R: P, param: list[P]) -> dict[str, Any]:
    return answer(D.compose(param), R.compose(param))


# ---------------------------------------------------- the explicit curves

def leading(f: P) -> tuple[Q, int]:
    """(coefficient, exponent) of the lowest power of sigma in a one-variable polynomial."""
    e, c = min(f.t.items())
    return c, e[0]


def lower_bound(a: Q, p: int, b: Q, k: int) -> tuple[Q, dict]:
    """Along a curve with R ~ a s^p, D ~ b s^k (a, b > 0, p < k): gamma = k/(k-p) and C'^(B-A) exactly."""
    q = Q(p, k)
    A, B = q.numerator, q.denominator
    power = Q(B - A, B) ** (B - A) * q ** A * a ** B / b ** A
    return 1 / (1 - q), {"k": B - A, "value": power}


def curves():
    """The nine counterexample curves, as polynomials in sigma (tau = sigma^N where needed)."""
    s, = variables(1)
    out = {}
    D, R = CASES["K1"][:2]
    out["K1"] = (D, R, [s ** 2 / 2, P.const(0, 1), s])
    D, R = CASES["T1"][:2]
    out["T1"] = (D, R, [s ** 2 / 2, P.const(0, 1), s])
    D, R = CASES["T2"][:2]
    out["T2"] = (D, R, [P.const(0, 1), s ** 2 / 2, s])
    D, R = CASES["N1"][:2]
    out["N1"] = (D, R, [s, s, s - s ** 2 / 2])
    D, R = CASES["G2"][:2]
    out["G2"] = (D, R, [s + s ** 2 / 2, s, s])
    D, R = CASES["H1"][:2]
    out["H1"] = (D, R, [s ** 2 + s ** 3 / 2, P.const(0, 1), s])
    D, R = CASES_4D["P4b"][:2]
    out["P4b"] = (D, R, [s ** 2 / 2, P.const(0, 1), s, s])
    x, y = variables(2)
    out["E2"] = (x ** 6 + y ** 6, -(x - y) ** 2 + (x - y) * y ** 2 + y ** 5, [s + s ** 2 / 2, s])
    return out


def q1_curve() -> dict[str, Any]:
    """Q1: c2 = sigma^3, c1 = 0, c0 = kappa sigma^4 with kappa^3 = 1/4, kept symbolic in kappa.

    The coefficients are polynomials in kappa: R ~ (kappa - kappa^4) sigma^16, D ~ sigma^24.
    With q = 2/3, C'^1 = (4/27) a^3 / b^2 and a^3 = kappa^3 (1 - kappa^3)^3, a polynomial in kappa^3."""
    sg, kp = variables(2)
    D, R = CASES["Q1"][:2]
    Rc = R.compose([kp * sg ** 4, P.const(0, 2), sg ** 3])
    Dc = D.compose([kp * sg ** 4, P.const(0, 2), sg ** 3])
    low_r = min(e[0] for e in Rc.t)
    low_d = min(e[0] for e in Dc.t)
    a = {e[1]: c for e, c in Rc.t.items() if e[0] == low_r}
    b = {e[1]: c for e, c in Dc.t.items() if e[0] == low_d}
    k3 = Q(1, 4)
    a_cubed = k3 * (1 - k3) ** 3
    return {"p": low_r, "k": low_d, "a": a, "b": b, "C": Q(4, 27) * a_cubed}


# ---------------------------------------------- the 2D recursive law, exact

def _failing(D: P, R: P):
    """The lowest failing weight of (N2) and the positive roots of its face part R_w(x, 1)."""
    rays = sorted(w for w in fgc.candidate_rays(D.t, R.t) if min(w) > 0)
    rows = []
    for w in rays:
        (od, dp), (orr, rp) = fgc.part(D.t, w), fgc.part(R.t, w)
        rows.append((Q(orr, od), w, rp, fgc.face_signs_2d(rp)))
    quals = [r for r, _, _, sg in rows if sg[0]]
    cut = min(min(quals), 1) if quals else 1
    bad = sorted((r, w, rp) for r, w, rp, sg in rows if r < cut and sg[1])
    if not bad:
        return None
    r, w, rp = bad[0]
    deg = max(e[0] for e in rp)
    poly = [Q(0)] * (deg + 1)
    for e, c in rp.items():
        poly[e[0]] += c
    return w, _roots(poly, fgc)


def recurse2d(D: P, R: P, depth: int = 0, maxdepth: int = 10, path: str = "root") -> tuple[dict, Any]:
    """Theorem 3 and Prop K; where (N2) fails at weight (a, b) with one rational root lam, re-chart:
    b = 1: x = lam y^a + L (side x >= lam y^a); x = lam X^a, y = X + L (side x <= lam y^a).
    b > 1: x = lam (Y + L)^a, y = Y^b; and x = lam X^a, y = (X + L)^b.
    Returns (tree, answer) with answer (gamma, C_power) or None for zero response or 'abstain'."""
    status, q_all = fgc.decide(D.t, R.t)
    node = {"path": path, "status": status, "q": q_all}
    if status == "law":
        k = constant(D.t, R.t, q_all, fgc)
        node.update(C=k["C"], C_power=k["C_power"])
        return node, (1 / (1 - q_all), k["C_power"])
    if status == "zero":
        return node, None
    if status != "unresolved" or depth >= maxdepth:
        return node, "abstain"
    found = _failing(D, R)
    if found is None:
        return node, "abstain"
    (a, b), roots = found
    if len(roots) != 1 or not roots[0][2]:
        node["why"] = "the failing face part has not exactly one rational positive root"
        return node, "abstain"
    lam = roots[0][0]
    x, y = variables(2)
    if b == 1:
        charts = [("+", [lam * y ** a + x, y]), ("-", [lam * x ** a, x + y])]
    else:
        charts = [("+", [lam * (y + x) ** a, y ** b]), ("-", [lam * x ** a, (x + y) ** b])]
    node.update(weight=(a, b), root=lam, children=[])
    results = []
    for name, subs in charts:
        kid, res = recurse2d(D.compose(subs), R.compose(subs), depth + 1, maxdepth, f"{path}/w{a},{b}{name}")
        node["children"].append(kid)
        results.append(res)
    if "abstain" in results:
        return node, "abstain"
    real = [r for r in results if r is not None]
    if not real:
        return node, None
    g = min(r[0] for r in real)
    best = max((r for r in real if r[0] == g), key=lambda r: float(Q(r[1]["value"])) ** (1 / r[1]["k"]))
    return node, best


def count(node) -> tuple[int, int]:
    kids = node.get("children", [])
    if not kids:
        return 1, 1
    sub = [count(k) for k in kids]
    return 1 + sum(c for c, _ in sub), 1 + max(d for _, d in sub)


def cases_2d():
    x, y = variables(2)
    return {
        "E1": (x ** 8 + y ** 8, -(x * (1 - y) - y) ** 2 + y ** 7, (Q(8), Q(1, 8) * Q(7, 8) ** 7 / 2 ** 7)),
        "E1b": (x ** 12 + y ** 12, -(x * (1 - y) - y) ** 2 + y ** 11, (Q(12), Q(1, 12) * Q(11, 12) ** 11 / 2 ** 11)),
        "E2": (x ** 6 + y ** 6, -(x - y) ** 2 + (x - y) * y ** 2 + y ** 5, (Q(3), Q(1, 1728))),
        "V22": (x ** 6 + y ** 6, -(x - y ** 2 / 2) ** 2 + y ** 5, (Q(6), Q(3125, 46656))),
        "E3": (x ** 8 + y ** 8, -(x - y - y ** 2) ** 2 + y ** 7, (Q(8), Q(1, 8) * Q(7, 8) ** 7 / 2 ** 7)),
        "E4": (x ** 4 + y ** 4, -(x * (1 - y) - y) ** 2 * (2 * y - x) + x ** 3, (Q(4), Q(27, 16))),
    }


def exact_C(C_power: dict) -> Q | None:
    """C when C^k is the k-th power of a rational, else None."""
    value, k = Q(C_power["value"]), C_power["k"]
    from gitcalculator.propk import _root
    return _root(value, k)


# ------------------------------------------------------------------ main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--quick", action="store_true", help="skip the slow 2D chain E1b")
    args = ap.parse_args(argv)
    for name, (D, R, charts, param, holds) in CASES.items():
        cl = chart_law(D, R, charts)
        rz = restricted(D, R, param)
        g, C = EXPECTED[name]
        require(not cl["undecided"], f"{name}: charts {cl['undecided']} undecided by Theorem 3")
        require(cl["gamma"] == g, f"{name}: chart law gamma {cl['gamma']} != {g}")
        require(abs(cl["value"] / value_of(C) - 1) < 1e-9, f"{name}: chart law C {cl['value']} != {C}")
        same = rz["gamma"] == cl["gamma"] and abs(C_float(rz) / cl["value"] - 1) < 1e-9
        require(same == holds, f"{name}: the restriction to Z {'should' if holds else 'should not'} be right")
        print(f"{name:4} chart law gamma {cl['gamma']}, C {cl['value']} ({cl['precision']}); "
              f"restriction to Z gamma {rz['gamma']}, C {rz['value']}: {'right' if holds else 'WRONG'}")
    for name, (D, R, sub) in curves().items():
        a, p = leading(R.compose(sub))
        b, k = leading(D.compose(sub))
        g, cp = lower_bound(a, p, b, k)
        Cx = exact_C({"k": cp["k"], "value": cp["value"]})
        print(f"curve {name}: R ~ {a} s^{p}, D ~ {b} s^{k}: Delta >= (1+o(1)) {Cx} s^{g}")
    for name, (D, R, (g, C)) in cases_2d().items():
        if args.quick and name == "E1b":
            continue
        tree, ans = recurse2d(D, R)
        require(ans not in (None, "abstain") and ans[0] == g and exact_C(ans[1]) == C, f"{name}: 2D recursion")
        print(f"2D {name}: gamma {g}, C {C}; charts, depth {count(tree)}")
    print(MARKER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
