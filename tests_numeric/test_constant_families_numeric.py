"""Numeric checks for docs/RESEARCH_CONSTANT_FAMILIES.md (needs numpy, scipy, sympy, mpmath).

These cover what the standard-library tests in tests/test_constant_families.py cannot:

1. Exact eliminations (sympy): lex Groebner bases on every coordinate stratum give the minimal
   polynomial of B for E1 at k = -1, 1, 6, 10, 14, 30, for E2 at k = -1/2, 1, 10, 14, 20, 100 and
   for the three signed-channel face pairs; each must equal the recorded polynomial and agree with
   the closed form to 1e-40. The resultants behind E2's transition at k = 14 and behind the sharp
   thresholds of X2 and X5 are recomputed and compared exactly.
2. Theorem S in sympy: the closed form, written symbolically, equals the standard-library one on
   all eleven cases.
3. Direct maximization (scipy L-BFGS-B, seeded starts, mpmath re-evaluation) of s R - D for the
   Theorem S cases at s = 1, 0.1, 0.01, against the two-term expansion.
4. The crossover curve Psi (scipy, every face): kappa_half for X1-X6, the tail law out to
   kappa = 1e6, the sharp thresholds of X2 and X5 by bisection, and all 16 entries of the tie's
   crossover table.

Deterministic: fixed seeds, pinned versions. The searches are floating point, so their
comparisons carry the tolerances stated per test.
"""
from __future__ import annotations

import os

# One BLAS thread per test worker: with pytest -n auto, threaded BLAS in every worker
# oversubscribes the runner and slowed this file about tenfold.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import importlib.util  # noqa: E402
import math  # noqa: E402

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from conftest import ROOT, numeric_dir  # noqa: E402

numeric_dir("constant_families_numeric")
import check as CK  # noqa: E402

_spec = importlib.util.spec_from_file_location("constant_families", ROOT / "experiments" / "constant_families.py")
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)

mp.mp.dps = 60
X = CK.X3
LOC = {f"c{i}": X[i] for i in range(3)}
V = sp.Symbol("v")
R3 = X[0] + X[1] + X[2]
BASE = sum(x ** 4 for x in X)
MIXED = X[0] ** 2 * X[1] ** 2 + X[1] ** 2 * X[2] ** 2 + X[0] ** 2 * X[2] ** 2


def B1(k):
    f = 16 / (2 + k) if k <= 6 else (k + 2) / (k - 2)
    return (1 + f ** sp.Rational(1, 3)) ** sp.Rational(3, 4)


def B2(k):
    if k <= 14:
        return (27 / (1 + k)) ** sp.Rational(1, 4)
    u = (k - 2 + sp.sqrt(k ** 2 - 12 * k - 12)) / 4
    return ((2 + u) ** 3 / (u * (k + u ** 2))) ** sp.Rational(1, 4)


# ------------------------------------------------------------------ 1. exact eliminations

E1_POLY = {"-1": "v**12 - 51*v**8 + 435*v**4 - 4913", "1": "27*v**12 - 513*v**8 - 639*v**4 - 6859",
           "6": "v**12 - 9*v**8 - 27*v**4 - 27", "10": "8*v**12 - 60*v**8 - 174*v**4 - 125",
           "14": "27*v**12 - 189*v**8 - 531*v**4 - 343", "30": "343*v**12 - 2205*v**8 - 5859*v**4 - 3375"}
E2_POLY = {"-1/2": "v**4 - 54", "1": "2*v**4 - 27", "10": "11*v**4 - 27", "14": "5*v**4 - 9",
           "20": "2079*v**8 - 5780*v**4 + 3993", "100": "12367551*v**8 - 16704100*v**4 + 3581577"}


def _same_poly(a, b):
    pa, pb = sp.Poly(sp.sympify(a), V), sp.Poly(sp.sympify(b, locals={"v": V}), V)
    return sp.Poly(pa.monic(), V) == sp.Poly(pb.monic(), V)


@pytest.mark.parametrize("k", list(E1_POLY))
def test_e1_by_elimination(k):
    kk = sp.Rational(k)
    root, mpoly = CK.crit_values(BASE + kk * X[0] ** 2 * X[1] ** 2, R3, 4, 1)
    assert _same_poly(mpoly, E1_POLY[k])
    assert abs(sp.N(root - B1(kk), 60)) < sp.Float("1e-40")


@pytest.mark.parametrize("k", list(E2_POLY))
def test_e2_by_elimination(k):
    kk = sp.Rational(k)
    root, mpoly = CK.crit_values(BASE + kk * MIXED, R3, 4, 1)
    assert _same_poly(mpoly, E2_POLY[k])
    assert abs(sp.N(root - B2(kk), 60)) < sp.Float("1e-40")


FACE_PAIRS = {
    "S3": ("c1**6+c2**6", "-c0**2+c0*c1*c2", 6, 4, sp.Rational(1, 4) * 2 ** sp.Rational(-2, 3), "256*v**3 - 1"),
    "U3": ("c1**4+c2**12", "-c0**2+c0*c1*c2", 12, 8, 2 ** sp.Rational(2, 3) * sp.sqrt(3) / 16, "1048576*v**6 - 27"),
    "M3": ("c1**6+c2**6", "-c0**3+c0*c1*c2", 6, 3, sp.sqrt(6) / 9, "27*v**2 - 2"),
}


@pytest.mark.parametrize("name", list(FACE_PAIRS))
def test_theorem_s_face_pairs_by_elimination(name):
    Dw, Rw, oD, oR, closed, poly = FACE_PAIRS[name]
    root, mpoly = CK.crit_values(sp.sympify(Dw, locals=LOC), sp.sympify(Rw, locals=LOC), oD, oR)
    assert _same_poly(mpoly, poly)
    assert abs(sp.N(root - closed, 60)) < sp.Float("1e-40")
    # and B is the one Theorem S gives
    case = {"S3": ("S3",), "U3": ("U3",), "M3": ("M3",)}[name][0]
    m, p0, a, p = next(c[1:] for c in F.SIGNED if c[0] == case)
    assert abs(float(F.theorem_s(m, p0, a, p)["B"]) / float(closed) - 1) < 1e-14


def test_e2_transition_resultant():
    u, k = sp.symbols("u k")
    res = sp.resultant(2 * u ** 2 - (k - 2) * u + (k + 2), sp.expand((2 + u) ** 3 * (1 + k) - 27 * u * (k + u ** 2)), u)
    assert sp.expand(res - (-432 * (k - 14) * (k + 1))) == 0


@pytest.mark.parametrize("name", ["X2", "X5"])
def test_sharp_threshold_polynomials_by_resultant(name):
    x, K = sp.symbols("x K")
    C1cubed = sp.Rational(27, 256)  # (3 2^(1/3)/8)^3
    if name == "X2":
        p1, p2 = sp.expand((x + 2 * x ** 4) ** 3 - C1cubed), sp.expand(K * x - (1 - 4 * x ** 3))
    else:
        p1, p2 = sp.expand((2 * x + x ** 4) ** 3 - 8 * C1cubed), sp.expand(K * x ** 2 - (1 - 4 * x ** 3))
    factors = [f for f, _ in sp.factor_list(sp.resultant(p1, p2, x))[1]]
    want = sum(c * K ** (3 * (4 - i)) for i, c in enumerate(F.KAPPA_C_POLY[name]))
    assert any(sp.expand(f - want) == 0 or sp.expand(f + want) == 0 for f in factors)
    roots = [r for r in sp.Poly(want, K).real_roots() if r > 0]
    assert any(abs(float(sp.N(r, 30)) - F.kappa_c_predicted(name)) < 1e-12 for r in roots)


# ------------------------------------------------------------------ 2. Theorem S in sympy

@pytest.mark.parametrize("case", F.SIGNED, ids=[c[0] for c in F.SIGNED])
def test_theorem_s_symbolic_equals_the_standard_library_form(case):
    name, m, p0, a, p = case
    q, g, C, K, e2 = CK.theorem_S(m, p0, a, p)
    t = F.theorem_s(m, p0, a, p)
    assert q == sp.Rational(t["q"].numerator, t["q"].denominator)
    exact = sp.Mul(*[sp.Integer(pr) ** sp.Rational(e.numerator, e.denominator) for pr, e in t["C"].e.items()])
    assert sp.simplify(C - exact) == 0
    assert abs(float(sp.N(K, 30)) / float(t["K"]) - 1) < 1e-13


# ------------------------------------------------------------------ 3. direct maximization (scipy)

DIRECT = {  # name: tolerance on |Delta - two-term| / (C s^gamma) at s = 1, 0.1, 0.01
    "S2": (3e-7, 1e-12, 1e-14), "S2b": (3e-7, 1e-12, 1e-14), "S3": (1e-9, 1e-14, 1e-14),
    "S3b": (1e-9, 1e-14, 1e-14), "S4": (1e-10, 1e-14, 1e-14), "S5": (1e-11, 1e-14, 1e-14),
    "S6": (1e-12, 1e-14, 1e-14), "U3": (3e-9, 1e-14, 1e-14), "U4": (1e-10, 1e-14, 1e-14),
    "M3": (2e-5, 1e-6, 5e-8), "M2q": (1e-11, 1e-14, 1e-14),
}


@pytest.mark.parametrize("name", list(DIRECT))
def test_theorem_s_two_term_expansion_by_scipy(name):
    m, p0, a, p = next(c[1:] for c in F.SIGNED if c[0] == name)
    n = len(a) + 1
    xs = sp.symbols(f"c0:{n}")
    D = xs[0] ** p0 + sum(xs[i] ** p[i - 1] for i in range(1, n))
    R = -xs[0] ** m + xs[0] * sp.Mul(*[xs[i] ** a[i - 1] for i in range(1, n)])
    q, g, C, K, e2 = CK.theorem_S(m, p0, a, p)
    Cf, Kf = mp.mpf(str(sp.N(C, 40))), mp.mpf(str(sp.N(K, 40)))
    for s, tol in zip((1.0, 0.1, 0.01), DIRECT[name]):
        v = CK.direct_max(D, R, xs, s, float(g), starts=300 if n <= 3 else 160)
        lead = Cf * mp.mpf(s) ** float(g)
        err = abs(v - lead + Kf * mp.mpf(s) ** float(e2)) / lead
        assert err < tol, (s, float(err))
        assert v <= lead * (1 + mp.mpf("1e-13"))  # the global bound


# ------------------------------------------------------------------ 4. the crossover curve (scipy)

_PSI = {}


def psi(name, kappa, starts=250):
    """Psi(kappa) for family `name`, compiled once per family (and per number of starts)."""
    key = (name, starts)
    if key not in _PSI:
        n, D0, m, R, _, _ = F.FAMILIES[name]
        xs = sp.symbols(f"c0:{n}")

        def expr(T):
            return sum(sp.Integer(c) * sp.Mul(*[x ** e for x, e in zip(xs, ex)]) for ex, c in T.items())
        mono = sp.Mul(*[x ** e for x, e in zip(xs, m)])
        _PSI[key] = CK.psi_factory(expr(D0), mono, expr(R), xs, starts=starts)
    return _PSI[key](float(kappa))


KAPPA_HALF = {"X1": 1.879082, "X2": 0.6901056, "X3": 3.752081, "X4": 2.434660, "X5": 1.168539, "X6": 1.694656}


@pytest.mark.parametrize("name", list(F.FAMILIES))
def test_kappa_half(name):
    C0, C1 = F.CONSTANTS[name]
    assert abs(float(psi(name, 0)) / C0 - 1) < 1e-12
    half = 0.5 * (C0 + C1)
    lo, hi = math.log(KAPPA_HALF[name]) - 0.05, math.log(KAPPA_HALF[name]) + 0.05
    assert psi(name, math.exp(lo)) > half > psi(name, math.exp(hi))
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if psi(name, math.exp(mid)) > half:
            lo = mid
        else:
            hi = mid
    assert abs(math.exp(0.5 * (lo + hi)) / KAPPA_HALF[name] - 1) < 2e-6


@pytest.mark.parametrize("name", list(F.TAIL))
def test_tail_law_out_to_a_million(name):
    lam, A = F.TAIL[name]
    C1 = F.CONSTANTS[name][1]
    ratios = [float((psi(name, kap) - C1) / (A * kap ** -lam)) for kap in (1e3, 1e4, 1e5, 1e6)]
    assert abs(ratios[-1] - 1) < 1e-4, ratios
    assert all(abs(b - 1) < abs(a - 1) for a, b in zip(ratios, ratios[1:])), ratios  # closing in
    k = (1e5, 1e6)
    ex = [float(psi(name, kap) - C1) for kap in k]
    assert abs(math.log(ex[1] / ex[0]) / math.log(k[1] / k[0]) + lam) < 1e-4  # fitted exponent


@pytest.mark.parametrize("name", ["X2", "X5"])
def test_sharp_threshold_by_bisection(name):
    C1 = mp.mpf(F.CONSTANTS[name][1])
    kc = F.kappa_c_predicted(name)
    lo, hi = kc * (1 - 1e-3), kc * (1 + 1e-3)
    assert psi(name, lo) - C1 > 1e-8 and abs(psi(name, hi) - C1) < 1e-13
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if psi(name, mid) - C1 > 1e-12:
            lo = mid
        else:
            hi = mid
    assert abs(0.5 * (lo + hi) - kc) < 1e-9


TABLE = [  # (k, s, value recorded by the direct maximization behind Proposition K's checks)
    (1e-2, 1e-2, "1.975"), (1e-2, 1e-4, "1.853"), (1e-2, 1e-6, "1.404"), (1e-2, 1e-8, "1.057"),
    (1e-2, 1e-10, "1.009"), (1e-2, 1e-12, "1.0014"), (1e-2, 1e-14, "1.0002"), (1e-2, 1e-16, "1.00003"),
    (1e-4, 1e-2, "1.99974"), (1e-4, 1e-4, "1.99837"), (1e-4, 1e-6, "1.98978"), (1e-4, 1e-8, "1.93780"),
    (1e-4, 1e-10, "1.68066"), (1e-4, 1e-12, "1.14767"), (1e-4, 1e-14, "1.02225"), (1e-4, 1e-16, "1.00350"),
]


@pytest.mark.parametrize("k,s,recorded", TABLE)
def test_the_tie_crossover_table(k, s, recorded):
    predicted = float(psi("X1", k * s ** -0.4) / mp.mpf(F.C_SIX))
    digits = len(recorded.split(".")[1])
    assert abs(predicted - float(recorded)) <= 0.5 * 10 ** -digits + 1e-6, predicted
