"""docs/RESEARCH_ZERO_SET_Q1.md: the zero-set step at q = 1 (the valley rule).

Exact parts (sympy): the valley predictions, the literal zero-set rule's different answers on V1 and
V2, and the exact one-variable reductions of section 2. Direct parts: theory-free maxima of the
original sR - D (experiments/zero_set_q1_numeric/direct_q1.py, no D*, no valley, no Newton data)
against the valley rule and against the literal rule. Nothing here is independently reviewed.
"""
from __future__ import annotations

import mpmath as mp
import pytest
import sympy as sp

from conftest import numeric_dir

numeric_dir("zero_set_q1_numeric")

import direct_q1  # noqa: E402
import valley as V  # noqa: E402

V1 = ("(c0-c1)**2 + c0**2*(c0-c1) + c0**4", "2*c0*c1")
V2 = ("(c0-c1+c0**2)**2 + c0**6", "2*c0*c1")
V3 = ("(c0-c1)**2 + c0**4", "2*c0*c1 + 3*c0*(c0-c1)")
INTERIOR_SUP = ("(c0-c1)**2 + c0**4", "2*c0*c1")
V5 = ("(c0-c1+c0**2)**4 + c0**10", "4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3")
TC2 = ("(c0-c1+c0**2)**4 + c0**10", "c0**2 + c1**2")


@pytest.mark.parametrize("case, gamma, C", [
    (INTERIOR_SUP, sp.Integer(2), sp.Integer(1)),
    (V1, sp.Integer(2), sp.Rational(4, 3)),
    (V2, sp.Rational(3, 2), 4 * sp.sqrt(6) / 9),
    (V3, sp.Integer(2), sp.Integer(1)),
    (V5, sp.Rational(5, 3), 12 * sp.cbrt(10) / 25),
    (TC2, sp.Rational(5, 4), 8 * sp.Integer(2) ** sp.Rational(1, 4) * sp.Integer(5) ** sp.Rational(3, 4) / 25),
])
def test_valley_prediction_exact(case, gamma, C):
    p = V.predict(*case)
    assert p["valley"]["gamma"] == gamma
    assert sp.simplify(p["valley"]["C"] - C) == 0


def test_literal_rule_disagrees_on_v1_and_v2():
    z1 = V.predict(*V1)["Zrule"]
    z2 = V.predict(*V2)["Zrule"]
    assert (z1["gamma"], z1["C"]) == (2, 1)            # valley: 2, 4/3
    assert (z2["gamma"], z2["C"]) == (2, 1)            # valley: 3/2, 4 sqrt 6 / 9


def test_exact_reductions_of_section_2():
    y, L, M, e = sp.symbols("y L M e", real=True)
    # V1: eps R - D* is a concave quadratic in L; its max is the stated one-variable polynomial.
    f1 = e * 2 * y * (y - L) - (L ** 2 + y ** 2 * L + y ** 4)
    L1 = sp.solve(sp.diff(f1, L), L)[0]
    assert sp.expand(f1.subs(L, L1) - ((2 * e + e ** 2) * y ** 2 + e * y ** 3 - sp.Rational(3, 4) * y ** 4)) == 0
    # V2: with M = L + y^2, the same in M.
    f2 = e * 2 * y * (y - (M - y ** 2)) - (M ** 2 + y ** 6)
    M2 = sp.solve(sp.diff(f2, M), M)[0]
    assert sp.expand(f2.subs(M, M2) - ((2 * e + e ** 2) * y ** 2 + 2 * e * y ** 3 - y ** 6)) == 0


def _direct(case, n, s, scale, Lbox=0.5, **kw):
    Ds, R = case
    Df = direct_q1.compile_poly(f"({Ds}) + ({R})", n)
    Rf = direct_q1.compile_poly(R, n)
    return direct_q1.delta(Df, Rf, n, s, scale, Lbox=Lbox, **kw)[0]


def _valley_value(case, eps):
    p = V.predict(*case)
    fD = sp.lambdify(V.y, p["DV_poly"], "mpmath")
    fR = sp.lambdify(V.y, p["RV_poly"], "mpmath")
    g = lambda t: eps * fR(t) - fD(t)
    # best point of a log grid in y, then the nearby critical point of g
    t0 = max((mp.mpf(10) ** (-k / mp.mpf(50)) for k in range(1, 600)), key=g)
    t1 = mp.findroot(lambda u: mp.diff(g, u), t0)
    return max(g(t0), g(t1))


@pytest.mark.parametrize("name, case, literal_floor", [
    ("interior-sup", INTERIOR_SUP, None),
    ("V1", V1, 1.3),
    ("V2", V2, 100.0),
    ("V3", V3, None),
])
def test_direct_maximum_follows_the_valley(name, case, literal_floor):
    eps = mp.mpf("1e-4")
    assert _direct(case, 2, 1 - mp.mpf("1e-3"), mp.mpf("1e-12")) == 0
    val = _valley_value(case, eps)
    d = _direct(case, 2, 1 + eps, val)
    assert abs(d / val - 1) < 1e-3, (name, float(d / val))
    if literal_floor is not None:
        z = V.predict(*case)["Zrule"]
        lit = mp.mpf(sp.N(z["C"], 30)) * eps ** mp.mpf(sp.N(z["gamma"], 30))
        assert d / lit > literal_floor, (name, float(d / lit))


def test_w1_three_variables():
    direct_q1.FAST = True
    try:
        case = ("(c0-c1+c2**2)**2 + c0**4 + c2**4", "2*c0*c1 + c2**2")
        eps = mp.mpf("1e-4")
        # A coarser 3D grid than the note's runs (28 points a side, 2 polished starts per chart)
        # keeps the numeric job short; it reaches the same maximum (ratio 1.0081654 in both).
        d = _direct(case, 3, 1 + eps, eps ** 2, npts={1: 2000, 2: 240, 3: 28}, top=2)
    finally:
        direct_q1.FAST = False
    assert abs(d / (mp.mpf(5) / 4 * eps ** 2) - 1) < 0.02          # valley rule: 5/4 (ratio 1.0082)
    assert d / (mp.mpf(9) / 8 * eps ** 2) > 1.1                    # literal rule: 9/8 (ratio 1.120)
