"""Numeric checks for docs/RESEARCH_PROPK_EXTENSIONS.md (needs numpy, scipy, sympy, mpmath).

These cover what the standard-library tests in tests/test_propk_extensions.py cannot:

1. The 3D cover rule (§1.2): under the cover the rule picks (a ray on the zero direction of D's
   lowest part: ``star8`` on the square pyramid, ``axis8`` on the kite), the note's numeric Newton
   code decides every piece, and Prop K-D's constant matches direct maximization of sR - D over
   the pyramid at s = 1e-8 to 1e-4. K2 and the twelve seeded random cones (seed 2412).
2. The seeded random cases: the rho law at q_all >= 1 (seeds 7 and 8), and the Lemma A cases
   (seed 31) classified as sub-critical (onset law) or super-critical (threshold below s*, set by
   the box) from the Newton data of D* alone, then checked against direct search. Where the
   calculator's own exact Theorem 3 decides a random pair, its q_all and B must agree too.
3. The flat and super-critical onsets of Theorem T (critical-layer, tilted-q1, super-critical).
4. Exact 3D constants by sympy (Groebner eliminants and exact root isolation), compared with the
   closed forms, with the note's numeric sup and with the calculator's own numeric 3D sup.

Deterministic: fixed seeds, fixed grids, Nelder-Mead from fixed starts, pinned versions. The
direct searches are floating point, so their comparisons carry tolerances (stated per test).
"""
from __future__ import annotations

import os

# One BLAS thread per test worker: with pytest -n auto, threaded BLAS in every worker
# oversubscribes the runner and slows this file many times over.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import math  # noqa: E402
from fractions import Fraction as Fr  # noqa: E402

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from conftest import ROOT, numeric_dir  # noqa: E402

numeric_dir("propk_extensions_numeric")
import direct as DM  # noqa: E402
import exact3d  # noqa: E402
import newtonk as NK  # noqa: E402
import part1_nonsimple as P1  # noqa: E402
import part2_qge1 as P2  # noqa: E402
import part3_absorption as P3  # noqa: E402

import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("propk_extensions", ROOT / "experiments" / "propk_extensions.py")
EX = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(EX)
from gitcalculator import propk  # noqa: E402


def close(a, b, rel):
    return abs(a - b) <= rel * abs(b)


# ------------------------------------------------------------------ 1. the 3D cover rule

CASES_3D = {"K2-kite-signed": P1.CASES["K2-kite-signed"]}
CASES_3D.update(P1.random_cases(12, 2412))


@pytest.mark.parametrize("name", list(CASES_3D))
def test_cover_rule_decides_and_matches_direct(name):
    Dx, Rx, poly, _ = CASES_3D[name]
    cover = "star8" if poly == P1.SQUARE else "axis8"
    pred = P1.predict(Dx, Rx, poly, only={cover})[cover]["prediction"]
    assert "verdict" not in pred or pred["verdict"].startswith("zero"), pred      # the rule's cover decides
    if "C" in pred:
        g = Fr(pred["gamma"])
        s = 1e-8
        v, _ = P1.direct(Dx, Rx, poly, s, nh=60)
        assert close(float(v), pred["C"] * s ** float(g), 1e-4), (float(v), pred)
    else:
        for s in (1e-6, 1e-8):
            assert P1.direct(Dx, Rx, poly, s, nh=40)[0] == 0


# ------------------------------------------------------------------ 2. seeded random cases

RHO_RANDOM = P2.random_rho_cases(10, 2, 7) + P2.random_rho_cases(5, 3, 8)


@pytest.mark.parametrize("case", RHO_RANDOM, ids=[c[0] for c in RHO_RANDOM])
def test_random_rho_law(case):
    name, d, r, n = case
    D, R = NK.parse(d, n), NK.parse(r, n)
    A = NK.analyse(D, R, n)
    q, B = A["q_all"], A["B"]
    assert q >= 1 and A["N1"] and A["N2p"]
    status, q_calc = EX.theorem3(D, R)
    if status in ("law", "zero"):                 # the calculator's exact Theorem 3 decided it
        assert q_calc == q
        assert close(EX.b_constant(D, R, q)[0], float(B), 1e-9)
    t = 1e-10
    v, _ = DM.rho_orthant(D, R, n, t)
    assert close(float(v), float(B) * t ** float(q), 2e-3)


ABSORPTION = [c for c in P3.CASES if c[0] in ("A2-shared+extra",)] + P3.random_cases(12, 31)


@pytest.mark.parametrize("case", ABSORPTION, ids=[c[0] for c in ABSORPTION])
def test_random_lemma_a_next_order(case):
    name, d, r, n = case
    D = NK.parse(d, n) if isinstance(d, str) else d
    R = NK.parse(r, n) if isinstance(r, str) else r
    s0 = P3.lemmaA(D, R)[0]
    A = NK.analyse(D, R, n)
    q, B = A["q_all"], A["B"]
    assert q >= 1                                                   # Prop A1
    assert EX.theorem3(D, R) == ("zero", q)                          # and the calculator agrees
    if q > 1:                                                       # Prop A2: rho law, no local edge
        t = 1e-10
        assert close(float(DM.rho_orthant(D, R, n, t)[0]), float(B) * t ** float(q), 2e-3)
        # the box threshold keeps growing as the box shrinks (at least doubling from L = 0.1 to 0.01)
        assert 1 / P3.sup_ratio_box(D, R, n, 0.01) > 2 / P3.sup_ratio_box(D, R, n, 0.1)
        return
    Bq = P2.rational_B(B)
    s_star = 1 / Bq
    assert s0 <= s_star                                             # Prop A3
    Dst = NK.sub(D, R, s_star)
    AD = NK.analyse(Dst, R, n)
    box = {L: 1 / P3.sup_ratio_box(D, R, n, L) for L in (0.1, 0.01)}
    ss = mp.mpf(s_star.numerator) / s_star.denominator
    if AD["D_faces_nonneg"]:
        # sub-critical by D*'s Newton data: the box threshold is s* and the onset follows Prop K on (D*, R)
        assert AD["D_convenient"] and AD["N1"] and AD["N2"] and AD["q_all"] < 1
        assert all(close(v, float(s_star), 1e-6) for v in box.values())
        e = mp.mpf(10) ** -6
        v, _ = DM.delta_orthant(D, R, n, ss + e, L=0.1)
        gm = mp.mpf(AD["gamma"].numerator) / AD["gamma"].denominator
        assert close(float(v / (AD["C"] * e ** gm)), 1.0, 1e-2)
        assert DM.delta_orthant(D, R, n, ss * (1 - mp.mpf("1e-3")), L=0.1)[0] == 0
    else:
        # super-critical: the threshold lies below s*, above s0, and climbs as the box shrinks
        assert float(s0) <= box[0.1] <= box[0.01] < float(s_star)


# ------------------------------------------------------------------ 3. flat and super-critical onsets

@pytest.mark.parametrize("name,D,R", [
    ("critical-layer", "c0^2+c1^2", "c0^2"),
    ("tilted-q1", "c0^2+c1^4+c0*c1", "c0*c1 - c1^3 + c0^2"),
])
def test_flat_onset(name, D, R):
    # D* vanishes on the axis c1 = 0, where R = c0^2; on [0, L]^2 the slope tends to max R there, L^2.
    D, R = NK.parse(D, 2), NK.parse(R, 2)
    assert NK.analyse(D, R, 2)["q_all"] == 1 and P2.rational_B(NK.analyse(D, R, 2)["B"]) == 1
    Dst = NK.sub(D, R, Fr(1))
    assert all(m[1] > 0 for m in Dst)                               # D* = 0 on c1 = 0: not strict
    L = 0.5
    assert DM.delta_orthant(D, R, 2, mp.mpf(1) - mp.mpf("1e-3"), L=L)[0] == 0
    e = mp.mpf(10) ** -6
    assert close(float(DM.delta_orthant(D, R, 2, 1 + e, L=L)[0] / e), L * L, 1e-3)


def test_supercritical_onset():
    # D = c0^2 + c1^2, R = c0^2 + c0^3: sup over [0, L]^2 of R/D is 1 + L, so the box threshold is
    # 1/(1 + L) < s* = 1, and the response is already positive at s*.
    D, R = NK.parse("c0^2+c1^2", 2), NK.parse("c0^2+c0^3", 2)
    AD = NK.analyse(NK.sub(D, R, Fr(1)), R, 2)
    assert not AD["D_faces_nonneg"]
    for L in (0.5, 0.1, 0.01):
        assert close(1 / P3.sup_ratio_box(D, R, 2, L), 1 / (1 + L), 1e-9)
    assert DM.delta_orthant(D, R, 2, mp.mpf(1) - mp.mpf("1e-3"), L=0.5)[0] > 0


# ------------------------------------------------------------------ 4. exact 3D constants

EXACT_3D = [
    # name, D, R, deciding weight, q, exact B^b, exact C^(b-a) or None
    ("3D signed channel", "c0^6+c1^6+c2^6", "-c0^2+c0*c1*c2", (2, 1, 1), Fr(2, 3), sp.Rational(1, 256), sp.Rational(1, 1728)),
    ("absorbed-3d, D*", "c0^4+c1^4+c2^4", "c0*c1*c2", (1, 1, 1), Fr(3, 4), sp.Rational(1, 27), sp.Rational(1, 256)),
    ("boundary-sup-3d, D*", "c2^3+c1^2-c0*c1+c0^2", "c0*c1+c2^2-c2^3", None, Fr(2, 3), sp.Integer(1), sp.Rational(4, 27)),
    ("3d-a (q = 3/2)", "c0^2+c1^2+c2^2", "c0*c1*c2", (1, 1, 1), Fr(3, 2), sp.Rational(1, 27), None),
    ("3d-b (q = 5/4)", "c0^4+c1^4+c2^4", "c0^2*c1^2*c2-c2^5", (1, 1, 1), Fr(5, 4), sp.Rational(16, 9375), None),
]


@pytest.mark.parametrize("name,d,r,w,q,V,Ck", EXACT_3D, ids=[e[0] for e in EXACT_3D])
def test_exact_3d_constant(name, d, r, w, q, V, Ck):
    D, R = NK.parse(d, 3), NK.parse(r, 3)
    A = NK.analyse(D, R, 3)
    assert A["q_all"] == q
    w = w or A["B_weight"]
    Vx, Bx = exact3d.sup_ratio_exact(NK.face(R, w), NK.face(D, w), q)
    assert abs(sp.N(Vx - V, 60)) < sp.Float("1e-50")                # exact value, to 50 digits
    assert close(float(A["B"]), float(sp.N(Bx, 30)), 1e-10)          # the note's numeric sup
    if Ck is not None:
        k = q.denominator - q.numerator
        assert abs(sp.N(exact3d.propk_constant_power(q, Vx) - Ck ** k, 60)) < sp.Float("1e-50")
    # the calculator's own numeric 3D sup at the same weight, a lower estimate
    (od, dp), (orr, rp) = EX.fgc.part(D, w), EX.fgc.part(R, w)
    calc = propk._sup_3d(dp, rp, q)
    assert calc is not None and close(calc, float(sp.N(Bx, 30)), 1e-9)
