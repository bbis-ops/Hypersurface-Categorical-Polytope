"""Tests for experiments/exact_theorem3.py: Theorem 3 decided exactly in any number of variables.

Needs sympy (skipped without it); the exact-theorem3 CI job installs it. Each expected verdict was
checked against an independent method: the Prop K review's numeric 4D/5D code (section 8.3 of
docs/RESEARCH_EXACT_N2.md), PR 69's numeric newton4d, fgc.decide in two and three variables, or a
hand argument (rand3-059, and the hand-built cases).
"""
from __future__ import annotations

import importlib.util
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

pytest.importorskip("sympy")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
_spec = importlib.util.spec_from_file_location("exact_theorem3", ROOT / "experiments" / "exact_theorem3.py")
X = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(X)
import feasible_germ_check as fgc  # noqa: E402

ND = [  # Prop K review section 8.3: (name, n, D, R, status, q_all)
    ('H1 4D tie', 4, 'c0**4+c1**4+c2**4+c3**4', 'c0+c1+c2+c3', 'law', '1/4'),
    ('H2 4D tie split by mixed terms', 4, 'c0**4+c1**4+c2**4+c3**4+c0**2*c1**2+c2**2*c3**2', 'c0+c1+c2+c3', 'law', '1/4'),
    ('H3 4D signed channel + c3^5', 4, 'c0**6+c1**6+c2**6+c3**6', '-c0**2+c0*c1*c2+c3**5', 'law', '2/3'),
    ('H4 4D signed channel + c3^4 (one weight, both)', 4, 'c0**6+c1**6+c2**6+c3**6', '-c0**2+c0*c1*c2+c3**4', 'law', '2/3'),
    ('H5 4D signed product channel', 4, 'c0**6+c1**6+c2**6+c3**6', '-c0**2+c0*c1*c2*c3', 'zero', '1'),
    ('H6 5D mixed signs', 5, 'c0**4+c1**4+c2**4+c3**4+c4**4', 'c0*c1-c2**2+c3*c4', 'law', '1/2'),
    ('H7 5D tie', 5, 'c0**4+c1**4+c2**4+c3**4+c4**4', 'c0+c1+c2+c3+c4', 'law', '1/4'),
    ('H8 5D signed channel', 5, 'c0**6+c1**6+c2**6+c3**6+c4**6', '-c0**2+c0*c1*c2+c3**5+c4**5', 'law', '2/3'),
    ('rev4d-00', 4, '(1)*c0**6+(1)*c1**6+(1)*c2**6+(1)*c3**8+(1/5)*c0**2*c1**2', '(1)*c1**1+(1)*c2**1*c3**2', 'law', '1/6'),
    ('rev4d-01', 4, '(1)*c0**4+(2)*c1**4+(1)*c2**6+(2)*c3**4+(1/5)*c0**2*c2**2', '(1)*c2**1+(-1)*c1**1*c3**1+(-1)*c0**1*c1**1', 'law', '1/6'),
    ('rev4d-02', 4, '(2)*c0**8+(2)*c1**2+(2)*c2**8+(1)*c3**8+(1/2)*c2**2*c3**2', '(1/2)*c1**2*c3**1+(-2)*c0**1*c1**1*c2**1+(1)*c2**1+(1)*c0**1*c2**1', 'law', '1/8'),
    ('rev4d-03', 4, '(1)*c0**4+(1)*c1**6+(2)*c2**8+(2)*c3**2+(1/5)*c0**2*c1**2', '(-1)*c2**1+(1/2)*c0**1+(-1)*c1**1+(1)*c0**1*c2**1', 'law', '1/4'),
    ('rev4d-04', 4, '(1)*c0**6+(1)*c1**6+(1)*c2**2+(1)*c3**4+(1/2)*c0**2*c3**2', '(-1)*c1**1+(1)*c2**1*c3**1+(1)*c1**1*c2**1', 'law', '3/4'),
    ('rev4d-05', 4, '(2)*c0**4+(1)*c1**2+(1)*c2**8+(2)*c3**4+(1)*c2**2*c3**2', '(1)*c1**2+(1)*c0**1*c2**2+(1/2)*c0**1', 'law', '1/4'),
    ('rev4d-06', 4, '(2)*c0**6+(2)*c1**6+(1)*c2**8+(1)*c3**8+(1)*c1**2*c2**2', '(2)*c0**1*c1**1+(2)*c1**1+(-1)*c0**1', 'law', '1/6'),
    ('rev4d-07', 4, '(1)*c0**8+(2)*c1**4+(1)*c2**6+(1)*c3**4+(1/5)*c0**2*c3**2', '(1/2)*c1**1*c2**1+(1)*c2**2', 'law', '1/3'),
    ('rev5d-00', 5, '(1)*c0**2+(2)*c1**4+(1)*c2**4+(1)*c3**8+(1)*c4**4+(1/2)*c3**2*c4**2', '(2)*c2**1*c3**1+(2)*c0**1*c1**1*c2**1+(1)*c0**1*c1**1*c3**1+(1)*c4**1', 'law', '1/4'),
    ('rev5d-01', 5, '(1)*c0**4+(1)*c1**4+(1)*c2**6+(1)*c3**4+(1)*c4**4+(1)*c1**2*c4**2', '(-1/2)*c1**1+(1)*c1**2*c3**1+(2)*c3**2*c4**1', 'law', '3/4'),
    ('rev5d-02', 5, '(2)*c0**6+(2)*c1**8+(1)*c2**2+(1)*c3**4+(1)*c4**2+(1/2)*c0**2*c3**2', '(1/2)*c0**1*c3**1+(-1/2)*c2**1+(-1/2)*c3**2*c4**1', 'law', '1/2'),
    ('rev5d-03', 5, '(1)*c0**2+(1)*c1**4+(2)*c2**8+(1)*c3**8+(2)*c4**4', '(-1/2)*c2**1+(1/2)*c3**1*c4**1', 'law', '3/8'),
]
CHARTS4 = [  # PR 69: the charts of P4a and P4b (name, D, R, status, q_all)
    ('P4a c0 >= 1 c1', 'c0**4 + 4*c0**3*c1 + 6*c0**2*c1**2 + 4*c0*c1**3 + 2*c1**4 + c2**4 + c3**4', '-c0**2 + c0*c2*c3 + c1*c2*c3', 'law', '3/4'),
    ('P4a c0 <= 1 c1', '2*c0**4 + 4*c0**3*c1 + 6*c0**2*c1**2 + 4*c0*c1**3 + c1**4 + c2**4 + c3**4', 'c0*c2*c3 - c1**2', 'law', '3/4'),
    ('P4b c0 >= 1 c1', 'c0**4 + 4*c0**3*c1 + 6*c0**2*c1**2 + 4*c0*c1**3 + 2*c1**4 + c2**6 + c3**6', 'c0**3 + 3*c0**2*c1 - c0**2 + 3*c0*c1**2 + c0*c2*c3 + c1**3', 'law', '2/3'),
    ('P4b c0 <= 1 c1', '2*c0**4 + 4*c0**3*c1 + 6*c0**2*c1**2 + 4*c0*c1**3 + c1**4 + c2**6 + c3**6', 'c0**3 - c1**2 - c1*c2*c3', 'law', '3/4'),
]
ORIGINALS3 = [  # PR 69 three-variable originals that face_signs_3d cannot decide (name, D, R)
    ('Z1', 'c0**4 + c1**4 + c2**4', 'c0**2*c2 - c0**2 + 2*c0*c1 - c1**2'),
    ('Z1b', 'c0**4 + c1**4 + c2**4', '-c0**2 + c0*c1*c2 + 2*c0*c1 - c1**2'),
    ('Z5', 'c0**4 + c1**4 + c2**4', '-c0**2 + 2*c0*c1 - c1**2 + c2**3'),
    ('Z8', 'c0**4 + c1**4 + c2**4', 'c0**3 - c0**2 + 2*c0*c1 - 2*c1**2 + 2*c1*c2 - c2**2'),
    ('Z9', 'c0**4 + c1**4 + c2**6', '-c0**2 + c0*c1*c2 + 4*c0*c1 - 4*c1**2'),
    ('G1', 'c0**4 + c1**4 + c2**4', '-c0**2 + c0*c1*c2 - 2*c0*c1 + 4*c0*c2 - c1**2 + 4*c1*c2 - 4*c2**2'),
    ('Q2', 'c0**8 + c1**8 + c2**8', '-c0**4 + 4*c0**3*c1 - 6*c0**2*c1**2 + c0**2*c2**4 + 4*c0*c1**3 - c1**4'),
    ('S1', 'c0**10 + c1**10 + c2**10', '-c0**6 + 6*c0**5*c1 - 15*c0**4*c1**2 + 20*c0**3*c1**3 - 15*c0**2*c1**4 + 6*c0*c1**5 + c0*c2**6 - c1**6'),
    ('H0', 'c0**6 + c1**6 + c2**6', '-c0**2 + 2*c0*c1 + 2*c0*c2**2 - c1**2 - 2*c1*c2**2 + c2**5 - c2**4'),
    ('K1', 'c0**4 + c1**4 + c2**6', 'c0**3 - c0**2 + 2*c0*c1 + c0*c2**2 - c1**2 - c1*c2**2'),
    ('T1', 'c0**6 + c1**6 + c2**6', '-c0**2 + 2*c0*c1 + c0*c2**2 - c1**2 - c1*c2**2 + c2**4'),
    ('T2', 'c0**6 + c1**6 + c2**6', '-c0**2 + 2*c0*c1 - c0*c2**2 - c1**2 + c1*c2**2 + c2**4'),
    ('Q1', 'c0**8 + c1**8 + c2**8', '-c0**4 + 4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3 + c0*c2**4 - c1**4 - c1*c2**4 + c2**6'),
    ('N1', 'c0**6 + c1**6 + c2**6', 'c0**4 + c0**2*c1 - c0**2*c2 - c0**2 + 2*c0*c1 - 2*c1**2 + 2*c1*c2 - c2**2'),
    ('G2', 'c0**6 + c1**6 + c2**6', '-c0**2 + c0*c1*c2**2 - 2*c0*c1 + c0*c2**2 + 4*c0*c2 - c1**2 + c1*c2**2 + 4*c1*c2 - 2*c2**3 - 4*c2**2'),
    ('H1', 'c0**8 + c1**8 + c2**8', '-c0**2 + 2*c0*c1 + c0*c2**3 + 2*c0*c2**2 - c1**2 - c1*c2**3 - 2*c1*c2**2 + c2**7 - c2**5 - c2**4'),
]

HARD = [  # (name, n, D, R, status, q_all, N1, N2)
    ("N1 fails on the top face", 4, "(c0**2-c1**2)**2+(c2**2-c3**2)**2", "c0+c1+c2+c3", "base", "1/4", False, True),
    ("N1 holds, mixed-sign top face", 4, "c0**4+c1**4+c2**4+c3**4-c0**2*c1**2-c2**2*c3**2", "c0*c1+c2*c3-c0**2",
     "law", "1/2", True, True),
    ("N1 fails on an irrational line", 4, "(c0**2-2*c1**2)**2+(c0-c2)**4+(c0-c3)**4", "c0*c1+c2*c3",
     "base", "1/2", False, True),
    ("N2 strict quartic (eps-shift proves no zero)", 4, "c0**8+c1**8+c2**8+c3**8",
     "-(c0**4+c1**4+c2**4+c3**4)+c0**2*c1**2+c1**2*c2**2+c2**2*c3**2+c0*c1*c2*c3**5", "zero", None, True, True),
    ("N2 irrational touch, nothing qualifies", 4, "c0**8+c1**8+c2**8+c3**8",
     "-(c0**2-2*c1*c2)**2-c3**4+c0*c1*c2*c3**2", "unresolved", None, True, False),
    ("N2 irrational line on the top face", 4, "c0**8+c1**8+c2**8+c3**8",
     "-((c0**2-2*c1**2)**2+(c0-c2)**4+(c0-c3)**4)+c0*c1*c2*c3**5", "unresolved", None, True, False),
    ("P4a carried to five variables", 5, "c0**4+c1**4+c2**4+c3**4+c4**4", "-(c0-c1)**2+c0*c2*c3*c4",
     "unresolved", "3/2", True, False),
    ("N2 strict in five variables", 5, "c0**6+c1**6+c2**6+c3**6+c4**6",
     "-(c0**2+c1**2+c2**2+c3**2+c4**2)+c0*c1+c2*c3+c0*c1*c2*c3*c4", "zero", None, True, True),
]


def verdict(D, R, n):
    r = X.theorem3(X.parse(D, n), X.parse(R, n))
    return r["status"], (None if r["q_all"] is None else str(r["q_all"])), r


@pytest.mark.parametrize("case", ND, ids=[c[0] for c in ND])
def test_review_four_and_five_variables(case):
    name, n, D, R, status, q = case
    s, qq, r = verdict(D, R, n)
    assert (s, qq) == (status, q)
    assert r["N1"] and r["N2"]


@pytest.mark.parametrize("case", CHARTS4, ids=[c[0] for c in CHARTS4])
def test_pr69_four_variable_charts(case):
    name, D, R, status, q = case
    assert verdict(D, R, 4)[:2] == (status, q)


def test_pr69_four_variable_originals_fail_n2():
    for D, R in [("c0**4+c1**4+c2**4+c3**4", "-(c0-c1)**2+c0*c2*c3"),
                 ("c0**4+c1**4+c2**6+c3**6", "-(c0-c1)**2+(c0-c1)*c2*c3+c0**3")]:
        s, _, r = verdict(D, R, 4)
        assert s == "unresolved" and r["N1"] and not r["N2"]


@pytest.mark.parametrize("case", ORIGINALS3, ids=[c[0] for c in ORIGINALS3])
def test_three_variable_cases_the_old_test_leaves_undecided(case):
    name, D, R = case
    assert fgc.decide(X.parse(D, 3), X.parse(R, 3))[0] == "undecided"
    s, _, r = verdict(D, R, 3)
    assert s == "unresolved" and not r["N2"]


def test_rand3_059_no_weight_qualifies():
    D, R = "c0**2*c1*c2**2 + c0**2 + 3*c1**2 + 3*c2**6 + c2**2", \
        "-c0**3*c1*c2 - 3*c0**2*c1*c2 - 2*c0*c1**3 + 3*c0*c1**2*c2**2 - c1**3*c2**3"
    assert fgc.decide(X.parse(D, 3), X.parse(R, 3))[0] == "undecided"
    assert verdict(D, R, 3)[:2] == ("zero", None)


@pytest.mark.parametrize("case", HARD, ids=[c[0] for c in HARD])
def test_hand_built(case):
    name, n, D, R, status, q, n1, n2 = case
    s, qq, r = verdict(D, R, n)
    assert (s, qq, r["N1"], r["N2"]) == (status, q, n1, n2)


@pytest.mark.parametrize("dim,gen", [(2, fgc.random_pair_2d), (3, fgc.random_pair_3d)])
def test_agrees_with_fgc_where_it_decides(dim, gen):
    rng = random.Random(20261225)
    seen = 0
    for _ in range(60):
        D, R = gen(rng)
        if not R:
            continue
        ref, q = fgc.decide(D, R)
        r = X.theorem3(D, R)
        if ref == "undecided":
            continue
        seen += 1
        assert r["status"] == ref
        if ref in ("law", "unresolved", "base"):
            assert r["q_all"] == q
    assert seen > 40


@pytest.mark.parametrize("expr,n,zero", [
    ("-(c0-c1)**2", 2, True),
    ("-c0**2+c0*c1-c1**2", 2, False),
    ("-(c0-c1)**2-(c1-c2)**2-(c2-2*c3)**2", 4, True),
    ("-(c0-c1)**2*c2**2-c0**4-c1**4-c2**4+c0**2*c1**2", 3, False),
])
def test_zero_test_with_and_without_shortcuts(expr, n, zero):
    for fast in (True, False):
        X.FAST = fast
        try:
            assert X.classify(X.parse(expr, n))["zero"] is zero
        finally:
            X.FAST = True


def test_classify_abstains_when_a_proper_face_vanishes():
    c = X.classify(X.parse("-(c0-c1)**2-c2**2*c0", 3))
    assert c["zero"] is None and not c["pos"]


def test_simplest_rational_and_faces():
    assert X.simplest_between(Q(1, 3), Q(1, 2)) == Q(2, 5)
    assert X.simplest_between(Q(5, 2), Q(8, 3)) == Q(13, 5)
    square = X.faces([(0, 0), (1, 0), (0, 1), (1, 1)])
    assert len(square) == 9
