"""germ3d (Theorem PC) in the calculator: receipts, the exact site with engine laws, and a regression set.

Needs cypari2 (PARI/GP); skipped without it.  The regression set (data/germ3d_regression.json) is 50
random germs from experiments/complete_3d/families.py whose laws were checked against a theory-free
direct maximization; each must come back with the same exponent and the same exact constant.
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from pathlib import Path

import pytest

pytest.importorskip("cypari2")

from gitcalculator import germ3d  # noqa: E402
from gitcalculator.cone_site import (Cone, GermSite, Law, glue, orthants, polar_engine, refine,  # noqa: E402
                                     star)
from gitcalculator.realalg import RealAlg  # noqa: E402

SQUARE = [(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)]
KITE = [(2, 0, 1), (0, 1, 1), (-1, 0, 1), (0, -1, 1)]
DATA = Path(__file__).resolve().parent / "data" / "germ3d_regression.json"


# ---------------------------------------------------------------- receipts

def test_receipt_proves_k2():
    rec = germ3d.decide("x1^4+x2^2+x3^6", "-x1^2+x1*x3^2+x2*x3^3", rays=KITE)
    assert rec["verdict"] == "PROVED"
    assert rec["law"]["q"] == "2/3" and rec["law"]["C_exact"] == "1/432" and rec["law"]["gamma"] == "3"
    assert any("Theorem PC" in t for t in rec["theorems"])
    assert all(b for b in rec["provenance"]["files"].values())
    assert "PROVED   Delta(s) = C s^3" in germ3d.text(rec)


def test_receipt_decides_ce1_and_ce2_which_no_straight_cover_decides():
    for D in ("(x1^2+x2^2-x3^2/4)^2+x3^6", "(x1-x3^2)^2+x2^2+x3^6"):
        rec = germ3d.decide(D, "x3", rays=SQUARE)
        assert rec["verdict"] == "PROVED" and rec["law"]["q"] == "1/6" and rec["law"]["B"].startswith("1")


def test_receipt_fails_closed_outside_the_hypothesis():
    rec = germ3d.decide("(x1^2+x2^2-x3^2/4)^2", "x3", rays=SQUARE)
    assert rec["verdict"] == "OUTSIDE" and "law" not in rec


def test_receipt_interior_point_glues_orthants():
    # the Fisher counterexample of the bridge note: interior optimum, Delta ~ s^2 / 4
    rec = germ3d.decide("2*x1^2+2*x2^2", "-x1-x2-x1*x2", interior_dim=2)
    assert rec["verdict"] == "PROVED" and rec["law"]["C_exact"] == "1/4" and len(rec["pieces"]) == 4
    assert any("Proposition S2" in t for t in rec["theorems"])


def test_receipt_zero_response_at_q_one():
    rec = germ3d.decide("x1^2+x2^2+x3^2", "x1*x2+x3^2-x3^3", rays=[(1, 0, 0), (0, 1, 0), (0, 0, 1)])
    assert rec["verdict"] == "PROVED" and rec["law"]["response"] == "zero" and rec["law"]["q"] == "1"


# ---------------------------------------------------------------- the site with engine laws

@pytest.mark.parametrize("D", ["(x1^2+x2^2-x3^2/4)^2+x3^6", "(x1-x3^2)^2+x2^2+x3^6"])
def test_ce1_ce2_glue_exactly_over_covers(D):
    S = GermSite(D, "x3", polar_engine)
    sq = Cone(SQUARE)
    for pieces in (star(sq, (0, 0, 1)), refine([sq], 2),
                   [Cone([SQUARE[0], SQUARE[1], SQUARE[2]]), Cone([SQUARE[0], SQUARE[2], SQUARE[3]])]):
        ok, whole, joined = S.check_gluing(sq, pieces)
        assert ok and whole.q == F(1, 6)
    assert S.check_restriction(sq, Cone([(1, 1, 1), (0, 1, 1), (0, 0, 1)]))


def test_refinement_keeps_the_law_of_a_signed_channel():
    # N2-channel-x2 of PR 70: q = 2/3, C = 1/432
    S = GermSite("x2^2+x3^6", "-x1^2+x1*x3^2", polar_engine)
    sq = Cone(SQUARE)
    ok, whole, joined = S.check_gluing(sq, refine([sq], 2))
    assert ok and whole.q == F(2, 3) and whole.C().exact() == F(1, 432)


def test_fisher_quadrants_and_products():
    S = GermSite("2*x1^2+2*x2^2", "-x1-x2-x1*x2", polar_engine)
    laws = [S.law(c) for c in orthants(2)]
    assert sorted(str(l.C().exact()) if not l.zero_response() else "0" for l in laws) == ["0", "1/4", "1/8", "1/8"]
    assert glue(laws).C().exact() == F(1, 4)
    a = GermSite("x1^4", "x1", polar_engine).law(Cone([(1,)]))
    b = GermSite("x1^2", "x1", polar_engine).law(Cone([(1,)]))
    prod = GermSite("x1^4+x2^2", "x1+x2", polar_engine).law(Cone([(1, 0), (0, 1)]))
    assert a.times(b) == prod
    tie = GermSite("x1^2+x2^2", "x1+x2", polar_engine).law(Cone([(1, 0), (0, 1)]))
    assert b.times(b) == tie and tie.C().exact() == F(1, 2)


def test_stalk_sequence_can_tend_to_a_non_law():
    # Proposition S4: D = |x|^2, R = x1 on thin cones around the axis: q = 1/2 and B -> 0
    S = GermSite("x1^2+x2^2+x3^2", "x1", polar_engine)
    seq = S.stalk_sequence((0, 0, 1), [(1, 1, 0), (-1, 1, 0), (-1, -1, 0), (1, -1, 0)], [1, 2, 3, 4])
    Bs = [l.B for _, l in seq]
    assert all(l.q == F(1, 2) for _, l in seq)
    assert all(x > y for x, y in zip(Bs, Bs[1:]))


# ---------------------------------------------------------------- regression

CASES = json.loads(DATA.read_text())["cases"] if DATA.exists() else []
CONES = {"square": SQUARE, "kite": KITE}


@pytest.mark.parametrize("case", CASES, ids=[str(c["seed"]) for c in CASES])
def test_random_family_regression(case):
    law = polar_engine(case["D"], case["R"], CONES[case["cone"]])
    if case["q"] is None:
        assert law.is_zero()
        return
    assert law.q == F(case["q"])
    from gitcalculator import polar3d
    mp = polar3d.pari(case["B_minpoly"])
    d = int(polar3d.pari.poldegree(mp, polar3d.Xv))
    expected = RealAlg.root_near([F(str(polar3d.pari.polcoef(mp, i, polar3d.Xv))) for i in range(d + 1)],
                                 F(repr(case["B"])))
    assert law.B == expected


# ---------------------------------------------------------------- the arc that carries the law

def test_thin_channel_law_is_attained_along_its_arc():
    # Seed 261 of the families: the maximizers run in a channel too thin for the direct search, which
    # returns 0.  The engine's arc, rounded to rationals and evaluated exactly inside the cone, attains
    # the law: a lower bound for Delta(s) that tends to C s^3 with C = 4/27.
    pytest.importorskip("flint")
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "complete_3d"))
    import arc_lower
    import families as fam
    c = fam.random_case(261)
    rays = [(u, v, 1) for (u, v) in fam.CONES[c["cone"]]]
    out = arc_lower.check(c["D"], c["R"], fam.CONES[c["cone"]], rays, [F(1, 10 ** 8)], seed=261)
    assert out["q"] == "2/3"
    row = out["rows"][0]
    assert row["inside"] and abs(row["ratio"] - 1) < 1e-3


# ---------------------------------------------------------------- the fast test of (H)

def test_polya_shortcut_for_H():
    from gitcalculator import polar3d
    assert polar3d.lowest_form_positive("x1^6+x2^6+x3^6", SQUARE) == (6, 4)
    assert polar3d.lowest_form_positive("x1^2-x1*x2+x2^2", [(1, 0, 0), (0, 1, 0)]) == (2, 4)
    # the lowest form vanishes in the cone: no certificate, the polar test decides
    assert polar3d.lowest_form_positive("(x1^2+x2^2-x3^2/4)^2+x3^6", SQUARE) is None
    assert polar3d.lowest_form_positive("x1^4+x2^4-x3^4/100+x3^6", SQUARE) is None
    ok, L, _ = polar3d.check_H("(x1^2+x2^2-x3^2/4)^2+x3^6", SQUARE)
    assert ok and L == 6


def test_receipt_proves_pr2():
    # PR 77 section 8.3: no straight cover decides it; the polar test of (H) on this D used to run out of
    # PARI's stack, the Polya certificate settles (H) at once
    rec = germ3d.decide("x1^6+x2^6+x3^6", "-(x2-x1^2)^2+x3^5", SQUARE)
    assert rec["verdict"] == "PROVED"
    assert rec["law"]["q"] == "5/6"


# ---------------------------------------------------------------- the review's inputs (REVIEW.md section 5)

OCT = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


@pytest.mark.parametrize("name,D,R,rays,q,B", [
    # T2: all minors of [grad D, grad R] vanish; Lemma N, the rays carry the law
    ("T2", "x3^2", "x3", SQUARE, F(1, 2), F(1)),
    # T3: the lift over the axis needs a subresultant of order 5
    ("T3", "x1^6+x2^6+x1^4*x2^2+x1^2*x2^4+x3^2", "x3", SQUARE, F(1, 2), F(1)),
    # TB1: two rays offer B = 1 and 1 + 10^-400; the exact comparison keeps the larger
    ("TB1", "x1^2+x2^2+x3^2+10*(x1*x2+x2*x3+x1*x3)", "x1+(1+10^(-400))*x2-10*x3", OCT, F(1, 2), 1 + F(1, 10**400)),
    # T5: a tiny exact coefficient has an exact sign
    ("T5", "x1^2+x2^2+x3^2", "10^(-300)*x3", SQUARE, F(1, 2), F(1, 10**300)),
    # AD1: the law is attained on a whole polar surface (Lemma S)
    ("AD1", "(x1^2+x2^2-x3^2/4)^2+(x3^2+x1*x3)^3", "x3^2+x1*x3", SQUARE, F(1, 3), F(1)),
    # the second all-minors input of the review: D = R, a q = 1 law on the orthant
    ("DeqR", "(x1+x2+x3)^2", "(x1+x2+x3)^2", OCT, F(1), F(1)),
    # LR2: q >= 1 is still an exact law of rho
    ("LR2", "x1^2+x2^2+x3^2", "-(x1-x2)^2+x3^4-x3^2*(x1+x2)^2", OCT, F(2), F(1)),
])
def test_review_inputs(name, D, R, rays, q, B):
    from gitcalculator import polar3d
    r = polar3d.Germ(D, R, rays, seed=1).decide()
    assert r.q == q
    assert r.B_exact == RealAlg.rational(B)


def test_R_identically_zero():
    from gitcalculator import polar3d
    r = polar3d.Germ("x1^2+x2^2+x3^2", "0", SQUARE).decide()
    assert r.law == "zero" and r.q is None


def test_decide_checks_its_hypotheses():
    from gitcalculator import polar3d
    with pytest.raises(ValueError):
        polar3d.Germ("x3^2+x1", "x3", SQUARE).decide()          # D < 0 at (-x3, 0, x3): (H) fails
    with pytest.raises(ValueError):
        polar3d.Germ("x3^2", "x3+1", SQUARE).decide()          # R(0) != 0
    with pytest.raises(ValueError):
        polar3d.Germ("(x1^2+x2^2-x3^2/4)^2", "x3", SQUARE).decide()   # (H) fails
