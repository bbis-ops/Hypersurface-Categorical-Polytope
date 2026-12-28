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


# ---------------------------------------------------------------- the linear test of (H) (Proposition H')

@pytest.mark.parametrize("D,rays,holds,L", [
    ("(x1^2+x2^2-x3^2/4)^2+x3^6", SQUARE, True, F(6)),
    ("(x1-x3^2)^2+x2^2+x3^6", SQUARE, True, F(6)),
    ("x1^2+x2^2+x3^4", SQUARE, True, F(4)),
    ("x1^4+x2^2+x3^6", KITE, True, F(6)),
    ("x1^4+x2^4+x3^4", OCT, True, F(4)),
    ("(x1^2+x2^2-x3^2/4)^2", SQUARE, False, None),
    ("x1^4+x2^4-x3^4/100+x3^6", SQUARE, False, None),
])
def test_linear_and_sphere_tests_of_H_agree(D, rays, holds, L):
    from gitcalculator import polar3d
    for method in ("linear", "sphere"):
        ok, LL, _ = polar3d.check_H(D, rays, method=method, polya=False)
        assert ok == holds and LL == L


def test_linear_test_of_H_on_many_polar_lines():
    # the sphere test needs minutes or runs out of memory on these; the linear one takes about a second
    from gitcalculator import polar3d
    assert polar3d.check_H("x1^2*x2^2+x1^6+x2^6+x3^8", SQUARE, polya=False)[:2] == (True, F(8))      # SW1
    assert polar3d.check_H("(x1^2+x2^2-x3^2/4)^2+x1^6+x2^6+x3^6", SQUARE, polya=False)[:2] == (True, F(6))


# ---------------------------------------------------------------- seed 231 and exact real roots

def test_seed_231_is_decided():
    # it timed out (1200 s) when the curve was cut out by random combinations of all three polar minors;
    # pairs of the minors' factors through 0 give a resultant of much lower degree
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "complete_3d"))
    import families as fam
    from gitcalculator import polar3d
    c = fam.random_case(231)
    rays = [(u, v, 1) for (u, v) in fam.CONES[c["cone"]]]
    r = polar3d.Germ(fam.to_pari_str(c["D"]), fam.to_pari_str(c["R"]), rays, seed=231).decide()
    assert r.q == F(1, 4) and r.B_exact == RealAlg.rational(2)     # along (x1, -x1^2/2, x1): D ~ x1^4, R ~ 2 x1


def test_real_roots_closer_than_the_working_precision():
    from gitcalculator import polar3d
    X = polar3d.Xv
    # two real roots 1 +- sqrt(2) 10^-350, closer than the 1100-bit approximations: exact bisection
    rs = polar3d.real_roots_certified(polar3d.pari("X^2-2*X+1-2*10^(-700)"), X)
    assert len(rs) == 2 and rs[0].hi <= rs[1].lo
    # (X-1)^4 - 5 10^-820: two real roots and two complex ones with imaginary part about 1.5 10^-205
    # (a test |Im z| < 10^-200 counted 4 real roots)
    assert len(polar3d.real_roots_certified(polar3d.pari("(X-1)^4-5*10^(-820)"), X)) == 2


def test_maximizers_on_two_lines_closer_than_the_working_precision():
    # quadrant, D = (x1+x2)^8; R is built so that the maximizers on each level lie on the two lines
    # x2 - x1 = +-s (x1 + x2)/(1 -+ s), s = 10^-350/sqrt(2); the larger value is at the minus sign.
    from gitcalculator import polar3d
    pari = polar3d.pari
    k = 350
    pari("hh(u,v) = u^2 - 2*10^(-%d)*((v-u)/2)^2" % (2 * k))
    Ruv = pari("-10^(%d)*subst(intformal(hh(w,v)*w, w), w, u)" % (4 * k))
    R = pari.substvec(Ruv, [pari("u"), pari("v")], [pari("x2-x1"), pari("x1+x2")])
    r = polar3d.Germ("(x1+x2)^8", str(R), [(1, 0), (0, 1)], seed=1).decide()
    assert r.q == F(1, 2)
    sq = pari("Mod(ss, ss^2 - 10^(-%d)/2)" % (2 * k))
    val = lambda u: pari.substvec(Ruv, [pari("u"), pari("v")], [u, pari(1)])
    bp, bm = val(sq / (1 + sq)), val(-sq / (1 - sq))
    old = pari.default("realprecision")
    pari.set_real_precision(3000)
    emb = lambda e: pari.subst(pari.lift(e), pari("ss"), pari("sqrt(1/2)*10^(-%d)" % k))
    tofr = lambda x: F(int(pari.round(x * pari(10) ** 2900)), 10 ** 2900)
    P, M = tofr(emb(bp)), tofr(emb(bm))
    pari.set_real_precision(int(old))
    assert M > P
    assert r.B_exact.lo < M < r.B_exact.hi and not (r.B_exact.lo < P < r.B_exact.hi)


# ---------------------------------------------------------------- the second review's inputs (REVIEW_PR81.md)

QUAD = [(1, 0), (0, 1)]


def _cluster_D(e):
    # P = c1 a^2 b - 2 a b^2 + c3 b^3, D = P + a^4 on the quadrant: (H) holds (the quadratic factor of P has
    # negative discriminant), and the polar curve of (|x|^2, D) has two branches 2.8 10^-e apart
    d2 = F(1, 10 ** (2 * e))
    lam = 3 - 2 * d2
    c1 = lam * (1 - 2 * d2)
    c3 = (lam - 4 + 2 * c1) / 3
    return "(%s)*x1^2*x2+(-2)*x1*x2^2+(%s)*x2^3+x1^4" % (c1, c3)


@pytest.mark.parametrize("method", ["linear", "sphere"])
def test_H_holds_with_polar_branches_closer_than_the_precision(method):
    from gitcalculator import polar3d
    ok, L, _ = polar3d.check_H(_cluster_D(300), QUAD, method=method)
    assert ok and L == 4


def test_cluster_germ_is_proved_not_outside():
    rec = germ3d.decide(_cluster_D(300), "x2", rays=QUAD)
    assert rec["verdict"] == "PROVED" and rec["law"]["q"] == "1/3"


def test_real_roots_of_tiny_clusters():
    from gitcalculator import polar3d
    X = polar3d.Xv
    for f, n in (("X^2-3*10^(-560)", 2), ("(X-1)^2-2*10^(-600)", 2), ("X^3-3*10^(-600)*X", 3)):
        rs = polar3d.real_roots_certified(polar3d.pari(f), X)
        assert len(rs) == n and all(a.hi <= b.lo for a, b in zip(rs, rs[1:]))


def test_power_of_an_irrational_base_with_a_close_conjugate():
    from gitcalculator.realalg import RealAlg
    # the root of (x - 2)^2 - 2 10^-140 in (2, 3); its conjugate is 2.8 10^-70 away
    x = RealAlg([F(4) - 2 * F(1, 10 ** 140), F(-4), F(1)], F(2), F(3))
    y = x.power(F(1, 2))
    assert y * y == x


def test_near_tie_of_conjugate_B_values():
    # D = x1^2 + x2^2, R a cubic whose two maximizing rays are 2.8 10^-30 apart: q = 3/2
    d2 = F(1, 10 ** 60)
    c1 = 1 - 2 * d2
    R = "(2/3)*x1^3+(%s)*x1^2*x2+(%s)*x2^3" % (c1, (1 + 2 * c1) / 3)
    rec = germ3d.decide("x1^2+x2^2", R, rays=QUAD)
    assert rec["verdict"] == "PROVED" and rec["law"]["q"] == "3/2"


def test_rays_out_of_cyclic_order_are_refused_before_the_polya_test():
    from gitcalculator import polar3d
    rays = [SQUARE[0], SQUARE[2], SQUARE[1], SQUARE[3]]
    with pytest.raises(ValueError):
        polar3d.check_H("x3^3+2*x2*(x2^2-x1^2)", rays)


def test_sign_of_an_isolated_zero():
    from gitcalculator.realalg import RealAlg
    assert RealAlg([F(0), F(-1), F(1)], F(-1, 3), F(1, 2)).sign() == 0


# --- third review of PR 81 ----------------------------------------------------------------------

@pytest.mark.parametrize("rays", [SQUARE + [SQUARE[0]], [SQUARE[0], SQUARE[1], SQUARE[1], SQUARE[2], SQUARE[3]],
                                  SQUARE + [(2, 2, 2)]])
def test_repeated_or_proportional_rays_are_refused(rays):
    # a repeated ray gave a zero facet normal; every interior arc was then judged outside the cone and germ3d
    # said PROVED with q = 1/2 for E1 (right: 1/4) and q = 1/4 for CE1 (right: 1/6)
    from gitcalculator import polar3d
    with pytest.raises(ValueError):
        polar3d.Germ("x1^2+x2^2+x3^4", "x3", rays)
    with pytest.raises(ValueError):
        Cone(rays)
    for D in ("x1^2+x2^2+x3^4", "(x1^2+x2^2-x3^2/4)^2+x3^6", "(x1^2+x2^2-x3^2/4)^2-x3^6"):
        assert germ3d.decide(D, "x3", rays=rays)["verdict"] != "PROVED"


def test_a_redundant_ray_on_a_facet_is_still_fine():
    rays = [SQUARE[0], (0, 1, 1), SQUARE[1], SQUARE[2], SQUARE[3]]
    rec = germ3d.decide("(x1^2+x2^2-x3^2/4)^2+x3^6", "x3", rays=rays)
    assert rec["verdict"] == "PROVED" and rec["law"]["q"] == "1/6" and rec["law"]["B"] == "1"


def test_a_cone_containing_a_line_is_refused():
    from gitcalculator import polar3d
    rays = [(1, 0, 0), (0, 1, 1), (-1, 0, 0), (0, -1, 1)]
    with pytest.raises(ValueError):
        polar3d.Germ("x1^2+x2^2+x3^4", "x3", rays).decide(check=False)
    with pytest.raises(ValueError):
        Cone(rays)


def test_H_failure_has_its_own_exception():
    from gitcalculator import polar3d
    with pytest.raises(polar3d.HypothesisFails):
        polar3d.Germ("(x1^2+x2^2-x3^2/4)^2-x3^6", "x3", SQUARE).decide()


def test_sturm_sequence_is_normalized_and_counts_right():
    from gitcalculator import realalg as ra
    p = [F(-2, 3), F(0), F(5, 7), F(0), F(1, 11)]          # (1/11) X^4 + (5/7) X^2 - 2/3
    seq = ra.sturm(p)
    for s in seq:
        assert all(c.denominator == 1 for c in s)
    raw = [ra.trim(p), ra.deriv(p)]
    while raw[-1]:
        r = ra.pdivmod(raw[-2], raw[-1])[1]
        if not r:
            break
        raw.append(ra.pscale(r, -1))
    for x in (F(-3), F(-1, 2), F(0), F(1, 3), F(2)):
        assert ra._changes(seq, x) == ra._changes(raw, x)
    assert ra.count_roots(p, F(-10), F(10)) == 2


def test_root_cluster_in_a_degree_10_polynomial():
    # T8(X) ((X - 1/7)^2 - 10^-1000): two roots 2 10^-500 apart among ten; took minutes before normalizing
    from gitcalculator import polar3d
    X = polar3d.Xv
    T8 = polar3d.pari.subst(polar3d.pari.polchebyshev(8), polar3d.pari("x"), X)
    f = T8 * ((X - polar3d.pari("1/7")) ** 2 - polar3d.pari("1/10^1000"))
    rs = polar3d.real_roots_certified(f, X)
    assert len(rs) == 10 and all(a.hi <= b.lo for a, b in zip(rs, rs[1:]))


def test_root_isolation_has_a_cap(monkeypatch):
    from gitcalculator import polar3d
    monkeypatch.setattr(polar3d, "ROOT_PRECISIONS", (1100,))
    monkeypatch.setattr(polar3d, "BISECTION_MAX_COUNTS", 50)
    X = polar3d.Xv
    f = (X - 1) ** 2 - polar3d.pari("2/10^2000")
    with pytest.raises(polar3d.RootIsolationCap):
        polar3d.real_roots_certified(f, X)


def test_receipt_prints_coefficients_over_4300_digits():
    big = F(10 ** 5000 + 7)
    txt = germ3d._poly_text([big, F(-3), F(1)])
    assert txt.startswith("X^2 - 3*X + 1000") and len(txt) > 5000
    assert germ3d._big(F(1, 10 ** 4400)).startswith("1/1000")
