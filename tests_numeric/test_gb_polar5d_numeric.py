"""The exact Groebner kernel (gitcalculator/gb4.py, gbn.py) and the 5-variable engine (gitcalculator/polar5d.py)."""
from __future__ import annotations

from fractions import Fraction as F

import pytest

pytest.importorskip("cypari2")
pytest.importorskip("flint")

from gitcalculator import gb4  # noqa: E402
from gitcalculator import polar5d as P5  # noqa: E402

X1, X2, X3, X4 = gb4.X[:4]
ID4 = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def test_dimension_of_points_curves_surfaces():
    assert gb4.dimension(gb4.basis([X1, X2, X3, X4])) == 0
    assert gb4.dimension(gb4.basis([X2 - X1**2, X3 - X1**3, X4])) == 1
    assert gb4.dimension(gb4.basis([X1 * X2 - X3**2, X4])) == 2
    assert gb4.dimension(gb4.basis([X1**2 + 1, X1])) == -1


def test_in_ideal_and_normal_form():
    G = gb4.basis([X2 - X1**2, X3 - X1**3])
    assert gb4.in_ideal(X3 - X1 * X2, G)
    assert not gb4.in_ideal(X3 - X2, G)
    nf = gb4.normal_form(X3 * X4 + X4, G)
    assert nf and all(c != 0 for c in nf.values())


def test_kernel_and_rational_reconstruction():
    # v0 + 2 v1 - v2 = 0 exactly, with rational and large entries
    big = 10**40 + 7
    v0 = {(1, 0, 0, 0): F(1, 3), (0, 1, 0, 0): F(big)}
    v1 = {(1, 0, 0, 0): F(1, 6), (0, 0, 1, 0): F(-5, 7)}
    v2 = {(1, 0, 0, 0): F(2, 3), (0, 1, 0, 0): F(big), (0, 0, 1, 0): F(-10, 7)}
    ker = gb4._kernel([v0, v1, v2])
    assert len(ker) == 1
    a, b, c = ker[0]
    assert a != 0 and b == 2 * a and c == -a
    assert gb4._ratrec(F(-22, 7).numerator * pow(7, -1, 1000003) % 1000003, 1000003) == F(-22, 7)


def test_eliminant_and_lift_on_twisted_cubic():
    G = gb4.basis([X2 - X1**2, X3 - X1**3, X4])
    P = gb4.Projection(G, ID4)
    h = gb4.eliminant(P)
    # h(u, v) vanishes on (t, t^2) and has degree 2: a multiple of v - u^2
    for t in (F(1, 2), F(3), F(-7, 5)):
        assert sum(c * t**i * (t * t)**j for (i, j), c in h.items()) == 0
    assert max(i + j for (i, j) in h) == 2
    e, rels = next(gb4.lift_relations(P, "w"))
    A, B = rels[0]
    for t in (F(1, 2), F(3), F(-7, 5)):
        Av = sum(c * t**i * (t * t)**j for (i, j), c in A.items())
        Bv = sum(c * t**i * (t * t)**j for (i, j), c in B.items())
        assert Av * t**3 == Bv


ORTH5 = [tuple(1 if i == j else 0 for j in range(5)) for i in range(5)]
CUBE5 = [(a, b, c, d, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]

CASES5 = [
    ("orth_lin_5", "x1^2+x2^2+x3^2+x4^2+x5^2", "x1+x2+x3+x4+x5", ORTH5, "1/2", "2.2360679774"),
    ("E1_orth_5", "x1^2+x2^2+x3^2+x4^2+x5^4", "x5", ORTH5, "1/4", "1"),
    ("E1_cube_5", "x1^2+x2^2+x3^2+x4^2+x5^4", "x5", CUBE5, "1/4", "1"),
    ("mixed_orth_5", "x1^2+x2^2+x3^4+x4^4+x5^6", "x1*x5+x3", ORTH5, "1/4", "1"),
]


@pytest.mark.parametrize("name,D,R,rays,q,B", CASES5)
def test_named_5d_laws(name, D, R, rays, q, B):
    r = P5.Germ5(D, R, rays, seed=1).decide()
    assert r.law == "power"
    assert str(r.q) == q
    assert r.B_exact.decimal(12).startswith(B)


def test_5d_zero_response_when_R_is_negative():
    r = P5.Germ5("x1^2+x2^2+x3^2+x4^2+x5^4", "-x5", ORTH5, seed=1).decide()
    assert r.law == "zero"


def test_cone5_refuses_repeated_rays():
    with pytest.raises(ValueError):
        P5.Cone5(ORTH5 + [ORTH5[0]])


# ---- the modular normal forms, ball filter, common field and coordinate-branch route

from gitcalculator import gbmod as GM  # noqa: E402
from gitcalculator import polar4d as P4  # noqa: E402
from gitcalculator import polar3d as P3  # noqa: E402


def test_modular_eliminant_matches_exact():
    G = gb4.basis([X2 - X1**2, X3 - X1**3, X4])
    M = [[1, 2, 0, 1], [0, 1, 1, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    P = gb4.Projection(G, M)
    he = gb4.eliminant(P)
    hm = GM.eliminant(GM.ModProjection([g.to_dict() for g in G], M, 4))
    # same polynomial up to a scalar
    k = next(iter(he))
    r = hm[k] / he[k]
    assert set(he) == set(hm) and all(hm[m] == r * he[m] for m in he)
    e, rels = next(GM.lift_relations(GM.ModProjection([g.to_dict() for g in G], M, 4), 2))
    assert rels and all(A for A, _ in rels)


def test_common_field_embeddings():
    W = P3.W
    K1 = P3.NF(W**2 - 2, P3.pari("sqrt(2)"))
    K2 = P3.NF(W**2 - 3, P3.pari("-sqrt(3)"))
    K, maps = P4._common_field([K1, P3.NF(), K2])
    a = maps[0](P3.pari.Mod(W, W**2 - 2))
    b = maps[2](P3.pari.Mod(W, W**2 - 3))
    assert abs(float(K.real(a)) - 2 ** 0.5) < 1e-12
    assert abs(float(K.real(b)) + 3 ** 0.5) < 1e-12
    assert K.sign(a) == 1 and K.sign(b) == -1


def test_ball_filter_certifies_a_nonzero_term():
    import flint
    one, zero = flint.arb(1), flint.arb(0)
    # x = t, y = t^2: y - x^2 vanishes, y - x^2 - x^3 does not
    xs = [[zero, one, zero, zero, zero], [zero, zero, one, zero, zero]]
    assert not P4._certainly_off([{(0, 1): 1, (2, 0): -1}], xs, 5)
    assert P4._certainly_off([{(0, 1): 1, (2, 0): -1, (3, 0): -1}], xs, 5)


def test_coordinate_branch_route_on_a_named_germ():
    # force the coordinate-branch route for every curve: the laws stay those of the named germs
    old = P4.SPLIT_DEGREE
    P4.SPLIT_DEGREE = 0
    try:
        CUBE = [(a, b, c, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
        r = P4.Germ4("(x1^2+x2^2+x3^2-x4^2/4)^2+x4^6", "x4", CUBE, seed=1).decide()
        assert str(r.q) == "1/6" and r.B_exact.decimal(12).startswith("1")
        r = P4.Germ4("x1^2+x2^2+x3^2+x4^4", "x4", CUBE, seed=1).decide()
        assert str(r.q) == "1/4" and r.B_exact.decimal(12).startswith("1")
    finally:
        P4.SPLIT_DEGREE = old


def test_5d_polar_set_of_dimension_3_by_the_critical_set():
    # R does not involve x1, x4, x5 and grad R = 0 on {x2 = x3 = 0}: the polar set has dimension 3;
    # PR 73's Theorem 3 gives zero response with q = 3/2
    D = "x1^4+x2^2+x3^4+x4^2+x5^2+x1^2*x2^2"
    R = "x2*x5^2-x3^2"
    r = P5.Germ5(D, R, ORTH5, seed=1).decide()
    assert str(r.q) == "3/2"


def test_ball_filter_powers_in_any_order():
    import flint
    one, zero = flint.arb(1), flint.arb(0)
    xs = [[zero, one] + [zero] * 6, [zero, zero, one] + [zero] * 5]     # x = t, y = t^2
    # x^3 is met before x^1 (the cache of powers must not reuse x^3 for x)
    assert not P4._certainly_off([{(3, 0): 1, (1, 1): -1}], xs, 8)
    assert P4._certainly_off([{(3, 0): 1, (1, 0): 1}], xs, 8)


def test_non_polar_surface_piece():
    # D does not involve x3, R = x1 x4 (x3 - 1): a two-equation piece found on the way is not polar, and its
    # polar points off l = 0 are a curve (random cube germ 31: no verdict before; direct maximization and the
    # exact arc bound both give B = 0.747409...)
    CUBE = [(a, b, c, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
    D = "(82/81)*x4^4-(2/9)*x2^2*x4^2+x2^4-(2/9)*x1^2*x4^2+2*x1^2*x2^2+x1^4"
    R = "-x1*x4+x1*x3*x4"
    r = P4.Germ4(D, R, CUBE, seed=1).decide()
    assert str(r.q) == "1/2" and r.B_exact.decimal(12).startswith("0.7474093186")


def test_5d_lift_with_a_pole_along_a_facet_branch():
    # random 5D orthant germ 2 (experiments/complete_4d/run5d.py): on a facet, the 4D kernel's lift z1 had a
    # denominator with no nonzero term below the series precision, and PARI's series division failed; the
    # precision is now raised (or the component retried).  PR 73's Theorem 3: zero response.
    r = P5.Germ5("x1^2+3*x4*x2^2*x1+(x2^2+(x3^6+(x4^6+x5^4)))", "-x5^2*x2^2*x1", ORTH5, seed=1).decide()
    assert r.law == "zero"



def test_dividing_out_monomial_factors_of_the_basis():
    """x4 times the curve (x2 - x1^2, x3 - x1, x5 - x1, x4 - x1^3) has the hyperplane x4 = 0 as a component; every
    basis element has the factor x4, and dividing it out leaves the curve (5D seed 6: 4 of 117 elements carry
    x4 or x5, dimension 2 -> 1).  Without x4 among the positive coordinates nothing changes."""
    R5 = P5.RING
    pari = P5.pari
    xs = P5.XS5
    curve = [xs[1] - xs[0] ** 2, xs[2] - xs[0], xs[4] - xs[0], xs[3] - xs[0] ** 3]
    Gb = R5.basis([R5.from_pari(xs[3] * c, pari, xs) for c in curve])
    assert R5.dimension(Gb) == 4
    D = P4.divide_monomial_factors(Gb, 5, {0, 1, 2, 3, 4}, R5)
    assert R5.dimension(D) == 1
    assert P4.divide_monomial_factors(Gb, 5, {0, 1, 2, 4}, R5) is Gb
    # a curve inside x3 = 0 is not on the open cone: dividing x3 x4 out of x3 x4 gives the unit ideal
    Gb0 = R5.basis([R5.from_pari(xs[3] * c, pari, xs) for c in [xs[1] - xs[0] ** 2, xs[2], xs[4] - xs[0]]])
    assert R5.dimension(P4.divide_monomial_factors(Gb0, 5, {0, 1, 2, 3, 4}, R5)) == -1

def test_saturation_by_the_coordinates_positive_on_the_cone():
    """(x1 x3, x1 x4, x1 x5, x2 - x3) has a component {x1 = 0, x2 = x3} of dimension 3; on a cone where only x1
    is positive on every ray, saturating by x1 leaves the x1-axis: dimension 1 (5D seed 5: 3, then 1)."""
    from gitcalculator import ps_route as PR
    if not PR.available():
        pytest.skip("needs Singular")
    R5 = P5.RING
    pari = P5.pari
    xs = P5.XS5
    eqs = [xs[0] * xs[2], xs[0] * xs[3], xs[0] * xs[4], xs[1] - xs[2]]
    Gb = R5.basis([R5.from_pari(e, pari, xs) for e in eqs])
    assert R5.dimension(Gb) == 3
    rays = [(1, 0, 0, 0, 0), (1, 1, 1, 1, 1), (1, -1, -1, -1, -1)]
    S = P4.saturated_basis([P4.pari_to_dict(e, xs) for e in eqs], Gb, 5, rays, R5)
    assert S is not None and R5.dimension(S) == 1
    assert P4.saturated_basis([P4.pari_to_dict(e, xs) for e in eqs], Gb, 5,
                              [(1, -1, 0, 0, 0), (-1, 1, 0, 0, 0)], R5) is None      # no positive coordinate
