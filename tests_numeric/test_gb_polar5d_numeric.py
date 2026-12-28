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
