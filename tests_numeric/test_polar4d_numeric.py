"""The 4-variable engine (gitcalculator/polar4d.py) on germs whose laws are known by hand."""
from __future__ import annotations

from fractions import Fraction as F

import pytest

pytest.importorskip("cypari2")

from gitcalculator import polar4d as P4  # noqa: E402

CUBE = [(a, b, c, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
ORTH = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]

CASES = [
    # name, D, R, rays, q, B (as a decimal prefix)
    ("E1_4", "x1^2+x2^2+x3^2+x4^4", "x4", CUBE, "1/4", "1"),
    ("E2_4", "x1^2+x2^2+x3^2+x4^4", "x1", CUBE, "1/2", "1"),
    # a polar hypersurface: the round cone x1^2 + x2^2 + x3^2 = x4^2/4, where D = x4^6
    ("CE1_4", "(x1^2+x2^2+x3^2-x4^2/4)^2+x4^6", "x4", CUBE, "1/6", "1"),
    # a polar surface: x3 = 0 and the circle x1^2 + x2^2 = x4^2/4
    ("S1_4", "(x1^2+x2^2-x4^2/4)^2+x3^2+x4^6", "x4", CUBE, "1/6", "1"),
    # the same surface, R not constant on its level circles: max of x4 + x1 there is (3/2) x4
    ("S2_4", "(x1^2+x2^2-x4^2/4)^2+x3^2+x4^6", "x4+x1", CUBE, "1/6", "1.5"),
    ("orthant", "x1^2+x2^2+x3^2+x4^2", "x1+x2+x3+x4", ORTH, "1/2", "2"),
    # D and R do not involve x1: decided on the projected 3D cone
    ("missing x1", "(x2-x4^2/2)^2+x3^2+x4^4", "x4", CUBE, "1/4", "1"),
]


@pytest.mark.parametrize("name,D,R,rays,q,B", CASES)
def test_named_4d_laws(name, D, R, rays, q, B):
    r = P4.Germ4(D, R, rays, seed=1).decide()
    assert str(r.q) == q
    assert r.B_exact.decimal(12).startswith(B)


def test_zero_response_when_R_is_negative():
    r = P4.Germ4("(x3-x4^2/2)^2+x4^6", "-2*x3^2", CUBE, seed=1).decide()
    assert r.law == "zero"


def test_cone_checks():
    with pytest.raises(ValueError):
        P4.Cone4(CUBE + [CUBE[0]])       # a repeated ray is not an extreme ray listed once
    with pytest.raises(ValueError):
        P4.Cone4([(1, 0, 0, 0), (-1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)])   # contains a line
    c = P4.Cone4(CUBE)
    assert len(c.facets) == 6


def test_H_fails_along_an_axis_the_germ_ignores():
    # D and R do not involve x1, and the cone contains the direction e1: D(t e1) = 0
    rays = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    with pytest.raises(ValueError):
        P4.Germ4("x2^2+x3^2+x4^2", "x4", rays, seed=1).decide()


def test_linear_test_of_H_in_4d():
    ok, L, _ = P4.check_H4(P4.pari("x1^2+x2^2+x3^2+x4^4"), CUBE, seed=1)
    assert ok and L == F(4)
    ok, _, _ = P4.check_H4(P4.pari("(x1^2+x2^2+x3^2-x4^2/4)^2-x4^6"), CUBE, seed=1)
    assert not ok


def test_embedding_of_an_extension_with_a_wide_image_enclosure():
    # cube germ, seed 22: the 3D engine used to stop with "embedding of the extension not decided" when the
    # enclosure of a(w) shrank much slower than theta's isolating interval; now w is refined faster
    D = "5/4*x4^4-x1*x4^2+(x3^4+x3^2+(-2*x2-4*x1)*x3+(x2^4+x2^2+4*x1*x2+(x1^4+5*x1^2)))"
    r = P4.Germ4(D, "x1*x4^2-x3^2", CUBE, seed=1).decide()
    assert r.law == "power" and str(r.q) == "1"
    assert r.B_exact.decimal(12).startswith("0.80901699437")   # (1 + sqrt 5)/4
