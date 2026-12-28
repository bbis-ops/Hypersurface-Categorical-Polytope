"""Exact real algebraic numbers and the exact site of cones (standard library only).

The laws here are given by hand (their values are proved in docs/RESEARCH_COMPLETE_3D.md and the
bridge note); tests_numeric/test_germ3d_numeric.py checks the same structure with laws computed by
the polar engine.
"""

from fractions import Fraction as F

import pytest

from gitcalculator.cone_site import (Cone, Law, certificate_sheaf_condition, covers, glue, orthants,
                                     refine, star)
from gitcalculator.realalg import RealAlg


def sqrt(n):
    return RealAlg.root_near([-n, 0, 1], F(n) ** 0 * F(str(float(n) ** 0.5)))


def test_order_and_equality_are_exact():
    s2, s3 = sqrt(2), sqrt(3)
    assert s2 < s3 and s3 > s2 and s2 == sqrt(2)
    assert (s2 * s2) == 2 and (s2 * s2).exact() == 2
    assert (s2 * s3) == sqrt(6)
    assert (s2 + s3).p == [1, 0, -10, 0, 1]
    assert s2.inverse() * s2 == 1


def test_rational_powers():
    B = RealAlg.root_near([-4, 0, 0, 0, 27], F(62040, 100000))   # B^4 = 4/27
    assert B.power(4).exact() == F(4, 27)
    assert RealAlg.rational(F(27, 64)).power(F(1, 3)).exact() == F(3, 4)
    assert sqrt(2).power(F(1, 2)).p == [-2, 0, 0, 0, 1]


def test_constant_of_a_law():
    # RH1 (docs/RESEARCH_COMPLETE_3D.md): q = 3/4, B^4 = 4096/4913, so C = 432/4913
    B = RealAlg.root_near([-4096, 0, 0, 0, 4913], F(955549734, 10**9))
    assert Law.power(F(3, 4), B).C().exact() == F(432, 4913)
    # K2: q = 2/3, B = 1/4, C = 1/432
    assert Law.power(F(2, 3), F(1, 4)).C().exact() == F(1, 432)


def test_law_order_join_and_sheaf_condition():
    z = Law.zero()
    a = Law.power(F(1, 2), sqrt(2) * F(1, 2))
    b = Law.power(F(1, 2), 1)
    c = Law.power(F(1, 4), F(1, 100))
    assert z < a < b < c
    # Fisher counterexample of the bridge note, R^2 by quadrants: laws 0, (1/2, 2^-1/2) twice, (1/2, 1)
    laws = [z, a, a, b]
    g = glue(laws)
    assert g == b and g.C().exact() == F(1, 4)
    for U in (b, Law.power(F(1, 2), F(9, 10)), c, z):
        assert certificate_sheaf_condition(laws, U)


def test_products_of_separable_blocks():
    one_quarter = Law.power(F(1, 4), 1)     # D = x^4, R = x on a ray
    half = Law.power(F(1, 2), 1)            # D = x^2, R = x
    assert one_quarter.times(half) == one_quarter
    tie = half.times(half)                  # D = c0^2 + c1^2, R = c0 + c1: B = sqrt 2, C = 1/2
    assert tie.B == sqrt(2) and tie.C().exact() == F(1, 2)
    # distributivity A x (B v B') = (A x B) v (A x B')
    bp = Law.power(F(1, 2), F(3, 2))
    assert one_quarter.times(half.join(bp)) == one_quarter.times(half).join(one_quarter.times(bp))
    assert Law.zero().times(half) == half
    # q >= 1 ties: max
    assert Law.power(2, 3).times(Law.power(2, 5)) == Law.power(2, 5)


SQUARE = Cone([(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)])


def test_exact_cover_checks():
    assert covers(SQUARE, star(SQUARE, (0, 0, 1)))
    assert covers(SQUARE, refine([SQUARE], 2))
    assert covers(SQUARE, [Cone([(1, 1, 1), (-1, 1, 1), (-1, -1, 1)]), Cone([(1, 1, 1), (-1, -1, 1), (1, -1, 1)])])
    assert not covers(SQUARE, [Cone([(1, 1, 1), (-1, 1, 1), (-1, -1, 1)])])
    assert not covers(SQUARE, star(SQUARE, (0, 0, 1))[:3])
    q = Cone([(1, 0), (0, 1)])
    assert covers(q, [Cone([(1, 0), (1, 1)]), Cone([(1, 1), (0, 1)])])
    assert not covers(q, [Cone([(1, 0), (1, 1)])])
    assert len(orthants(3)) == 8


def test_cones_must_be_convex_and_in_cyclic_order():
    with pytest.raises(ValueError):
        Cone([(1, 1, 1), (-1, -1, 1), (-1, 1, 1), (1, -1, 1)])
