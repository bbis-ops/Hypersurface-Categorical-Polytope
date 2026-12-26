"""Numeric checks for section 7 of docs/RESEARCH_COVER_RULE.md (needs sympy, numpy and mpmath).

1. Proposition G and Lemma R_G: M1 decides piece by piece under diag02 but not under its refinements,
   which the single cut min(q_hat, 1) still decides with the same q.
2. Theorem E_R: RH1 decides once its R channel is a ray; RV0's curved R valley at the axis leaves
   every straight cover open while Delta(s) ~ (5^5/6^6) s^6.
3. Theorem E': DG1's valleys at the axis are all degenerate along x1 = 0; fans with that wall pass
   (N1), fans without it fail.
4. Theorem P: the transverse test finds the axis for K2, the axis and (1/2, 0, 1) for P2, and a whole
   arc of directions on the side x2 > 0 for CE3; exact (N1) on covers agrees.
"""
from __future__ import annotations

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

from fractions import Fraction as Q  # noqa: E402

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from conftest import numeric_dir  # noqa: E402

numeric_dir("cover_rule_numeric")
import arrfan  # noqa: E402
import open_items2 as oi2  # noqa: E402
from exactdecide import decide, n1_holds  # noqa: E402
from open_items import KITE, SQUARE, chart, diagonal_fan, random_fans, x1, x2, x3  # noqa: E402

M1 = (x1**4 + x2**4 + x3**4, x1 * x3 - (x2 - x3 / 2)**2 * x3)
RH1 = (x1**4 + x2**4 + x3**4, -(x1 - x3 / 2)**2 - x2**2 + x3**3)
RV0 = (x1**4 + x2**4 + x3**6, -(x1 - x3**2)**2 - x2**2 + x3**5)
DG1 = x1**2 * x3**2 + x2**4 + x3**6
K2 = x1**4 + x2**2 + x3**6
P2 = x2**2 + x1**2 * (x1 - x3 / 2)**2 + x3**6
CE3 = (x2 - x1**2)**2 + x1**6 + x3**8


def test_global_cut_survives_refinement_where_the_per_piece_cut_does_not():
    D, R = M1
    per_piece = [decide(chart(D, r), chart(R, r))[0] for r in diagonal_fan(SQUARE)]
    assert per_piece == ["law", "law"]
    for fan in (diagonal_fan(SQUARE), arrfan.fan(SQUARE, [(1, 0, 0)]), arrfan.fan(SQUARE, [(1, 0, 0), (0, 1, 0)])):
        status, q_hat, _ = oi2.global_decide(D, R, fan)
        assert status == "law" and q_hat == Q(1, 2)
    split = [decide(chart(D, r), chart(R, r))[0] for r in arrfan.fan(SQUARE, [(1, 0, 0)])]
    assert "unresolved" in split


def test_theorem_e_r_needs_the_channel_as_a_ray():
    D, R = RH1
    assert oi2.global_decide(D, R, arrfan.fan(SQUARE, [(2, 0, -1), (0, 1, 0)]))[:2] == ("law", Q(3, 4))
    assert oi2.global_decide(D, R, diagonal_fan(SQUARE))[0] == "unresolved"
    assert oi2.r_valleys(D, R, (sp.Rational(1, 2), 0, 1), sp.Rational(3, 4)) == []


def test_a_curved_r_valley_obstructs_every_straight_cover():
    D, R = RV0
    [(rho, ratio, form)] = oi2.r_valleys(D, R, (0, 0, 1), 1)
    assert rho == 2 and ratio == sp.Rational(2, 3)
    assert oi2.global_decide(D, R, random_fans(SQUARE, (0, 0), 1, 3)[0])[0] == "unresolved"
    # the response is not zero: Delta(s) ~ (5^5 / 6^6) s^6 along x1 = x3^2
    mp.mp.dps = 50
    s = mp.mpf(10) ** -4

    def f(a, b):
        return s * (-(a - b**2)**2 + b**5) - (a**4 + b**6)
    x = mp.matrix([(5 * s / 6)**2, 5 * s / 6])
    for _ in range(60):
        g = mp.matrix([mp.diff(lambda u: f(u, x[1]), x[0]), mp.diff(lambda v: f(x[0], v), x[1])])
        H = mp.matrix([[mp.diff(lambda u: f(u, x[1]), x[0], 2), mp.diff(f, (x[0], x[1]), (1, 1))],
                       [mp.diff(f, (x[0], x[1]), (1, 1)), mp.diff(lambda v: f(x[0], v), x[1], 2)]])
        x = x - mp.lu_solve(H, g)
    assert abs(f(x[0], x[1]) / (mp.mpf(5)**5 / mp.mpf(6)**6 * s**6) - 1) < 1e-6


def test_theorem_e_prime_degenerate_valleys_need_a_wall():
    found = oi2.valleys(DG1, (0, 0, 1))
    assert found and all(kind == "degenerate" and d in ((0, 1), (0, -1)) for _, _, kind, d in found)
    assert oi2.canonical_ok(DG1, (0, 0, 1), (0, 1, 0), (1, 0, 0), 1)[0]
    assert oi2.canonical_ok(DG1, (0, 0, 1), (0, -1, 0), (1, 0, 0), -1)[0]
    assert all(n1_holds(chart(DG1, r)) for r in arrfan.fan(SQUARE, [(1, 0, 0), (0, 1, 0)]))
    no_wall = arrfan.fan(SQUARE, [(1, 1, 0), (1, -1, 0)])        # the axis is a ray, x1 = 0 is no wall
    assert not all(n1_holds(chart(DG1, r)) for r in no_wall)


@pytest.mark.parametrize("name,D,polygon,ends,side,expected", [
    ("K2", K2, KITE, ((2, 0, 1), (-1, 0, 1)), 1, ("rays", [2])),
    ("P2", P2, SQUARE, ((1, 0, 1), (-1, 0, 1)), 1, ("rays", [sp.Rational(1, 3), 1])),
    ("CE3+", CE3, SQUARE, ((1, 0, 1), (-1, 0, 1)), 1, ("arc", 2)),
    ("CE3-", CE3, SQUARE, ((1, 0, 1), (-1, 0, 1)), -1, ("rays", [1])),
])
def test_theorem_p_transverse_test(name, D, polygon, ends, side, expected):
    assert oi2.transverse(D, None, (0, 1, 0), ends[0], ends[1], side) == expected


def _n1(D, fan):
    return [n1_holds(chart(D, r)) for r in fan]


def test_theorem_p_k2_and_p2_need_their_forced_rays():
    assert all(_n1(K2, arrfan.fan(KITE, [(0, 1, 0), (1, 0, 0)])))              # wall x2 = 0, axis a ray
    assert not all(_n1(K2, arrfan.fan(KITE, [(0, 1, 0), (2, 0, -1)])))         # wall split elsewhere
    assert all(_n1(P2, arrfan.fan(SQUARE, [(0, 1, 0), (1, 0, 0), (2, 0, -1)])))  # both directions rays


@pytest.mark.parametrize("cut", [[(0, 1, 0), (1, 0, 0)], [(0, 1, 0), (2, 0, -1)]])
def test_theorem_p_p2_fails_without_one_of_them(cut):
    assert not all(_n1(P2, arrfan.fan(SQUARE, cut)))


def test_theorem_p_ce3_has_no_n1_cover():
    # a piece on the side x2 > 0 with a face on the wall x2 = 0 always fails; the side x2 < 0 passes
    fan = arrfan.fan(SQUARE, [(1, 0, 0), (0, 1, 0)])
    for rays, ok in zip(fan, _n1(CE3, fan)):
        on_wall = sum(1 for u in rays if u[1] == 0) == 2
        upper = any(u[1] > 0 for u in rays)
        if upper and on_wall:
            assert not ok
        if not upper:
            assert ok
    assert not oi2.canonical_ok(CE3, (0, 0, 1), (1, 0, 0), (0, 1, 0), 1)[0]
    assert oi2.canonical_ok(CE3, (0, 0, 1), (1, 0, 0), (0, 1, 0), -1)[0]


@pytest.mark.parametrize("D", [(x1 - x3**2)**2 + x2**2 + x3**6, (x1 + x3**2)**2 + x2**2 + x3**6,
                               (x1 - x3**2)**2 + (x2 - x3**2)**2 + x3**8, (x1 - x3**3)**2 + x2**2 + x3**8])
def test_section_6_obstructions_are_nondegenerate(D):
    # CE2, V2, V4, V6: Theorem E' part 1 applies, so the verdicts of section 6.2 stand
    assert any(kind == "nondegenerate" for _, _, kind, _ in oi2.valleys(D, (0, 0, 1)))
