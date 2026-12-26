"""Numeric checks for section 8 of docs/RESEARCH_COVER_RULE.md (needs sympy and numpy).

1. Theorem E'_R: DR1's R valleys at the axis are all degenerate along x1 = 0 and pass the R canonical
   test; the quadrant fan satisfies (G) with q = 7/8, a fan without the wall x1 = 0 does not.
2. Several wedges (Theorem P): SW1's two zero planes cross on the axis; the quadrant fan has (N1), a
   fan with only one of the two walls does not.
3. Theorem P_R: PR1 (wedge of Z(R_e), no R edge zero below 3/4) decides once the wedge is a wall;
   PR2's R edge polynomial -(t - z1^2)^2 vanishes on an arc at ratio 2/3 < 5/6, so no cover decides.
4. Proposition CC: CE2 and CE3 pulled back by a shear decide (G) on the square pyramid narrowed and
   widened by 1/10, with the q of their known laws (RV0 and PR2: curved_sandwich.py, by hand).
5. The calculator's face parts in blocks, and curved_sandwich's pieces in parallel, change no decision.
"""
from __future__ import annotations

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

from fractions import Fraction as Q  # noqa: E402

import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from conftest import numeric_dir  # noqa: E402

numeric_dir("cover_rule_numeric")
import arrfan  # noqa: E402
import curved_sandwich  # noqa: E402
import open_items3 as oi3  # noqa: E402
from exactdecide import n1_holds  # noqa: E402
from open_items import SQUARE, chart, diagonal_fan, x1, x2, x3  # noqa: E402
from open_items2 import canonical_ok, global_decide, transverse, valleys  # noqa: E402

QUAD = [(1, 0, 0), (0, 1, 0)]


def test_degenerate_r_valleys_need_a_wall():
    D, R = x1**4 + x2**4 + x3**8, -x1**2 * x3**2 - x2**4 + x3**7
    found = oi3.r_valleys_kinds(D, R, (0, 0, 1), sp.Rational(7, 8))
    assert found and all(kind == "degenerate" and set(lines) == {(0, 1), (0, -1)} for *_, kind, lines in found)
    assert oi3.r_canonical_ok(D, R, (0, 0, 1), (0, 1, 0), (1, 0, 0), Q(7, 8), 1)[0]
    assert oi3.r_canonical_ok(D, R, (0, 0, 1), (0, -1, 0), (1, 0, 0), Q(7, 8), -1)[0]
    assert global_decide(D, R, arrfan.fan(SQUARE, QUAD))[:2] == ("law", Q(7, 8))
    assert global_decide(D, R, arrfan.fan(SQUARE, [(1, 1, 0), (1, -1, 0)]))[0] == "unresolved"


def test_two_zero_wedges_cross_on_a_forced_ray():
    D = x1**2 * x2**2 + x1**6 + x2**6 + x3**8
    for side in (1, -1):
        assert transverse(D, None, (1, 0, 0), (0, 1, 1), (0, -1, 1), side) == ("rays", [1])   # the axis
    assert all(kind == "degenerate" for _, _, kind, _ in valleys(D, (0, 0, 1)))
    assert canonical_ok(D, (0, 0, 1), (0, 1, 0), (1, 0, 0), 1)[0]
    assert all(n1_holds(chart(D, r)) for r in arrfan.fan(SQUARE, QUAD))
    assert not all(n1_holds(chart(D, r)) for r in arrfan.fan(SQUARE, [(0, 1, 0), (1, 1, 0)]))


def test_a_planar_zero_set_of_r_lowest_form():
    D, R = x1**4 + x2**4 + x3**4, -x2**2 + x3**3
    assert oi3.r_transverse(D, R, (0, 1, 0), (1, 0, 1), (-1, 0, 1), Q(3, 4), 1) == ("rays", [])
    assert global_decide(D, R, arrfan.fan(SQUARE, QUAD))[:2] == ("law", Q(3, 4))
    assert global_decide(D, R, diagonal_fan(SQUARE))[0] == "unresolved"
    D, R = x1**6 + x2**6 + x3**6, -(x2 - x1**2)**2 + x3**5
    assert oi3.r_transverse(D, R, (0, 1, 0), (1, 0, 1), (-1, 0, 1), Q(5, 6), 1) == ("arc", 2)
    assert global_decide(D, R, arrfan.fan(SQUARE, QUAD))[:2] == ("unresolved", Q(5, 6))


@pytest.mark.parametrize("name", ["CE2", "CE3"])     # RV0 and PR2: curved_sandwich.py, by hand
@pytest.mark.parametrize("eps", [Q(-1, 10), Q(1, 10)])
def test_curved_chart_sandwich(name, eps):
    (status, q_hat), q = curved_sandwich.check(name, eps)
    assert (status, q_hat) == ("law", q)


def test_face_parts_in_blocks_match_one_block():
    """exactdecide._parts works through the weights in blocks; the block size changes nothing."""
    import numpy as np

    import exactdecide as ed
    from open_items import chart

    D, R, kind, _ = curved_sandwich.CC["CE3"]
    rays = curved_sandwich.fan(kind, Q(-1, 10))[0]
    Dk, Rk = chart(D, rays), chart(R, rays)
    ws = ed.weights(Dk, Rk)[:20000]
    W = np.array(ws, dtype=np.int64).reshape(len(ws), -1)
    for P in (Dk, Rk):
        assert ed._parts(P, W, chunk=7)[0] == ed._parts(P, W, chunk=len(ws))[0]


def test_parallel_pieces_give_the_same_decision():
    """curved_sandwich.check_parallel (pieces worked out two at a time) agrees with check on CE2."""
    out = curved_sandwich.check_parallel("CE2", 2)
    for eps in (Q(-1, 10), Q(1, 10)):
        assert out[eps] == curved_sandwich.check("CE2", eps)[0] == ("law", Q(1, 6))
