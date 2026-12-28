"""Theorem PC (docs/RESEARCH_COMPLETE_3D.md): the polar-curve procedure on the named cases.

Needs cypari2 (PARI/GP) and python-flint; skipped without them.  Each case is checked against the law
proved in the cover-rule notes and against the theory-free maximizer in experiments/complete_3d/direct3d.py.
"""

from __future__ import annotations

import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

pytest.importorskip("cypari2")
pytest.importorskip("flint")

HERE = Path(__file__).resolve().parents[1] / "experiments" / "complete_3d"
sys.path.insert(0, str(HERE))

import polar_decide as pd  # noqa: E402
from direct3d import direct_delta_closed  # noqa: E402
from run_named import NAMED, _dict  # noqa: E402

FAST = ["E1", "E2", "E3", "E4", "N1-tie-edges", "N2-channel-x2", "N3-unequal", "K1-kite", "K2-kite",
        "CE1", "CE2", "CE3", "M1", "RH1", "DG1-R=x3", "PR1"]


@pytest.mark.parametrize("name", FAST)
def test_polar_law_matches_the_notes_and_direct_maximization(name):
    D, R, poly, q_exp, C_exp, _ = NAMED[name]
    res = pd.Germ(D, R, [(u, v, 1) for (u, v) in poly], seed=7).decide()
    assert res.q == q_exp
    if C_exp is not None and q_exp < 1:
        assert abs(float(res.C()) / C_exp - 1) < 1e-12
    if res.q < 1:
        s = F(1, 10**5)
        d, _, _ = direct_delta_closed(_dict(pd.P(D)), _dict(pd.P(R)), poly, s)
        ratio = float(d) / (float(res.C()) * float(s) ** float(1 / (1 - res.q)))
        assert 0.99 < ratio < 1.01


def test_exact_constants_found_here():
    # RH1 and M1: only the exponent was known before
    sq = [(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)]
    r = pd.Germ("x1^4+x2^4+x3^4", "-(x1-x3/2)^2-x2^2+x3^3", sq).decide()
    assert r.q == F(3, 4) and str(r.B_minpoly) == "4913*X^4 - 4096"
    assert abs(float(r.C()) - 432 / 4913) < 1e-15
    r = pd.Germ("x1^4+x2^4+x3^4", "x1*x3-(x2-x3/2)^2*x3", sq).decide()
    assert r.q == F(1, 2) and str(r.B_minpoly) == "2*X^2 - 1" and abs(float(r.C()) - 1 / 8) < 1e-15


def test_hypothesis_test():
    sq = [(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)]
    assert pd.check_H("(x1^2+x2^2-x3^2/4)^2+x3^6", sq)[:2] == (True, F(6))
    assert pd.check_H("(x1^2+x2^2-x3^2/4)^2", sq)[0] is False
    assert pd.check_H("x1^4+x2^4-x3^4/100+x3^6", sq)[0] is False


def test_zero_response():
    sq = [(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)]
    r = pd.Germ("x1^2+x2^2+x3^2", "x1*x2+x3^2-x3^3", sq).decide()
    assert r.zero_response and r.q == 1
