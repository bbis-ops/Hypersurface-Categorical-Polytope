"""Numeric checks for docs/RESEARCH_RIDGE_RULE.md (Theorem RR).

* Theorem RR's constant, B = sup over Z of Pt_e / D_d^q maximized on a parametrization of Z, against every
  recorded value (19 cases, including the 4-variable P4a and P4b and the curved C1 to C4).
* Direct maximization of s R - D (experiments/ridge_rule_numeric/direct_rr.py, no theory used) on the
  curved cases at s = 1e-4, 1e-8, 1e-12: the gap Delta - Delta_Z shrinks at least like s^eta with the
  theorem's eta, and for M = 0 it matches the second-order term lambda^2/(4 h s).
"""
from __future__ import annotations

import math

import mpmath as mp
import pytest

from conftest import numeric_dir

numeric_dir("ridge_rule_numeric")
import direct_rr  # noqa: E402
import rr_constants  # noqa: E402

C4_CONSTANT = mp.mpf("0.0012923357491287562347")   # rr_constants.py, no recorded value elsewhere


@pytest.mark.parametrize("name", list(rr_constants.cases))
def test_constant_matches_the_recorded_value(name):
    gamma, C, rec = rr_constants.constant(name, starts=80)
    if name == "C4":
        assert abs(C / C4_CONSTANT - 1) < 1e-12
    elif name == "K3":           # recorded to six digits in the Prop K review
        assert abs(C / rec - 1) < 1e-5
    else:
        assert abs(C / rec - 1) < 1e-12


# name: (eta, bound K on |gap| / s^eta, sign of the gap or 0 if either)
DIRECT = {"C1": (1, 1.2, 1), "C3": (1, 0.05, 1), "C2": (0.25, 2.5, -1), "C4": (0.25, 0.5, -1)}


@pytest.mark.parametrize("name", list(DIRECT))
def test_direct_maximization_agrees_at_the_theorems_rate(name):
    eta, K, sign = DIRECT[name]
    svals = ["1e-4", "1e-8", "1e-12"]
    rows = direct_rr.run(name, svals, grid_n=41, n_cells=3)
    gaps = [float(r["_gap"]) for r in rows]
    for s, g in zip(svals, gaps):
        assert abs(g) <= K * float(s) ** eta, (name, s, g)
        assert g * sign >= 0, (name, s, g)
    # the observed rate between 1e-8 and 1e-12 is the theorem's eta (within 10 %)
    rate = math.log(gaps[1] / gaps[2]) / math.log(1e4)
    assert abs(rate - eta) < 0.1 * eta, (name, rate)
    if name == "C1":    # second-order term (125/108) s
        assert abs(gaps[1] / (125 / 108 * 1e-8) - 1) < 1e-3
    if name == "C3":    # (5/108) s
        assert abs(gaps[1] / (5 / 108 * 1e-8) - 1) < 1e-3
