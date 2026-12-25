"""docs/RESEARCH_RIDGE_RULE.md (Theorem RR), checked exactly with the repository's own code.

What these tests establish, and what they do not:

* For every case the theorem covers: the identity R = Pt - sum h G^2, hypotheses (H1) and (H2), and the
  error exponent eta, all in exact rational arithmetic (experiments/ridge_rule.py).
* Theorem RR's constant is Theorem 3 plus Proposition K (the calculator's own) on the restricted pair
  (D, Pt) along a rational parametrization of Z. It equals every recorded constant exactly, including
  the cases where Conjecture R fails (K1, T1, T2, N1, G2, E2).
* The closed forms for C1, C2, C3 and the projection hypotheses (H3), (H4) on grids of points (exact for
  the cone c0 c2 = c1^2, floating point for the quadric c0^2 + c1^2 = 2 c2^2).
* The theorem's proof itself is in the note and is not checked by machine. Direct maximization is in
  tests_numeric/test_ridge_rule_numeric.py.

Nothing here is independently reviewed.
"""
from __future__ import annotations

import importlib.util
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_spec = importlib.util.spec_from_file_location("ridge_rule", ROOT / "experiments" / "ridge_rule.py")
RR = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RR)

NAMES = list(RR.cases())
EXPECTED = {  # name: (gamma, eta)
    "C1": (Q(6), Q(1)), "C2": (Q(5, 2), Q(1, 4)), "C3": (Q(6), Q(1)), "C4": (Q(5, 2), Q(1, 4)),
    "K3": (Q(8, 3), Q(1, 3)), "Z1": (Q(4), Q(1)), "Z1b": (Q(4), Q(1)), "Z5": (Q(4), Q(1)),
    "Z8": (Q(4), Q(1)), "Z9": (Q(3), Q(1, 2)), "G1": (Q(4), Q(1)), "K1": (Q(3), Q(1, 4)),
    "T1": (Q(3), Q(1, 2)), "T2": (Q(3), Q(1, 2)), "N1": (Q(3), Q(1, 2)), "G2": (Q(3), Q(1, 2)),
    "E2": (Q(3), Q(1, 2)),
}


@pytest.mark.parametrize("name", NAMES)
def test_hypotheses_h1_h2_and_the_identity(name):
    hy = RR.hypotheses(name)          # raises on any failed check
    assert (hy["gamma"], hy["eta"]) == EXPECTED[name]


@pytest.mark.parametrize("name", [n for n in NAMES if RR.cases()[n][5] is not None])
def test_theorem_rr_constant_equals_the_recorded_value(name):
    rc = RR.restricted_constant(name)
    assert rc["status"] == "law" and rc["gamma"] == EXPECTED[name][0]
    rec = RR.cases()[name][6][1]
    if isinstance(rec, Q):
        assert RR.L.exact_C(rc["C_power"]) == rec
    elif isinstance(rec, dict) and rec.get("value") is not None:
        assert rc["C_power"]["k"] == rec["k"] and Q(rc["C_power"]["value"]) == rec["value"]
    elif isinstance(rec, dict):
        assert abs(RR.L.C_float(rc) - RR.L.value_of(rec["text"])) < 1e-12
    else:  # K3: recorded only to six digits in the review
        assert abs(RR.L.C_float(rc) - 0.0274555) < 1e-6


def test_closed_forms_for_the_curved_cases():
    cf = RR.closed_forms()
    assert cf["C1"] == Q(3125, 11337408)
    assert cf["C2_squared"] == Q(1, 800000)          # C2 = sqrt(5)/2000
    assert cf["C3_B6"] == Q(1, 243) and cf["C3_monotone"]   # C3 has C1's B, so C1's constant


def test_projection_and_lift_for_the_cone():
    pc = RR.projection_cone()
    assert pc["H3_constant"] <= 2 and pc["H4_constant"] == Q(1, 2)


def test_projection_and_lift_for_the_quadric():
    pq = RR.projection_quadric()
    assert pq["H3_constant"] <= 2 ** -0.5 + 1e-12
    assert pq["H4_constant"] <= 0.25 and pq["ridge_residual"] < 1e-12


def test_script_runs_to_its_marker(capsys):
    assert RR.main([]) == 0
    assert RR.MARKER in capsys.readouterr().out
