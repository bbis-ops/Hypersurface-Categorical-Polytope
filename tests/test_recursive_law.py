"""docs/RESEARCH_RECURSIVE_LAW.md, checked with the repository's own code.

What the calculator itself decides, and what only these tests add:

* On every original pair (N2) fails or the three-variable sign test cannot
  settle it, so the calculator's Theorem 3 abstains. These tests assert that.
* In every chart of the chart law the calculator's own Theorem 3
  (experiments/feasible_germ_check.decide, exact sign tests) decides, and its
  own Proposition K (gitcalculator/propk.py) gives the constant: exact in two
  variables, a numeric lower estimate in three, compared with the note's closed
  form to 1e-9. Lemma 1 (the max over charts) is the note's, not the
  calculator's.
* Theorem RZ's ridge test, the counterexample curves and the 2D recursion are
  exact rational computations in experiments/recursive_law.py.
* Four variables (P4a, P4b) are outside the calculator's Theorem 3, so only the
  restricted pair, the ridge test and the curve are checked.
* The curved zero sets C1 to C3 have no polynomial chart; only the ridge rule's
  exact lower bounds are checked here. The upper bounds are Theorem RR
  (docs/RESEARCH_RIDGE_RULE.md, tests/test_ridge_rule.py).

Nothing here is independently reviewed.
"""
from __future__ import annotations

import functools
import importlib.util
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_spec = importlib.util.spec_from_file_location("recursive_law", ROOT / "experiments" / "recursive_law.py")
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)

HOLDS = [n for n, c in L.CASES.items() if c[4]]
FAILS = [n for n, c in L.CASES.items() if not c[4]]


@functools.lru_cache(maxsize=None)
def chart_law(name):
    D, R, charts, _, _ = L.CASES[name]
    return L.chart_law(D, R, charts)


@functools.lru_cache(maxsize=None)
def restricted(name):
    D, R, _, param, _ = (L.CASES | L.CASES_4D)[name]
    return L.restricted(D, R, param)


# ------------------------------------------------- the calculator alone abstains

@pytest.mark.parametrize("name", list(L.CASES))
def test_calculator_alone_abstains_on_the_original_pair(name):
    D, R = L.CASES[name][:2]
    status, _ = L.fgc.decide(D.t, R.t)
    assert status in ("undecided", "unresolved")


# --------------------------------------------------------------- the chart law

@pytest.mark.parametrize("name", list(L.CASES))
def test_chart_law_every_chart_decided_by_the_calculator(name):
    cl = chart_law(name)
    assert cl["undecided"] == []
    for row in cl["rows"]:
        assert row["status"] in ("law", "zero")


@pytest.mark.parametrize("name", list(L.CASES))
def test_chart_law_matches_the_closed_form(name):
    cl = chart_law(name)
    gamma, C = L.EXPECTED[name]
    assert cl["gamma"] == gamma
    assert cl["value"] == pytest.approx(L.value_of(C), rel=1e-9)


@pytest.mark.parametrize("name", list(L.CASES))
def test_conjecture_r_holds_exactly_where_the_note_says(name):
    cl, rz = chart_law(name), restricted(name)
    agrees = rz["gamma"] == cl["gamma"] and math.isclose(L.C_float(rz), cl["value"], rel_tol=1e-9)
    assert agrees == L.CASES[name][4]


@pytest.mark.parametrize("name", FAILS)
def test_conjecture_r_prediction_recorded(name):
    gamma, C = L.CONJ_R[name]
    rz = restricted(name)
    assert rz["gamma"] == gamma
    assert L.C_float(rz) == pytest.approx(L.value_of(C), rel=1e-9)


def test_restricted_pairs_in_two_variables_are_exact():
    # Z5, K1: restricted pairs on (u, u, v) with exact Prop K
    assert L.exact_C(restricted("Z5")["C_power"]) == Q(27, 256)
    assert L.exact_C(restricted("K1")["C_power"]) == Q(27, 2048)
    assert L.exact_C(restricted("T1")["C_power"]) == Q(4, 27)
    # Z9: C^2 = 4*51/2601^2, so C = 2 sqrt(51)/2601
    cp = restricted("Z9")["C_power"]
    assert float(Q(cp["value"])) ** (1 / cp["k"]) == pytest.approx(2 * math.sqrt(51) / 2601, rel=1e-12)


# --------------------------------------------------------- Theorem RZ's test

def _ridge(name):
    D, R, charts, param, _ = (L.CASES | L.CASES_4D)[name]
    qZ = restricted(name)["q"]
    return [L.ridge_test(R.compose(s), D.compose(s), T, qZ) for _, s, T in charts if T]


@pytest.mark.parametrize("name", [n for n in HOLDS if n != "H0"] + ["P4a"])
def test_ridge_condition_passes_where_theorem_rz_proves_conjecture_r(name):
    assert all(r["ok"] for r in _ridge(name))


@pytest.mark.parametrize("name", [n for n in FAILS if n != "H1"] + ["P4b"])
def test_ridge_condition_fails_in_some_chart_of_every_counterexample(name):
    assert not all(r["ok"] for r in _ridge(name))


def test_ridge_ratios_of_the_note():
    worst = {n: min(r["min_ratio"] for r in _ridge(n) if r.get("min_ratio") is not None)
             for n in ("Z1", "Z9", "Q2", "S1", "K1", "T1", "Q1")}
    assert worst == {"Z1": 1, "Z9": Q(5, 6), "Q2": Q(5, 6), "S1": Q(18, 25), "K1": Q(2, 3), "T1": Q(2, 3), "Q1": Q(2, 3)}


# --------------------------------------------------- the counterexample curves

CURVE_EXPECTED = {"K1": (3, "1/432"), "T1": (3, "125/432"), "T2": (3, "125/432"), "N1": (3, "125/3888"),
                  "G2": (3, "125/3888"), "H1": (4, "27/65536"), "P4b": (3, "1/1728"), "E2": (3, "1/1728")}


@pytest.mark.parametrize("name", list(CURVE_EXPECTED))
def test_curve_lower_bound_is_exact_and_beats_conjecture_r(name):
    D, R, sub = L.curves()[name]
    a, p = L.leading(R.compose(sub))
    b, k = L.leading(D.compose(sub))
    assert a > 0 and b > 0 and p < k
    gamma, cp = L.lower_bound(a, p, b, k)
    g, C = CURVE_EXPECTED[name]
    assert gamma == g
    assert L.exact_C(cp) == Q(C)
    cg, cC = L.CONJ_R[name]
    assert gamma < cg or (gamma == cg and Q(C) > Q(cC))


def test_q1_curve_with_kappa_cubed_one_quarter():
    found = L.q1_curve()
    assert (found["p"], found["k"]) == (16, 24)        # R ~ a s^16, D ~ s^24: gamma = 1/(1 - 2/3) = 3 < 4
    assert found["a"] == {1: 1, 4: -1}                  # a = kappa - kappa^4
    assert found["b"] == {0: 1}
    assert found["C"] == Q(1, 64)                       # C' = (4/27) a^3 with a^3 = kappa^3 (1 - kappa^3)^3


@pytest.mark.parametrize("name", [n for n in CURVE_EXPECTED if n in L.EXPECTED])
def test_curve_attains_the_chart_law(name):
    g, C = CURVE_EXPECTED[name]
    eg, eC = L.EXPECTED[name]
    assert (g, Q(C)) == (eg, Q(eC))


# ----------------------------------------------------- four variables

@pytest.mark.parametrize("name, gamma, C", [("P4a", 4, 1 / 512), ("P4b", 4, 27 / 2048)])
def test_four_variables_restricted_pair_by_the_calculator(name, gamma, C):
    rz = restricted(name)
    assert rz["gamma"] == gamma
    assert L.C_float(rz) == pytest.approx(C, rel=1e-9)


# ------------------------------------------------------- curved zero sets

def test_curved_zero_sets_outside_the_chart_law():
    c0, c1, c2 = L.variables(3)
    F = c0 * c2 - c1 ** 2
    pairs = {"C1": (c0 ** 6 + c1 ** 6 + c2 ** 6, -F ** 2 + c1 ** 5),
             "C2": (c0 ** 10 + c1 ** 10 + c2 ** 10, -F ** 2 + F * c1 ** 3 + c1 ** 7),
             "C3": (c0 ** 6 + c1 ** 6 + c2 ** 6, -(c0 ** 2 + c1 ** 2 - 2 * c2 ** 2) ** 2 + c0 * c1 * c2 ** 3)}
    for D, R in pairs.values():
        assert L.fgc.decide(D.t, R.t)[0] in ("undecided", "unresolved")
    u, v = L.variables(2)
    # C1: Conjecture R on Z = (u^2, uv, v^2), exact in two variables: C = 3125/11337408 (a lower bound, proved)
    D, R = pairs["C1"]
    rz = L.restricted(D, R, [u ** 2, u * v, v ** 2])
    assert rz["gamma"] == 6 and L.exact_C(rz["C_power"]) == Q(3125, 11337408)
    # C2: the ridge curve c1 = c2 = s^2, c0 = s^2 + s^4/2 gives the ridge rule's value exactly: C'^2 = 1/800000
    s, = L.variables(1)
    D, R = pairs["C2"]
    sub = [s ** 2 + s ** 4 / 2, s ** 2, s ** 2]
    a, p = L.leading(R.compose(sub))
    b, k = L.leading(D.compose(sub))
    gamma, cp = L.lower_bound(a, p, b, k)
    assert gamma == Q(5, 2) and cp == {"k": 2, "value": Q(1, 800000)}   # C' = sqrt(5)/2000
    # Conjecture R's gamma for C2 is 10/3 > 5/2, so the curve refutes it there
    rz = L.restricted(D, R, [u ** 2, u * v, v ** 2])
    assert rz["gamma"] == Q(10, 3)
    # C3: the point (s, s, s) lies on Z and gives Conjecture R's value 3125/11337408 exactly (a lower bound)
    D, R = pairs["C3"]
    a, p = L.leading(R.compose([s, s, s]))
    b, k = L.leading(D.compose([s, s, s]))
    gamma, cp = L.lower_bound(a, p, b, k)
    assert gamma == 6 and L.exact_C(cp) == Q(3125, 11337408)


# ------------------------------------------------ the recursive law in 2D

@pytest.mark.parametrize("name", ["E1", "E1b", "E2", "V22", "E3", "E4"])
def test_recursive_law_2d_terminates_with_the_exact_constant(name):
    D, R, (gamma, C) = L.cases_2d()[name]
    tree, ans = L.recurse2d(D, R)
    assert ans not in (None, "abstain")
    assert ans[0] == gamma
    assert L.exact_C(ans[1]) == C


def test_recursive_law_2d_chart_counts():
    counts = {n: L.count(L.recurse2d(D, R)[0]) for n, (D, R, _) in L.cases_2d().items() if n != "E1b"}
    assert counts == {"E1": (7, 4), "E2": (3, 2), "V22": (3, 2), "E3": (5, 3), "E4": (1, 1)}


def test_calculator_alone_abstains_on_the_2d_cases_that_recurse():
    for name in ("E1", "E2", "V22", "E3"):
        D, R, _ = L.cases_2d()[name]
        assert L.fgc.decide(D.t, R.t)[0] == "unresolved"
