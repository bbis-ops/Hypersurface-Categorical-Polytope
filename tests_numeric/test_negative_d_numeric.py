"""Numeric checks for docs/RESEARCH_NEGATIVE_D.md: D with negative coefficients.

Direct maximization (experiments/negative_d_numeric/direct_shift.py: sR - D expanded exactly in u = c0 - g
before any float arithmetic, maximized over the whole box) against the constants proved in the note, and the
two sufficient conditions (Theorem RZ- and Theorem V) against where restriction to the zero set is right.
"""
from __future__ import annotations

import mpmath as mp
import pytest
import sympy as sp

from conftest import numeric_dir

numeric_dir("negative_d_numeric")
import conditions  # noqa: E402
import direct_shift as ds  # noqa: E402
from cases import CASES  # noqa: E402

BY_NAME = {c["name"]: c for c in CASES}
SHIFT = {"B3": "2*c1", "V3": "c1^2"}

CONSTANTS = {
    # name: (gamma, exact C, s exponent, tolerance on direct / (C s^gamma))
    "A6": (mp.mpf(4), mp.mpf(1) / 32, 6, 1e-6),
    "B0": (mp.mpf(4) / 3, 3 * mp.mpf(4) ** (-mp.mpf(4) / 3) * (1 - 3 * (mp.mpf(3) / 8) ** (mp.mpf(4) / 3)) ** (-mp.mpf(1) / 3), 10, 1e-3),
    "B1": (mp.mpf(4), mp.mpf(1) / 256, 8, 1e-6),
    "V1": (mp.mpf(4) / 3, 3 * mp.mpf(4) ** (-mp.mpf(4) / 3), 8, 1e-9),
    "V2": (mp.mpf(6) / 5, mp.mpf(5) / 3 * mp.mpf(6) ** (-mp.mpf(1) / 5), 8, 1e-12),
    "V3": (mp.mpf(6) / 5, mp.mpf(5) / 6 * mp.mpf(6) ** (-mp.mpf(1) / 5), 8, 1e-6),
    "V4": (mp.mpf(4), mp.mpf(9) / 256, 8, 1e-6),
    "V5": (mp.mpf(3), mp.sqrt(3) / 36, 10, 1e-4),
    "V7": (mp.mpf(2), mp.mpf(1) / 4, 10, 1e-5),
}


def direct(name, e):
    c = BY_NAME[name]
    value, _ = ds.direct_max(c["D"], c["R"], c["n"], sp.Rational(1, 10 ** e), 0, SHIFT.get(name, "c1"))
    return value


@pytest.mark.parametrize("name", sorted(CONSTANTS))
def test_direct_maximum_matches_the_proved_constant(name):
    gamma, C, e, tol = CONSTANTS[name]
    ratio = direct(name, e) / (C * mp.mpf(10) ** (-e * gamma))
    assert abs(ratio - 1) < tol, (name, ratio)


def test_restriction_to_z_is_wrong_for_b0():
    # Theorem RZ's formula without its hypothesis (a): restricting to c0 = c1 gives 3 * 4^(-4/3); the true C
    # is larger by B^(4/3) = 1.7433, because D's minimum over the fibre lies off c0 = c1.
    ratio = direct("B0", 10) / (3 * mp.mpf(4) ** (-mp.mpf(4) / 3) * mp.mpf(10) ** (-10 * mp.mpf(4) / 3))
    assert 1.74 < ratio < 1.75


@pytest.mark.parametrize("name, mode, holds", [
    ("B0", "RZ", False), ("B1", "RZ", True), ("B2", "RZ", True), ("B3", "RZ", True), ("B4", "RZ", True),
    ("B5", "RZ", True), ("B6", "RZ", True), ("B7", "RZ", False),
    ("V1", "V", True), ("V2", "V", True), ("V3", "V", True), ("V4", "V", False), ("V5", "V", False),
    ("V6", "V", True), ("V7", "V", False), ("V8", "V", True), ("V9", "V", True),
])
def test_conditions_hold_exactly_where_restriction_is_right(name, mode, holds):
    assert conditions.check(BY_NAME[name], mode) is holds


@pytest.mark.parametrize("a", ["19/10", "199/100", "2"])
def test_valley_onset_formula(a):
    # Delta_a(s) = max over t of 2 s t - (2 - a) t^4 - 2 t^6: the maximizer is on the diagonal.
    s = sp.Rational(1, 10 ** 6)
    D = f"c0^4 - ({a})*c0^2*c1^2 + c1^4 + c0^6 + c1^6"
    value, _ = ds.direct_max(D, "c0 + c1", 2, s, 0, "c1")
    av, sv = mp.mpf(sp.Rational(a)), mp.mpf(s)
    f = lambda t: 2 * sv * t - (2 - av) * t ** 4 - 2 * t ** 6
    df = lambda t: 2 * sv - 4 * (2 - av) * t ** 3 - 12 * t ** 5
    t = mp.findroot(df, (mp.mpf(0), mp.mpf(1)), solver="bisect")
    assert abs(value / f(t) - 1) < 1e-10
