"""Numeric checks for docs/RESEARCH_RECURSIVE_LAW.md (needs numpy, scipy, sympy, mpmath).

These cover what the standard-library tests in tests/test_recursive_law.py cannot:

1. Direct maximization of sR - D (experiments/recursive_law_numeric/direct_inner.py: one coordinate
   eliminated exactly, the rest on a fixed log grid, polished from fixed starts, re-evaluated in
   mpmath). It uses no Newton data, no weights and no charts. For each case it must agree with the
   chart law's gamma and C, and for each counterexample it must disagree with the restriction to Z.
   Curved cases C1 to C3 are compared with the restriction or the conjectural ridge rule.
2. Four variables (P4a, P4b), where the calculator's exact Theorem 3 does not run: a numeric
   Theorem 3 and Proposition K (newton4d.py) on both charts, which checks (N1) and (N2) there
   numerically, and finds the chart law's constants.

Deterministic: fixed grids, fixed starts, fixed seeds, pinned versions. The searches are floating
point, so every comparison carries a tolerance, stated per case. Slow approaches (Q1, S1, C2) are
checked by a looser tolerance at the last scale and by the ratio falling toward 1 between scales.
"""
from __future__ import annotations

import importlib.util
import math

import mpmath as mp
import pytest

from conftest import ROOT, numeric_dir

numeric_dir("recursive_law_numeric")
import direct_inner as DI  # noqa: E402
import newton4d as N4  # noqa: E402

_spec = importlib.util.spec_from_file_location("recursive_law_for_numeric", ROOT / "experiments" / "recursive_law.py")
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)

mp.mp.dps = 60

# name: (D, R, n, elim, scales, (gamma, C) of the law checked, tolerance at the last scale,
#        the restriction's (gamma, C) for counterexamples or None, search options)
F = "(c0*c2-c1**2)"
CASES = {
    "Z1": ("c0**4+c1**4+c2**4", "-(c0-c1)**2+c0**2*c2", 3, 0, (6, 8), (4, 1 / 256), 1e-3, None, {}),
    "Z1b": ("c0**4+c1**4+c2**4", "-(c0-c1)**2+c0*c1*c2", 3, 0, (6, 8), (4, 1 / 256), 1e-3, None, {}),
    "Z5": ("c0**4+c1**4+c2**4", "-(c0-c1)**2+c2**3", 3, 0, (6, 8), (4, 27 / 256), 1e-3, None, {}),
    "Z8": ("c0**4+c1**4+c2**4", "-(c0-c1)**2-(c1-c2)**2+c0**3", 3, 0, (6, 8), (4, 1 / 256), 1e-3, None, {}),
    "Z9": ("c0**4+c1**4+c2**6", "-(c0-2*c1)**2+c0*c1*c2", 3, 0, (6, 8), (3, 2 * math.sqrt(51) / 2601), 1e-3, None, {}),
    "G1": ("c0**4+c1**4+c2**4", "-(c0+c1-2*c2)**2+c0*c1*c2", 3, 0, (6, 8), (4, 1 / 256), 1e-4, None, {}),
    "Q2": ("c0**8+c1**8+c2**8", "-(c0-c1)**4+c0**2*c2**4", 3, 0, (8, 10), (4, 1 / 128), 2e-3, None, {}),
    "S1": ("c0**10+c1**10+c2**10", "-(c0-c1)**6+c0*c2**6", 3, 0, (30, 40), (mp.mpf(10) / 3, 0.0397875401853),
           1e-3, None, dict(step=0.25, top=6, maxiter=8000)),
    "H0": ("c0**6+c1**6+c2**6", "-(c0-c1-c2**2)**2+c2**5", 3, 0, (6, 8), (6, 3125 / 46656), 1e-6, None, {}),
    "K1": ("c0**4+c1**4+c2**6", "-(c0-c1)**2+(c0-c1)*c2**2+c0**3", 3, 0, (6, 8), (3, 1 / 432), 1e-5,
           (4, 27 / 2048), {}),
    "T1": ("c0**6+c1**6+c2**6", "-(c0-c1)**2+(c0-c1)*c2**2+c2**4", 3, 0, (4, 6), (3, 125 / 432), 1e-6,
           (3, 4 / 27), {}),
    "T2": ("c0**6+c1**6+c2**6", "-(c0-c1)**2-(c0-c1)*c2**2+c2**4", 3, 0, (4, 6), (3, 125 / 432), 1e-6,
           (3, 4 / 27), {}),
    "Q1": ("c0**8+c1**8+c2**8", "-(c0-c1)**4+(c0-c1)*c2**4+c2**6", 3, 0, (8, 10), (3, 1 / 64), 2e-2,
           (4, 27 / 256), {}),
    "N1": ("c0**6+c1**6+c2**6", "-(c0-c1)**2-(c1-c2)**2+(c1-c2)*c0**2+c0**4", 3, 0, (6, 8), (3, 125 / 3888), 1e-3,
           (3, 4 / 243), {}),
    "G2": ("c0**6+c1**6+c2**6", "-(c0+c1-2*c2)**2+(c0+c1-2*c2)*c2**2+c0*c1*c2**2", 3, 0, (6, 8), (3, 125 / 3888),
           1e-3, (3, 4 / 243), {}),
    "H1": ("c0**8+c1**8+c2**8", "-(c0-c1-c2**2)**2+(c0-c1-c2**2)*c2**3+c2**7", 3, 0, (6, 8), (4, 27 / 65536),
           2e-3, (8, 0.0490869879722595), {}),
    "P4a": ("c0**4+c1**4+c2**4+c3**4", "-(c0-c1)**2+c0*c2*c3", 4, 0, (4, 6), (4, 1 / 512), 1e-4, None,
            dict(lo=-16.0, step=1.0)),
    "P4b": ("c0**4+c1**4+c2**6+c3**6", "-(c0-c1)**2+(c0-c1)*c2*c3+c0**3", 4, 0, (4, 6), (3, 1 / 1728), 1e-3,
            (4, 27 / 2048), dict(lo=-16.0, step=1.0)),
    "E2": ("c0**6+c1**6", "-(c0-c1)**2+(c0-c1)*c1**2+c1**5", 2, 0, (6, 8), (3, 1 / 1728), 1e-3,
           (6, 3125 / 1492992), {}),
    # curved zero sets: the restriction (C1, C3) and the conjectural ridge rule (C2)
    "C1": ("c0**6+c1**6+c2**6", f"-{F}**2+c1**5", 3, 1, (6, 8), (6, 3125 / 11337408), 1e-5, None, {}),
    "C2": ("c0**10+c1**10+c2**10", f"-{F}**2+{F}*c1**3+c1**7", 3, 1, (8, 10), (mp.mpf(5) / 2, math.sqrt(5) / 2000),
           2e-2, (mp.mpf(10) / 3, 0.0100554247524382), {}),
    "C3": ("c0**6+c1**6+c2**6", "-(c0**2+c1**2-2*c2**2)**2+c0*c1*c2**3", 3, 2, (4, 6), (6, 3125 / 11337408), 1e-5,
           None, {}),
}
SLOW = {"Q1", "S1", "C2", "Q2"}  # approach 1 from above; the ratio must fall between the two scales


def _run(name):
    D, R, n, elim, scales, (g, C), tol, conj, opts = CASES[name]
    out = []
    for e in scales:
        s = mp.mpf(10) ** -e
        val, _ = DI.direct_max(D, R, n, s, elim=elim, **({"step": 0.5, "top": 3, "maxiter": 3000} | opts))
        out.append((s, val, val / (mp.mpf(C) * s ** mp.mpf(g))))
    return out


@pytest.mark.parametrize("name", list(CASES))
def test_direct_maximization_agrees_with_the_law(name):
    D, R, n, elim, scales, (g, C), tol, conj, opts = CASES[name]
    rows = _run(name)
    (s1, v1, r1), (s2, v2, r2) = rows
    assert v1 > 0 and v2 > 0
    assert abs(r2 - 1) < tol, f"{name}: ratio {mp.nstr(r2, 12)} at s = {mp.nstr(s2, 3)}"
    slope = mp.log(v2 / v1) / mp.log(s2 / s1)
    assert abs(slope - g) < (0.1 if name in SLOW else 0.01), f"{name}: local slope {mp.nstr(slope, 8)}"
    if name in SLOW:
        assert r1 > r2 > 1 - tol, f"{name}: ratios {mp.nstr(r1, 8)}, {mp.nstr(r2, 8)} do not fall toward 1"
    if conj is not None:
        cg, cC = conj
        rc = v2 / (mp.mpf(cC) * s2 ** mp.mpf(cg))
        if cg == g:
            assert rc > 1.9, f"{name}: the restriction's ratio {mp.nstr(rc, 8)} is not far from 1"
        else:
            assert rc > 100, f"{name}: the restriction's ratio {mp.nstr(rc, 8)} is not far from 1"


@pytest.mark.parametrize("name", ["P4a", "P4b"])
def test_four_variable_charts_numeric_theorem3_and_prop_k(name):
    D, R, charts, _, _ = L.CASES_4D[name]
    gamma, C = L.EXPECTED[name]
    results = [N4.newton(D.compose(subs).t, R.compose(subs).t) for _, subs, _ in charts]
    for r in results:
        assert r["N1"] and r["N2"]
    g = min(r["gamma"] for r in results)
    best = max(r["C"] for r in results if r["gamma"] == g)
    assert g == gamma
    assert best == pytest.approx(L.value_of(C), rel=1e-6)


@pytest.mark.parametrize("name", ["P4a", "P4b"])
def test_four_variable_original_pair_fails_n2(name):
    D, R = L.CASES_4D[name][:2]
    r = N4.newton(D.t, R.t, M=4)
    assert r.get("N2") is False


@pytest.mark.parametrize("name", ["K1", "T1"])
def test_numeric_newton_code_matches_the_calculator_in_three_variables(name):
    D, R, charts, _, _ = L.CASES[name]
    for _, subs, _ in charts:
        Dc, Rc = D.compose(subs), R.compose(subs)
        num, ex = N4.newton(Dc.t, Rc.t), L.law(Dc, Rc)
        assert num["q"] == ex["q"] and num["N2"] is True
        assert num["C"] == pytest.approx(L.C_float(ex), rel=1e-6)
