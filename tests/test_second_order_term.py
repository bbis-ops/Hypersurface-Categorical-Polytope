"""Quick checks of the second-order script (docs/RESEARCH_SECOND_ORDER_TERM.md).

They need sympy and mpmath, which are not dependencies of this project, so they
are skipped without them. They check the branch series and the predicted second
term only; the comparison with direct maximization is the script's full run.
"""

import importlib.util
from fractions import Fraction
from pathlib import Path

import pytest

pytest.importorskip("sympy")
mp = pytest.importorskip("mpmath")

SCRIPT = Path(__file__).resolve().parents[1] / "experiments" / "second_order_term.py"
_spec = importlib.util.spec_from_file_location("second_order_term_under_test", SCRIPT)
so = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(so)


def _K(name):
    D, R = so.EXAMPLES[name]
    w = so.winner(so.sp.expand(D), so.sp.expand(R))
    q, B = w["q"], w["B"]
    eps, c = so.first_correction(w)
    if eps is None:
        return w, None, None, mp.mpf(0)
    theta = eps / (1 - Fraction(q))
    qq = mp.mpf(q.numerator) / q.denominator
    K = c / (1 - qq) * (qq * B) ** (mp.mpf(theta.numerator) / theta.denominator)
    return w, eps, theta, K


def test_box_second_term_is_minus_s_squared_over_four():
    w, eps, theta, K = _K("box")
    assert (w["q"], eps, theta) == (Fraction(1, 2), Fraction(1), Fraction(2))
    assert abs(K + mp.mpf(1) / 4) < mp.mpf(10) ** -30


def test_closed_form_x2_y6_has_second_term_minus_3s():
    # Delta = s^6 / (432 (1+s)^3) = (s^6/432)(1 - 3 s + ...)
    w, eps, theta, K = _K("x^2+y^6")
    assert (w["q"], eps, theta) == (Fraction(5, 6), Fraction(1, 6), Fraction(1))
    assert abs(K + 3) < mp.mpf(10) ** -30


def test_constant_ratio_on_the_winner_means_no_second_term():
    for name in ("simplex", "unit square", "tie, mu=0", "tie, later eps"):
        w, eps, theta, K = _K(name)
        assert eps is None and K == 0, name


def test_a_tie_is_broken_by_the_larger_series():
    # valleys c1 ~ c0 and c1 ~ 2 c0 tie at (q, B) = (1/4, 1); corrections mu and 4 mu
    w, eps, _, _ = _K("tie, mu=+1/2")
    assert len(w["tied"]) == 2 and eps == Fraction(1, 4)
    assert abs(so.first_correction(w)[1] - 2) < mp.mpf(10) ** -30
    w, eps, _, _ = _K("tie, mu=-1/2")
    assert len(w["tied"]) == 2 and eps == Fraction(1, 4)
    assert abs(so.first_correction(w)[1] + mp.mpf(1) / 2) < mp.mpf(10) ** -30


def test_legendre_of_the_series_matches_the_two_term_formula():
    # rho = t^(1/4) + t^(1/2) exactly: Delta/Delta0 = 1 + (4/3) eta + (8/9) eta^2 + O(eta^3)
    w, _, _, _ = _K("simplex, R=c0+c0^2")
    s = mp.mpf(10) ** -9
    eta = (s / 4) ** (mp.mpf(1) / 3)
    rel = so.legendre(w, s) / so.delta0(w["q"], w["B"], s) - 1
    assert abs(rel - (mp.mpf(4) / 3 * eta + mp.mpf(8) / 9 * eta**2)) < 10 * eta**3
