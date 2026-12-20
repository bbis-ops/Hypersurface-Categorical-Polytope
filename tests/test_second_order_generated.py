"""Quick checks of experiments/second_order_generated.py: the stored examples and the rules
that choose their s values and read the winner's place. No direct maximization runs here;
the script's own run does that. Skipped without sympy and mpmath, like the other second-order test."""

import importlib.util
from fractions import Fraction
from pathlib import Path

import pytest

pytest.importorskip("sympy")
mp = pytest.importorskip("mpmath")

SCRIPT = Path(__file__).resolve().parents[1] / "experiments" / "second_order_generated.py"
_spec = importlib.util.spec_from_file_location("second_order_generated_under_test", SCRIPT)
gen = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gen)


def test_stored_examples_fill_every_quota_with_degree_at_most_six():
    rows = gen.load()
    counts = {}
    for _, cls, D, R in rows:
        counts[cls] = counts.get(cls, 0) + 1
        for P in (D, R):
            assert gen.sp.Poly(P, gen.c0, gen.c1).total_degree() <= 6
    assert counts == gen.QUOTA


def test_s_values_move_up_only_when_the_second_term_is_out_of_sight():
    Rat = gen.Rat
    assert gen.s_values(Fraction(1, 3), mp.mpf(1)) == [Rat(1, 10**6), Rat(1, 10**8), Rat(1, 10**10)]
    # kappa=1/4: theta = 6, K = -0.026; |K| (1e-6)^6 is 2.6e-38, so the values start at 1e-4
    assert gen.s_values(Fraction(6), mp.mpf("-0.0261639"))[0] == Rat(1, 10**4)
    assert gen.s_values(Fraction(1, 3), mp.mpf(1), start=10)[0] == Rat(1, 10**10)


def test_the_first_slide_is_read_from_a_branch_label():
    assert gen._location("axis c1=0") == ("c1=0", None, None)
    assert gen._location("J: c0**3 - c1**2 (3/2,1.0)") == ("J", Fraction(3, 2), 1.0)
    assert gen._location("J: f (2/1,1.0)(1/2,-1.0)") == ("J", Fraction(2), 1.0)


def test_hard_set_keeps_D_positive_off_the_origin():
    for _, _, D, R in gen.hard_examples():
        assert R == gen.c0
        assert all(a > 0 for a in gen.HARD_C5)
        assert D.subs({gen.c0: 0}).as_poly(gen.c1).LC() > 0
