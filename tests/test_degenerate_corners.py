"""Quick checks of the degenerate-corner script (docs/RESEARCH_DEGENERATE_CORNERS.md)."""

from fractions import Fraction as Q
import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "experiments" / "degenerate_corner_check.py"
_spec = importlib.util.spec_from_file_location("degenerate_corner_check_under_test", SCRIPT)
check = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check)

S = Q(1, 10 ** 6)


def _ratio(name, rays, q, B):
    Dp, Rp, _, _ = check.EXAMPLES[name]
    d = check.delta(Dp, Rp, S, rays)
    return float(d) / float(S) ** (1 / (1 - q)) / check.C_of(q, B)


def test_the_pyramid_apex_is_not_simple():
    # four edges at the apex of a 3-dimensional polyhedron
    assert len(check.SQUARE) == 4


def test_the_wall_carries_the_curved_channel():
    # E4: Delta ~ s^3/432 on P and on the T_ac piece (a,b,c), whose winning arc lies on its wall
    assert abs(_ratio("E4 curved channel on a wall", check.SQUARE, 2 / 3, 0.25) - 1) < 1e-9
    piece = check.SUBDIVISIONS["T_ac"][0]
    assert abs(_ratio("E4 curved channel on a wall", piece, 2 / 3, 0.25) - 1) < 1e-9


def test_the_newton_reading_of_the_wall_piece_says_no_response():
    Dp, Rp, _, _ = check.EXAMPLES["E4 curved channel on a wall"]
    piece = check.SUBDIVISIONS["T_ac"][0]
    q_all, n1, n2 = check.newton_scan(check.subst(Dp, piece), check.subst(Rp, piece), W=4)
    assert (q_all, n1, n2) == (2, True, False)


def test_the_largest_B_wins_a_tie_in_q():
    name = "E2 tie-break of B"
    Dp, Rp, _, _ = check.EXAMPLES[name]
    pieces = check.SUBDIVISIONS["star"]
    deltas = [check.delta(Dp, Rp, S, rays) for rays in pieces]
    assert max(deltas) == check.delta(Dp, Rp, S, check.SQUARE)
    assert abs(_ratio(name, pieces[0], 0.5, 1.0) - 1) < 1e-9
    assert abs(_ratio(name, pieces[1], 0.5, 2 ** -0.5) - 1) < 1e-9
    assert deltas[2] == 0


def test_the_closed_forms_hold_up_to_their_s_range_and_fail_past_it():
    cases = {
        "E1 interior ray": (lambda s: 3 * (s / 4) ** (4 / 3), 4),
        "E3 edge channel": (lambda s: s * s / 4, 2),
        "E4 curved channel on a wall": (lambda s: s ** 3 / 432, 6),
    }
    for name, (formula, bound) in cases.items():
        Dp, Rp, _, _ = check.EXAMPLES[name]
        for s in (Q(bound, 2), Q(bound)):
            assert abs(float(check.delta(Dp, Rp, s, check.SQUARE)) / formula(float(s)) - 1) < 1e-9
        s = Q(3 * bound, 2)
        assert float(check.delta(Dp, Rp, s, check.SQUARE)) < formula(float(s)) * (1 - 1e-3)
