"""The exact pieces of the feasible-germ comparison script, and its quick run."""

from fractions import Fraction as Q
import importlib.util
import json
from math import inf
from pathlib import Path
import random

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "experiments" / "feasible_germ_check.py"
_spec = importlib.util.spec_from_file_location("feasible_germ_check_under_test", SCRIPT)
check = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check)

X6Y6 = {(6, 0): Q(1), (0, 6): Q(1)}
AUDIT = {(2, 0): Q(-1), (1, 2): Q(1)}


def family(kappa):
    return {(2, 0): Q(-1), (1, 2): Q(1), (0, 4): -kappa, (0, 5): Q(1)}


def test_the_audit_example_is_decided_by_an_off_face_weight():
    assert check.decide(X6Y6, AUDIT) == ("law", Q(2, 3))
    assert check.part(AUDIT, (1, 1)) == (2, {(2, 0): Q(-1)})
    assert check.part(AUDIT, (2, 1)) == (4, AUDIT)


def test_the_coefficient_family_has_three_regimes_with_the_same_signs():
    assert check.decide(X6Y6, family(Q(1, 5))) == ("law", Q(2, 3))
    assert check.decide(X6Y6, family(Q(1, 4)))[0] == "unresolved"
    assert check.decide(X6Y6, family(Q(3, 10)))[0] == "zero"


def test_the_cone_and_the_base_condition():
    simplex = {(4, 0): Q(1), (0, 2): Q(1)}
    box = {(2, 0): Q(1), (1, 1): Q(2), (0, 2): Q(1), (4, 0): Q(1)}
    diagonal_zero = {(2, 0): Q(1), (1, 1): Q(-2), (0, 2): Q(1), (4, 0): Q(1)}
    gain = {(1, 0): Q(1)}
    assert check.decide(simplex, gain) == ("law", Q(1, 4))
    assert check.decide(box, gain) == ("law", Q(1, 2))
    assert check.decide(diagonal_zero, gain) == ("base", Q(1, 2))
    assert check.decide({(2, 0): Q(1), (0, 6): Q(1)}, AUDIT) == ("law", Q(5, 6))


def test_three_variables_find_the_curved_channel():
    base = {(6, 0, 0): Q(1), (0, 6, 0): Q(1), (0, 0, 6): Q(1)}
    assert check.decide(base, {(2, 0, 0): Q(-1), (1, 1, 1): Q(1)}) == ("law", Q(2, 3))


def _recorded(name):
    path = SCRIPT.parents[1] / "conjectures" / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8"))


def test_theorem_3_proves_every_recorded_verdict_of_the_quadratic_form_law():
    # F = -(x0^4 + x1^4) and G = t x0^2 + u x0 x1 - x1^2 on the square; see
    # docs/GITCALCULATOR.md, "How a law gets sharpened".
    base = {(4, 0): Q(1), (0, 4): Q(1)}
    record = _recorded("quadratic-form-law")
    for item in record["instances"]:
        t, u = Q(item["params"]["t"]), Q(item["params"]["u"])
        gain = {m: c for m, c in {(2, 0): t, (1, 1): u, (0, 2): Q(-1)}.items() if c}
        status, q = check.decide(base, gain)
        assert status in ("law", "zero"), item["label"]
        assert ("none" if status == "zero" else str(1 / (1 - q))) == item["prediction"], item["label"]
    # The calculator now decides every recorded input itself (the exact face sign
    # and Criterion N), and Theorem 3 agrees with each of them.
    assert all(item["established"] for item in record["instances"])
    # It abstains on the curve u^2 = -4t, u > 0, where G = -(x1 - u x0/2)^2 <= 0
    # and the response is zero without it.
    for u in (Q(1, 6), Q(1, 2), Q(1)):
        assert check.decide(base, {(2, 0): -u * u / 4, (1, 1): u, (0, 2): Q(-1)})[0] == "unresolved"


def test_theorem_3_decides_the_whole_quadratic_family_in_thirteen_sign_cells():
    # The finite reduction still needs zero/sign checks of the face parts. Those of
    # the base do not depend on (t, u), and every face part of G is a monomial
    # except G itself, at the weight (1, 1): x1^2 (t z^2 + u z - 1) with
    # z = x0/x1 > 0. Its sign and positive roots, like the supports, depend only on
    # the signs of t, u and u^2 + 4t, and so does decide(). One exact point per
    # sign cell therefore covers every real (t, u).
    base = {(4, 0): Q(1), (0, 4): Q(1)}
    points = [(1, -1), (1, 0), (1, 1), (0, 0), (0, 1), (0, -1), (-1, 0),
              (-1, 1), (Q(-1, 4), 1), (Q(-1, 8), 1), (-1, -1), (Q(-1, 4), -1), (Q(-1, 8), -1)]
    sign = lambda x: (x > 0) - (x < 0)
    cells = set()
    for t, u in ((Q(t), Q(u)) for t, u in points):
        cells.add((sign(t), sign(u), sign(u * u + 4 * t)))
        status, q = check.decide(base, {m: c for m, c in {(2, 0): t, (1, 1): u, (0, 2): Q(-1)}.items() if c})
        if u > 0 and u * u == -4 * t:
            assert status == "unresolved", (t, u)  # the curve, where G <= 0
        elif t > 0 or (u > 0 and u * u > -4 * t):
            assert (status, q) == ("law", Q(1, 2)), (t, u)  # gamma = 2, as the rule says
        else:
            assert (status, q) == ("zero", None), (t, u)  # zero response, as the rule says
    assert len(cells) == 13  # every realizable sign pattern of (t, u, u^2 + 4t)


def test_theorem_3_gives_the_curved_sextic_exponent_4_where_the_face_gives_6():
    # The input that contradicts the unabsorbed-fastest-channel rule. t enters
    # only as the coefficient of x1^5, so the signs and zeros of the face parts,
    # and with them decide(), depend on t only through its sign: these points
    # cover every t != 0.
    for t in (Q(-1, 2), Q(1, 8), Q(7, 8), Q(1)):
        gain = {(3, 0): Q(-1), (1, 3): Q(1), (0, 5): t}
        assert check.decide(X6Y6, gain) == ("law", Q(3, 4))
        assert check.part(gain, (3, 2)) == (9, {(3, 0): Q(-1), (1, 3): Q(1)})
        assert check.part(gain, (6, 1)) == (5, {(0, 5): t})  # the face x0 = 0: q = 5/6


def test_face_signs_in_two_variables_are_exact():
    square = {(2, 0): Q(1), (1, 1): Q(-2), (0, 2): Q(1)}
    assert check.face_signs_2d(square) == (True, True)
    assert check.face_signs_2d({m: -c for m, c in square.items()}) == (False, True)
    # Positive only through an interior coefficient, with two simple zeros.
    assert check.face_signs_2d({(2, 0): Q(-1), (1, 1): Q(3), (0, 2): Q(-1)}) == (True, True)
    # Negative definite: no zero on the open quadrant.
    assert check.face_signs_2d({(2, 0): Q(-1), (1, 1): Q(1), (0, 2): Q(-1)}) == (False, False)


def test_face_signs_in_three_variables_abstain_when_unsure():
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (1, 1, 1): Q(1)}) == (True, None)
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (0, 2, 0): Q(-2)}) == (False, False)
    # The positive coefficient is not at a vertex, so the test does not decide.
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (1, 1, 0): Q(3), (0, 2, 0): Q(-1)}) is None


def test_squarefree_factors_and_sturm_counts():
    # (z - 1)^2 (z + 2) = z^3 - 3z + 2
    p = [Q(2), Q(-3), Q(0), Q(1)]
    factors = check.squarefree_factors(p)
    assert factors == [([Q(2), Q(1)], 1), ([Q(-1), Q(1)], 2)]
    assert check.positive_roots(p) == 1


def test_the_exact_linear_program():
    assert check.lp_value([(2, 0), (0, 2)], (1, 1)) == 1
    assert check.lp_value([(6, 0), (0, 6)], (1, 2)) == Q(1, 2)


def test_intersection_numbers_and_milnor_counts():
    assert check.fulton({(2, 0): Q(1), (0, 3): Q(-1)}, {(1, 0): Q(1)}) == 3
    assert check.milnor_counts({(2, 0): Q(1), (0, 3): Q(1)}) == (2, 6)
    assert check.milnor_counts({(4, 0): Q(1), (0, 2): Q(1)}) == (3, 8)
    assert check.milnor_counts({(2, 0): Q(1), (1, 1): Q(2), (0, 2): Q(1), (4, 0): Q(1)}) == (3, 6)


def test_the_direct_search_finds_the_gain_the_base_weight_misses():
    # At the base's own weight (1, 1) the part of R is -x^2, which promises no gain.
    assert check.direct_maximum(X6Y6, AUDIT, 60.0, check.SPAN[2], random.Random(3)) > -inf


def test_the_direct_comparison_catches_a_wrong_exponent(monkeypatch):
    # Halving the gap 1 - q doubles every predicted exponent; the direct
    # maximization must refuse the first such prediction it measures.
    real = check.decide

    def doubled(D, R):
        status, q = real(D, R)
        return (status, (1 + q) / 2) if status == "law" else (status, q)

    monkeypatch.setattr(check, "decide", doubled)
    with pytest.raises(check.CheckFailed, match="disagreement"):
        check.compare_with_direct(2, 2, 0, random.Random(20261212), random.Random(7))


def test_the_quick_seeded_run_passes(capsys):
    assert check.main(["--quick"]) == 0
    assert check.MARKER in capsys.readouterr().out


# ------------------------------------------------ Proposition A, exact table
POLAR_SCRIPT = SCRIPT.parent / "feasible_side_polar_check.py"
_polar_spec = importlib.util.spec_from_file_location("feasible_side_polar_check_under_test",
                                                     POLAR_SCRIPT)
polar = importlib.util.module_from_spec(_polar_spec)
_polar_spec.loader.exec_module(polar)


@pytest.mark.parametrize("name", list(polar.TABLE))
def test_each_row_of_the_proposition_a_table_is_exact(name):
    polar.check_row(name, polar.TABLE[name])


def test_the_theorem_3_column_of_the_proposition_a_table():
    decides = {"Simplex", "Box", "Audit", "x^2 + y^6"}
    for name, row in polar.TABLE.items():
        status, q = check.decide(row["D"], row["R"])
        if name in decides:
            assert (status, q) == ("law", row["q"])
        else:
            assert status != "law"


def test_the_exact_table_check_rejects_the_old_x2_y6_branch():
    row = dict(polar.TABLE["x^2 + y^6"])
    row["branches"] = [("J", polar.Num(Q(1, 2)), Q(5, 6))]  # c0 ~ c1^2 / 2, as first printed
    with pytest.raises(polar.CheckFailed, match="no branch"):
        polar.check_row("x^2 + y^6", row)


def test_the_kappa_branch_needs_a_second_slide():
    found = polar.evaluate(polar.TABLE["Coefficients, kappa=1/4"]["D"],
                           polar.TABLE["Coefficients, kappa=1/4"]["R"])["branches"]
    assert [label for label, _, _ in found] == ["J -> 1/2*T^2 -> -5/64*T^7"]


def test_the_polar_check_prints_its_marker(capsys):
    assert polar.main() == 0
    assert polar.MARKER in capsys.readouterr().out
