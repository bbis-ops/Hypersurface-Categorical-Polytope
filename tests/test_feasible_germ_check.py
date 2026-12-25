"""The exact pieces of the feasible-germ comparison script, and its quick run."""

from fractions import Fraction as Q
import importlib.util
import json
from math import inf
from pathlib import Path
import random
import shutil
import subprocess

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


def test_face_signs_in_three_variables_are_exact_on_polygons():
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (0, 2, 0): Q(-2)}) == (False, False)
    # A positive vertex of a polygon part: positive somewhere, and it vanishes (a^2 + b^2 = abc).
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (0, 2, 0): Q(-1), (1, 1, 1): Q(1)}) == (True, True)
    # Positive coefficients off every vertex: 3(ab + bc + ca) - a^2 - b^2 - c^2 vanishes at a = b, c small.
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (0, 2, 0): Q(-1), (0, 0, 2): Q(-1),
                                (1, 1, 0): Q(3), (0, 1, 1): Q(3), (1, 0, 1): Q(3)}) == (True, True)
    # (a - c)^2 + (b - c)^2: an isolated zero at a = b = c (needs the subresultant step).
    iso = {(2, 0, 0): Q(1), (0, 2, 0): Q(1), (0, 0, 2): Q(2), (1, 0, 1): Q(-2), (0, 1, 1): Q(-2)}
    assert check.face_signs_3d(iso) == (True, True)
    assert check.face_signs_3d({m: -c for m, c in iso.items()}) == (False, True)
    # (a - c)^2 + (b - c)^2 + c^2: positive definite, no zero; and its negative.
    pd = dict(iso)
    pd[(0, 0, 2)] = Q(3)
    assert check.face_signs_3d(pd) == (True, False)
    assert check.face_signs_3d({m: -c for m, c in pd.items()}) == (False, False)
    # ((a - c)^2 + (b - c)^2)^2: not squarefree, still an isolated zero.
    sq = {}
    for m1, c1 in iso.items():
        for m2, c2 in iso.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            sq[m] = sq.get(m, Q(0)) + c1 * c2
    assert check.face_signs_3d({m: c for m, c in sq.items() if c}) == (True, True)
    # (a - b)^2 + a^2 c^2 > 0: a polygon whose zero set misses the open orthant.
    assert check.face_signs_3d({(2, 0, 0): Q(1), (1, 1, 0): Q(-2), (0, 2, 0): Q(1), (2, 0, 2): Q(1)}) == (True, False)


def _polygon_parts(count, seed):
    """Random weighted-homogeneous face parts in three variables whose support spans a polygon;
    a third are squares (or negated squares), which have more zeros on the orthant."""
    rnd, parts = random.Random(seed), []
    while len(parts) < count:
        w, n = [rnd.randint(1, 4) for _ in range(3)], rnd.randint(4, 12)
        mons = [(a, b, c) for a in range(n + 1) for b in range(n + 1) for c in range(n + 1)
                if w[0] * a + w[1] * b + w[2] * c == n]
        if len(mons) < 3:
            continue
        f = {m: Q(rnd.choice([-3, -2, -1, 1, 2, 3])) for m in rnd.sample(mons, rnd.randint(3, min(6, len(mons))))}
        if rnd.random() < 0.3 and len(f) <= 3 and n <= 7:
            g = {}
            for m1, c1 in f.items():
                for m2, c2 in f.items():
                    m = tuple(x + y for x, y in zip(m1, m2))
                    g[m] = g.get(m, Q(0)) + c1 * c2
            sign = rnd.choice([1, -1])
            f = {m: sign * c for m, c in g.items() if c}
        if check._polygon(f) is not None:
            parts.append(f)
    return parts


NODE = shutil.which("node")
CONFORMANCE = Path(__file__).resolve().parent / "engine_conformance.js"


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_face_signs_match_python_on_polygon_parts():
    fixed = [{(2, 0, 0): Q(-1), (0, 2, 0): Q(-1), (1, 1, 1): Q(1)},
             {(2, 0, 0): Q(1), (0, 2, 0): Q(1), (0, 0, 2): Q(2), (1, 0, 1): Q(-2), (0, 1, 1): Q(-2)},
             {(2, 0, 0): Q(1), (0, 2, 0): Q(1), (0, 0, 2): Q(3), (1, 0, 1): Q(-2), (0, 1, 1): Q(-2)},
             {(2, 0, 0): Q(1), (1, 1, 0): Q(-2), (0, 2, 0): Q(1), (2, 0, 2): Q(1)},
             {(2, 0, 0): Q(-1), (0, 2, 0): Q(-2)}]
    expected = [(True, True), (True, True), (True, False), (True, False), (False, False)]
    parts = fixed + _polygon_parts(60, 7)
    jobs = [{"mode": "faceSigns3", "part": [[list(m), c.numerator, c.denominator] for m, c in f.items()]}
            for f in parts]
    done = subprocess.run([NODE, str(CONFORMANCE)], input=json.dumps(jobs), capture_output=True,
                          encoding="utf-8", timeout=300, check=True)
    browser = [r["signs"] for r in json.loads(done.stdout)]
    python = [check.face_signs_3d(f) for f in parts]
    assert python[:len(fixed)] == expected
    assert [None if b is None else tuple(b) for b in browser] == python
    assert sum(p is not None and p[1] is not None for p in python) >= len(parts) - 1


def test_face_signs_in_three_variables_are_exact_on_segments():
    # -a^2 + abc = a^2 (z - 1) with z = bc/a: changes sign.
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (1, 1, 1): Q(1)}) == (True, True)
    # -a^2 + 3ab - b^2: mixed signs, two simple positive roots in b/a.
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (1, 1, 0): Q(3), (0, 2, 0): Q(-1)}) == (True, True)
    # The kite cone K2, cover axis8: -b^2 + a^2 b - a^4 is negative definite in z = b/a^2.
    assert check.face_signs_3d({(0, 2, 0): Q(-1), (2, 1, 0): Q(1), (4, 0, 0): Q(-1)}) == (False, False)
    # boundary-sup-3d: a^2 - ab + b^2 > 0 (discriminant -3), no zero.
    assert check.face_signs_3d({(2, 0, 0): Q(1), (1, 1, 0): Q(-1), (0, 2, 0): Q(1)}) == (True, False)
    # boundary-sup-3d's D*: (a^2 - ab + b^2) + c^3 > 0, a polygon split into positive blocks.
    assert check.face_signs_3d({(2, 0, 0): Q(1), (1, 1, 0): Q(-1), (0, 2, 0): Q(1), (0, 0, 3): Q(1)}) == (True, False)
    assert check.face_signs_3d({(2, 0, 0): Q(-1), (1, 1, 0): Q(1), (0, 2, 0): Q(-1), (0, 0, 3): Q(-1)}) == (False, False)
    # (2a - c)^4 vanishes on the open orthant.
    assert check.face_signs_3d({(4, 0, 0): Q(16), (3, 0, 1): Q(-32), (2, 0, 2): Q(24),
                                (1, 0, 3): Q(-8), (0, 0, 4): Q(1)}) == (True, True)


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
