"""docs/RESEARCH_PROPK_EXTENSIONS.md, checked with the repository's own code.

What the calculator itself confirms, and what only these tests add:

* Part 1 (non-simple vertices). The calculator refuses a non-simple vertex. These tests expand
  every piece of every cover exactly (experiments/propk_extensions.py) and run the calculator's
  own Theorem 3 (experiments/feasible_germ_check.decide, exact signs) and Proposition K
  (gitcalculator/propk.py; a numeric lower estimate in three variables) on each piece. The
  combination q = min, B = max is Prop K-D, which is the note's, not the calculator's. The test
  checks it against PR 47's exact constants to 1e-9 and checks that a sum would be wrong.
* Part 2. The calculator's Theorem 3 already returns q_all >= 1 ("zero"). B at q_all >= 1 uses
  propk's own sup routines (_sup_2d, _sup_3d) at r(w) = q_all; Prop K1 itself is the note's. The
  rho law and the onset law are checked against a small theory-free maximizer in
  experiments/propk_extensions.py, which uses no Newton data.
* Theorem T's onset constant is the calculator's Proposition K applied to the renormalised pair
  (D - s*R, R), exact in two variables. Where that pair fails (N1) (interior-sup), the calculator
  abstains ("base"), and only the note's exact identity and the direct maximum are checked. The
  zero-set step there is a conjecture.
* The closed forms (pyramid-apex preset, loss-absorption preset, sub-critical, interior-sup, 3D
  absorbed) are checked in exact rational arithmetic with their sum-of-squares certificates. The
  calculator refuses the pyramid-apex preset and proves only Delta = 0 for small s on
  loss-absorption; both verdicts are asserted.
* Lemma A: s0 over every assignment, q_all from the calculator's Theorem 3, s* = 1/B, s0 <= s*.

Nothing here is independently reviewed.
"""
from __future__ import annotations

import functools
import importlib.util
import itertools
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_spec = importlib.util.spec_from_file_location("propk_extensions", ROOT / "experiments" / "propk_extensions.py")
E = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(E)

from gitcalculator import propk  # noqa: E402


def close(a, b, rel):
    return abs(a - b) <= rel * abs(b)


# ------------------------------------------------------------------ Part 1: non-simple vertices

# Which covers the calculator's exact Theorem 3 decides on every piece. A drift here is a change
# in the calculator's sign tests or in the charts, so it fails the run.
DECIDING = {
    "E1": {"star", "star8"},
    "E2": {"star", "star8"},
    "E3": {"diag02", "star", "star8"},
    "E4": {"star", "star8"},
    "N1-tie-edges": {"diag02", "star", "star8"},
    "N2-channel-x2": {"star8"},
    "N3-unequal": {"star", "star8"},
    "K1-kite": {"axis8"},
    "K2-kite-signed": {"axis8"},   # exact since the 3D sign test settles segment parts of mixed sign
}


@functools.lru_cache(maxsize=None)
def pieces(name):
    D, R, polygon, _, _ = E.PART1[name]
    return E.piecewise(D, R, polygon)


@pytest.mark.parametrize("name", list(E.PART1))
def test_prop_k_d_every_deciding_cover_gives_the_exact_constant(name):
    _, _, _, q, C = E.PART1[name]
    res = pieces(name)
    decided = {cov for cov, e in res.items() if e["decides"]}
    assert decided == DECIDING[name]
    for cov in decided:
        e = res[cov]
        assert e["q"] == q, (cov, e["q"])
        assert close(E.propk_c(e["q"], e["B"]), C, 1e-9), (cov, E.propk_c(e["q"], e["B"]), C)


@pytest.mark.parametrize("name", [n for n in E.PART1 if DECIDING[n]])
def test_prop_k_d_the_constant_never_adds_across_pieces(name):
    _, _, _, q, C = E.PART1[name]
    for cov, e in pieces(name).items():
        if e["decides"] and e["at_q"] > 1:
            assert E.propk_c(q, e["B_sum"]) > C * 1.5


def test_prop_k_d_covers_have_simple_pieces():
    for polygon in (E.SQUARE, E.KITE):
        for cov, ps in E.covers(polygon).items():
            for rays in ps:
                det = (rays[0][0] * (rays[1][1] * rays[2][2] - rays[1][2] * rays[2][1])
                       - rays[0][1] * (rays[1][0] * rays[2][2] - rays[1][2] * rays[2][0])
                       + rays[0][2] * (rays[1][0] * rays[2][1] - rays[1][1] * rays[2][0]))
                assert det != 0, (cov, rays)


# ------------------------------------------------------------------ Part 2 (a): Prop K1, rho at q_all >= 1

@pytest.mark.parametrize("name", list(E.RHO))
def test_prop_k1_calculator_gives_q_all_and_b(name):
    D, R, q, B = E.RHO[name]
    status, q_all = E.theorem3(D, R)
    assert (status, q_all) == ("zero", q)
    found, exact, _ = E.b_constant(D, R, q)
    assert close(found, B, 1e-12)


@pytest.mark.parametrize("name", list(E.RHO))
def test_prop_k1_rho_matches_direct_search(name):
    D, R, q, B = E.RHO[name]
    for t in (1e-6, 1e-8):
        assert close(E.direct_rho_2d(D, R, t), B * t ** float(q), 1e-3), t


def test_prop_k1_settles_pr48_s5_exactly():
    # PR 48 (S5): D = c0^2 + c1^2 with R = c0^3 or c0^5; rho(t) = t^{3/2}, t^{5/2}, so q_Gamma = 3/2, 5/2, B = 1.
    for name, k in (("S5a", 3), ("S5b", 5)):
        D, R, q, _ = E.RHO[name]
        assert E.b_constant(D, R, q)[1] == 1          # B^b = 1 exactly
        for r in (Q(1, 3), Q(2, 7), Q(1, 100)):
            t = r * r
            assert E.evaluate(R, (r, Q(0))) == r ** k   # attained at (sqrt t, 0)
            for c0, c1 in itertools.product((Q(0), r / 2, r), (Q(0), r / 3)):
                if E.evaluate(D, (c0, c1)) <= t:
                    assert E.evaluate(R, (c0, c1)) ** 2 <= t ** k   # R^2 <= t^k on {D <= t}


# ------------------------------------------------------------------ Part 2 (b) and 3: Theorem T

@pytest.mark.parametrize("name", list(E.ONSET))
def test_theorem_t_threshold_and_renormalised_pair(name):
    D, R, s_star, status, gamma, C = E.ONSET[name]
    assert E.theorem3(D, R) == ("zero", Q(1))
    B, B_exact, _ = E.b_constant(D, R, Q(1))
    assert B_exact == 1 / s_star
    D_star = E.add(D, E.scale(R, -s_star))
    st, q2 = E.theorem3(D_star, R)
    assert st == status
    if status == "law":
        assert Q(1) / (1 - q2) == gamma
        out = propk.constant(D_star, R, q2, E.fgc)
        if isinstance(C, Q):
            assert out["status"] == "exact" and Q(out["C"]) == C
        else:
            assert close(float(out["value"]), C, 1e-9)


def test_theorem_t_a3_exact_power():
    D, R, s_star, *_ = E.ONSET["A3"]
    out = propk.constant(E.add(D, E.scale(R, -s_star)), R, Q(5, 8), E.fgc)
    assert out["C_power"] == {"k": 3, "value": "27/65536"}    # C'^3 = 27/65536, C' = 3·2^{2/3}/64


@pytest.mark.parametrize("name", list(E.ONSET))
def test_theorem_t_onset_matches_direct_search(name):
    D, R, s_star, _, gamma, C = E.ONSET[name]
    s = float(s_star)
    assert E.direct_delta_2d(D, R, s * (1 - 1e-3)) <= 1e-30
    eps = 1e-3
    assert close(E.direct_delta_2d(D, R, s + eps), float(C) * eps ** float(gamma), 0.02)


@pytest.mark.parametrize("name", list(E.ONSET_3D))
def test_theorem_t_three_variables(name):
    D, R, s_star, gamma, C = E.ONSET_3D[name]
    assert E.theorem3(D, R) == ("zero", Q(1))
    assert close(E.b_constant(D, R, Q(1))[0], float(1 / s_star), 1e-9)
    D_star = E.add(D, E.scale(R, -s_star))
    st, q2 = E.theorem3(D_star, R)
    assert st == "law" and Q(1) / (1 - q2) == gamma
    assert close(float(propk.constant(D_star, R, q2, E.fgc)["value"]), C, 1e-9)


# ------------------------------------------------------------------ exact closed forms

def test_pyramid_apex_preset_exact_response():
    assert len(E.pyramid_apex_vertices()) == 5
    for s in (Q(0), Q(1, 3), Q(99, 100), Q(1), Q(1001, 1000), Q(3, 2), Q(2), Q(7)):
        assert E.pyramid_apex_delta(s) == max(Q(0), (s - 1) / 2)


def test_loss_absorption_preset_exact_response():
    grid = [Q(i, 7) for i in range(8)]
    for s in (Q(1), Q(3, 2), Q(2), Q(5)):
        for x0, x1 in itertools.product(grid, grid):
            gap, cert = E.loss_absorption_gap(s, x0, x1)
            assert gap == cert >= 0
    for r in (Q(1, 10), Q(1, 2), Q(1)):          # attained at x0 = x1 = sqrt((s - 1)/4) = r
        assert E.loss_absorption_gap(1 + 4 * r * r, r, r)[0] == 0
    for s in (Q(0), Q(1, 2), Q(1)):               # no response up to s = 1
        for x0, x1 in itertools.product(grid, grid):
            assert s * x0 * x1 - (x0 ** 4 + x1 ** 4 + x0 * x1) <= 0


def test_subcritical_and_interior_sup_exact_onsets():
    grid = [Q(i, 9) for i in range(10)]
    for eps in (Q(1, 100), Q(1, 10), Q(1, 2)):
        for c0, c1 in itertools.product(grid, grid):
            gap, cert = E.subcritical_gap(eps, c0, c1)
            assert gap == cert and gap >= 0
            gap, cert = E.interior_sup_gap(eps, c0, c1)
            assert gap == cert and gap >= 0
        s = 1 + eps
        assert E.subcritical_gap(eps, 2 * eps / (3 * s), Q(0))[0] == 0
    # interior-sup is attained where c0^2 = (2 eps + eps^2)/2 and c1 = (1 + eps) c0: eps = 2 gives c0 = 2.
    assert E.interior_sup_gap(Q(2), Q(2), Q(6))[0] == 0


def test_absorbed_3d_lower_bound_exact():
    D, R, *_ = E.ONSET_3D["absorbed-3d"]
    for eps in (Q(1, 100), Q(1, 10), Q(1)):
        c = eps / 4
        assert (1 + eps) * E.evaluate(R, (c, c, c)) - E.evaluate(D, (c, c, c)) == eps ** 4 / 256


def test_calculator_verdicts_on_the_presets():
    from gitcalculator.presets import preset_request
    from gitcalculator.receipt import calculate
    assert calculate(preset_request("pyramid-apex"))["answer"]["verdict"] == "refused"
    answer = calculate(preset_request("loss-absorption"))["answer"]
    assert answer["verdict"] == "proved" and answer["gamma"] is None


# ------------------------------------------------------------------ Lemma A

@pytest.mark.parametrize("name", list(E.LEMMA_A))
def test_lemma_a_threshold_and_next_order(name):
    D, R, s0, q_all, s_star = E.LEMMA_A[name]
    assert E.lemma_a_s0(D, R) == s0
    status, q = E.theorem3(D, R)
    assert (status, q) == ("zero", q_all) and q >= 1            # Prop A1
    shared = any(c > 0 and m in D for m, c in R.items())
    if not shared:
        assert q > 1                                            # Prop A2: strict absorption
        assert s_star is None
    else:
        B, B_exact, _ = E.b_constant(D, R, Q(1))
        assert q == 1 and B_exact == 1 / s_star and s0 <= s_star  # Prop A3


def test_prop_k_d_silent_pieces_need_n2_prime():
    # rnd2412-01 of the note: R = -2x1^2 + 2x1x2x3 has no qualifying weight in the star's pieces
    # with x2 >= 0, yet R > 0 near x1 = x2x3/2 there. Those pieces are not silent.
    D = E.poly({(2, 0, 0): 2, (0, 2, 0): 3, (0, 0, 4): 1})
    R = E.poly({(2, 0, 0): -2, (1, 1, 1): 2})
    res = E.piecewise(D, R, E.SQUARE)
    assert [s for s, _, _ in res["star"]["pieces"]] == ["unresolved", "silent", "unresolved", "silent"]
    assert not res["star"]["decides"]
    assert res["star8"]["decides"] and res["star8"]["q"] == Q(3, 2)


# ------------------------------------------------------------------ Proposition G: one cut for the cover

_fan_spec = importlib.util.spec_from_file_location("arrfan", ROOT / "experiments" / "cover_rule_numeric" / "arrfan.py")
arrfan = importlib.util.module_from_spec(_fan_spec)
_fan_spec.loader.exec_module(arrfan)

X = E.X
M1 = (E.poly({X(4, 0, 0): 1, X(0, 4, 0): 1, X(0, 0, 4): 1}),
      E.poly({X(1, 0, 1): 1, X(0, 2, 1): -1, X(0, 1, 2): 1, X(0, 0, 3): Q(-1, 4)}))       # x1x3 - (x2 - x3/2)^2 x3
RH1 = (E.poly({X(4, 0, 0): 1, X(0, 4, 0): 1, X(0, 0, 4): 1}),
       E.poly({X(2, 0, 0): -1, X(1, 0, 1): 1, X(0, 0, 2): Q(-1, 4), X(0, 2, 0): -1, X(0, 0, 3): 1}))  # -(x1 - x3/2)^2 - x2^2 + x3^3
RV0 = (E.poly({X(4, 0, 0): 1, X(0, 4, 0): 1, X(0, 0, 6): 1}),
       E.poly({X(2, 0, 0): -1, X(1, 0, 2): 2, X(0, 0, 4): -1, X(0, 2, 0): -1, X(0, 0, 5): 1}))  # -(x1 - x3^2)^2 - x2^2 + x3^5


def _per_piece(D, R, pieces):
    return [E.theorem3(E.chart(D, r), E.chart(R, r))[0] for r in pieces]


def test_global_cut_decides_a_refinement_that_the_per_piece_cut_does_not():
    D, R = M1
    diag02 = E.covers(E.SQUARE)["diag02"]
    split = arrfan.fan(E.SQUARE, [(1, 0, 0)])           # the wall x1 = 0 refines diag02's pieces
    assert _per_piece(D, R, diag02) == ["law", "law"]
    assert "unresolved" in _per_piece(D, R, split)       # silent side: -(x2 - x3/2)^2 x3 on the wall, r = 3/4
    for pieces in (diag02, split, arrfan.fan(E.SQUARE, [(1, 0, 0), (0, 1, 0)])):
        g = E.global_cut(D, R, pieces)
        assert g["status"] == "law" and g["q"] == Q(1, 2)


def test_global_cut_needs_the_r_channel_as_a_ray():
    D, R = RH1
    ray = arrfan.fan(E.SQUARE, [(2, 0, -1), (0, 1, 0)])  # (1/2, 0, 1), where -(x1 - x3/2)^2 - x2^2 vanishes
    assert E.global_cut(D, R, ray)["status"] == "law" and E.global_cut(D, R, ray)["q"] == Q(3, 4)
    assert E.global_cut(D, R, E.covers(E.SQUARE)["diag02"])["status"] == "unresolved"


def test_a_curved_r_valley_leaves_every_straight_cover_open():
    D, R = RV0
    star = E.covers(E.SQUARE)["star"]                    # the axis is a ray, as Theorem E needs
    g = E.global_cut(D, R, star)
    # No piece has a qualifying weight, and R_w = -(y1 - a^2)^2 - y2^2 at r = 4/6 has a zero, so the
    # cover is open; yet Delta(s) ~ (5^5/6^6) s^6 along the valley x1 = x3^2 (section 7.3).
    assert g["status"] == "unresolved" and g["q_hat"] is None and g["blocking"]


def test_global_cut_needs_no_n1_where_r_has_no_positive_part():
    # Review of Proposition G (docs/REVIEW_COVER_RULE.md, GC1): CE2's base with R = -x1. Under star8 the
    # pieces with x1 >= 0 fail (N1) on CE2's valley, but R <= 0 there; piece by piece they are silent and
    # the cover decides with q = 1/2, B = 1. global_cut must agree instead of answering 'base'.
    D = E.poly({X(2, 0, 0): 1, X(1, 0, 2): -2, X(0, 0, 4): 1, X(0, 2, 0): 1, X(0, 0, 6): 1})
    R = E.poly({X(1, 0, 0): -1})
    pieces = E.covers(E.SQUARE)["star8"]
    per_piece = E.piecewise(D, R, E.SQUARE)["star8"]
    assert per_piece["decides"] and per_piece["q"] == Q(1, 2)
    g = E.global_cut(D, R, pieces)
    assert g["status"] == "law" and g["q"] == Q(1, 2)
    assert abs(g["B"] - 1) < 1e-9


def test_curved_chart_sandwich_gives_ce2_its_law():
    # Proposition CC: CE2 pulled back by (x1 + x3^2, x2, x3) is x1^2 + x2^2 + x3^6 with R = x3; on the
    # square pyramid narrowed and widened by 1/10 the star cover decides with q = 1/6 and B = 1,
    # so Delta(s) ~ (5/6) 6^(-1/5) s^(6/5), as the direct bound gives.
    D = E.poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 6): 1})
    R = E.poly({X(0, 0, 1): 1})
    for eps in (Q(-1, 10), Q(1, 10)):
        r = 1 + eps
        g = E.global_cut(D, R, E.covers([(r, r), (-r, r), (-r, -r), (r, -r)])["star"])
        assert g["status"] == "law" and g["q"] == Q(1, 6) and close(g["B"], 1.0, 1e-9)
