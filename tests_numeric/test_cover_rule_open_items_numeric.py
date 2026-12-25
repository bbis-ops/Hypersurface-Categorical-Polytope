"""Numeric checks for "Three open items" in docs/RESEARCH_COVER_RULE.md (needs sympy and numpy).

1. The calculator's standard-library sign test on polygon face parts in three variables
   (experiments/feasible_germ_check.face_signs_3d) against the sympy test exactsign.exact_signs.
2. Theorem S_R: on the arrangement fan of all linear forms, every piece has (N1), a piece with no
   mixed tie below its cut is decided, and the cases decide with the listed q; R written in
   coordinate monomials leaves the tie pieces open where the factored R decides.
3. Theorem E: the valley test at the zero ray of D's lowest form predicts (N1) on fans that have
   that ray, both ways; a fan without the ray fails (N1) (Lemma F).
"""
from __future__ import annotations

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import random  # noqa: E402
from fractions import Fraction as Q  # noqa: E402

import pytest  # noqa: E402

from conftest import numeric_dir  # noqa: E402

numeric_dir("cover_rule_numeric")
import open_items as oi  # noqa: E402
from exactdecide import fgc  # noqa: E402
from exactsign import exact_signs  # noqa: E402


def _polygon_parts(count, seed):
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
        if fgc._polygon(f) is not None:
            parts.append(f)
    return parts


@pytest.mark.parametrize("seed", [3, 11])
def test_polygon_sign_test_agrees_with_sympy(seed):
    parts = _polygon_parts(120, seed)
    undecided = 0
    for f in parts:
        ours = fgc.face_signs_3d(f)
        if ours is None or ours[1] is None:
            undecided += 1
            continue
        assert tuple(ours) == tuple(exact_signs(f)), f
    assert undecided <= 2
    zeros = sum(1 for f in parts if (fgc.face_signs_3d(f) or (None, None))[1])
    assert 10 <= zeros <= len(parts) - 10   # both answers occur


Q_EXPECTED = {"E1": Q(1, 4), "E2": Q(1, 2), "E3": Q(1, 2), "E4": Q(2, 3), "N1-tie-edges": Q(1, 2),
              "N2-channel-x2": Q(2, 3), "N3-unequal": Q(1, 2), "K1-kite": Q(1, 2), "K2-kite": Q(2, 3),
              "T-factored": Q(1, 2)}


@pytest.mark.parametrize("name", sorted(oi.ARRANGEMENT_CASES))
def test_theorem_s_r_on_the_arrangement_fan(name):
    rows = oi.arrangement_check(*oi.ARRANGEMENT_CASES[name])
    assert all(r["refines"] for r in rows)
    assert not [r for r in rows if r["status"] == "base"]          # (N1) on every piece
    assert not [r for r in rows if r["no_low_tie"] and r["status"] not in ("law", "zero", "silent")]
    if name == "T-monomials":
        # The open pieces are exactly the two that x1 = x2 cuts (the coordinate fan does not refine
        # -(x1 - x2)^2); both have a mixed tie. Two more pieces have a tie and are still decided.
        def cut(r):
            return any(u[0] > u[1] for u in r["rays"]) and any(u[0] < u[1] for u in r["rays"])
        open_pieces = [r for r in rows if r["status"] not in ("law", "zero", "silent")]
        assert len(open_pieces) == 2 and open_pieces == [r for r in rows if cut(r)]
        assert all(not r["no_low_tie"] for r in open_pieces)
        assert sum(not r["no_low_tie"] for r in rows) == 4
    else:
        assert oi.decides(rows) and oi.q_of(rows) == Q_EXPECTED[name]


@pytest.mark.parametrize("name,ratio", [("E1", None), ("V5-shallow", None), ("V3-outside", None),
                                        ("CE2", Q(2)), ("V2-minus", Q(2))])
def test_theorem_e_finite_cover_test(name, ratio):
    obstruction, verdicts, diagonal = oi.cover_check(*oi.COVER_CASES[name], fans=2, seed=sum(map(ord, name)),
                                                   around_theta=True)
    assert not diagonal                                   # the zero ray on a wall: Lemma F
    if ratio is None:
        assert obstruction is None and all(verdicts)      # every fan with the ray has (N1)
    else:
        assert Q(obstruction["ratio_q_over_p"]) == ratio and not any(verdicts)
