"""The certified power-series route (gitcalculator/ps_route.py) and its use by the 4D engine."""
from __future__ import annotations

from fractions import Fraction as F

import pytest

pytest.importorskip("cypari2")
pytest.importorskip("numpy")

from gitcalculator import ps_route as PR  # noqa: E402

if not PR.available():
    pytest.skip("Singular is not installed", allow_module_level=True)

from gitcalculator import polar4d as P4  # noqa: E402


def test_cusp_curve_in_4_variables():
    # x1 = t^2, x2 = t^4, x3 = t^3, x4 = t^5: one complex branch, ramified twice over x1 (e = 2)
    gens = [{(0, 1, 0, 0): F(1), (2, 0, 0, 0): F(-1)},
            {(0, 0, 2, 0): F(1), (3, 0, 0, 0): F(-1)},
            {(0, 0, 0, 1): F(1), (1, 0, 1, 0): F(-1)}]
    res = PR.certified_branches(gens, 4)
    assert res is not None
    assert len(res.halves) == 2                      # t > 0 and t < 0 of the one real branch
    for h in res.halves:
        S = h.series(8)
        lead3 = next(k for k, c in enumerate(S[2]) if any(c))
        assert lead3 == 3 and h.L == 2 and h.a == 0



def test_upper_bound_multiplicity_is_enough(monkeypatch):
    # when step 1 has only mod-p upper bounds for e (the exact kernel lift did not finish), the route still
    # certifies: branches summing to an upper bound of e are all of them (5D seed 6, e <= 75 in x4)
    from gitcalculator import ps_local as P1
    real = P1.local_curve_equations

    def bounds_only(*a, **k):
        LC = real(*a, **k)
        for L in LC.mu.values():
            if L is not None:
                L.exact = False
        return LC
    monkeypatch.setattr(P1, "local_curve_equations", bounds_only)
    gens = [{(0, 1, 0, 0): F(1), (2, 0, 0, 0): F(-1)},
            {(0, 0, 2, 0): F(1), (3, 0, 0, 0): F(-1)},
            {(0, 0, 0, 1): F(1), (1, 0, 1, 0): F(-1)}]
    res = PR.certified_branches(gens, 4)
    assert res is not None and len(res.halves) == 2

def test_parameter_axis_on_the_curve_is_split_off():
    # x2^2 (x2 - x1) = 0, x3 = x1 x2, x4 = x2: the x1-axis with length 2 (non-reduced) and the branch
    # (t, t, t^2, t); x2, x3, x4 vanish on the axis, so only x1 has a finite e = 3.  W = Y^2 (Y - l(branch))
    # has no separating linear form at any order; with the axis split off (W / Y^2) the route certifies the
    # branch, step 4 counts it against e - 2 = 1, and the axis itself is listed with it
    gens = [{(1, 2, 0, 0): F(-1), (0, 3, 0, 0): F(1)},
            {(0, 0, 1, 0): F(1), (1, 1, 0, 0): F(-1)},
            {(0, 0, 0, 1): F(1), (0, 1, 0, 0): F(-1)}]
    res = PR.certified_branches(gens, 4)
    assert res is not None and res.info.get("axis") == 2
    assert len(res.halves) == 4                      # the branch and the axis, t > 0 and t < 0 of each
    lead3 = sorted(next((k for k, c in enumerate(h.series(6)[2]) if any(c)), None) or 0 for h in res.halves)
    assert lead3 == [0, 0, 2, 2]                     # x3 = t^2 on the branch, x3 = 0 on the axis


def test_two_lines_and_a_complex_pair():
    # x2 = x3 = x4 = 0 is cut by x1 (x1^2 + x2^2)... : the curve x3 = x4 = 0, x2 (x2^2 + x1^2) = 0 has
    # three branches over C (x2 = 0, x2 = +-i x1), one of them real
    gens = [{(0, 0, 1, 0): F(1)}, {(0, 0, 0, 1): F(1)}, {(0, 3, 0, 0): F(1), (2, 1, 0, 0): F(1)}]
    res = PR.certified_branches(gens, 4)
    assert res is not None
    assert len(res.halves) == 2                      # the real line x2 = 0, both directions


@pytest.mark.parametrize("D,R,q,B", [
    ("x1^2+x2^2+x3^2+x4^4", "x4", "1/4", "1"),
    # S2_4 of test_polar4d_numeric: a polar surface whose level curves carry the law, 3/2
    ("(x1^2+x2^2-x4^2/4)^2+x3^2+x4^6", "x4+x1", "1/6", "1.5"),
])
def test_engine_law_through_the_route(monkeypatch, D, R, q, B):
    # every curve the engine meets counts as of high degree, so each goes through the power-series route
    monkeypatch.setattr(P4, "SPLIT_DEGREE", 0)
    calls = []
    orig = P4.ps_route_arcs

    def spy(*a, **k):
        r = orig(*a, **k)
        calls.append(r is not None)
        return r

    monkeypatch.setattr(P4, "ps_route_arcs", spy)
    cube = [(a, b, c, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
    r = P4.Germ4(D, R, cube, seed=1).decide()
    assert any(calls)
    assert str(r.q) == q
    assert r.B_exact.decimal(12).startswith(B)


def test_arc_over_a_quadratic_field():
    # the lines x2 = +-sqrt(2) x1 (x3 = x4 = 0) and the complex pair x2 = +-i x1: one orbit over Q(sqrt 2),
    # two real branches, and their arcs in the engine's number fields
    gens = [{(0, 0, 1, 0): F(1)}, {(0, 0, 0, 1): F(1)},
            {(0, 4, 0, 0): F(1), (2, 2, 0, 0): F(-1), (4, 0, 0, 0): F(-2)}]
    res = PR.certified_branches(gens, 4)
    assert res is not None
    assert len(res.halves) == 4
    normals = [(1, 0, 0, 0)]                 # half-space x1 > 0
    D = P4.pari("x1^2+x2^2+x3^2+x4^2")
    R = P4.pari("x2")
    offers = []
    for h in res.halves:
        arc = P4._ps_arc("test", h, 4, P4.XS, normals, D, R, 16)
        if arc is not None and arc.offers():
            offers.append(arc.offers())
    # x1 = t, x2 = sqrt(2) t: D = 3 t^2, R = sqrt(2) t: q = 1/2, B = sqrt(2) / sqrt(3)
    assert len(offers) == 1
    q, Bv = offers[0]
    assert str(q) == "1/2" and abs(float(Bv) - (2 / 3) ** 0.5) < 1e-12


def test_time_limit_returns_nothing_and_leaves_no_process():
    import os
    import time
    gens = [{(0, 1, 0, 0): F(1), (2, 0, 0, 0): F(-1)},
            {(0, 0, 2, 0): F(1), (3, 0, 0, 0): F(-1)},
            {(0, 0, 0, 1): F(1), (1, 0, 1, 0): F(-1)}]
    t = time.time()
    assert PR.certified_branches_within(gens, 4, 0.05) is None
    assert time.time() - t < 10
    res = PR.certified_branches_within(gens, 4, 300)
    assert res is not None and len(res.halves) == 2


def test_galois_orbits_of_different_size_are_disjoint():
    """Step 4's pairwise test can need far more precision than the branches carry (cube seed 11); a pair of
    individually certified orbits with different (d, n) is disjoint as Galois orbits, a pair with the same
    (d, n) still needs the test."""
    from types import SimpleNamespace as NS
    from gitcalculator import ps_complete as PCOMP
    orbs = [NS(d=2, n=2, weight=4, label="A"), NS(d=4, n=1, weight=4, label="B")]
    dist = PCOMP.Distinctness(False, 8, precision=10)
    comp = PCOMP.Completeness("not_certified_distinct", False, 8, 8, None, False, dist, [], 0, "x", [], [(0, 1)])
    out = PR._galois_disjoint(comp, orbs, 8, PCOMP)
    assert out.complete and out.status == "complete" and out.D == 8
    assert not PR._galois_disjoint(comp, orbs, 9, PCOMP).complete            # D != e: unchanged
    same = [NS(d=4, n=1, weight=4, label="A"), NS(d=4, n=1, weight=4, label="B")]
    assert not PR._galois_disjoint(comp, same, 8, PCOMP).complete
    alone = PCOMP.Completeness("not_certified_distinct", False, 8, 8, None, False, dist, [], 0, "x", [0], [])
    assert not PR._galois_disjoint(alone, orbs, 8, PCOMP).complete
