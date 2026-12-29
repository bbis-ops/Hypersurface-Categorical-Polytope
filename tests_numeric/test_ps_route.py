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
