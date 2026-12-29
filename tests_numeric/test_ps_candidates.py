"""Step 2 of the power-series route (gitcalculator/ps_candidates.py).  Needs Singular for the end-to-end
tests (skipped without it); the arithmetic helpers run everywhere."""
import json
import os
import sys
from fractions import Fraction

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments", "complete_4d"))

from gitcalculator import ps_candidates as PC

needs_singular = pytest.mark.skipif(not PC.singular_available(), reason="Singular not installed")


def test_ratrec_and_primes():
    P = PC.primes_below(1 << 28, 3)
    m = P[0] * P[1]
    x = Fraction(-12345, 678)
    u = x.numerator * pow(x.denominator, -1, m) % m
    assert PC.ratrec(u, m) == x


def test_number_field_inverse():
    F = PC.NumberField([Fraction(-2), Fraction(0), Fraction(0), Fraction(1)])    # w^3 = 2
    x = F.elt({0: Fraction(1), 1: Fraction(3), 2: Fraction(-1, 2)})
    assert F.mul(x, F.inv(x)) == F.one


def test_parse_nf():
    assert PC.parse_nf("(-64/891*@a^3+64/297*@a^2-@a+1/2)") == {3: Fraction(-64, 891), 2: Fraction(64, 297),
                                                                  1: Fraction(-1), 0: Fraction(1, 2)}
    assert PC.minpoly_list("(@a^2+1)") == [1, 0, 1]
    assert PC.minpoly_list("0") is None


def test_local_nf_drops_below_corner():
    # J = (x^2 - y^3, y^4) in two variables, ds: x^2 -> y^3; monomials of degree > 6 lie in J
    p = 1000003
    G = [{(2, 0): 1, (0, 3): p - 1}, {(0, 4): 1}]
    nf = PC.LocalNF(G, (1, 3), p)
    assert nf.nf({(2, 1): 1}) == {}            # x^2 y = y^4 = 0
    assert nf.nf({(2, 0): 5}) == {(0, 3): 5}


def _seed4_gens():
    import families4d as F4
    from ps_candidates_seeds import polar_minors
    case = F4.random_case(4)
    return ",".join(PC.poly_to_singular(m) for m in polar_minors(case["D"], case["R"]))


@needs_singular
def test_seed4_local_matrices_commute_and_rank():
    gens = _seed4_gens()
    mats, B0, info = PC.local_matrices(gens, 3, 12, PC.primes_below(1 << 28, 1)[0])
    assert len(B0) == 9                       # local degree of x4 on the polar curve of seed 4
    assert sorted(mats) == [0, 1, 2] and mats[0].shape == (9, 9, 12)


@needs_singular
def test_seed4_candidates():
    gens = _seed4_gens()
    data = PC.weierstrass_data(gens, 3, 24, {0: 1, 1: 2, 2: -3}, procs=1)   # K = 16 is below the contact
    # order of the rational branch and the complex pair: the truncated W then merges them (degree 3)
    assert data["mu"] == 9 and len(data["W"]) == 10 and data["W"][9][0] == 1
    exps = PC.puiseux_branches(data, 1, maxdeg=12)
    # three Galois orbits: degrees 6, 1 and 2 (the complex pair a^2 = -289/64 of Singular's CurveParam)
    degs = sorted(1 if PC.minpoly_list(e["minpoly"]) is None else len(PC.minpoly_list(e["minpoly"])) - 1
                  for e in exps)
    assert degs == [1, 2, 6]
    cands = PC.candidates_from_expansions(exps, 24, None, 3, 3)
    assert all(c["a"] == 3 and c["L"] == 1 for c in cands)
    kinds = sorted((c["embedding"] or ["Q"])[0] for c in cands)
    assert kinds.count("complex") == 6 and kinds.count("real") == 4 and kinds.count("Q") == 2


@needs_singular
def test_newton_branches_simple_edges():
    # W = (Y - s)(Y + 2 s)(Y^2 - 3 s^4)(Y - s - s^2): slopes 1 (factors c - 1, c + 2, c - 1?) -> repeated,
    # so take (Y - s)(Y + 2 s)(Y^2 - 3 s^4): edge slope 1: (c - 1)(c + 2); slope 2: c^2 - 3
    K = 12
    def mul(a, b):
        out = {}
        for (j1, k1), c1 in a.items():
            for (j2, k2), c2 in b.items():
                out[(j1 + j2, k1 + k2)] = out.get((j1 + j2, k1 + k2), 0) + c1 * c2
        return out
    f = mul(mul({(1, 0): 1, (0, 1): -1}, {(1, 0): 1, (0, 1): 2}), {(2, 0): 1, (0, 4): -3})
    W = [[Fraction(f.get((j, k), 0)) for k in range(K)] for j in range(5)]
    recs = PC.newton_branches({"W": W, "g": {}, "K": K}, 1)
    got = sorted((r["slope"], r["field_degree"]) for r in recs)
    assert got == [(1, 1), (1, 1), (2, 2)]


def test_isolation_check_contact():
    # W = (Y - s)(Y - s - s^5): roots of contact 5.  The root phi = s of the truncation W_K is certified to
    # belong to one true root only when K - v > d_max, v = 5 (order of W_Y at phi) and d_max = 5.
    def W_of(K):
        full = {(2, 0): 1, (1, 1): -2, (1, 5): -1, (0, 2): 1, (0, 6): 1}
        return [[Fraction(full.get((j, k), 0)) for k in range(K)] for j in range(3)]
    F = PC.NumberField(None)
    phi = [F.zero, F.one] + [F.zero] * 20
    assert not PC.isolation_check(W_of(8), F, phi, 1, 1, 8)["ok"]          # 8 - 5 = 3, not above 5
    iso = PC.isolation_check(W_of(11), F, phi, 1, 1, 11)
    assert iso["ok"] and iso["v"] == 5 and iso["d_max"] == "5" and iso["exact_terms_of_l"] == 6
    assert not PC.isolation_check(W_of(4), F, phi, 1, 1, 4)["ok"]          # W_4 = (Y - s)^2: repeated


def test_detect_scale():
    D = 3 * 7
    W = [[Fraction(1, D ** k) if k else Fraction(0) for k in range(6)] for _ in range(3)]
    sc = PC.detect_scale({"W": W, "g": {}})
    assert sc["scale"] is not None and sc["D"] == 21 and sc["scaled_height"] < sc["height"]
    assert PC.detect_scale({"W": [[Fraction(1)] * 4] * 2, "g": {}})["scale"] is None


@needs_singular
def test_choose_parameter_and_form_seed4():
    gens = _seed4_gens()
    par = PC.choose_parameter(gens)
    assert par["lam"] == [0, 0, 0, 1] and par["mu"] == 9 and par["multiplicity"] == 9
    mats, B0, _ = PC.local_matrices(gens, 3, 36, PC.primes_below(1 << 28, 1)[0])
    p = PC.primes_below(1 << 28, 1)[0]
    assert PC.discriminant_order(mats, {1: 1, 2: 1}, p) == 102     # = sum over the 9 roots of ord W_Y
    assert PC.discriminant_order(mats, {0: 1}, p) is None            # x1 does not separate the fibre


@needs_singular
def test_seed4_order16_merging_is_caught():
    gens = _seed4_gens()
    with pytest.raises(PC.TruncationTooLow):
        PC.candidates(gens, 3, 16, {0: 1, 1: 2, 2: -3}, 0, lam=[0, 0, 0, 1], scale=None, procs=2,
                      auto_K=False, maxdeg=16)


@needs_singular
def test_seed4_fully_automatic():
    import families4d as F4
    from ps_candidates_seeds import polar_minors
    case = F4.random_case(4)
    mins = polar_minors(case["D"], case["R"])
    cands, exps, data = PC.candidates(_seed4_gens(), a_out=0, procs=2, eqs=[mins[2], mins[4], mins[5]])
    ch = data["checks"]
    assert ch["all_isolated"] and data["K"] >= 25 and len(cands) == 18
    assert sorted({c["L"] for c in cands}) == [2]
