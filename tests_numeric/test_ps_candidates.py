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


@needs_singular
def test_free_normal_forms_match_the_general_ones():
    # seed 4, y = x4, K = 10: the x_a-free route (product basis), the all-monomial route and LocalNF.nf agree
    gens = _seed4_gens()
    p = PC.primes_below(1 << 28, 1)[0]
    mats, B0, info = PC.local_matrices(gens, 3, 10, p)
    assert info["product_basis"]
    import numpy as np
    out = PC.run_singular(PC._DUMP + "ring r=%d,(x1,x2,x3,x4),ds; ideal I=%s; ideal J=std(I+x4^10); "
                          "poly HC=highcorner(J); print(\"HC \"+string(leadexp(HC))); int i; "
                          "for(i=1;i<=size(J);i++){ print(\"G \"+dumppoly(J[i])); } ideal B=kbase(J); "
                          "for(i=1;i<=size(B);i++){ print(\"B \"+string(leadexp(B[i]))); }" % (p, gens), 600)
    G, B, hc = [], [], None
    for ln in out.split("\n"):
        if ln.startswith("HC "):
            hc = tuple(int(x) for x in ln[3:].split(","))
        elif ln.startswith("G "):
            d = {}
            for tt in ln[2:].split(";"):
                if tt:
                    c, e = tt.split(":")
                    d[tuple(int(x) for x in e.split(","))] = int(c) % p
            G.append(d)
        elif ln.startswith("B "):
            B.append(tuple(int(x) for x in ln[2:].split(",")))
    L = PC.LocalNF(G, hc, p)
    idx = {e: i for i, e in enumerate(B)}
    targets = [tuple(m[:b] + (m[b] + 1,) + m[b + 1:]) for m in B0 for b in range(3)]
    A = L.nf_monomials(targets, idx)
    Bf = L.nf_monomials_free(targets, idx, 3, B0, 10)
    for t in targets:
        v = np.zeros(len(B), dtype=np.int64)
        for e, c in L.nf({t: 1}).items():
            v[idx[e]] = c
        assert np.array_equal(A[t], v) and np.array_equal(Bf[t], v)


def test_series_rational_times_field_and_powers():
    F = PC.NumberField([Fraction(-2), Fraction(0), Fraction(1)])     # Q(sqrt 2)
    S = PC._Ser(F, 6)
    a = [F.zero, F.elt({1: Fraction(1)}), F.elt({0: Fraction(1, 3)})] + [F.zero] * 3
    r = [Fraction(0), Fraction(2), Fraction(-1, 5)] + [Fraction(0)] * 3
    assert S.mul_q(r, a) == S.mul([F.scal(c, F.one) for c in r], a)
    pw = S.powers(a, 3)
    assert pw[3] == S.mul(S.mul(a, a), a)
    rows = [[Fraction(1)] + [Fraction(0)] * 5, r, [Fraction(0), Fraction(7)] + [Fraction(0)] * 4]
    want = [F.add(x, y) for x, y in zip(S.mul_q(rows[0], pw[0]), S.mul_q(r, a))]
    want = [F.add(x, y) for x, y in zip(want, S.mul_q(rows[2], pw[2]))]
    assert S.poly_at(rows, pw) == want


@needs_singular
def test_flip_sign_gives_the_roots_of_W_at_minus_s():
    # W = (Y - s - s^2)(Y^2 - 2 s^2): the roots of W(-s, Y) are phi(-s); the flipped records must be roots of
    # W(-s, Y) (isolation check with the same v and contact) and carry the series of x_b at -s
    K = 10
    W = [[Fraction(0)] * K for _ in range(4)]
    # expand (Y - s - s^2)(Y^2 - 2 s^2) = Y^3 - (s + s^2) Y^2 - 2 s^2 Y + 2 s^3 + 2 s^4
    W[3][0] = Fraction(1)
    W[2][1] = W[2][2] = Fraction(-1)
    W[1][2] = Fraction(-2)
    W[0][3] = W[0][4] = Fraction(2)
    g = {1: [[Fraction(0)] * K, [Fraction(0)] * K, [Fraction(1)] + [Fraction(0)] * (K - 1)]}   # x_1 = Y^2 / W_Y
    data = {"W": W, "g": g, "K": K}
    plus = PC.newton_branches(data, 1)
    minus = PC.newton_branches(data, -1)
    Wm = [[c * (-1) ** k for k, c in enumerate(r)] for r in W]
    gm = {1: [[c * (-1) ** k for k, c in enumerate(r)] for r in g[1]]}
    direct = PC.newton_branches({"W": Wm, "g": gm, "K": K}, 1)
    assert sorted((r["slope"], r["field_degree"]) for r in minus) == sorted((r["slope"], r["field_degree"])
                                                                         for r in direct)
    for r, rp in zip(minus, plus):
        assert r["sigma"] == -1 and r["isolation"]["v"] == rp["isolation"]["v"]
        ser_p, ser_m = rp["coords"][1]["ser"], r["coords"][1]["ser"]
        F = r["field"]
        assert all(x == (y if k % 2 == 0 else F.neg(y)) for k, (x, y) in enumerate(zip(ser_m, ser_p)))
    # the rational root Y = s + s^2 of W becomes Y = -s + s^2 of W(-s, Y): compare with the direct record
    q_minus = next(r for r in minus if r["field_degree"] == 1)
    q_direct = next(r for r in direct if r["field_degree"] == 1)
    assert q_minus["coords"][1]["ser"] == q_direct["coords"][1]["ser"]


class _FakeField:
    def __init__(self, d, mod, emb):
        self.d, self.mod, self.embedding = d, mod, emb
        self.zero = Fraction(0)

    def add(self, x, y):
        return x + y

    def scal(self, q, x):
        return q * x

    def is_zero(self, x):
        return x == 0


class _FakeBranch:
    """x_2 = c tau^L, x_0 = tau^y_order (y = x_0), x_1 = k tau^2: elements of Q given as 1-tuples."""

    def __init__(self, label, K, y_order, L=1, c=1, k=0, sign=1):
        self.label, self.K, self.exact, self.n, self.a, self.L = label, K, 6, 3, 2, L
        self.c = (Fraction(c),)
        self._yo, self._k, self._sg = y_order, Fraction(k), sign

    def series(self, N):
        s = {b: [(Fraction(0),)] * N for b in range(3)}
        s[0] = list(s[0])
        s[0][self._yo] = (Fraction(self._sg ** self._yo),)
        s[1] = list(s[1])
        s[1][2] = (self._k,)
        s[2] = list(s[2])
        s[2][self.L] = self.c
        return s


class _FakeQ(_FakeField):
    def add(self, x, y):
        return (x[0] + y[0],)

    def scal(self, q, x):
        return (q * x[0],)

    def is_zero(self, x):
        return x[0] == 0


def test_completeness_check_counts_each_complex_branch_once():
    Q = _FakeQ(1, None, None)
    Q.zero = (Fraction(0),)
    # one real branch given twice (tau -> -tau with L = 2 keeps x_a = tau^2: the two halves), one other branch
    br = [_FakeBranch("a", Q, 1, L=2, k=1), _FakeBranch("a tau<0", Q, 1, L=2, k=1, sign=-1),
          _FakeBranch("b", Q, 2, L=2, k=5)]
    r = PC.completeness_check(br, [1, 0, 0], 3)
    assert r["complete"] and r["sum"] == 3 and r["branches_counted"] == 2
    r = PC.completeness_check(br, [1, 0, 0], 4)
    assert not r["complete"] and not r["overcount"]
    r = PC.completeness_check(br + [_FakeBranch("c", Q, 1, L=2, k=7)], [1, 0, 0], 3)
    assert not r["complete"] and r["overcount"]


@needs_singular
def test_hensel_simulation_matches_step3_on_seed4():
    # at order 28 step 3 leaves the rational branch and its complex pair uncertified ((m, e) = (14, 11) after
    # 8 Newton steps); the simulation says so, and the automatic run raises the order until it passes
    import families4d as F4
    from ps_candidates_seeds import polar_minors
    case = F4.random_case(4)
    mins = polar_minors(case["D"], case["R"])
    eqs = [mins[2], mins[4], mins[5]]
    cands, _, data = PC.candidates(_seed4_gens(), a_out=0, K=28, auto_K=False, procs=2, lam=[0, 0, 0, 1],
                                   ell={1: 1, 2: 1}, scale=[2, 1, 0])
    sims = [PC.hensel_simulate(eqs, c) for c in cands]
    bad = [s for s in sims if not s["ok"]]
    assert len(bad) == 6 and all((s["m"], s["e"]) == (14, 11) for s in bad)
    cands, _, data = PC.candidates(_seed4_gens(), a_out=0, procs=2, eqs=eqs)
    assert all(PC.hensel_simulate(eqs, c)["ok"] for c in cands) and data["K"] >= 29


def _ci5():
    def P(d):
        return {tuple(k): Fraction(v) for k, v in d}
    return [
        P([((0, 3, 0, 0, 0), 1), ((3, 0, 0, 0, 0), -2), ((2, 0, 1, 0, 0), 1)]),
        P([((0, 0, 1, 0, 0), 1), ((2, 0, 0, 0, 0), -1), ((0, 2, 0, 0, 0), -1)]),
        P([((0, 0, 0, 1, 0), 1), ((1, 1, 0, 0, 0), -1), ((0, 0, 2, 0, 0), -1)]),
        P([((0, 0, 0, 0, 2), 1), ((2, 0, 0, 0, 0), -1), ((0, 0, 0, 3, 0), -1), ((0, 1, 0, 0, 2), -1)]),
    ]



@needs_singular
def test_normal_forms_across_chunk_boundaries(monkeypatch):
    # the batched normal forms gather a chunk of terms at a time; a monomial whose terms were split across two
    # chunks used to get only the second part (5D seed 0: 75 of 256 normal forms wrong at K = 16, so the change
    # of basis came out singular).  With chunks of a few terms every boundary falls inside some monomial.
    import numpy as np
    gens = _seed4_gens()
    p = PC.primes_below(1 << 28, 1)[0]
    mats_ref, B0_ref, _ = PC.local_matrices(gens, 3, 10, p)
    monkeypatch.setattr(PC, "_NF_CHUNK", 7)
    monkeypatch.setattr(PC, "_NF_FREE_CHUNK", 5)
    mats, B0, info = PC.local_matrices(gens, 3, 10, p)
    assert info["product_basis"] and B0 == B0_ref
    assert all(np.array_equal(mats[b], mats_ref[b]) for b in mats)
    eqs = _ci5()
    g5 = ",".join(PC.poly_to_singular(f) for f in eqs)
    small = PC.local_matrices(g5, 0, 10, p, n=5, order=list(range(5)))      # the all-monomial route
    monkeypatch.setattr(PC, "_NF_CHUNK", 4_000_000)
    big = PC.local_matrices(g5, 0, 10, p, n=5, order=list(range(5)))
    assert not small[2]["product_basis"]
    assert all(np.array_equal(small[0][b], big[0][b]) for b in big[0])



@needs_singular
def test_cached_normal_form_structure_across_primes():
    # the closure of nf_monomials_free depends only on the supports of the standard basis, so it is kept from
    # one prime to the next; the matrices with the cached structure are those computed afresh
    import numpy as np
    gens = _seed4_gens()
    p1, p2 = PC.primes_below(1 << 28, 2)
    PC._FREE_CACHE.clear()
    PC.local_matrices(gens, 3, 10, p1)
    S1 = PC._FREE_CACHE["struct"]
    m2, _, _ = PC.local_matrices(gens, 3, 10, p2)               # with p1's structure
    assert PC._FREE_CACHE["struct"] is S1
    PC._FREE_CACHE.clear()
    m2f, _, _ = PC.local_matrices(gens, 3, 10, p2)              # afresh
    assert all(np.array_equal(m2[b], m2f[b]) for b in m2f)
    PC._FREE_CACHE.clear()

@needs_singular
def test_parameter_as_the_last_variable_gives_the_product_basis():
    # ci5 with y = x1: in x1..x5 the standard monomials of I + x1^K are not x1^k times those of I + x1, with x1
    # last they are; local_matrices then reorders, maps back to x1..x5, and W = det(Y - M_l) is unchanged
    eqs = _ci5()
    g5 = ",".join(PC.poly_to_singular(f) for f in eqs)
    p = PC.primes_below(1 << 28, 1)[0]
    slow = PC.local_matrices(g5, 0, 10, p, n=5, order=list(range(5)))
    fast = PC.local_matrices(g5, 0, 10, p, n=5)
    assert not slow[2]["product_basis"] and fast[2]["product_basis"] and fast[2]["order"] == [1, 2, 3, 4, 0]
    assert sorted(fast[0]) == [1, 2, 3, 4] and all(m[0] == 0 for m in fast[1])
    for ell in ({1: 1, 2: 3, 3: 2, 4: 5}, {2: 1, 4: 1}):
        w1, _ = PC.rur_mod_p(slow[0], ell, p)
        w2, _ = PC.rur_mod_p(fast[0], ell, p)
        assert [list(map(int, c)) for c in w1] == [list(map(int, c)) for c in w2]
    assert PC.local_matrices(g5, 4, 10, p, n=5)[2].get("order") is None     # x5 is last already

@needs_singular
def test_five_variables_complete_intersection():
    # a curve in C^5 cut out by 4 equations: x2^3 = 2 x1^3 - x1^2 x3, x3 = x1^2 + x2^2, x4 = x1 x2 + x3^2,
    # x5^2 = x1^2 + x4^3 + x2 x5^2: six smooth branches, in two Galois orbits of degree 3
    eqs = _ci5()
    gens = ",".join(PC.poly_to_singular(f) for f in eqs)
    cands, exps, data = PC.candidates(gens, n=5, eqs=eqs, procs=2)
    ch = data["checks"]
    assert data["mu"] == 6 and ch["all_isolated"] and len(cands) == 12
    assert sorted(e["isolation"]["field_degree"] for e in exps) == [3, 3, 3, 3]
    assert all(c["n"] == 5 and len(c["series"]) == 4 for c in cands)
    assert all(PC.hensel_simulate(eqs, c)["ok"] for c in cands)


def _singular_polys(gens: str, n: int):
    xs = ",".join("x%d" % (i + 1) for i in range(n))
    out = PC.run_singular(PC._DUMP + "ring r=0,(%s),dp; ideal S=%s; int i; for(i=1;i<=size(S);i++){ "
                          "print(\"G \"+dumppoly(S[i])); }" % (xs, gens), 120)
    G = []
    for ln in out.split("\n"):
        if ln.startswith("G "):
            p = {}
            for t in ln[2:].split(";"):
                if t:
                    c, e = t.split(":")
                    p[tuple(int(x) for x in e.split(","))] = Fraction(c)
            G.append(p)
    return G


@needs_singular
def test_five_variables_ramified_cycle_run5d_case17():
    # run5d's case 17: the 10 polar minors, saturated by x1...x5 (the curve in the open cone, multiplicity 12):
    # one Galois orbit of Puiseux cycles with y = tau^3 (field of degree 12, 4 branches).  The coordinates
    # along it used to be lost (the precision was counted in s, not tau, and W_Y has order 70 in tau)
    import random
    import run5d
    D, R = run5d.case(17)

    def deriv(p, i):
        out = {}
        for m, c in p.items():
            if m[i]:
                mm = list(m)
                mm[i] -= 1
                out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[i]
        return out

    def pmul(p, q):
        out = {}
        for a, c in p.items():
            for b, d in q.items():
                e = tuple(x + y for x, y in zip(a, b))
                out[e] = out.get(e, 0) + c * d
        return out
    gD, gR = [deriv(D, i) for i in range(5)], [deriv(R, i) for i in range(5)]
    mins = []
    for i in range(5):
        for j in range(i + 1, 5):
            m = pmul(gD[i], gR[j])
            for k, v in pmul(gD[j], gR[i]).items():
                m[k] = m.get(k, 0) - v
            m = {k: v for k, v in m.items() if v}
            if m:
                mins.append(m)
    gens = ",".join(PC.poly_to_singular(m) for m in mins)
    out = PC.run_singular('LIB "elim.lib"; ring r0=0,(x1,x2,x3,x4,x5),dp; ideal I=%s; def SS=sat(I, x1*x2*x3*x4*x5); '
                          'ideal S; if(typeof(SS)=="list"){ S=SS[1]; } else { S=SS; } S=simplify(S,2); int i; '
                          'for(i=1;i<=size(S);i++){ print(S[i]); print("@"); }' % gens, 300)
    sat = [x.strip() for x in out.split("@") if x.strip()]
    G = _singular_polys(",".join(sat), 5)
    rng = random.Random(3)
    eqs = []
    for _ in range(4):                  # four generic combinations of the saturated generators
        cs = [rng.randint(-3, 3) for _ in G]
        e = {}
        for a, g in zip(cs, G):
            for m, v in g.items():
                e[m] = e.get(m, 0) + a * v
        eqs.append({m: v for m, v in e.items() if v})
    cands, exps, data = PC.candidates(",".join(sat), n=5, eqs=eqs, procs=2)
    assert data["mu"] == 12 and data["checks"]["all_isolated"] and len(cands) == 18
    assert {e["fr"] for e in exps} == {3}
    assert all(PC.hensel_simulate(eqs, c)["ok"] for c in cands)


@needs_singular
def test_parameter_without_a_standard_basis_of_I_seed99():
    # seed 99's nonlinear piece: a local standard basis of I runs past 10 minutes; the parameter search uses
    # only I + y and I + y^2 and takes well under a second
    import time
    import families4d as F4
    from ps_candidates_seeds import polar_minors, nonlinear_piece
    case = F4.random_case(99)
    gens = ",".join(nonlinear_piece(polar_minors(case["D"], case["R"])))
    t = time.time()
    par = PC.choose_parameter(gens)
    assert par["mu"] == 9 and time.time() - t < 30


@needs_singular
def test_modular_route_matches_the_exact_route():
    # the 5D test curve: W over Q (exact route) and the modular route (roots and coordinates modulo primes,
    # only the coordinates reconstructed) give the same candidates
    eqs = _ci5()
    gens = ",".join(PC.poly_to_singular(f) for f in eqs)
    c_mod, e_mod, d_mod = PC.candidates(gens, n=5, procs=2, K=20, auto_K=False, lam=[1, 0, 0, 0, 0],
                                        ell={1: 1, 4: 1}, route="modular")
    c_ex, e_ex, d_ex = PC.candidates(gens, n=5, procs=2, K=20, auto_K=False, lam=[1, 0, 0, 0, 0],
                                     ell={1: 1, 4: 1}, route="exact", scale=None)
    assert d_mod["route"] == "modular" and "W" in d_ex
    assert len(c_mod) == 12 and c_mod == c_ex


@needs_singular
def test_5d_seed0_facet_curve_after_saturation():
    # run5d's 5D seed 0 on the facet x3 = 0: the 4D polar curve's nonlinear piece has local degree 24, most of
    # it in coordinate hyperplanes; saturated by x1 x2 x3 x4 it has local degree 8, and step 2 is quick
    import run5d
    from ps_candidates_seeds import polar_minors, nonlinear_piece
    D, R = run5d.case(0)
    Df = {e[:2] + e[3:]: c for e, c in D.items() if e[2] == 0}
    Rf = {e[:2] + e[3:]: c for e, c in R.items() if e[2] == 0}
    gens = nonlinear_piece([m for m in polar_minors(Df, Rf) if m])
    assert PC.choose_parameter(",".join(gens))["mu"] == 24
    out = PC.run_singular('LIB "elim.lib"; ring r0=0,(x1,x2,x3,x4),dp; ideal I=%s; def SS=sat(I, x1*x2*x3*x4); '
                          'ideal S; if(typeof(SS)=="list"){ S=SS[1]; } else { S=SS; } S=simplify(S,2); int i; '
                          'for(i=1;i<=size(S);i++){ print(S[i]); print("@"); }' % ",".join(gens), 300)
    sat = [x.strip() for x in out.split("@") if x.strip()]
    cands, exps, data = PC.candidates(",".join(sat), procs=2)
    assert data["mu"] == 8 and data["checks"]["all_isolated"] and len(cands) == 8
