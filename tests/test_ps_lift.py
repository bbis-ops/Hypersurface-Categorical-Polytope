"""Exact Hensel lifting of candidate branches (gitcalculator.ps_lift, standard library only).

Every lifted series is checked independently here: substituted into the original equations by plain
monomial expansion (not the module's Horner code), and compared with closed forms where they are known
(Catalan and ternary-tree numbers)."""

import random
from fractions import Fraction as Fr
from math import comb

import pytest

from gitcalculator import ps_lift as PL


# ------------------------------------------------------------------------------------- helpers

def substitute(eqs, br, N):
    """f_i along the branch mod tau^N, by naive monomial expansion over the branch's field."""
    K = br.K
    S = br.series(N)
    n = br.n
    out = []
    for f in eqs:
        acc = [K.zero] * N
        for mon, c in f.items():
            term = [K.zero] * N
            term[0] = K.elt(c)
            for b in range(n):
                for _ in range(mon[b]):
                    new = [K.zero] * N
                    for i, x in enumerate(term):
                        if any(x):
                            for j in range(N - i):
                                if any(S[b][j]):
                                    new[i + j] = K.add(new[i + j], K.mul(x, S[b][j]))
                    term = new
            acc = [K.add(u, v) for u, v in zip(acc, term)]
        out.append(acc)
    return out


def all_zero(vals):
    return all(not any(x) for row in vals for x in row)


QF = PL.Field()
CUSP = [{(0, 2, 0): 1, (3, 0, 0): -1}, {(0, 0, 1): 1, (0, 1, 0): -1, (1, 0, 2): -1}]   # y^2 = x^3, z = y + x z^2


def sqrt2():
    return PL.Field([-2, 0, 1], ("real", 1, 2))


SYS4 = [{(0, 1, 0, 0): 1, (1, 0, 0, 0): -1, (0, 3, 0, 0): -1},      # x2 = x1 + x2^3
        {(0, 0, 2, 0): 1, (3, 0, 0, 0): -1, (2, 1, 0, 0): -1},      # x3^2 = x1^3 + x1^2 x2
        {(0, 0, 0, 1): 1, (0, 1, 1, 0): -1, (1, 0, 0, 2): 1}]       # x4 = x2 x3 - x1 x4^2


# ------------------------------------------------------------------------------------- arithmetic

@pytest.mark.parametrize("mod", [None, [-3, 0, 0, 0, 1], [Fr(1, 3), 2, Fr(-5, 7), 1], [1, 0, 1]])
def test_kronecker_product_equals_schoolbook(mod):
    rng = random.Random(7)
    K = PL.Field(mod, None, irreducible=True) if mod else QF
    for r in (1, 3, 9, 30):
        A = [K.elt([Fr(rng.randint(-50, 50), rng.randint(1, 9)) for _ in range(K.d)]) for _ in range(r)]
        B = [K.elt([Fr(rng.randint(-50, 50), rng.randint(1, 9)) for _ in range(K.d)]) for _ in range(r)]
        if r > 2:
            A[1] = K.zero
        assert PL._kronecker_mul(K, A, B, r) == PL._naive_mul(K, A, B, r)


def test_field_inverse_sign_and_split():
    K = sqrt2()
    w = K.gen()
    x = K.add(K.elt(1), w)                      # 1 + sqrt 2
    assert K.mul(x, K.inv(x)) == K.one
    assert K.sign(K.sub(w, K.elt(Fr(141, 100)))) == 1 and K.sign(K.sub(w, K.elt(Fr(142, 100)))) == -1
    Kr = PL.Field([6, 0, -5, 0, 1], ("real", Fr(14, 10), Fr(15, 10)))    # (w^2 - 2)(w^2 - 3), root sqrt 2
    with pytest.raises(PL.FieldSplit):
        Kr.is_zero(Kr.elt([-2, 0, 1]))
    K2 = Kr.split(PL.pgcd([-2, 0, 1], Kr.mod))
    assert K2.mod == [-2, 0, 1]
    with pytest.raises(ValueError):
        PL.Field([-2, 0, 1], ("real", -2, 2))   # two roots in the interval


# ------------------------------------------------------------------------------------- branches

def test_cusp_branch_catalan_numbers():
    cd = PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: [0, 0, 0, 1]})
    br = PL.lift(CUSP, cd, N=60)
    assert br.e == 3 and br.L == 2 and br.primitive and br.exact >= 60
    S = br.series(60)
    assert [x[0] for x in S[1]] == [Fr(1) if k == 3 else Fr(0) for k in range(60)]
    # z = t^3 C(t^5), C the Catalan generating function
    for k in range(60):
        want = Fr(comb(2 * j, j), j + 1) if (k - 3) % 5 == 0 and k >= 3 and (j := (k - 3) // 5) >= 0 else Fr(0)
        assert S[2][k][0] == want
    assert all_zero(substitute(CUSP, br, 60))
    v = PL.verify(CUSP, br)
    assert v["m"] >= 2 * v["e"] + 1 and v["exact"] >= 60


def test_number_field_branch_and_ternary_numbers():
    K = sqrt2()
    cd = PL.Candidate(4, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 0, [0, 1]], 3: []})
    br = PL.lift(SYS4, cd, N=50)
    assert br.e == 3 and br.exact >= 50 and br.primitive
    S = br.series(50)
    # x2 = sum_k binom(3k, k)/(2k+1) t^(2(2k+1))
    for k in range(50):
        want = Fr(comb(3 * (k // 4), k // 4), 2 * (k // 4) + 1) if k % 4 == 2 else Fr(0)
        assert S[1][k] == K.elt(want)
    assert all_zero(substitute(SYS4, br, 50))
    # the other sign of sqrt 2 is another branch, and is certified too
    cd2 = PL.Candidate(4, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 0, [0, -1]], 3: []})
    br2 = PL.lift(SYS4, cd2, N=20)
    # tau -> -tau (L even): x2 is even and x3, x4 odd in tau, so br2 is br itself
    assert PL.same_branch(br, br2)


def test_complex_branch_over_gaussian_rationals():
    Ki = PL.Field([1, 0, 1], ("complex", 0, 1))
    eqs = [{(0, 2, 0): 1, (3, 0, 0): 1}, {(0, 0, 1): 1, (1, 1, 0): -1}]     # y^2 = -x^3, z = x y
    br = PL.lift(eqs, PL.Candidate(3, 0, 2, 1, Ki, {1: [0, 0, 0, [0, 1]], 2: []}), N=30)
    S = br.series(30)
    assert S[1][3] == Ki.gen() and S[2][5] == Ki.gen()
    assert all_zero(substitute(eqs, br, 30))


def test_five_variables_four_equations():
    eqs = [{(0, 1, 0, 0, 0): 1, (1, 0, 0, 0, 0): -1, (0, 2, 0, 0, 0): -1},
           {(0, 0, 1, 0, 0): 1, (0, 1, 0, 0, 0): -1, (0, 0, 0, 0, 2): -1},
           {(0, 0, 0, 2, 0): 1, (3, 0, 0, 0, 0): -1, (2, 0, 1, 0, 0): -3},
           {(0, 0, 0, 0, 1): 1, (0, 0, 0, 1, 0): -1, (1, 1, 1, 1, 0): -1}]
    # Q[w]/(w^2 - 4) is not a field, but no zero divisor is met: the lift holds in both factors (w = +-2)
    K = PL.Field([-4, 0, 1], ("real", 1, 3))
    cd = PL.Candidate(5, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 1], 3: [0, 0, 0, [0, 1]], 4: [0, 0, 0, [0, 1]]})
    br = PL.lift(eqs, cd, N=30)
    assert all_zero(substitute(eqs, br, 30))


def test_reducible_modulus_is_split_during_the_lift():
    K = PL.Field([6, 0, -5, 0, 1], ("real", Fr(14, 10), Fr(15, 10)))     # (w^2 - 2)(w^2 - 3), root sqrt 2
    cd = PL.Candidate(4, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 0, [0, 1]], 3: []})
    br = PL.lift(SYS4, cd, N=20)
    assert br.K.mod == [-2, 0, 1]
    assert all_zero(substitute(SYS4, br, 20))


def test_non_primitive_parametrization_is_reduced():
    for L, k in ((4, 6), (6, 9)):
        cd = PL.Candidate(3, 0, L, 1, QF, {1: {k: 1}, 2: {k: 1}})
        br = PL.lift(CUSP, cd, N=20)
        assert br.L == 2 and br.primitive and br.reduced_from is not None
        assert br.series(4)[1][3] == QF.one
    # a primitive odd case is left alone
    eqs = [{(0, 3, 0): 1, (2, 0, 0): -1}, {(0, 0, 1): 1, (1, 0, 0): -1}]      # y^3 = x^2: x = t^3, y = t^2
    br = PL.lift(eqs, PL.Candidate(3, 0, 3, 1, QF, {1: {2: 1}, 2: {3: 1}}), N=10)
    assert br.L == 3 and br.primitive and br.reduced_from is None


def test_not_a_branch_is_certified():
    K = sqrt2()
    bad = PL.Candidate(4, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 0, [0, 1]], 3: {5: 7}}, exact_terms=6)
    with pytest.raises(PL.NotABranch) as ex:
        PL.lift(SYS4, bad)
    assert ex.value.order == 5
    with pytest.raises(PL.NotABranch):
        PL.lift(CUSP, PL.Candidate(3, 0, 2, 1, QF, {1: [1], 2: []}))     # not through 0


def test_non_reduced_equations_are_not_certified():
    eqs = [{(0, 2, 0): 1}, {(0, 0, 1): 1}]       # y^2 = 0, z = 0: the x-axis counted twice
    with pytest.raises(PL.NotCertified):
        PL.lift(eqs, PL.Candidate(3, 0, 1, 1, QF, {1: [], 2: []}), max_prec=64)


def test_close_candidate_is_moved_then_certified():
    # z = t^3 + 2 t^5 is off at t^5: Hensel's condition fails at first (m = 5, e = 3, 5 < 7); Newton steps
    # from the candidate reach it, and the certified branch differs from the candidate at order 5
    cd = PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: {3: 1, 5: 2}})
    br = PL.lift(CUSP, cd, N=20)
    assert br.newton_steps >= 1 and br.moved == 5
    assert all_zero(substitute(CUSP, br, 20))
    with pytest.raises(PL.NotCertified):
        PL.lift(CUSP, cd, max_uncertified_steps=0)


def test_hensel_condition_failing_is_reported():
    with pytest.raises(PL.NotCertified) as ex:
        PL.lift(CUSP, PL.Candidate(3, 0, 2, 1, QF, {1: {3: 1, 4: 1}, 2: {3: 1}}), max_uncertified_steps=0)
    assert (ex.value.m, ex.value.e) == (4, 3)
    with pytest.raises(PL.NotCertified) as ex:                      # det J = 0 along y = z = 0
        PL.lift(CUSP, PL.Candidate(3, 0, 2, 1, QF, {1: [], 2: []}), max_prec=64)
    assert ex.value.e is None


def test_extension_and_verify_detects_tampering():
    br = PL.lift(CUSP, PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: [0, 0, 0, 1]}))
    e0 = br.exact
    S = br.series(e0 + 40)
    assert br.exact >= e0 + 40 and all_zero(substitute(CUSP, br, e0 + 40))
    PL.verify(CUSP, br)
    br._y[1].c[5] = (Fr(1),)                     # z has no t^5 term: F then has order 5 < 2e + 1 = 7
    with pytest.raises(AssertionError):
        PL.verify(CUSP, br)


def test_lift_all_dedupes_and_sorts_outcomes():
    cands = [PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: [0, 0, 0, 1]}),
             PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: [0, 0, 0, 1, 0, 0, 0, 0, 1]}),
             PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, -1], 2: [0, 0, 0, -1]}),          # tau -> -tau
             PL.Candidate(3, 0, 2, 1, QF, {1: [0, 0, 0, 1], 2: [0, 0, 0, 2]}, exact_terms=4),
             PL.Candidate(3, 0, 2, -1, QF, {1: [0, 0, 0, 1], 2: []}, exact_terms=7)]       # x = -t^2: y^2 = -t^6
    brs, rej, unc = PL.lift_all(CUSP, cands, N=10)
    assert len(brs) == 1 and len(rej) == 2 and not unc


def test_orbit_data_for_step_4():
    K = sqrt2()
    br = PL.lift(SYS4, PL.Candidate(4, 0, 2, 1, K, {1: [0, 0, 1], 2: [0, 0, 0, [0, 1]], 3: []}, label="s2"))
    od = PL.orbit_data(br, 12)
    assert od["a"] == 0 and od["n"] == 2 and od["prec"] == 12 and od["minpoly"] == [-2, 0, 1]
    assert od["series"][0] is None and od["series"][2][3] == [0, 1] and od["c"] == 1 and od["label"] == "s2"
    # the same certificate holds at the other root (-sqrt 2): conjugate the series and substitute
    Km = PL.Field([-2, 0, 1], ("real", -2, -1))
    brm = PL.lift(SYS4, PL.Candidate(4, 0, 2, 1, Km, {1: [0, 0, 1], 2: [0, 0, 0, [0, 1]], 3: []}))
    assert all_zero(substitute(SYS4, brm, 12))
