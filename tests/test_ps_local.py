"""Step 1 of the power-series route (gitcalculator/ps_local.py): local equations of a curve germ at 0 and their
exact local multiplicity, on germs whose multiplicities are known by hand (standard library only; numpy, when
present, is compared with the pure-Python elimination)."""

import itertools
import random
import sys
from fractions import Fraction as F
from pathlib import Path

from gitcalculator import ps_local as L

ROOT = Path(__file__).resolve().parents[1]


def E(n, *pairs):
    """Polynomial from (coefficient, exponent tuple) pairs."""
    out = {}
    for c, e in pairs:
        out[tuple(e)] = out.get(tuple(e), 0) + F(c)
    return out


def coord(n, a):
    return tuple(int(i == a) for i in range(n))


def mu(eqs, n, ell, **kw):
    return L.local_length(eqs, n, ell, **kw)


def not_certified(eqs, n, ell, **kw):
    try:
        L.local_length(eqs, n, ell, **kw)
    except L.NotCertified:
        return True
    return False


# a monomial curve t -> (t, t^2, t^3, t^5): mu_{x_a} = ord_t x_a
MONO4 = [E(4, (1, (0, 1, 0, 0)), (-1, (2, 0, 0, 0))), E(4, (1, (0, 0, 1, 0)), (-1, (3, 0, 0, 0))),
         E(4, (1, (0, 0, 0, 1)), (-1, (5, 0, 0, 0)))]
# the cusp y^2 = x^3 in z = 0, w = x y: t -> (t^2, t^3, 0, t^5)
CUSP4 = [E(4, (1, (0, 2, 0, 0)), (-1, (3, 0, 0, 0))), E(4, (1, (0, 0, 1, 0))),
         E(4, (1, (0, 0, 0, 1)), (-1, (1, 1, 0, 0)))]


def test_monomial_curve():
    for a, want in enumerate((1, 2, 3, 5)):
        r = mu(MONO4, 4, coord(4, a))
        assert (r.mu, r.exact) == (want, True)
        assert r.k0 <= r.mu and r.h[-1] == r.mu


def test_cusp_and_a_branch_inside_a_coordinate_hyperplane():
    assert mu(CUSP4, 4, coord(4, 0)).mu == 2
    assert mu(CUSP4, 4, coord(4, 1)).mu == 3
    assert mu(CUSP4, 4, coord(4, 3)).mu == 5
    assert not_certified(CUSP4, 4, coord(4, 2), kmax=16)      # z = 0 on the branch: mu = infinity
    assert mu(CUSP4, 4, (1, 2, 3, 5)).mu == 2                  # a generic form: the multiplicity of the cusp


def test_lengths_count_a_double_line_twice():
    eqs = [E(4, (1, (0, 2, 0, 0))), E(4, (1, (0, 0, 1, 0))), E(4, (1, (0, 0, 0, 1)))]
    r = mu(eqs, 4, coord(4, 0))
    assert (r.mu, r.exact) == (2, True)                          # length 2 along the x1-axis, ord 1
    assert not_certified(eqs, 4, coord(4, 1), kmax=12)


def test_two_lines_and_more_equations_than_n_minus_1():
    eqs = [E(4, (1, (0, 2, 0, 0)), (-1, (2, 0, 0, 0))), E(4, (1, (0, 0, 1, 0))), E(4, (1, (0, 0, 0, 1)))]
    assert mu(eqs, 4, coord(4, 0)).mu == 2
    # an extra generator: the same scheme, the same number
    assert mu(eqs + [E(4, (1, (0, 1, 1, 0)))], 4, coord(4, 0)).mu == 2
    # the x1-axis with an embedded point at 0: (y, w, x z, z^2) = (y, z, w) cap (x, y, z^2, w); not
    # Cohen-Macaulay, and dim O/(I, x) = 2 counts the line once and the embedded point once
    emb = [E(4, (1, (1, 0, 1, 0))), E(4, (1, (0, 1, 1, 0))), E(4, (1, (0, 0, 2, 0))), E(4, (1, (0, 0, 0, 1))),
           E(4, (1, (0, 1, 0, 0)))]
    assert mu(emb, 4, coord(4, 0)).mu == 2


def test_point_length():
    eqs = [E(4, (1, (1, 0, 0, 0))), E(4, (1, (0, 1, 0, 0))), E(4, (1, (0, 0, 1, 0))), E(4, (1, (0, 0, 0, 3)))]
    r = mu(eqs, 4, None)
    assert (r.mu, r.exact) == (3, True)


def test_not_through_0():
    eqs = [E(4, (1, (0, 1, 0, 0)), (1, (0, 0, 0, 0)))] + MONO4[1:]
    assert mu(eqs, 4, coord(4, 0)).mu == 0


def test_large_coefficients_lift_over_several_primes():
    a, b, c = 1000003, 999983, 3 ** 41
    eqs = [E(4, (1, (0, 1, 0, 0)), (-a, (2, 0, 0, 0))), E(4, (c, (0, 0, 1, 0)), (-b, (3, 0, 0, 0))),
           E(4, (1, (0, 0, 0, 1)), (-a * b, (5, 0, 0, 0)), (c, (1, 1, 0, 0)))]
    r = mu(eqs, 4, (7, -3, 2, 1))
    assert (r.mu, r.exact) == (1, True)
    r = mu(eqs, 4, (0, 0, 1, 5))
    assert r.mu == 3 and r.exact and r.primes_used >= 2      # one prime does not determine the kernel


def test_numpy_and_pure_python_agree():
    rng = random.Random(7)
    saved = L.USE_NUMPY
    try:
        for _ in range(4):
            eqs = []
            for _ in range(3):
                g = {}
                for _ in range(5):
                    e = tuple(rng.randint(0, 3) for _ in range(4))
                    if 1 <= sum(e) <= 5:
                        g[e] = F(rng.randint(-4, 4))
                eqs.append({k: v for k, v in g.items() if v})
            eqs = [g for g in eqs if g]
            if len(eqs) < 3:
                continue
            res = []
            for use in (True, False):
                L.USE_NUMPY = use
                try:
                    r = mu(eqs, 4, (1, 2, -1, 3), kmax=12)
                    res.append((r.mu, r.k0, r.exact, tuple(r.h)))
                except L.NotCertified as e:
                    res.append(("NC", str(e)))
            assert res[0] == res[1]
    finally:
        L.USE_NUMPY = saved


def test_pivot_column_gives_the_exact_local_ideal():
    D = E(4, (1, (2, 0, 0, 0)), (1, (0, 2, 0, 0)), (1, (0, 0, 2, 0)), (1, (0, 0, 0, 4)))
    R = E(4, (1, (0, 0, 0, 1)))
    lc = L.polar_local_curve(D, R, 4)
    assert lc.exact_ideal and "column 4" in lc.how
    assert lc.mu[coord(4, 3)].mu == 1 and lc.mu[coord(4, 3)].exact      # the x4-axis
    assert all(lc.mu[coord(4, a)] is None for a in range(3))
    assert lc.best in (coord(4, 3),) or lc.mu[lc.best].mu == 1
    minors, gF, gG = L.polar_minors(L.normalize(D, 4), L.normalize(R, 4), 4)
    assert L.plucker_check(minors, gG, 4, 3)
    # combo rows pick the minors (1,4), (2,4), (3,4) among the six
    keys = list(itertools.combinations(range(4), 2))
    assert [keys[row.index(1)] for row in lc.combo] == [(0, 3), (1, 3), (2, 3)]


def test_random_combinations_when_no_entry_is_a_unit():
    # V(x1 x2, x2 x3, x3 x1, x4): the three coordinate axes in x4 = 0, not a complete intersection
    gens = [E(4, (1, (1, 1, 0, 0))), E(4, (1, (0, 1, 1, 0))), E(4, (1, (1, 0, 1, 0))), E(4, (1, (0, 0, 0, 1)))]
    lc = L.local_curve_equations(gens, 4, tries=4)
    assert not lc.exact_ideal
    g = lc.mu_ideal[(lambda f: f)(L.default_forms(4)[-1])]
    assert g.mu == 3 and g.exact            # three reduced lines (a Cohen-Macaulay curve): 1 + 1 + 1
    lb = lc.mu[lc.best]
    assert lb.mu >= g.mu                    # (g) inside I: mu_g >= mu_I
    for row, eq in zip(lc.combo, lc.eqs):   # eqs = combo . gens
        s = {}
        for c, gg in zip(row, gens):
            s = L.padd(s, gg, c)
        assert s == L.normalize(eq, 4)


def test_five_variables():
    mono5 = [E(5, (1, (0, 1, 0, 0, 0)), (-1, (2, 0, 0, 0, 0))), E(5, (1, (0, 0, 1, 0, 0)), (-1, (3, 0, 0, 0, 0))),
             E(5, (1, (0, 0, 0, 1, 0)), (-1, (4, 0, 0, 0, 0))), E(5, (1, (0, 0, 0, 0, 1)), (-1, (7, 0, 0, 0, 0)))]
    assert [mu(mono5, 5, coord(5, a)).mu for a in range(5)] == [1, 2, 3, 4, 7]
    D = E(5, (1, (2, 0, 0, 0, 0)), (1, (0, 2, 0, 0, 0)), (1, (0, 0, 2, 0, 0)),
          (1, (0, 0, 0, 2, 0)), (1, (0, 0, 0, 0, 4)), (1, (1, 0, 0, 0, 1)))
    R = E(5, (1, (0, 0, 0, 0, 1)), (1, (0, 2, 0, 0, 0)))
    lc = L.polar_local_curve(D, R, 5)
    assert lc.exact_ideal and len(lc.eqs) == 4
    assert lc.mu[coord(5, 4)].mu >= 1 and lc.mu[coord(5, 4)].exact


def test_unimodular_change_keeps_mu():
    for ell in [(1, 3, -3, 1), (2, -3, 0, 5), (0, 0, 4, 6), (0, 0, 0, -1)]:
        A, U = L.unimodular_with_first_row(ell)
        n = len(ell)
        prod = [[sum(A[i][k] * U[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        assert prod == [[int(i == j) for j in range(n)] for i in range(n)]
    for ell in [(1, 3, -3, 1), (2, -3, 0, 5)]:
        ey, A, U = L.with_first_coordinate(CUSP4, 4, ell)
        assert mu(ey, 4, coord(4, 0)).mu == mu(CUSP4, 4, ell).mu


def _cube(seed):
    sys.path.insert(0, str(ROOT / "experiments" / "complete_4d"))
    import families4d
    c = families4d.random_case(seed)
    return L.normalize(c["D"], 4), L.normalize(c["R"], 4)


def test_seed_4_matches_the_engine_multiplicities():
    # PR 83's flint computation: 18 for x1 and 9 for x4 (the polar ideal at 0)
    D, R = _cube(4)
    lc = L.polar_local_curve(D, R, 4)
    assert lc.exact_ideal
    assert lc.mu[coord(4, 0)].mu == 18 and lc.mu[coord(4, 0)].exact
    assert lc.mu[coord(4, 3)].mu == 9 and lc.mu[coord(4, 3)].exact
    assert lc.mu[coord(4, 1)] is None and lc.mu[coord(4, 2)] is None      # branches in x2 = 0 and x3 = 0


def test_seed_11_curve_piece():
    # grad R(0) = 0: the minors also vanish on surfaces; the piece with every monomial factor removed has
    # mu_I = 17 for x1 and x3 (PR 83's flint number for seed 11)
    D, R = _cube(11)
    minors, _, _ = L.polar_minors(D, R, 4)
    gens = []
    for k in itertools.combinations(range(4), 2):
        m = minors[k]
        cont = tuple(min(e[i] for e in m) for i in range(4))
        gens.append(L.exact_div(m, {cont: F(1)}))
    assert mu(gens, 4, coord(4, 0)).mu == 17
    assert mu(gens, 4, coord(4, 2)).mu == 17
    assert mu(gens, 4, coord(4, 3)).mu == 21
