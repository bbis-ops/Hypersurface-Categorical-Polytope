"""Step 4 of the power-series route: completeness of a list of curve branches at 0, counted over C
(gitcalculator/ps_complete.py, docs/RESEARCH_PS_COMPLETENESS.md).  Standard library only.

Every germ here is made by hand so that its branches and its local multiplicity e = dim C{x}/(g, x_0)
are known independently: a plane curve h(x0, x1) = 0 lifted to C^4 (or C^5) by graphs x_j = p_j(x0, x1),
where e = ord_y h(0, y) and the branches are the Puiseux branches of h; and the monomial curve
(t^3, t^4, t^5), which is not a complete intersection.
"""

import random
from fractions import Fraction as F

import pytest

from gitcalculator import ps_complete as PC

N = 24


def poly(*terms):
    """poly((coef, (e0, e1, ...)), ...) -> dict."""
    out = {}
    for c, e in terms:
        out[tuple(e)] = out.get(tuple(e), F(0)) + F(c)
    return {e: c for e, c in out.items() if c != 0}


def ser(terms, N=N, d=1):
    """{exponent: coefficient (rational or list over K)} -> list of length N."""
    z = [0] * d if d > 1 else 0
    out = [z] * N
    for k, c in terms.items():
        if k < N:
            out[k] = c
    return out


def lifted(h, nv=4):
    """Equations h(x0, x1) = 0, x2 = x0 x1, x3 = x1 (, x4 = x0^2 + x1): a curve in C^nv isomorphic to the
    plane curve h, with e = ord_y h(0, y) for the projection x0."""
    h = {tuple(e) + (0,) * (4 - len(e)): c for e, c in h.items()}
    eqs = [h, poly((1, (0, 0, 1, 0)), (-1, (1, 1, 0, 0))), poly((1, (0, 0, 0, 1)), (-1, (0, 1, 0, 0)))]
    if nv == 5:
        eqs = [{e + (0,): c for e, c in g.items()} for g in eqs]
        eqs.append(poly((1, (0, 0, 0, 0, 1)), (-1, (2, 0, 0, 0, 0)), (-1, (0, 1, 0, 0, 0))))
    return eqs


def e_plane(h):
    """dim C{x0,x1}/(h, x0) = ord_y h(0, y) (h in the variables x0, x1 only)."""
    return min(e[1] for e, c in h.items() if all(v == 0 for i, v in enumerate(e) if i != 1))


def lift_orbit(n, x1, minpoly=(0, 1), c=1, nv=4, N=N, label=""):
    """The branch x0 = c t^n, x1 = x1(t) (dict exponent -> coefficient over K), lifted as in `lifted`."""
    d = len(minpoly) - 1
    K = PC._as_elem

    def mul(A, B):        # series over K = Q[a]/(m), exact, for building the lift
        out = [[F(0)] * d for _ in range(N)]
        for i, u in enumerate(A):
            for j, v in enumerate(B):
                if i + j < N and any(u) and any(v):
                    r = [F(0)] * (2 * d - 1)
                    for p_, a_ in enumerate(u):
                        for q_, b_ in enumerate(v):
                            r[p_ + q_] += a_ * b_
                    for k in range(2 * d - 2, d - 1, -1):
                        cc = r[k]
                        for jj in range(d):
                            r[k - d + jj] -= cc * F(minpoly[jj])
                    out[i + j] = [x + y for x, y in zip(out[i + j], r[:d])]
        return out

    X1 = [K(x1.get(k, 0), d) for k in range(N)]
    X0 = [K(c if k == n else 0, d) for k in range(N)]
    X2 = mul(X0, X1)
    sers = [None, X1, X2, X1]
    if nv == 5:
        sers.append([[a + b for a, b in zip(u, v)] for u, v in zip(mul(X0, X0), X1)])
    return PC.BranchOrbit(a=0, n=n, series=sers, minpoly=minpoly, c=c, label=label)


I = [0, 1]          # alpha with alpha^2 + 1 = 0
MI = (1, 0, 1)


# ------------------------------------------------------------------------------------------ complete lists

def test_cusp_is_complete():
    h = poly((1, (0, 2)), (-1, (3, 0)))                     # y^2 = x^3
    eqs = lifted(h)
    assert e_plane(h) == 2
    b = lift_orbit(2, {3: 1})                                 # x = t^2, y = t^3
    r = PC.check_completeness([b], 2, equations=eqs)
    assert r.complete and r.status == "complete" and r.D == 2 and r.real_branches == 1
    # roots +-x^(3/2) of L(branch): disc ~ (2 x^(3/2))^2 up to the form's factor: order 3
    assert r.distinct.disc_order == 3


def test_complex_pair_and_real_branch():
    # h = (y^2 + x^2)(y - x^2): branches y = +-i x (one orbit over Q(i)) and y = x^2
    h = poly((1, (0, 3)), (-1, (2, 2)), (1, (2, 1)), (-1, (4, 0)))
    eqs = lifted(h)
    assert e_plane(h) == 3
    pair = lift_orbit(1, {1: I}, minpoly=MI, label="y = +-i x")
    par = lift_orbit(1, {2: 1}, label="y = x^2")
    r = PC.check_completeness([pair, par], 3, equations=eqs)
    assert r.complete and r.D == 3
    assert r.real_branches == 1                  # only y = x^2 is real
    assert [o["real"] for o in r.orbits] == [0, 1]


def test_cubic_field_one_real_two_complex():
    h = poly((1, (0, 3)), (-2, (3, 0)))                     # y^3 = 2 x^3: y = alpha x, alpha^3 = 2
    eqs = lifted(h)
    b = lift_orbit(1, {1: [0, 1, 0]}, minpoly=(-2, 0, 0, 1))
    r = PC.check_completeness([b], e_plane(h), equations=eqs)
    assert r.complete and r.D == 3 and r.real_branches == 1
    roots = PC.real_roots((-2, 0, 0, 1))
    assert len(roots) == 1 and abs(float(roots[0]) - 2 ** (1 / 3)) < 1e-12


def test_ramified_branch_over_a_field_and_its_normal_form():
    # y^2 = 2 x^3 is one real branch.  x = 2 t^2, y = 4 t^3 over Q is a primitive parametrization;
    # x = t^2, y = sqrt(2) t^3 over Q(sqrt 2) lists it twice (alpha -> -alpha is t -> -t): not certified.
    h = poly((1, (0, 2)), (-2, (3, 0)))
    eqs = lifted(h)
    good = lift_orbit(2, {3: 4}, c=2)
    r = PC.check_completeness([good], e_plane(h), equations=eqs)
    assert r.complete
    twice = lift_orbit(2, {3: [0, 1]}, minpoly=(-2, 0, 1))
    r2 = PC.check_completeness([twice], 4, equations=eqs)
    assert not r2.complete and r2.status == "not_certified_distinct"


def test_negative_c_real_branch():
    # y^2 = -x^3 is real (x <= 0): x = -t^2, y = t^3
    h = poly((1, (0, 2)), (1, (3, 0)))
    r = PC.check_completeness([lift_orbit(2, {3: 1}, c=-1)], 2, equations=lifted(h))
    assert r.complete and r.real_branches == 1


def test_monomial_curve_not_a_complete_intersection():
    # (t^3, t^4, t^5, 0): four equations in C^4, Cohen-Macaulay (a domain), e = dim C[y,z]/(y^2, yz, z^2) = 3
    eqs = [poly((1, (0, 2, 0, 0)), (-1, (1, 0, 1, 0))), poly((1, (3, 0, 0, 0)), (-1, (0, 1, 1, 0))),
           poly((1, (0, 0, 2, 0)), (-1, (2, 1, 0, 0))), poly((1, (0, 0, 0, 1)))]
    b = PC.BranchOrbit(a=0, n=3, series=[None, ser({4: 1}), ser({5: 1}), ser({})])
    r = PC.check_completeness([b], 3, equations=eqs)
    assert r.complete and r.D == 3


def test_five_variables():
    h = poly((1, (0, 3)), (-1, (2, 2)), (1, (2, 1)), (-1, (4, 0)))
    eqs = lifted(h, nv=5)
    pair = lift_orbit(1, {1: I}, minpoly=MI, nv=5)
    par = lift_orbit(1, {2: 1}, nv=5)
    r = PC.check_completeness([pair, par], 3, equations=eqs)
    assert r.complete and r.D == 3
    r = PC.check_completeness([par], 3, equations=eqs)          # 4 equations in C^5: complete intersection
    assert r.status == "incomplete" and r.missing_certified and r.deficit == 2


# ------------------------------------------------------------------------------- what must not pass

def test_duplicate_branch_is_not_counted_twice():
    h = poly((1, (0, 2)), (-1, (3, 0)))
    b = lift_orbit(2, {3: 1})
    r = PC.check_completeness([b, b], 4, equations=lifted(h))   # e = 4 is a lie that the count would fit
    assert not r.complete and r.status == "not_certified_distinct"


def test_reparametrized_duplicate():
    # the same cusp as t -> -t: x = t^2, y = -t^3
    h = poly((1, (0, 2)), (-1, (3, 0)))
    r = PC.check_completeness([lift_orbit(2, {3: 1}), lift_orbit(2, {3: -1})], 4)
    assert not r.complete


def test_non_primitive_parametrization():
    # the cusp through t -> t^2: x = t^4, y = t^6 counts 4 for a branch of weight 2
    h = poly((1, (0, 2)), (-1, (3, 0)))
    r = PC.check_completeness([lift_orbit(4, {6: 1})], 4, equations=lifted(h))
    assert not r.complete and r.status == "not_certified_distinct"


def test_conjugate_listed_separately():
    # y = i x and y = -i x listed as two orbits over Q(i) count each branch twice
    a = lift_orbit(1, {1: I}, minpoly=MI)
    b = lift_orbit(1, {1: [0, -1]}, minpoly=MI)
    r = PC.check_completeness([a, b], 4)
    assert not r.complete


def test_orbit_off_the_curve_raises():
    h = poly((1, (0, 2)), (-1, (3, 0)))
    with pytest.raises(ValueError):
        PC.check_completeness([lift_orbit(2, {3: 1, 7: 1})], 2, equations=lifted(h))


def test_more_than_the_multiplicity_is_inconsistent():
    h = poly((1, (0, 3)), (-1, (2, 2)), (1, (2, 1)), (-1, (4, 0)))
    with pytest.raises(ValueError):
        PC.check_completeness([lift_orbit(1, {1: I}, minpoly=MI), lift_orbit(1, {2: 1})], 2)


def test_branch_not_through_zero_rejected():
    with pytest.raises(ValueError):
        PC.BranchOrbit(a=0, n=1, series=[None, ser({0: 1, 1: 1}), ser({}), ser({})])


# ---------------------------------------------------------------------------- incomplete: what is said

def test_missing_branch_is_certified_missing():
    h = poly((1, (0, 3)), (-1, (2, 2)), (1, (2, 1)), (-1, (4, 0)))
    r = PC.check_completeness([lift_orbit(1, {2: 1})], 3, equations=lifted(h))
    assert r.status == "incomplete" and r.missing_certified and r.deficit == 2
    assert r.orbits[0]["reduced"] is True


def test_non_reduced_component_is_not_called_missing():
    # (y - x^2)^2 = 0: one branch of multiplicity 2, e = 2, D = 1; the Jacobian vanishes along it
    h = poly((1, (0, 2)), (-2, (2, 1)), (1, (4, 0)))
    r = PC.check_completeness([lift_orbit(1, {2: 1})], 2, equations=lifted(h))
    assert r.status == "incomplete" and not r.missing_certified and r.deficit == 1
    assert r.orbits[0]["reduced"] is False


def test_too_many_equations_not_called_missing():
    # the monomial curve with its branch dropped from a union: 4 equations in C^4 -> CM not known
    eqs = [poly((1, (0, 2, 0, 0)), (-1, (1, 0, 1, 0))), poly((1, (3, 0, 0, 0)), (-1, (0, 1, 1, 0))),
           poly((1, (0, 0, 2, 0)), (-1, (2, 1, 0, 0))), poly((1, (0, 0, 0, 1)))]
    b = PC.BranchOrbit(a=0, n=3, series=[None, ser({4: 1}), ser({5: 1}), ser({})])
    r = PC.check_completeness([b], 4, equations=eqs)
    assert r.status == "incomplete" and not r.missing_certified


def test_no_branches():
    assert PC.check_completeness([], 0).complete
    r = PC.check_completeness([], 2)
    assert r.status == "incomplete" and r.deficit == 2


# ------------------------------------------------------------------------- the discriminant certificate

def test_disc_order_matches_contact_orders():
    # roots over Q: y = x + x^3, x + 2 x^3, 2 x (contacts 3, 1, 1): ord disc = 2 (3 + 1 + 1) = 10.
    # Only x1 enters the form [0, 1, 0, 0].
    orbs = [PC.BranchOrbit(a=0, n=1, series=[None, ser(t), ser({}), ser({})])
            for t in ({1: 1, 3: 1}, {1: 1, 3: 2}, {1: 2})]
    r = PC.distinct_branches(orbs, forms=[[0, 1, 0, 0]])
    assert r.distinct and r.disc_order == 10
    # alpha x + x^2 (alpha^2 = 2) and +-x^(3/2) (x = t^2, y = t^3):
    # within the first orbit 2*1, within the second 2*(3/2), across 4 pairs of contact 1: total 2 + 3 + 8 = 13
    o1 = PC.BranchOrbit(a=0, n=1, minpoly=(-2, 0, 1), series=[None, ser({1: [0, 1], 2: 1}, d=2), ser({}, d=2), ser({}, d=2)])
    o2 = PC.BranchOrbit(a=0, n=2, series=[None, ser({3: 1}), ser({}), ser({})])
    r = PC.distinct_branches([o1, o2], forms=[[0, 1, 0, 0]])
    assert r.distinct and r.disc_order == 13


def test_precision_decides_late_separation():
    # two branches that agree up to x^5: ord disc = 10, so F must be known past x^10
    def two(Nn):
        return [PC.BranchOrbit(a=0, n=1, series=[None, ser({2: 1, 5: c}, N=Nn), ser({}, N=Nn), ser({}, N=Nn)])
                for c in (1, 2)]
    assert not PC.distinct_branches(two(8)).distinct
    r = PC.distinct_branches(two(12), forms=[[0, 1, 0, 0]])
    assert r.distinct and r.disc_order == 10


def test_det_order_small_cases():
    p = PC.PRIMES[0]
    M = 6
    x = lambda k: [1 if i == k else 0 for i in range(M)]
    assert PC.det_order([[x(0), x(1)], [x(1), x(0)]], M, p) == 0          # 1 - x^2
    assert PC.det_order([[x(2), x(0)], [x(0), x(0)]], M, p) == 0          # x^2 - 1
    assert PC.det_order([[x(2), x(3)], [x(3), x(5)]], M, p) == 6          # x^7 - x^6
    assert PC.det_order([[x(1), x(1)], [x(1), x(1)]], M, p) is None       # singular to this precision


def test_random_lists_never_overcount():
    """Random lists of plane branches over Q (n = 1, 2) with injected duplicates: whenever the
    certificate says distinct there is no duplicate, and every duplicate-free list with enough terms
    is certified."""
    rng = random.Random(7)
    certified = 0
    for trial in range(40):
        k = rng.randint(1, 4)
        base = []
        for _ in range(k):
            n = rng.choice([1, 1, 2])
            terms = {j: F(rng.randint(-3, 3)) for j in range(1, 8)}
            terms[n + 1] = F(rng.randint(1, 3))           # a term with exponent coprime to n=2: primitive
            base.append((n, terms))
        lst = list(base)
        dup = rng.random() < 0.4
        if dup:
            n, terms = rng.choice(base)
            lst.append((n, {j: (c if j % 2 == 0 or n == 1 else -c) for j, c in terms.items()}))  # t -> -t
        orbs = [PC.BranchOrbit(a=0, n=n, series=[None, ser(t, N=40), ser({j: c for j, c in t.items() if j > 2}, N=40), ser({}, N=40)])
                for n, t in lst]
        distinct_truth = len({(n, tuple(sorted(t.items()))) for n, t in base}) == len(base) and not dup
        r = PC.distinct_branches(orbs)
        if r.distinct:
            certified += 1
            assert distinct_truth, (trial, lst)
    assert certified >= 10


def _sqrt1p(N):
    """Coefficients of (1 + u)^(1/2) up to u^(N-1)."""
    out, c = [], F(1)
    for k in range(N):
        out.append(c)
        c = c * (F(1, 2) - k) / (k + 1)
    return out


def test_ten_branches_mixed_fields_and_drop_each():
    """h = (y^2 + x^2)(y^3 - 2 x^2)(y - x)(y^2 - 3 x^4 - x^5)(y^2 - x^3 - x^4), e = 2 + 3 + 1 + 2 + 2 = 10.
    Each orbit is checked against the equations (a nonzero term would raise), the list is complete, and
    dropping any one orbit leaves a certified gap equal to its weight."""
    fac = [poly((1, (0, 2)), (1, (2, 0))), poly((1, (0, 3)), (-2, (2, 0))), poly((1, (0, 1)), (-1, (1, 0))),
           poly((1, (0, 2)), (-3, (4, 0)), (-1, (5, 0))), poly((1, (0, 2)), (-1, (3, 0)), (-1, (4, 0)))]
    h = {(0, 0): F(1)}
    for f in fac:
        nh = {}
        for e1, c1 in h.items():
            for e2, c2 in f.items():
                e = (e1[0] + e2[0], e1[1] + e2[1])
                nh[e] = nh.get(e, F(0)) + c1 * c2
        h = {e: c for e, c in nh.items() if c != 0}
    assert e_plane(h) == 10
    eqs = lifted(h)
    NN = 72
    s = _sqrt1p(NN)
    # y = alpha x^2 sqrt(1 + x/3), alpha^2 = 3
    sq3 = {2 + k: [0, s[k] / 3 ** k] for k in range(NN - 2)}
    # y = t^3 sqrt(1 + t^2), x = t^2
    cusp = {3 + 2 * k: s[k] for k in range((NN - 3) // 2 + 1)}
    orbs = [lift_orbit(1, {1: I}, minpoly=MI, label="+-i x", N=NN),
            lift_orbit(3, {2: 2}, c=2, label="y^3 = 2 x^2", N=NN),
            lift_orbit(1, {1: 1}, label="y = x", N=NN),
            lift_orbit(1, sq3, minpoly=(-3, 0, 1), label="y = +-sqrt3 x^2 ...", N=NN),
            lift_orbit(2, cusp, label="cusp", N=NN)]
    r = PC.check_completeness(orbs, 10, equations=eqs)
    assert r.complete and r.D == 10, r.distinct
    # contact orders by hand: ord disc = 2 * 40.5 = 81
    assert r.distinct.disc_order == 81
    assert r.real_branches == 1 + 1 + 2 + 1
    for i, o in enumerate(orbs):
        rest = orbs[:i] + orbs[i + 1:]
        r = PC.check_completeness(rest, 10, equations=eqs)
        assert r.status == "incomplete" and r.missing_certified and r.deficit == o.weight


# ------------------------------------------------------------- normal form (Lemma N): c in K, diagnosis

S3 = (-3, 0, 1)      # alpha^2 = 3


def test_c_in_the_field_normal_form():
    # y^4 = 3 x^6: branches y^2 = +-sqrt3 x^3, one orbit over Q(sqrt 3) in normal form
    # x = sqrt3 t^2, y = 3 t^3 (c = alpha is not rational); both embeddings are real branches; e = 4
    h = poly((1, (0, 4)), (-3, (6, 0)))
    eqs = lifted(h)
    assert e_plane(h) == 4
    b = lift_orbit(2, {3: 3}, minpoly=S3, c=[0, 1], label="y^2 = +-sqrt3 x^3")
    r = PC.check_completeness([b], 4, equations=eqs)
    assert r.complete and r.D == 4 and r.real_branches == 2


def test_diagnosis_names_the_orbit_not_in_normal_form():
    # step 3's case: x = t^2, y = sqrt2 t^3 over Q(sqrt 2) is one branch twice
    h = poly((1, (0, 2)), (-2, (3, 0)))
    bad = lift_orbit(2, {3: [0, 1]}, minpoly=(-2, 0, 1), label="sqrt2 form")
    other = lift_orbit(1, {1: 1}, label="y = x")
    r = PC.check_completeness([other, bad], 3)
    assert r.status == "not_certified_distinct" and r.repeated_orbits == [1] and not r.clashing_pairs
    assert "sqrt2 form" in r.reason


def test_diagnosis_names_conjugates_listed_twice():
    a = lift_orbit(1, {1: I}, minpoly=MI, label="i")
    b = lift_orbit(1, {1: [0, -1]}, minpoly=MI, label="-i")
    c = lift_orbit(1, {2: 1}, label="par")
    r = PC.check_completeness([a, b, c], 5)
    assert r.repeated_orbits == [] and r.clashing_pairs == [(0, 1)]


def test_c_must_be_a_unit():
    with pytest.raises(ValueError):
        PC.BranchOrbit(a=0, n=1, minpoly=(0, -1, 1), c=[0, 1], series=[None, ser({1: 1}), ser({}), ser({})])
    with pytest.raises(ValueError):
        PC.BranchOrbit(a=0, n=1, c=0, series=[None, ser({1: 1}), ser({}), ser({})])
    assert PC._kinv([F(1), F(1)], [F(-3), F(0), F(1)]) == [F(-1, 2), F(1, 2)]   # 1/(1 + sqrt3) = (sqrt3 - 1)/2


def test_normal_form_rewrites_step_3s_orbit_over_q():
    h = poly((1, (0, 2)), (-2, (3, 0)))
    bad = lift_orbit(2, {3: [0, 1]}, minpoly=(-2, 0, 1))     # x = t^2, y = sqrt2 t^3
    nf, rational = PC.normal_form(bad)
    assert rational and nf.d == 1 and nf.c == [F(1, 2)]      # lambda = 1/sqrt2: x = s^2/2, y = s^3/2
    assert nf.series[1][3] == [F(1, 2)]
    r = PC.check_completeness([nf], 2, equations=lifted(h))
    assert r.complete and r.real_branches == 1


def test_normal_form_keeps_a_genuine_orbit():
    b = lift_orbit(1, {1: I}, minpoly=MI)
    nf, rational = PC.normal_form(b)
    assert not rational and nf.d == 2
    h = poly((1, (0, 2)), (1, (2, 0)))
    assert PC.check_completeness([nf], 2, equations=lifted(h)).complete
    # the canonical scaling does not depend on t -> -t (here n = 2: y = t^3 and y = -t^3)
    a1, _ = PC.normal_form(lift_orbit(2, {3: 1, 4: 1}))
    a2, _ = PC.normal_form(lift_orbit(2, {3: -1, 4: 1}))
    assert a1.series == a2.series and a1.c == a2.c
