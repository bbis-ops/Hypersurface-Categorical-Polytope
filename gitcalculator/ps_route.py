"""The certified power-series route: every branch at 0 of a local curve, real and complex, with a proof
that none is missing (steps 1-4 of docs/RESEARCH_COMPLETE_ND.md, put together for the engines).

    steps 1-4                         module                      what is proved
    1  n - 1 local equations g        ps_local.local_curve_equations  V(g) is a curve germ containing V(I);
       and e = dim O/(g, x_a)                                         e exactly (Lemma 5)
    2  candidate branches             ps_candidates.candidates        nothing (discovery; Singular, numpy)
    3  exact Hensel lifting           ps_lift.lift                    each kept candidate is a branch of V(g)
    4  completeness over C            ps_complete.check_completeness  sum of n over the distinct orbits = e:
                                                                     no branch of V(g) at 0 is missing

The result: the real half-branches at 0 of V(g), which contain those of V(I) (V(I) is inside V(g) near 0).
An arc of V(g) that is not on V(I) is an arc of R^n all the same, so in the open cone it only gives a valid
lower bound (superset principle): the engine's law, the best offer over the list, is unchanged.

Real branches.  Once step 4 has certified the orbits distinct (the d branches of an orbit over Q(alpha),
one per complex root of its minimal polynomial, are pairwise distinct, and distinct from every other
orbit's), complex conjugation maps the branch at alpha to the branch at conj(alpha); so a branch is real
exactly when alpha is real, and then its coefficients are real and its real points near 0 are the images of
real t (a real primitive parametrization takes real values at t = zeta s, s real, only for zeta = +-1).
So the real half-branches are t > 0 and t < 0 at each real root of each orbit's minimal polynomial, the
roots isolated exactly (Sturm).  Step 2's own numerical labels of embeddings are not used.

Everything here returns None (route not available, or nothing certified within the budget) rather than
raising, so that the engine falls back to its other routes.
"""

from __future__ import annotations

import os
import pickle
import signal
import time
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

Poly = Dict[tuple, Fraction]


class RouteFailed(Exception):
    pass


def available() -> bool:
    try:
        import numpy  # noqa: F401
        from . import ps_candidates as PC
    except ImportError:
        return False
    return PC.singular_available()


class RealHalfBranch:
    """t > 0 of t -> (x_a = c t^L, x_b = y_b(t)) at a real root of a lifted branch's field, sign s = +-1 for
    t -> s t (so the half-branch is t > 0 of x(s t))."""

    def __init__(self, br, root, sign: int, label: str):
        self.br, self.root, self.sign, self.label = br, root, int(sign), label
        self.a, self.L, self.n = br.a, br.L, br.n

    @property
    def field(self):
        return self.br.K

    def series(self, N) -> Dict[int, List[tuple]]:
        """Exact coefficients (elements of the lifted branch's field) of t^0..t^(N-1), after t -> sign t."""
        S = self.br.series(N)
        K = self.br.K
        if self.sign == 1:
            return S
        return {b: [x if k % 2 == 0 else K.neg(x) for k, x in enumerate(s)] for b, s in S.items()}


class AxisBranch:
    """The x_a-axis tau -> (x_a = tau, x_b = 0), a branch of V(g) when every generator vanishes on it (exactly:
    none has a term free of the other coordinates).  Step 2 splits it off (ps_candidates._STRIP_AXIS) and the
    route lists it with the lifted branches."""

    def __init__(self, n: int, a: int, length: int):
        from . import ps_lift as PL
        self.n, self.a, self.L, self.length = n, a, 1, length
        self.K = PL.Field()
        self.exact = 1 << 30
        self.label = "the x%d-axis (length %d)" % (a + 1, length)

    def series(self, N) -> Dict[int, List[tuple]]:
        out = {b: [self.K.zero] * N for b in range(self.n)}
        if N > 1:
            out[self.a][1] = self.K.one
        return out


class RouteResult:
    def __init__(self, halves, info):
        self.halves = halves
        self.info = info


def _gens_singular(gens: Sequence[Poly]) -> str:
    from . import ps_candidates as PC
    return ",".join(PC.poly_to_singular({k: v for k, v in g.items()}) for g in gens)


def _group_key(c):
    ser = c["series"]
    return (str(c.get("minpoly")), str(c["c"]), c["a"], c["L"],
            tuple((b, tuple(map(str, ser[b]))) for b in sorted(ser)))


def _to_candidate(c, PL, fields):
    """Step 2's plain-data candidate as a ps_lift.Candidate; candidates over the same field share one Field
    object (ps_lift.same_branch compares branches over the same Field only)."""
    mp = c.get("minpoly")
    emb = c.get("embedding")
    e = None
    if mp is not None and emb is not None and emb[0] == "real":
        e = ("real", Fraction(emb[1]), Fraction(emb[2]))
    key = (None if mp is None else tuple(str(x) for x in mp), None if e is None else (str(e[1]), str(e[2])))
    if key not in fields:
        fields[key] = PL.Field(None) if mp is None else PL.Field([Fraction(x) for x in mp], e, irreducible=True)
    K = fields[key]

    def el(x):
        return [Fraction(v) for v in x] if isinstance(x, list) else Fraction(x)

    ser = {int(b): [el(x) for x in s] for b, s in c["series"].items()}
    return PL.Candidate(int(c["n"]), int(c["a"]), int(c["L"]), el(c["c"]), K, ser, c.get("exact_terms"),
                        c.get("label", ""))


def _lift_one(eqs, cand, PL=None):
    if PL is None:
        from . import ps_lift as PL
    try:
        return PL.lift(eqs, cand, 0)
    except PL.NotABranch:
        return "not a branch"
    except (PL.NotCertified, ValueError, ArithmeticError, ZeroDivisionError):
        return "uncertified"


_LIFT_FALLBACK: List[str] = []


def _lift_all(eqs, cands, PL, procs):
    """Step 3 on every candidate, in up to ``procs`` forked processes (each lift is independent; cube seed
    11's 26 orbit representatives took over an hour one after another); in this process when there is one
    candidate, one process, or the results cannot be passed back."""
    if procs <= 1 or len(cands) <= 1:
        return [_lift_one(eqs, c, PL) for c in cands]
    import multiprocessing as mp
    try:
        with mp.get_context("fork").Pool(min(procs, len(cands))) as pool:
            return pool.starmap(_lift_one, [(eqs, c) for c in cands], chunksize=1)
    except Exception as ex:        # noqa: BLE001 - e.g. a result that does not pickle: one after another
        _LIFT_FALLBACK.append(repr(ex)[:200])
        return [_lift_one(eqs, c, PL) for c in cands]


def _extend_one(br, N):
    br.series(N)
    return br


def _extend_all(branches, N, procs):
    """Each certified branch lifted to N exact coefficients (step 4 compares them at a common precision), in
    up to ``procs`` forked processes; the Field objects are restored afterwards (cube seed 11: this was the
    slow part once step 3 ran in parallel)."""
    if procs <= 1 or len(branches) <= 1:
        for br in branches:
            br.series(N)
        return branches
    import multiprocessing as mp
    try:
        with mp.get_context("fork").Pool(min(procs, len(branches))) as pool:
            out = pool.starmap(_extend_one, [(br, N) for br in branches], chunksize=1)
    except Exception as ex:        # noqa: BLE001 - one after another
        _LIFT_FALLBACK.append(repr(ex)[:200])
        for br in branches:
            br.series(N)
        return branches
    for old, new in zip(branches, out):
        new.K = old.K
    return out


def _galois_disjoint(comp, orbs, e, PCOMP):
    """Step 4's Lemma D for the whole list, from its tests on single orbits and on pairs (ps_complete._diagnose)
    and one more fact.  When each orbit alone is certified (its d conjugate branches distinct, each
    parametrization primitive), the orbit is the full Galois orbit over Q of any of its branches (a branch
    over K = Q(alpha) has all its conjugates among its d images, and these are d distinct branches), and its
    branches all have multiplicity n = L for the projection to x_a.  Two Galois orbits are equal or disjoint,
    and equal orbits have the same number d of branches and the same n.  So a pair with different (d, n)
    is disjoint without any computation, and a pair that passes the pairwise test is disjoint; when every
    pair is one or the other, the branches of all orbits are distinct and primitive, and the count
    D = sum d n against e is step 4's proof as before (Lemma C).  Cube seed 11: orbits of (d, n) = (2, 2),
    (3, 1), (4, 1), (6, 1) and (7, 1), whose pairwise Hankel tests need far more precision.  Otherwise comp
    is returned as it is."""
    if comp.status != "not_certified_distinct" or comp.repeated_orbits:
        return comp
    k = len(orbs)
    if k * (k - 1) // 2 > 66:                  # _diagnose stops after 66 pairs: its list is not exhaustive
        return comp
    if any((orbs[i].d, orbs[i].n) == (orbs[j].d, orbs[j].n) for i, j in comp.clashing_pairs):
        return comp
    D = sum(o.weight for o in orbs)
    if D != e:
        return comp
    import dataclasses
    return dataclasses.replace(
        comp, status="complete", complete=True, D=D, deficit=0, clashing_pairs=[],
        reason="sum of n over %d distinct complex branches = local multiplicity %d (each orbit certified alone; "
               "pairs %s disjoint as Galois orbits of different size or multiplicity; the others by the pairwise "
               "test): no branch is missing and every branch is reduced (Lemma C)"
               % (sum(o.d for o in orbs), e, [(orbs[i].label[:24], orbs[j].label[:24]) for i, j in comp.clashing_pairs]))


def _orbits(branches, N, PL, PCOMP):
    out = []
    for br in branches:
        S = br.series(N)
        d = br.K.d
        ser = []
        for b in range(br.n):
            if b == br.a:
                ser.append(None)
            else:
                ser.append([list(x) if d > 1 else x[0] for x in S[b]])
        c = list(br.c) if d > 1 else br.c[0]
        mp = list(br.K.mod) if d > 1 else [Fraction(0), Fraction(1)]
        orb = PCOMP.BranchOrbit(a=br.a, n=br.L, series=ser, prec=N, minpoly=mp, c=c, label=br.label)
        orb2, rational = PCOMP.normal_form(orb)
        if not rational and orb2.d > 1:
            orb3 = _descend(orb2, PCOMP)
            if orb3 is not None:
                orb2 = orb3
        out.append(orb2)
    return out


def _solve_q(cols, v):
    """Exact solution b of sum_j b_j cols[j] = v over Q (cols: vectors of length d), or None."""
    d, k = len(v), len(cols)
    M = [[Fraction(cols[j][i]) for j in range(k)] + [Fraction(v[i])] for i in range(d)]
    piv, r = [], 0
    for c in range(k):
        p = next((i for i in range(r, d) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(d):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    if any(M[i][k] != 0 for i in range(r, d)):
        return None
    b = [Fraction(0)] * k
    for i, c in enumerate(piv):
        b[c] = M[i][k]
    return b


def _descend(orb, PCOMP, tries=6):
    """An orbit in normal form whose coefficients lie in a proper subfield Q(beta) of K = Q(alpha): the same
    branches written over Q(beta), each listed once.  beta is a small integer combination of coefficients;
    its minimal polynomial is the squarefree part of its characteristic polynomial over Q when that part
    is irreducible (checked by PARI), and every coefficient is written exactly as a polynomial in beta (an
    exact linear solve over Q, then checked).  None when no such beta is found: the orbit stays as it is,
    and step 4 then does not certify the list."""
    import random
    import cypari2
    pari = cypari2.Pari()
    m = orb.minpoly
    d = orb.d
    coeffs = [list(v) for s in orb.series if s is not None for v in s if any(v)] + [list(orb.c)]
    if not coeffs:
        return None
    rng = random.Random(2027)
    W = pari("w")
    M = sum((pari(str(c)) * W ** i for i, c in enumerate(m)), pari(0))

    def to_pari(v):
        return pari.Mod(sum((pari(str(c)) * W ** i for i, c in enumerate(v)), pari(0)), M)

    def vec(x):
        x = pari.lift(x)
        out = [Fraction(0)] * d
        if x == 0:
            return out
        for i in range(int(pari.poldegree(x, W)) + 1):
            c = pari.polcoef(x, i, W)
            out[i] = Fraction(int(pari.numerator(c)), int(pari.denominator(c)))
        return out

    for t in range(tries):
        picks = coeffs[: 3 + t]
        beta = sum((rng.randint(-3, 3) or 1) * to_pari(v) for v in picks)
        cp = pari.charpoly(beta)
        fac = pari.factor(cp)
        if int(pari.matsize(fac)[0]) != 1:
            continue
        mp = fac[0, 0]
        e = int(pari.poldegree(mp))
        if e >= d or e < 1:
            continue
        pw = [vec(beta ** j) for j in range(e)]

        def express(v):
            b = _solve_q(pw, v)
            if b is None:
                return None
            back = [sum(b[j] * pw[j][i] for j in range(e)) for i in range(d)]
            return b if back == [Fraction(x) for x in v] else None

        ser, ok = [], True
        for s in orb.series:
            if s is None:
                ser.append(None)
                continue
            row = []
            for v in s:
                b = express(v)
                if b is None:
                    ok = False
                    break
                row.append(b)
            if not ok:
                break
            ser.append(row)
        cb = express(list(orb.c)) if ok else None
        if not ok or cb is None:
            continue
        lc = pari.pollead(mp)
        mono = [Fraction(int(pari.numerator(pari.polcoef(mp, i) / lc)), int(pari.denominator(pari.polcoef(mp, i) / lc)))
                for i in range(e + 1)]
        ser[orb.a] = None
        try:
            return PCOMP.BranchOrbit(a=orb.a, n=orb.n, series=ser, prec=orb.prec, minpoly=mono, c=cb,
                                     label=orb.label + " (over a subfield of degree %d)" % e)
        except ValueError:
            continue
    return None


def _matchings(idx):
    """All ways to split the list idx (even length) into pairs."""
    if not idx:
        yield []
        return
    a = idx[0]
    for k in range(1, len(idx)):
        rest = idx[1:k] + idx[k + 1:]
        for m in _matchings(rest):
            yield [(a, idx[k])] + m


def _sparse_subset(gens, n, target, P1, say, seconds: float = 20.0):
    """n - 1 sparse elements of the ideal with the same local multiplicities as step 1's equations in every
    coordinate where those are finite (``target``: {direction: e}, checked modulo p with cap e, so a set that
    is not a curve germ, or has a larger e, stops early).  Tried in order: sets of n - 1 of the sparsest
    generators themselves, then sums of two of the 2(n - 1) sparsest generators (every pairing).  Any n - 1
    elements of the ideal give V(g) containing V(gens); step 1 then certifies e for them exactly and step 4
    counts against it, so the choice affects only the cost.  Matching e in every coordinate keeps out sets
    with extra components or non-reduced structure in a coordinate hyperplane, which step 2 cannot separate
    (cube seed 11: three of its generators have e = 24 in x1 but no separating linear form; the sums of pairs
    of sparse generators 0 + 3, 1 + 4, 6 + 5 decide it).  None when no set qualifies within the time given."""
    import itertools
    gens = sorted((P1.normalize(g, n) for g in gens if g), key=len)
    if len(gens) <= n - 1 or not target:
        return None
    t0 = time.time()
    tgt = sorted(target.items(), key=lambda kv: kv[1])

    def ok(eqs):
        for ell, e in tgt:
            if time.time() - t0 > seconds:
                return False
            try:
                L = P1.local_length(eqs, n, ell, kmax=e + 1, exact=False, mu_cap=e)
            except Exception:
                return False
            if L.mu != e:
                return False
        return True

    sets = [("generators %s" % list(c), [gens[i] for i in c])
            for c in itertools.islice(itertools.combinations(range(min(len(gens), n + 2)), n - 1), 10)]
    m = 2 * (n - 1)
    if len(gens) >= m:
        for mt in itertools.islice(_matchings(list(range(m))), 30):
            sets.append(("sums %s" % ["%d+%d" % pr for pr in mt], [P1.padd(gens[a], gens[b]) for a, b in mt]))
    for k, (name, eqs) in enumerate(sets):
        if time.time() - t0 > seconds:
            break
        if any(not g for g in eqs):
            continue
        if ok(eqs):
            say("step 1: sparse equations, %s of the generators by size (%s terms), e as step 1's in every "
                "coordinate modulo p (set %d, %.0f s)" % (name, [len(g) for g in eqs], k + 1, time.time() - t0))
            return eqs
    # random combinations of the k sparsest generators only, for growing k (5D seed 1's polar curve: the 26
    # sparsest of its 35 generators already cut out the same germ, with half the terms of combinations of all)
    import random
    rng = random.Random(2027)
    k = 2 * (n - 1)
    while k < len(gens) and time.time() - t0 <= seconds:
        sub = gens[:k]
        for _ in range(2):
            eqs = []
            for _r in range(n - 1):
                f = {}
                for g in sub:
                    c = rng.randint(-3, 3)
                    if c:
                        f = P1.padd(f, g, c)
                eqs.append(f)
            if any(not g for g in eqs):
                continue
            if ok(eqs):
                say("step 1: sparse equations, combinations of the %d sparsest of the %d generators (%s terms), e as "
                    "step 1's in every coordinate modulo p (%.0f s)" % (k, len(gens), [len(g) for g in eqs],
                                                                       time.time() - t0))
                return eqs
        k = k + max(2, k // 4)
    say("step 1: no sparse equations with step 1's multiplicities (%.0f s)" % (time.time() - t0))
    return None


def _axis_length(gens, eqs, n: int, a: int, say, seconds: float = 900.0) -> int:
    """A certified lower bound m on the length of V(eqs) along the x_a-axis {x_b = 0, b != a}, returned only
    when it equals that length modulo a prime (so W = Y^m W_t exactly there and step 2 can split the axis off);
    0 when the axis is not on V(gens), or the two do not agree.

    Over Q, at the generic point P of the axis (x_a = t, Singular over Q(t), local order in the other
    variables): m_J = length of O_P / (gens).  eqs lie in the ideal of gens (step 1 takes combinations of them),
    so O_P / (eqs) maps onto O_P / (gens) and has length >= m_J; if (gens)_P needs more than n - 1 generators
    it is not a complete intersection, so (eqs)_P, generated by n - 1, is strictly smaller and the length is
    >= m_J + 1.  The other branches of V(eqs) weigh at most e - m, and step 4 counts against that; the route
    then lists the axis itself (AxisBranch) with them."""
    from . import ps_candidates as PC
    if any(all(k == 0 for i, k in enumerate(ex) if i != a) for g in gens for ex in g):
        return 0
    if not all(any(k for i, k in enumerate(ex) if i != a) for g in eqs for ex in g):
        return 0
    if not PC.singular_available():
        return 0
    xs = ["x%d" % (i + 1) for i in range(n)]
    # the length of V(eqs) at a point of the axis modulo p first (coefficients reduced), the cheap part
    p = 32003
    def ps(poly):
        tm = []
        for ex, c in poly.items():
            c = Fraction(c)
            if c.denominator % p == 0:
                return None
            v = c.numerator * pow(c.denominator, -1, p) % p
            if v:
                tm.append("%d*%s" % (v, "*".join("%s^%d" % (xs[i], k) for i, k in enumerate(ex))))
        return "+".join(tm) or "0"
    polys = [ps(g) for g in eqs]
    if any(q is None for q in polys):
        return 0
    shift = ",".join("%s+17" % x if i == a else x for i, x in enumerate(xs))
    sc = ("ring r=%d,(%s),ds; ideal I=%s; map f=r,%s; ideal J=f(I),%s; print(\"AXP \"+string(vdim(std(J))));"
          % (p, ",".join(xs), ",".join(polys), shift, xs[a]))
    out = PC.run_singular(sc, seconds)
    mp = next((int(ln.split()[1]) for ln in out.split("\n") if ln.startswith("AXP ")), None)
    if mp is None or mp < 2:                # a reduced axis (or none): nothing to split off
        return 0
    oth = ",".join(x for i, x in enumerate(xs) if i != a)
    img = ",".join("t" if i == a else x for i, x in enumerate(xs))
    t0 = time.time()
    sc = ("ring r0=0,(%s),dp; ideal I=%s; ring r=(0,t),(%s),ds; map f=r0,%s; ideal J=f(I); "
          'print("AXLEN "+string(vdim(std(J)))); print("AXGENS "+string(size(minbase(J))));'
          % (",".join(xs), _gens_singular(gens), oth, img))
    out = PC.run_singular(sc, seconds)
    vals = {ln.split()[0]: int(ln.split()[1]) for ln in out.split("\n")
            if ln.startswith("AX") and len(ln.split()) == 2 and ln.split()[1].lstrip("-").isdigit()}
    mJ = vals.get("AXLEN")
    if not mJ or mJ < 0:
        say("axis x%d: length over Q(t) not found (%.0f s)" % (a + 1, time.time() - t0))
        return 0
    nb = vals.get("AXGENS")
    m = mJ + (1 if nb is not None and nb > n - 1 else 0)
    say("axis x%d: length %d over Q(t) in the generators (%s minimal generators), so >= %d in step 1's equations; "
        "%s there modulo %d (%.0f s)" % (a + 1, mJ, nb, m, mp, p, time.time() - t0))
    return m if mp == m else 0


def certified_branches(gens: Sequence[Poly], n: int, *, rows=None, deadline: Optional[float] = None, log=None,
                       Ks=None, ells=None, procs: Optional[int] = None,
                       sparse: bool = True) -> Optional[RouteResult]:
    """All real half-branches at 0 of a curve germ V(g) containing (V(gens), 0), with the completeness
    proof of step 4; None when the route is not available or does not certify within the deadline."""
    if not available():
        return None
    if procs is None:
        # step 2's worker processes (PS_ROUTE_PROCS, default 4): each holds the normal forms of one prime,
        # about 6 GB for 5D seed 0 at order 54, so a large germ may need fewer
        procs = max(1, int(os.environ.get("PS_ROUTE_PROCS", "4")))
    from . import ps_local as P1
    from . import ps_candidates as PC
    from . import ps_lift as PL
    from . import ps_complete as PCOMP
    t0 = time.time()
    if log is None and os.environ.get("PS_ROUTE_LOG"):
        def log(msg, _f=os.environ["PS_ROUTE_LOG"]):
            with open(_f, "a") as fh:
                fh.write("%d %.1f %s\n" % (os.getpid(), time.time() - t0, msg))
    say = log or (lambda s: None)
    say("start: %d generators" % len(gens))
    if os.environ.get("PS_ROUTE_DUMP"):          # for diagnosis: the generators handed to step 1
        with open(os.path.join(os.environ["PS_ROUTE_DUMP"], "gens_%d_%d.pkl" % (os.getpid(), int(time.time()))), "wb") as fh:
            pickle.dump({"n": n, "gens": list(gens), "rows": rows}, fh)
    try:
        # rows = (grad F, grad G) when gens are the 2 x 2 minors of [grad F; grad G]: step 1 then takes the n - 1
        # minors with a column that is a unit at 0, which generate the ideal of all minors at 0 (Pluecker)
        # in five variables the Macaulay matrices of high degree are costly, and a coordinate whose
        # multiplicity is infinite runs to the cap: a lower cap there (multiplicities up to 23)
        LC = P1.local_curve_equations(list(gens), n, rows=rows, kmax=40 if n <= 4 else 24, ideal=False)
    except Exception as ex:          # caps, not a curve, ...
        say("step 1: %s" % ex)
        return None
    eqs = [P1.normalize(g, n) for g in LC.eqs]
    say("step 1: %s; mu %s" % (LC.how[:80], {a: (L.mu if L else None) for a, L in LC.mu.items()}))
    # e for a coordinate: exact, or a mod-p upper bound (ps_local: the mod-p rank is at most the rational one).
    # Step 4 needs only an upper bound: certified distinct branches whose multiplicities sum to a bound of e
    # are all of them, since they cannot sum past the true e (5D seed 6: e <= 75 in x4 mod p, where the exact
    # kernel lift does not finish).  The least value is used, an exact one first on a tie.
    coords = []
    for a in range(n):
        f = tuple(int(i == a) for i in range(n))
        Lm = LC.mu.get(f)
        if Lm is not None:
            coords.append((Lm.mu, not Lm.exact, a))
    coords = [(mu, a) for mu, _, a in sorted(coords)]
    if not coords:
        say("step 1: no coordinate with a finite local multiplicity")
        return None
    sparse_used = False
    if rows is None and sparse:
        target = {f: L.mu for f, L in LC.mu.items() if L is not None and sum(f) == 1}
        # a longer search when step 1's equations are large (5D seed 6: combinations of all 113 generators have
        # about 26,400 terms each and step 2 ran out of memory at order 36; combinations of the 15 sparsest, found
        # after 193 s, have 84 to 97 terms, and order 16 takes 34 s instead of 887 s)
        big = sum(map(len, eqs)) > 20000
        sub = _sparse_subset(list(gens), n, target, P1, say, seconds=900.0 if big else 20.0)
        if sub is not None and sum(map(len, sub)) < sum(map(len, eqs)):
            try:
                LC2 = P1.local_curve_equations(sub, n, kmax=40 if n <= 4 else 24, ideal=False)
                Lm = LC2.mu.get(tuple(int(i == coords[0][1]) for i in range(n)))
                if Lm is not None and Lm.mu == coords[0][0]:
                    LC = LC2
                    eqs = [P1.normalize(g, n) for g in LC.eqs]
                    coords = [(mu, b) for mu, _, b in sorted(
                        (L.mu, not L.exact, b) for b in range(n)
                        for L in [LC.mu.get(tuple(int(i == b) for i in range(n)))] if L is not None)]
                    say("step 1: using the sparse generators (%s terms; %s e = %d)"
                        % ([len(g) for g in eqs], "exact" if Lm.exact else "upper bound mod p of", coords[0][0]))
                    sparse_used = True
            except Exception as ex:
                say("step 1: sparse generators not used (%s)" % str(ex)[:80])
    gstr = _gens_singular(eqs)
    if os.environ.get("PS_ROUTE_DUMP"):          # for diagnosis: the curve germ handed to step 2
        with open(os.path.join(os.environ["PS_ROUTE_DUMP"], "germ_%d_%d.pkl" % (os.getpid(), int(time.time()))), "wb") as fh:
            pickle.dump({"n": n, "gens": list(gens), "eqs": eqs, "gstr": gstr, "coords": coords}, fh)
    tried = []
    # coordinates where step 1 found no finite e: step 2 does not try them (alone or together) as the parameter
    infinite = tuple(b for b in range(n) if LC.mu.get(tuple(int(i == b) for i in range(n))) is None)
    # step 2 chooses its parameter, linear form, rescaling and truncation order itself (and raises the order
    # until every root is isolated and step 3's Hensel orders are in reach); the candidates are written with
    # x_a = c t^L for the coordinate a with the least certified e, which vanishes on no branch (e finite)
    for e, a in coords[:1]:
        # the parameter's own axis on the curve (5D seed 6: the x4-axis, length 25 of e = 75): step 2 splits it
        # off (W = Y^m W_t) and step 4 counts the other branches against e - m
        # (only a non-reduced axis, m >= 2: a reduced one is a simple root of W, which step 2 separates as is)
        m_ax = _axis_length(list(gens), eqs, n, a, say) if n >= 4 else 0
        m_ax = m_ax if m_ax >= 2 else 0
        e = e - m_ax
        if m_ax and e == 0:
            halves = [RealHalfBranch(AxisBranch(n, a, m_ax), None, sg, "the x%d-axis, t %s 0" % (a + 1, ">" if sg == 1
                                                                                                else "<"))
                      for sg in (1, -1)]
            say("certified: the x%d-axis only (length %d = e)" % (a + 1, m_ax))
            return RouteResult(halves, {"eqs": LC.how, "exact_ideal": LC.exact_ideal, "tried": tried, "axis": m_ax})
        PC._STRIP_AXIS = m_ax
        try:
            res = _route_at(gens, n, rows, deadline, log, Ks, ells, procs, sparse, PC, PL, PCOMP, P1, LC, eqs, gstr,
                            infinite, e, a, m_ax, tried, say, t0)
        finally:
            PC._STRIP_AXIS = 0
            PC._PRIME_CACHE.clear()
        if res is not None:
            return res
    if sparse_used and (deadline is None or time.time() < deadline):
        # the sparse generators can cut out a larger (e.g. non-reduced) germ that step 2 cannot separate:
        # step 1's own combinations then
        say("sparse generators gave no certificate: step 1's combinations")
        return certified_branches(gens, n, rows=rows, deadline=deadline, log=log, Ks=Ks, ells=ells, procs=procs,
                                  sparse=False)
    return None


def _watch_parent(parent):
    """In the route's child (its own process group, for Singular and step 2's and 3's workers): when the
    parent is gone (killed by a caller's time limit, say), end the whole group, so nothing keeps running
    orphaned and taking the cores of later germs."""
    import threading

    def watch():
        while True:
            time.sleep(1.0)
            if os.getppid() != parent:
                try:
                    os.killpg(os.getpgid(0), signal.SIGKILL)
                except OSError:
                    os._exit(1)

    threading.Thread(target=watch, daemon=True).start()


def certified_branches_within(gens: Sequence[Poly], n: int, seconds: Optional[float], **kw) -> Optional[RouteResult]:
    """certified_branches in a child process (its own process group, with step 2's helper processes and
    Singular), stopped after ``seconds``: then None, and the caller goes on with its other routes.
    seconds None: no limit, in this process."""
    if seconds is None:
        return certified_branches(gens, n, **kw)
    if not available():
        return None
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    rd, wr = ctx.Pipe(duplex=False)

    parent = os.getpid()

    def child():
        os.setsid()
        _watch_parent(parent)
        try:
            res = certified_branches(gens, n, **kw)
            wr.send_bytes(pickle.dumps(res))
        except BaseException as ex:          # noqa: BLE001 - reported to the parent as "no result"
            try:
                wr.send_bytes(pickle.dumps(None))
            except BaseException:
                pass
        os._exit(0)

    p = ctx.Process(target=child)
    p.start()
    wr.close()
    out = None
    try:
        if rd.poll(seconds):
            try:
                out = pickle.loads(rd.recv_bytes())
            except (EOFError, pickle.UnpicklingError):
                out = None
    finally:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
        p.join(5)
        rd.close()
    return out


def _route_at(gens, n, rows, deadline, log, Ks, ells, procs, sparse, PC, PL, PCOMP, P1, LC, eqs, gstr, infinite, e, a,
              m_ax, tried, say, t0):
    """Steps 2 to 4 for the parameter x_a (the body of certified_branches' loop); e is the bound step 4 counts
    against (e minus the axis length m_ax when step 2 splits the axis off)."""
    for K in (Ks or (None,)):

        for ell in (ells or (None,)):
            if deadline is not None and time.time() > deadline:
                say("deadline")
                return None
            rec = {"a": a, "e": e, "K": K, "ell": ell}
            tried.append(rec)
            try:
                if K is None and ell is None:
                    cands, exps, data = PC.candidates(gstr, a_par=a if m_ax else None, a_out=a, n=n, procs=procs,
                                                      eqs=eqs, avoid=infinite)
                else:
                    cands, exps, data = PC.candidates(gstr, a, K, ell, a, n=n, procs=procs, eqs=eqs)
            except Exception as ex:
                PC._FREE_CACHE.clear()                  # step 2's cached normal-form structure
                rec["step2"] = "%s: %s" % (type(ex).__name__, str(ex)[:200])
                say("step 2 (x%d): %s" % (a + 1, rec["step2"]))
                continue
            PC._FREE_CACHE.clear()
            say("step 2 (x%d, order %s): %d candidates" % (a + 1, data.get("K"), len(cands)))
            if data.get("a") == a and data.get("lam") is None and data.get("mu") != e:
                rec["step2"] = "mu %s != e %d" % (data.get("mu"), e)
                say("step 2: " + rec["step2"])
                continue
            # one representative per orbit: y = + tau expansions (they meet every complex branch),
            # not the tau -> -tau copies, one embedding each
            reps = {}
            for c in cands:
                lab = c.get("label", "")
                if "tau<0" in lab or "(y = +1" not in lab:
                    continue
                k = _group_key(c)
                if k not in reps or (c.get("embedding") or [None])[0] == "real":
                    reps[k] = c
            branches, rejected, unc = [], 0, 0
            fields = {}
            cl = [_to_candidate(c, PL, fields) for c in reps.values()]
            for cand, out in zip(cl, _lift_all(eqs, cl, PL, procs)):
                if out == "not a branch":
                    rejected += 1
                    continue
                if out == "uncertified":
                    unc += 1
                    continue
                br = out
                br.K = cand.K               # the shared Field object (ps_lift.same_branch compares by identity)
                if any(PL.same_branch(o, br) for o in branches if o.K.mod == br.K.mod):
                    continue
                branches.append(br)
            rec.update(candidates=len(cands), orbits=len(reps), lifted=len(branches), rejected=rejected,
                       uncertified=unc)
            N = max([br.exact for br in branches] + [8])
            say("step 3: %d branches certified (%d not branches, %d not certified); precision %d"
                % (len(branches), rejected, unc, N))
            comp = None
            Ncap = 4 * N                    # br.exact grows as the branches are lifted further
            keep = list(range(len(branches)))
            dropped = 0
            for _ in range(6):
                try:
                    branches = _extend_all(branches, N, procs)
                    orbs = _orbits([branches[i] for i in keep], N, PL, PCOMP)
                    comp = PCOMP.check_completeness(orbs, e, eqs)
                    comp = _galois_disjoint(comp, orbs, e, PCOMP)
                except ValueError as ex:
                    rec["step4"] = str(ex)[:200]
                    comp = None
                    break
                if comp.status != "not_certified_distinct":
                    break
                if N < Ncap:
                    N *= 2
                    say("step 4: not yet certified distinct (%s); precision %d" % (comp.reason[:160], N))
                    continue
                # the same branch listed twice (e.g. one expansion over Q and one over a field with
                # roots of unity), or an orbit not in normal form: leave such orbits out.  This can
                # only lose completeness, never fake it: if the rest is certified distinct with sum
                # e, every branch left out (each certified a branch of V(g) by step 3) is one of them
                # (Lemma C: the distinct branches weigh at most e)
                out = set(comp.repeated_orbits) | {j for _, j in comp.clashing_pairs}
                if not out:
                    break
                keep = [k for i, k in enumerate(keep) if i not in out]
                dropped += len(out)
            rec["left_out_as_repeats"] = dropped
            if comp is None or not comp.complete:
                rec["step4"] = rec.get("step4") or (comp.reason[:200] if comp else "")
                say("step 4 (x%d, order %s): %s" % (a + 1, data.get("K"), rec["step4"]))
                if unc:
                    break           # candidates not certified at this truncation: a larger K, not another l
                continue
            halves = []
            if m_ax:
                branches = branches + [AxisBranch(n, a, m_ax)]
            for br in branches:
                roots = PCOMP.real_roots(list(br.K.mod)) if br.K.d > 1 else [None]
                for r in roots:
                    for s in (1, -1):
                        halves.append(RealHalfBranch(br, r, s, "%s%s, t %s 0" % (
                            br.label, "" if r is None else " at a real root", ">" if s == 1 else "<")))
            rec.update(complete=True, D=comp.D, real=len(halves), seconds=round(time.time() - t0, 2))
            say("certified: %d orbits, sum %d = e%s, %d real half-branches"
                % (len(branches) - (1 if m_ax else 0), comp.D, " - %d (the x%d-axis)" % (m_ax, a + 1) if m_ax else "", len(halves)))
            return RouteResult(halves, {"eqs": LC.how, "exact_ideal": LC.exact_ideal, "tried": tried, "axis": m_ax})
    return None
