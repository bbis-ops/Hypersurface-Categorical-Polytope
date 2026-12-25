"""Exact Theorem 3 data, (N1) and (N2), in any number of variables (see docs/RESEARCH_EXACT_N2.md).

Everything here is exact: integer and rational arithmetic, and sympy's exact algorithms over QQ
(factorization, resultants, discriminants, real-root isolation by intervals). No floating point.

Pipeline for a pair (D, R) of polynomials in n variables:

1. Weights. Every ray of the common refinement of the normal fans of N(D) and N(R) that lies in
   the open orthant is orthogonal to n-1 independent exponent differences of D or of R. All such
   (n-1)-subsets are crossed (generalized cross product); the strictly positive results form a
   finite superset of those rays. Extra weights are harmless: each is a genuine weight.
2. q_all = min r(u) over candidate weights u whose part R_u is positive somewhere (Lemma 4).
3. (N1): every compact face of N(D) is a face of some D_u; test each for a zero, smallest first.
4. (N2): for every candidate u with r(u) < min(q_all, 1), test every face of R_u for a zero,
   smallest first. (A face of R_u is R_w for w near u, where r(w) < min(q_all, 1) still holds;
   conversely every bad weight has such a u in the closure of its cone.)

Sign questions about one face part f on the open orthant:

- Reduce. f is supported on a k-dimensional lattice polytope; a monomial change of coordinates
  y_j = c^(b_j) maps (0,inf)^n onto (0,inf)^k and turns f into c^a * g(y), g a polynomial in k
  variables. Every sign question about f is the same question about g.
- "Positive somewhere" (POS). Decided by an open cylindrical decomposition with rational sample
  points only: project by leading coefficients, discriminants, resultants and the value at the
  boundary x = 0; lift by isolating positive roots exactly and taking a rational point in each gap.
  The positivity set is open, so if it is nonempty it meets an open cell, and the sign there is
  that of the cell's sample. A positive sample is an exact witness; finding none is a proof.
- "Has a zero" (ZERO), for f of one sign whose proper faces have no zero. Factor g over QQ. A
  factor that takes both signs has a zero (two rational witnesses, connectedness). A factor h of
  one sign, written so that h <= 0: with S the sum of h's monomials, h/S extends continuously to
  the compact toric closure of the orthant with boundary values h_F/S_F < 0 (the faces are zero
  free), so h has a zero iff h + eps*S is positive somewhere for every eps > 0, and has none iff it
  is nowhere positive for all small eps. Treat eps as the first variable of the same open
  decomposition: the truth of "positive somewhere" is constant for eps in (0, e1), e1 the least
  positive root of the eps-level projection, so one rational eps in that gap decides it exactly.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as Q
from functools import lru_cache, reduce

import sympy as sp

# ----------------------------------------------------------------- polynomials as dicts


def parse(expr: str, n: int) -> dict[tuple, Q]:
    gens = sp.symbols(f"c0:{n}")
    poly = sp.Poly(sp.sympify(expr, locals={f"c{i}": g for i, g in enumerate(gens)}), *gens)
    return {m: Q(int(c.p), int(c.q)) for m, c in poly.terms() if c != 0}


def to_text(f: dict[tuple, Q]) -> str:
    gens = sp.symbols(f"c0:{len(next(iter(f)))}")
    return str(sp.Add(*[sp.Rational(c.numerator, c.denominator) * sp.Mul(*[g ** e for g, e in zip(gens, m)])
                        for m, c in f.items()]))


def dot(w, m) -> int:
    return sum(a * b for a, b in zip(w, m))


def part(f: dict, w) -> tuple[int, dict]:
    o = min(dot(w, m) for m in f)
    return o, {m: c for m, c in f.items() if dot(w, m) == o}


def value(f: dict, x) -> Q:
    total = Q(0)
    for m, c in f.items():
        t = c
        for xi, e in zip(x, m):
            if e:
                t *= xi ** e
        total += t
    return total


# ----------------------------------------------------------------- exact linear algebra


def det(rows) -> Q:
    a = [[Q(x) for x in r] for r in rows]
    n, d = len(a), Q(1)
    for i in range(n):
        p = next((r for r in range(i, n) if a[r][i] != 0), None)
        if p is None:
            return Q(0)
        if p != i:
            a[i], a[p] = a[p], a[i]
            d = -d
        d *= a[i][i]
        for r in range(i + 1, n):
            f = a[r][i] / a[i][i]
            if f:
                a[r] = [x - f * y for x, y in zip(a[r], a[i])]
    return d


def cross(vectors) -> tuple:
    """Generalized cross product of n-1 vectors in R^n (orthogonal to all of them)."""
    n = len(vectors[0])
    return tuple(((-1) ** i) * det([v[:i] + v[i + 1:] for v in vectors]) for i in range(n))


def primitive(v) -> tuple:
    v = [Q(x) for x in v]
    den = reduce(lambda a, b: a * b // math.gcd(a, b), (x.denominator for x in v), 1)
    iv = [int(x * den) for x in v]
    g = reduce(math.gcd, (abs(x) for x in iv), 0)
    return tuple(x // g for x in iv) if g else tuple(iv)


def rank_basis(vectors):
    """A maximal linearly independent subset (greedy), with its pivot columns."""
    basis, rows, pivots = [], [], []
    for v in vectors:
        r = [Q(x) for x in v]
        for b, p in zip(rows, pivots):
            if r[p]:
                f = r[p] / b[p]
                r = [x - f * y for x, y in zip(r, b)]
        nz = next((i for i, x in enumerate(r) if x != 0), None)
        if nz is not None:
            basis.append(tuple(v))
            rows.append(r)
            pivots.append(nz)
    return basis, pivots


def solve(A, b):
    """Solve the square system A x = b exactly (A invertible)."""
    n = len(A)
    M = [[Q(x) for x in row] + [Q(y)] for row, y in zip(A, b)]
    for i in range(n):
        p = next(r for r in range(i, n) if M[r][i] != 0)
        M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i and M[r][i]:
                f = M[r][i] / M[i][i]
                M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]


# ----------------------------------------------------------------- faces of a lattice polytope


def affine_coordinates(points):
    """Injective affine coordinates on the affine hull: (dimension, projected points)."""
    p0 = points[0]
    diffs = [tuple(a - b for a, b in zip(p, p0)) for p in points[1:]]
    basis, _ = rank_basis(diffs)
    k = len(basis)
    if k == 0:
        return 0, [() for _ in points]
    for cols in itertools.combinations(range(len(p0)), k):
        if det([[b[c] for c in cols] for b in basis]) != 0:
            return k, [tuple(p[c] for c in cols) for p in points]
    raise AssertionError("no injective projection")


def faces(points) -> list[frozenset]:
    """Every nonempty face of conv(points), as the set of given points on it (exact)."""
    points = sorted(set(points))
    k, proj = affine_coordinates(points)
    whole = frozenset(points)
    if k == 0:
        return [whole]
    if k == 1:
        order = sorted(zip(proj, points))
        return [frozenset([order[0][1]]), frozenset([order[-1][1]]), whole]
    facets = set()
    for sub in itertools.combinations(range(len(points)), k):
        q0 = proj[sub[0]]
        vs = [tuple(a - b for a, b in zip(proj[i], q0)) for i in sub[1:]]
        nrm = cross(vs)
        if not any(nrm):
            continue
        c = dot(nrm, q0)
        vals = [dot(nrm, q) - c for q in proj]
        if all(v >= 0 for v in vals) or all(v <= 0 for v in vals):
            facets.add(frozenset(p for p, v in zip(points, vals) if v == 0))
    result = set(facets) | {whole}
    frontier = set(facets)
    while frontier:
        new = set()
        for a in frontier:
            for b in facets:
                c = a & b
                if c and c not in result:
                    new.add(c)
        result |= new
        frontier = new
    return sorted(result, key=lambda s: (len(s), sorted(s)))


# ----------------------------------------------------------------- reduction of a face part


def nullspace(rows, n):
    """A basis of {w in Q^n : <w, r> = 0 for every row r}."""
    basis, piv = rank_basis(rows)
    # reduced row echelon form
    M = [[Q(x) for x in r] for r in basis]
    pivots = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    out = []
    for fc in free:
        w = [Q(0)] * n
        w[fc] = Q(1)
        for i, pc in enumerate(pivots):
            w[pc] = -M[i][fc]
        out.append(w)
    return out


def _normalize(g: dict) -> dict:
    k = len(next(iter(g)))
    lows = [min(m[j] for m in g) for j in range(k)]
    g = {tuple(e - l for e, l in zip(m, lows)): c for m, c in g.items()}
    for j in range(k):
        gj = reduce(math.gcd, (m[j] for m in g), 0)
        if gj > 1:
            g = {m[:j] + (m[j] // gj,) + m[j + 1:]: c for m, c in g.items()}
    # drop variables that no longer occur
    keep = [j for j in range(k) if any(m[j] for m in g)]
    return {tuple(m[j] for j in keep): c for m, c in g.items()}


def reduce_part(f: dict):
    """(k, g): g a polynomial in k variables with the same signs and zeros on the open orthant.

    f is quasi-homogeneous for every weight in the space H orthogonal to its exponent
    differences (dimension n - k, k the dimension of its Newton polytope). For a set J of n - k
    coordinates on which H projects bijectively, the torus of H moves every point of the open
    orthant to one with c_J = 1, multiplying f by a positive number. So g = f(c_J = 1), with the
    exponents shifted and divided by their gcd, which keeps the original degrees low. J is chosen
    to minimize the total degree."""
    points = sorted(f)
    n = len(points[0])
    p0 = points[0]
    diffs = [tuple(a - b for a, b in zip(p, p0)) for p in points[1:]]
    basis, _ = rank_basis(diffs)
    k = len(basis)
    if k == 0:
        return 0, {(): f[p0]}
    H = nullspace(basis, n) if k < n else []
    best = None
    for J in itertools.combinations(range(n), n - k):
        if H and det([[h[j] for j in J] for h in H]) == 0:
            continue
        rest = [i for i in range(n) if i not in J]
        g = {}
        for m, c in f.items():
            key = tuple(m[i] for i in rest)
            assert key not in g, "setting c_J = 1 merged two monomials"
            g[key] = c
        g = _normalize(g)
        assert len(next(iter(g))) == k
        score = (max(sum(m) for m in g), sum(max(m[j] for m in g) for j in range(k)))
        if best is None or score < best[0]:
            best = (score, g)
    return k, best[1]


def order_for_cad(g: dict, k: int):
    """A variable order for projection: the variable of lowest degree is projected first."""
    degs = [max(m[j] for m in g) for j in range(k)]
    order = sorted(range(k), key=lambda j: (-degs[j], j))  # base first, projected-first last
    return {tuple(m[j] for j in order): c for m, c in g.items()}


# ----------------------------------------------------------------- open cylindrical decomposition


def simplest_between(a: Q, b: Q | None) -> Q:
    """The simplest rational (Stern-Brocot) in the open interval (a, b); b None means infinity."""
    if b is not None:
        assert a < b
        if a < 0 < b:
            return Q(0)
        if b <= 0:
            return -simplest_between(-b, -a)
    fl = a.numerator // a.denominator
    if b is None or Q(fl + 1) < b:
        return Q(fl + 1)
    lo = 1 / (b - fl)
    hi = None if a == fl else 1 / (a - fl)
    return fl + 1 / simplest_between(lo, hi)


def to_poly(f: dict, gens) -> sp.Poly:
    return sp.Poly.from_dict({m: sp.Rational(c.numerator, c.denominator) for m, c in f.items()}, *gens,
                             domain=sp.QQ)


def clean(polys, gens) -> list[sp.Poly]:
    """Irreducible factors over QQ, without constants and without pure monomials, deduplicated."""
    out = {}
    for f in polys:
        f = sp.Poly(f, *gens, domain=sp.QQ)
        if f.is_zero:
            raise ValueError("zero polynomial in a projection")
        _, facs = f.factor_list()
        for h, _ in facs:
            h = sp.Poly(h, *gens, domain=sp.QQ)
            if h.total_degree() == 0 or len(h.terms()) == 1:
                continue
            h = h.monic() if h.LC() != 0 else h
            # normalize the sign of the leading coefficient
            out[h.as_expr()] = h
    return list(out.values())


def _R(x: Q):
    return sp.Rational(x.numerator, x.denominator)


def _F(x) -> Q:
    return Q(int(x.p), int(x.q))


def _refine(p: sp.Poly, a: Q, b: Q) -> tuple[Q, Q]:
    if a == b:
        return a, b
    a2, b2 = p.refine_root(_R(a), _R(b), eps=_R((b - a) / 4))
    return _F(a2), _F(b2)


def positive_root_intervals(p: sp.Poly) -> list[tuple[Q, Q]]:
    """Disjoint isolating intervals [a, b] with 0 < a <= b < next a, for the positive real roots
    of a squarefree univariate polynomial with p(0) != 0; a == b marks an exact rational root."""
    if p.degree() <= 0:
        return []
    assert p.eval(0) != 0, "a root at 0 must be removed first"
    ivs = []
    for (a, b), _ in p.intervals():
        a, b = _F(a), _F(b)
        while a <= 0 <= b and a != b:
            a, b = _refine(p, a, b)
        if a > 0:
            ivs.append((a, b))
    ivs.sort()
    i = 0
    while i < len(ivs) - 1:
        (a1, b1), (a2, b2) = ivs[i], ivs[i + 1]
        if b1 >= a2:
            ivs[i], ivs[i + 1] = _refine(p, a1, b1), _refine(p, a2, b2)
            i = max(i - 1, 0)
            continue
        i += 1
    return ivs


def gap_points(polys: list[sp.Poly], first_only=False) -> list[Q]:
    """A rational point in every open interval of (0, inf) cut out by the positive roots."""
    if not polys:
        return [Q(1)]
    prod = reduce(lambda a, b: a * b, polys)
    ivs = positive_root_intervals(sp.Poly(prod, domain=sp.QQ))
    if not ivs:
        return [Q(1)]
    pts = [simplest_between(Q(0), ivs[0][0])]
    if first_only:
        return pts
    for (a1, b1), (a2, b2) in zip(ivs, ivs[1:]):
        pts.append(simplest_between(b1, a2))
    b = ivs[-1][1]
    pts.append(Q(math.floor(b) + 1))
    return pts


class OpenCAD:
    """Rational sample points in every open cell of a cylindrical decomposition of (0,inf)^k
    adapted to a list of polynomials. gens[0] is the base (last projected) variable."""

    def __init__(self, polys, gens):
        self.gens = list(gens)
        self.levels = [None] * len(gens)  # levels[j]: irreducible polys in gens[:j+1]
        top = clean(polys, gens)
        self.levels[-1] = top
        for j in range(len(gens) - 1, 0, -1):
            self.levels[j - 1] = self._project(self.levels[j], gens[:j + 1])
        self.projection_sizes = [len(l) for l in self.levels]
        self.projection_degrees = [max((p.total_degree() for p in l), default=0) for l in self.levels]

    @staticmethod
    def _project(polys, gens):
        x, low = gens[-1], gens[:-1]
        out = []
        withx = [p for p in polys if p.degree(x) > 0]
        for p in polys:
            if p.degree(x) == 0:
                out.append(sp.Poly(p.as_expr(), *low, domain=sp.QQ))
                continue
            d = p.degree(x)
            lc = sp.Poly(p.as_expr(), x).LC()
            out.append(sp.Poly(lc, *low, domain=sp.QQ))
            if d >= 2:
                out.append(sp.Poly(sp.discriminant(p.as_expr(), x), *low, domain=sp.QQ))
            out.append(sp.Poly(p.as_expr().subs(x, 0), *low, domain=sp.QQ))
        for p, q in itertools.combinations(withx, 2):
            out.append(sp.Poly(sp.resultant(p.as_expr(), q.as_expr(), x), *low, domain=sp.QQ))
        out = [o for o in out if not o.is_zero]
        return clean(out, low)

    def samples(self, first_only=False):
        yield from self._samples(0, (), first_only)

    def _samples(self, j, prefix, first_only):
        polys = self.levels[j]
        x = self.gens[j]
        if prefix:
            sub = dict(zip(self.gens[:j], [sp.Rational(v.numerator, v.denominator) for v in prefix]))
            univ = []
            for p in polys:
                if p.degree(x) > 0:
                    u = sp.Poly(p.as_expr().subs(sub), x, domain=sp.QQ)
                    if u.degree() > 0:
                        univ.append(u)
        else:
            univ = [sp.Poly(p.as_expr(), x, domain=sp.QQ) for p in polys]
            univ = [u for u in univ if u.degree() > 0]
        pts = gap_points(univ, first_only=(first_only and j == 0))
        for t in pts:
            point = prefix + (t,)
            if j == len(self.gens) - 1:
                yield point
            else:
                yield from self._samples(j + 1, point, first_only)


# ----------------------------------------------------------------- sign questions


# FAST = False switches off every shortcut that is not a full decision (positive vertex, the rational
# grid, rational zeros, the Polya certificate), so that each answer comes from the open
# decomposition alone. Used to cross-check the shortcuts against the complete method.
FAST = True

GRID = [Q(1), Q(2), Q(1, 2), Q(3), Q(1, 3), Q(3, 2), Q(2, 3), Q(5), Q(1, 5)]


def _grid(k, limit=4000):
    for i, x in enumerate(itertools.product(GRID, repeat=k)):
        if i >= limit:
            return
        yield x


def pos(g: dict, k: int, stats=None) -> tuple[bool, object]:
    """Is g positive somewhere on (0,inf)^k? Exact. Returns (answer, witness or reason)."""
    cs = list(g.values())
    if all(c <= 0 for c in cs):
        return False, "all coefficients <= 0"
    if all(c >= 0 for c in cs):
        return True, "all coefficients >= 0"
    if k == 0:
        return cs[0] > 0, "constant"
    for v in (faces(list(g)) if FAST else []):
        if len(v) == 1:
            (m,) = v
            if g[m] > 0 and _is_vertex(m, list(g)):
                return True, ("positive vertex", m)
        else:
            break
    for x in (_grid(k, 600) if FAST else []):
        if value(g, x) > 0:
            return True, ("rational point", x)
    g = order_for_cad(g, k)
    gens = sp.symbols(f"y0:{k}")
    cad = OpenCAD([to_poly(g, gens)], gens)
    count = 0
    for x in cad.samples():
        count += 1
        if value(g, x) > 0:
            if stats is not None:
                stats["cad_pos_samples"] = stats.get("cad_pos_samples", 0) + count
            return True, ("open-cell sample", x)
    if stats is not None:
        stats["cad_pos_samples"] = stats.get("cad_pos_samples", 0) + count
    return False, ("open CAD", count, cad.projection_sizes, cad.projection_degrees)


def _is_vertex(m, pts) -> bool:
    fs = faces(pts)
    return frozenset([m]) in fs


def zero_one_sign(h: dict, k: int, stats=None) -> tuple[bool, object]:
    """h <= 0 on (0,inf)^k (checked by the caller) and every proper face of h has no zero there.
    Does h vanish somewhere on the open orthant? Exact."""
    cs = list(h.values())
    if all(c < 0 for c in cs):
        return False, "all coefficients < 0"
    if k == 0:
        return False, "monomial"
    for x in (_grid(k, 600) if FAST else []):
        if value(h, x) == 0:
            return True, ("rational zero", x)
    gens = sp.symbols(f"y0:{k}")
    H = to_poly(h, gens)
    _, facs = H.factor_list()
    reasons = []
    for fac, _ in facs:
        fac = sp.Poly(fac, *gens, domain=sp.QQ)
        if fac.total_degree() == 0 or len(fac.terms()) == 1:
            continue
        fd = {m: Q(int(c.p), int(c.q)) for m, c in fac.terms()}
        pp, wp = pos(fd, k, stats)
        pn, wn = pos({m: -c for m, c in fd.items()}, k, stats)
        if pp and pn:
            return True, ("factor changes sign", str(fac.as_expr()), wp, wn)
        sign = -1 if pp else 1  # write the factor as <= 0
        f1 = {m: sign * c for m, c in fd.items()}
        z, why = _eps_test(f1, k, stats)
        reasons.append((str(fac.as_expr()), why))
        if z:
            return True, ("factor vanishes", str(fac.as_expr()), why)
    return False, ("no factor vanishes", reasons)


def polya(f: dict, k: int, top: int = 8):
    """Smallest N <= top with f*(1 + y_1 + ... + y_k)^N free of positive coefficients, or None.
    Such an N proves f < 0 on the open orthant (exact; a sufficient test only)."""
    gens = sp.symbols(f"y0:{k}")
    F = to_poly(f, gens)
    M = sp.Poly(1 + sum(gens), *gens, domain=sp.QQ)
    P = F
    for N in range(top + 1):
        if all(c <= 0 for c in P.coeffs()):
            return N
        P = P * M
    return None


def _eps_test(f: dict, k: int, stats=None) -> tuple[bool, object]:
    """f <= 0 on the open orthant, every proper face zero-free. Zero iff f + eps*S > 0 somewhere
    for eps in the first gap (0, e1) of the eps-level projection."""
    if all(c < 0 for c in f.values()):
        return False, "all coefficients < 0"
    if k == 1:
        # one variable: a one-signed squarefree factor has no positive root (simple roots change sign)
        gens = sp.symbols("y0:1")
        p = to_poly(f, gens)
        sq = sp.Poly(sp.sqf_part(p.as_expr()), *gens, domain=sp.QQ)
        ivs = positive_root_intervals(sq)
        return bool(ivs), ("one variable", len(ivs))
    cert = polya(f, k) if FAST else None
    if cert is not None:
        return False, ("Polya certificate: f*(1+sum y)^N has no positive coefficient", cert)
    f = order_for_cad(f, k)
    eps = sp.Symbol("eps")
    gens = sp.symbols(f"y0:{k}")
    P = to_poly(f, gens).as_expr() + eps * sum(sp.Mul(*[g ** e for g, e in zip(gens, m)]) for m in f)
    allg = [eps] + list(gens)
    Pd = {m: Q(int(c.p), int(c.q)) for m, c in sp.Poly(P, *allg, domain=sp.QQ).terms()}
    cad = OpenCAD([sp.Poly(P, *allg, domain=sp.QQ)], allg)
    count = 0
    e_star = None
    for x in cad.samples(first_only=True):
        count += 1
        e_star = x[0]
        if value(Pd, x) > 0:
            if stats is not None:
                stats["cad_eps_samples"] = stats.get("cad_eps_samples", 0) + count
            return True, ("eps-shift positive", x, cad.projection_sizes, cad.projection_degrees)
    if stats is not None:
        stats["cad_eps_samples"] = stats.get("cad_eps_samples", 0) + count
    return False, ("eps-shift nowhere positive", str(e_star), count, cad.projection_sizes, cad.projection_degrees)


def classify(f: dict, stats=None, need_zero=True, _memo=None):
    """Sign class of a face part on the open orthant: dict(pos=, neg=, zero=, k=, why_*=).

    zero is decided exactly when f takes both signs, or when every proper face of f is zero free
    (checked here, recursively). If a proper face vanishes, zero is None: Theorem 3 never needs it,
    because that face already decides (N1) or (N2)."""
    _memo = {} if _memo is None else _memo
    key = frozenset(f.items())
    if key in _memo:
        return _memo[key]
    k, g = reduce_part(f)
    p, wp = pos(g, k, stats)
    n, wn = pos({m: -c for m, c in g.items()}, k, stats)
    out = {"k": k, "pos": p, "neg": n, "why_pos": wp, "why_neg": wn}
    if p and n:
        out["zero"], out["why_zero"] = True, "takes both signs"
    elif not need_zero:
        out["zero"], out["why_zero"] = None, "not needed"
    else:
        bad = None
        for F in faces(list(f)):
            if len(F) < len(f) and len(F) > 1:
                c = classify({m: f[m] for m in F}, stats, True, _memo)
                if c["zero"] is not False:
                    bad = F
                    break
        if bad is not None:
            out["zero"], out["why_zero"] = None, ("a proper face vanishes or is undecided", sorted(bad))
        elif p:
            out["zero"], out["why_zero"] = zero_one_sign({m: -c for m, c in g.items()}, k, stats)
        else:
            out["zero"], out["why_zero"] = zero_one_sign(g, k, stats)
    _memo[key] = out
    return out


# ----------------------------------------------------------------- Theorem 3, exactly, any n


def candidate_weights(D: dict, R: dict) -> set[tuple]:
    n = len(next(iter(D)))
    dirs = set()
    for f in (D, R):
        for p, q in itertools.combinations(sorted(f), 2):
            v = primitive(tuple(a - b for a, b in zip(p, q)))
            if v < tuple(-x for x in v):
                v = tuple(-x for x in v)
            dirs.add(v)
    dirs = sorted(dirs)
    out = set()
    if n == 1:
        return {(1,)}
    for sub in itertools.combinations(dirs, n - 1):
        w = cross([list(v) for v in sub])
        if not any(w):
            continue
        if all(x <= 0 for x in w):
            w = tuple(-x for x in w)
        if all(x > 0 for x in w):
            out.add(primitive(w))
    return out


def theorem3(D: dict, R: dict, verbose=False) -> dict:
    """Exact Theorem 3 data: q_all, (N1), (N2) and the status, with the deciding certificates."""
    n = len(next(iter(D)))
    assert R, "Theorem 3 assumes R is not identically zero"
    for i in range(n):
        assert any(m[i] and sum(m) == m[i] for m in D), "the base needs a pure power of every coordinate"
    stats = {}
    memo = {}
    W = sorted(candidate_weights(D, R))
    rows = []
    cache_pos = {}
    for u in W:
        (od, dp), (orr, rp) = part(D, u), part(R, u)
        key = frozenset(rp.items())
        if key not in cache_pos:
            k, g = reduce_part(rp)
            cache_pos[key] = pos(g, k, stats)
        rows.append({"u": u, "r": Q(orr, od), "D_u": dp, "R_u": rp, "R_pos": cache_pos[key]})
    quals = [row for row in rows if row["R_pos"][0]]
    q_all = min((row["r"] for row in quals), default=None)
    q_weight = min(quals, key=lambda row: (row["r"], row["u"]))["u"] if quals else None
    out = {"n": n, "candidates": len(W), "q_all": q_all, "q_weight": q_weight, "stats": stats}

    # (N1): faces of every D_u, smallest first, stop at the first zero
    seen = {}
    n1, n1_witness = True, None
    dfaces = set()
    for row in rows:
        for F in faces(list(row["D_u"])):
            dfaces.add(F)
    for F in sorted(dfaces, key=lambda s: (len(s), sorted(s))):
        fp = {m: D[m] for m in F}
        key = frozenset(fp.items())
        if key in seen:
            continue
        c = classify(fp, stats, True, memo)
        seen[key] = c
        assert not c["neg"], "a face part of D took a negative value"
        if c["zero"]:
            n1, n1_witness = False, (to_text(fp), c["why_zero"])
            break
    out["N1"], out["N1_witness"], out["D_faces_tested"] = n1, n1_witness, len(seen)

    # (N2): faces of R_u for every candidate with r(u) < cut, smallest first
    cut = Q(1) if q_all is None else min(q_all, Q(1))
    low = [row for row in rows if row["r"] < cut]
    rfaces = set()
    for row in low:
        for F in faces(list(row["R_u"])):
            rfaces.add(F)
    seenR = {}
    n2, n2_witness = True, None
    for F in sorted(rfaces, key=lambda s: (len(s), sorted(s))):
        fp = {m: R[m] for m in F}
        key = frozenset(fp.items())
        if key in seenR:
            continue
        c = classify(fp, stats, True, memo)
        seenR[key] = c
        assert not c["pos"], "a face part of R below q_all was positive somewhere: q_all is wrong"
        if c["zero"]:
            n2, n2_witness = False, (to_text(fp), c["why_zero"])
            break
    out["N2"], out["N2_witness"], out["R_faces_tested"] = n2, n2_witness, len(seenR)
    out["low_weights"] = len(low)
    if not n1:
        status = "base"
    elif not n2:
        status = "unresolved"
    elif q_all is not None and q_all < 1:
        status = "law"
    else:
        status = "zero"
    out["status"] = status
    out["gamma"] = (1 / (1 - q_all)) if status == "law" else None
    if verbose:
        out["rows"] = rows
    return out
