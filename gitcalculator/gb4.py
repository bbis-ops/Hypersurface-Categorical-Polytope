"""An exact Groebner-basis kernel for the 4-variable engine (gitcalculator/polar4d.py).

Groebner bases come from python-flint (fmpz_mpoly_vec.buchberger_naive, degree reverse lexicographic order, in
the original coordinates, where the polar systems of the engine are sparse and their bases are cheap), with
limits so that a hard basis gives up instead of running on.  Everything else is exact linear algebra on normal
forms:

* the dimension of V(I) from the leading monomials of a basis;
* a polynomial h(u, v) in I for two generic linear forms u, v (so V(h) contains the projection of V(I)), found
  as a linear dependency among the normal forms of the monomials u^i v^j of degree <= d, d = 1, 2, ...;
* for a third linear form w, relations A(u, v) w - B(u, v) in I, the same way.

Each polynomial found is certified exactly: its normal form is zero, so it lies in I.  Normal forms are
taken with flint's reduction (exact, over Z) and a marker variable t that is not in any leading monomial:
reducing m + t gives c (NF(m) + t) for an unknown c > 0, and the coefficient of t returns c, so NF(m) is
exact over Q.
"""

from __future__ import annotations

import itertools
import random
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import flint

NAMES = ("x1", "x2", "x3", "x4", "tmark")
CTX = flint.fmpz_mpoly_ctx.get(NAMES, "degrevlex")
X = CTX.gens()[:4]
TM = CTX.gens()[4]
LIMITS = (400, 20000, 4096)        # basis length, polynomial length, coefficient bits
LIMITS_WIDE = (4000, 200000, 20000)  # a second try when the first limits stop the basis
NF_MAX_TERMS = 3000                # normal forms larger than this end the kernel's attempt (a cost cap)
NF_MAX_BITS = 1500


class GBFail(Exception):
    """The basis or a linear-algebra step went over its limits (a cost cap, never a verdict)."""


# ---------------------------------------------------------------- conversion

def from_pari(f, pari, xs):
    """A PARI polynomial in x1..x4 with rational coefficients as a primitive fmpz_mpoly (scaled by a positive
    rational, which does not change its zero set or the ideal it generates)."""
    f = pari.simplify(f)
    if f == 0:
        return CTX.from_dict({})
    den = pari.denominator(pari.content(f)) if str(pari.type(f)) == "t_POL" else pari.denominator(f)
    f = f * den
    d = {}

    def rec(q, k, exps):
        q = pari.simplify(q)
        if k == 4:
            if q != 0:
                d[tuple(exps) + (0,)] = int(q)
            return
        v = xs[k]
        if str(pari.type(q)) != "t_POL":
            rec(q, k + 1, exps + [0])
            return
        for e in range(int(pari.poldegree(q, v)) + 1):
            c = pari.polcoef(q, e, v)
            if c != 0:
                rec(c, k + 1, exps + [e])
    rec(f, 0, [])
    return CTX.from_dict(d)


def to_pari(g, pari, xs):
    out = pari(0)
    for mon, c in g.to_dict().items():
        term = pari(int(c))
        for k in range(4):
            if mon[k]:
                term *= xs[k] ** mon[k]
        out += term
    return out


def linear_form(cs):
    return sum((int(c) * X[k] for k, c in enumerate(cs) if c != 0), CTX.from_dict({}))


# ---------------------------------------------------------------- bases

def basis(polys: Sequence) -> "flint.fmpz_mpoly_vec":
    vec = flint.fmpz_mpoly_vec([p for p in polys if not p.is_zero()], CTX)
    if len(vec) == 0:
        raise GBFail("no equations")
    for lim in (LIMITS, LIMITS_WIDE):
        G, ok = vec.buchberger_naive(limits=lim)
        if ok:
            break
    if not ok:
        raise GBFail("Groebner basis over its limits")
    return G.autoreduction()


def leading_monomials(G) -> List[Tuple[int, ...]]:
    out = []
    for g in G:
        mons = list(g.monoms())
        out.append(tuple(mons[0][:4]))       # monoms() lists terms in decreasing order of the ordering
    return out


def dimension(G) -> int:
    """dim V(I) for I = (G), G a Groebner basis: the largest set S of variables such that no leading monomial
    uses only variables of S (-1 for the unit ideal)."""
    lms = leading_monomials(G)
    if any(sum(m) == 0 for m in lms):
        return -1
    best = 0
    for r in range(4, 0, -1):
        for S in itertools.combinations(range(4), r):
            if not any(all(m[k] == 0 or k in S for k in range(4)) for m in lms):
                return r
    return best


def curve_degree(G) -> int:
    """For a basis G of an ideal with dim V(I) = 1: the number of standard monomials of each large degree D
    (the leading coefficient of the Hilbert polynomial), i.e. the degree of V(I) counted with multiplicity,
    components at infinity included.  An upper bound for the degree of a generic plane projection."""
    lms = leading_monomials(G)
    top = max((sum(m) for m in lms), default=0)
    D = 4 * top + 8

    def count(D):
        n = 0
        for a in range(D + 1):
            for b in range(D + 1 - a):
                for c in range(D + 1 - a - b):
                    m = (a, b, c, D - a - b - c)
                    if not any(all(m[k] >= l[k] for k in range(4)) for l in lms):
                        n += 1
        return n
    return count(D)


def normal_form(f, G) -> Dict[Tuple[int, ...], Fraction]:
    """NF(f) w.r.t. the basis G, exactly over Q, as {monomial: coefficient}."""
    if f.is_zero():
        return {}
    r = (f + TM).reduction_primitive_part(G)
    d = r.to_dict()
    key = (0, 0, 0, 0, 1)
    c = d.pop(key, None)
    if c is None or c == 0:
        raise GBFail("marker lost in a reduction")
    c = Fraction(int(c))
    return {m[:4]: Fraction(int(v)) / c for m, v in d.items() if v != 0}


def in_ideal(f, G) -> bool:
    return f.is_zero() or f.reduction_primitive_part(G).is_zero()


# ---------------------------------------------------------------- linear algebra on normal forms

def _primes_from(start, k):
    out, q = [], start | 1
    while len(out) < k:
        if flint.fmpz(q).is_prime():
            out.append(q)
        q += 2
    return out


PRIMES = _primes_from(2 ** 62 + 1, 8)


def _next_primes():
    for p in PRIMES:
        yield p
    q = PRIMES[-1] + 2
    while True:
        if flint.fmpz(q).is_prime():
            yield q
        q += 2


def _ratrec(a, m):
    """Rational reconstruction of a mod m (|num|, den <= sqrt(m/2)), or None."""
    a %= m
    r0, r1, s0, s1 = m, a, 0, 1
    bound = __import__("math").isqrt(m // 2)
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1)


def _kernel(vectors: List[Dict], ncap=4000, max_primes=24):
    """A basis (in reduced echelon form) of the rational vectors c with sum c_i vectors_i = 0, by nullspaces
    modulo primes, Chinese remaindering and rational reconstruction; every vector returned is checked exactly
    (the relation holds over Q), so a bad prime or a wrong reconstruction can only cost time."""
    cols = {}
    for v in vectors:
        for m in v:
            if m not in cols:
                cols[m] = len(cols)
    if len(cols) > ncap:
        raise GBFail("normal forms too large for the linear algebra (%d monomials)" % len(cols))
    n = len(vectors)
    if n == 0:
        return []
    import math
    rows = max(len(cols), 1)
    Z = [[0] * n for _ in range(rows)]
    scales = []
    for jj, v in enumerate(vectors):
        den = 1
        for c in v.values():
            den = den * c.denominator // math.gcd(den, c.denominator)
        scales.append(den)
        for m, c in v.items():
            Z[cols[m]][jj] = int(c * den)
    best = None              # (nullity, pivots, list of residue matrices, primes)
    acc = []
    for k, p in enumerate(_next_primes()):
        if k >= max_primes:
            break
        Mp = flint.nmod_mat(rows, n, [z % p for row in Z for z in row], p)
        X, nul = Mp.nullspace()
        if nul == 0:
            return []
        B = flint.nmod_mat(nul, n, [int(X[r, c]) for c in range(nul) for r in range(n)], p)
        R, rk = B.rref()
        piv = []
        for r in range(rk):
            piv.append(next(c for c in range(n) if int(R[r, c]) != 0))
        key = (rk, tuple(piv))
        if best is None or rk < best[0]:
            best = (rk, tuple(piv))
            acc = []
        if key != best:
            continue
        acc.append((p, [[int(R[r, c]) for c in range(n)] for r in range(rk)]))
        # CRT the accumulated residues and try to reconstruct
        modulus = 1
        vals = None
        for (pp, mat) in acc:
            if vals is None:
                vals, modulus = [row[:] for row in mat], pp
                continue
            inv = pow(modulus, -1, pp)
            for r in range(len(vals)):
                for c in range(n):
                    a, b = vals[r][c], mat[r][c]
                    t = ((b - a) * inv) % pp
                    vals[r][c] = a + modulus * t
            modulus *= pp
        cand = []
        ok = True
        for r in range(len(vals)):
            vec = []
            for c in range(n):
                q = _ratrec(vals[r][c], modulus)
                if q is None:
                    ok = False
                    break
                vec.append(q * scales[c])      # a kernel vector of the scaled columns, back to the vectors
            if not ok:
                break
            cand.append(vec)
        if not ok:
            continue
        # exact check of every candidate
        good = True
        for vec in cand:
            tot = {}
            for jj, cj in enumerate(vec):
                if cj:
                    for m, c in vectors[jj].items():
                        tot[m] = tot.get(m, 0) + cj * c
            if any(x != 0 for x in tot.values()):
                good = False
                break
        if good:
            return cand
    raise GBFail("modular linear algebra did not converge")


def _nullity_mod(vectors: List[Dict], p=PRIMES[0]) -> int:
    """The number of independent dependencies among rational vectors, modulo one prime: a quick test (a bad
    prime can only make it larger) before the full reconstruction of _kernel."""
    cols = {}
    for v in vectors:
        for m in v:
            if m not in cols:
                cols[m] = len(cols)
    n = len(vectors)
    rows = max(len(cols), 1)
    ent = [0] * (rows * n)
    for jj, v in enumerate(vectors):
        for m, c in v.items():
            ent[cols[m] * n + jj] = c.numerator % p * pow(c.denominator % p, -1, p) % p
    return n - flint.nmod_mat(rows, n, ent, p).rank()


def _residues(P, key, p):
    """NF(u^i v^j [y]) of the projection P modulo p, as {monomial: residue}, cached on P."""
    cache = P.__dict__.setdefault("_res", {})
    k = (key, p)
    if k not in cache:
        v = P.nf_monomial(*key)
        cache[k] = {m: c.numerator % p * pow(c.denominator % p, -1, p) % p for m, c in v.items()}
    return cache[k]


def _nullity_at(P, d, p=None):
    """The number of dependencies modulo p among NF(u^i v^j), i + j <= d (a bad p can only enlarge it)."""
    p = PRIMES[0] if p is None else p
    rows = [_residues(P, (i, j), p) for (i, j) in monomials_uv(d)]
    cols = {}
    for v in rows:
        for m in v:
            if m not in cols:
                cols[m] = len(cols)
    n = len(rows)
    nr = max(len(cols), 1)
    ent = [0] * (nr * n)
    for jj, v in enumerate(rows):
        for m, c in v.items():
            ent[cols[m] * n + jj] = c
    return n - flint.nmod_mat(nr, n, ent, p).rank()


def least_eliminant_degree(P, dmax, step=None):
    """The least d <= dmax with a dependency modulo a prime among NF(u^i v^j), i + j <= d, or None: the
    degrees are tried in steps of about dmax / 8, then bisected (a dependency at d persists at every larger
    degree), so the normal forms are computed at most one step past the answer."""
    if step is None:
        step = max(1, dmax // 8)
    lo, d = 0, min(step, dmax)
    while _nullity_at(P, d) == 0:
        if d >= dmax:
            return None
        lo, d = d, min(d + step, dmax)
    hi = d
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _nullity_at(P, mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def monomials_uv(d):
    return [(i, e - i) for e in range(d + 1) for i in range(e, -1, -1)]


def _nf_scaled(p, G):
    """NF(p) = P / c exactly: (P, c) with P an fmpz_mpoly free of the marker and c a positive integer."""
    if p.is_zero():
        return p, 1
    if len(p) > NF_MAX_TERMS or max(abs(int(c)).bit_length() for c in p.coeffs()) > NF_MAX_BITS:
        raise GBFail("a normal form grew over its limits (%d terms)" % len(p))
    r = (p + TM).reduction_primitive_part(G)
    d = r.to_dict()
    c = d.pop((0, 0, 0, 0, 1), None)
    if c is None or c == 0:
        raise GBFail("marker lost in a reduction")
    c = int(c)
    if c < 0:
        d = {m: -v for m, v in d.items()}
        c = -c
    return CTX.from_dict(d), c


class Projection:
    """A generic linear change of coordinates y = M x with y = (u, v, w, z), and the normal forms of the
    monomials u^i v^j (and u^i v^j w, u^i v^j z), each computed from the previous one:
    NF(u m) = NF(u NF(m)), so every reduction starts from a polynomial already in normal form."""

    def __init__(self, G, M):
        self.G = G
        self.M = M
        self.u, self.v, self.w, self.z = (linear_form(row) for row in M)
        self._nf = {}

    def _scaled(self, i, j, extra=None):
        key = (i, j, extra)
        if key in self._nf:
            return self._nf[key]
        if extra is not None:
            P, c = self._scaled(i, j)
            Q, c2 = _nf_scaled(P * (self.w if extra == "w" else self.z), self.G)
            out = (Q, c * c2)
        elif i == 0 and j == 0:
            out = _nf_scaled(CTX.from_dict({(0, 0, 0, 0, 0): 1}), self.G)
        elif i > 0:
            P, c = self._scaled(i - 1, j)
            Q, c2 = _nf_scaled(P * self.u, self.G)
            out = (Q, c * c2)
        else:
            P, c = self._scaled(i, j - 1)
            Q, c2 = _nf_scaled(P * self.v, self.G)
            out = (Q, c * c2)
        # keep the integers small: divide P and c by their common content
        P, c = out
        g = abs(int(P.content())) if not P.is_zero() else c
        import math
        g = math.gcd(g, c)
        if g > 1:
            P = CTX.from_dict({m: int(v) // g for m, v in P.to_dict().items()})
            c //= g
        self._nf[key] = (P, c)
        return self._nf[key]

    def nf_monomial(self, i, j, extra=None):
        P, c = self._scaled(i, j, extra)
        return {m[:4]: Fraction(int(v), c) for m, v in P.to_dict().items() if v != 0}


def eliminant(P: Projection, dmax=40):
    """A nonzero h(u, v) in I of least degree (as {(i, j): coefficient}), or GBFail."""
    start = least_eliminant_degree(P, dmax)
    if start is None:
        raise GBFail("no eliminant up to degree %d" % dmax)
    for d in range(start, dmax + 1):
        mons = monomials_uv(d)
        vecs = [P.nf_monomial(i, j) for (i, j) in mons]
        if d > start and _nullity_at(P, d) == 0:
            continue
        ker = _kernel(vecs)
        if ker:
            # every kernel vector is an element of I; take the one of least degree support (first) and
            # certify it
            for vec in ker:
                h = {mons[k]: vec[k] for k in range(len(mons)) if vec[k] != 0}
                return h
    raise GBFail("no eliminant up to degree %d" % dmax)


def lift_relations(P: Projection, which: str, emax=40):
    """Relations A(u, v) * which - B(u, v) in I, from the least degree e that has any; returns a list of
    (A, B) dicts, each certified to lie in I by the caller."""
    for e in range(0, emax + 1):
        monsA = monomials_uv(e)
        monsB = monomials_uv(e + 1)
        vecs = [P.nf_monomial(i, j, which) for (i, j) in monsA] + [P.nf_monomial(i, j) for (i, j) in monsB]
        ker = _kernel(vecs)
        rels = []
        for vec in ker:
            A = {monsA[k]: vec[k] for k in range(len(monsA)) if vec[k] != 0}
            B = {monsB[k]: -vec[len(monsA) + k] for k in range(len(monsB)) if vec[len(monsA) + k] != 0}
            if A:
                rels.append((A, B))
        if rels:
            yield e, rels
    return
