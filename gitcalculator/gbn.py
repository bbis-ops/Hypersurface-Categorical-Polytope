"""The Groebner kernel of gb4.py in any number of variables (for gitcalculator/polar5d.py).

Same method: a degree reverse lexicographic basis in the original coordinates (python-flint, with limits), the
dimension from its leading monomials, and, for a set of dimension <= 1, an eliminant h(u, v) and relations
A(u, v) y_k - B(u, v) for the other coordinates y_k of a generic linear change y = M x, found by exact linear
algebra on normal forms (modular, every vector checked over Q) and certified by reduction to 0.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple

import flint

from .gb4 import GBFail, LIMITS, LIMITS_WIDE, NF_MAX_BITS, NF_MAX_TERMS, _kernel, _nullity_mod, _nullity_at, least_eliminant_degree, monomials_uv


class Ring:
    def __init__(self, n: int):
        self.n = n
        names = tuple("x%d" % (k + 1) for k in range(n)) + ("tmark",)
        self.ctx = flint.fmpz_mpoly_ctx.get(names, "degrevlex")
        gens = self.ctx.gens()
        self.X, self.TM = gens[:n], gens[n]
        self.one_key = (0,) * (n + 1)
        self.mark_key = (0,) * n + (1,)

    def zero(self):
        return self.ctx.from_dict({})

    def from_pari(self, f, pari, xs):
        f = pari.simplify(f)
        if f == 0:
            return self.zero()
        den = pari.denominator(pari.content(f)) if str(pari.type(f)) == "t_POL" else pari.denominator(f)
        f = f * den
        d = {}
        n = self.n

        def rec(q, k, exps):
            q = pari.simplify(q)
            if k == n:
                if q != 0:
                    d[tuple(exps) + (0,)] = int(q)
                return
            if str(pari.type(q)) != "t_POL":
                rec(q, k + 1, exps + [0])
                return
            v = xs[k]
            for e in range(int(pari.poldegree(q, v)) + 1):
                c = pari.polcoef(q, e, v)
                if c != 0:
                    rec(c, k + 1, exps + [e])
        rec(f, 0, [])
        return self.ctx.from_dict(d)

    def linear_form(self, cs):
        return sum((int(c) * self.X[k] for k, c in enumerate(cs) if c != 0), self.zero())

    def basis(self, polys):
        vec = flint.fmpz_mpoly_vec([p for p in polys if not p.is_zero()], self.ctx)
        if len(vec) == 0:
            raise GBFail("no equations")
        for lim in (LIMITS, LIMITS_WIDE):
            G, ok = vec.buchberger_naive(limits=lim)
            if ok:
                break
        if not ok:
            raise GBFail("Groebner basis over its limits")
        return G.autoreduction()

    def dimension(self, G):
        n = self.n
        lms = [tuple(list(g.monoms())[0][:n]) for g in G]
        if any(sum(m) == 0 for m in lms):
            return -1
        for r in range(n, 0, -1):
            for S in itertools.combinations(range(n), r):
                if not any(all(m[k] == 0 or k in S for k in range(n)) for m in lms):
                    return r
        return 0

    def in_ideal(self, f, G):
        return f.is_zero() or f.reduction_primitive_part(G).is_zero()

    def nf_scaled(self, p, G):
        if p.is_zero():
            return p, 1
        if len(p) > NF_MAX_TERMS or max(abs(int(c)).bit_length() for c in p.coeffs()) > NF_MAX_BITS:
            raise GBFail("a normal form grew over its limits (%d terms)" % len(p))
        r = (p + self.TM).reduction_primitive_part(G)
        d = r.to_dict()
        c = d.pop(self.mark_key, None)
        if c is None or c == 0:
            raise GBFail("marker lost in a reduction")
        c = int(c)
        if c < 0:
            d = {m: -v for m, v in d.items()}
            c = -c
        return self.ctx.from_dict(d), c


class Projection:
    """y = M x, y = (u, v, y_2, ..., y_{n-1}); normal forms of u^i v^j and of u^i v^j y_k, incrementally."""

    def __init__(self, ring: Ring, G, M):
        self.R = ring
        self.G = G
        self.M = M
        self.ys = [ring.linear_form(row) for row in M]
        self.u, self.v = self.ys[0], self.ys[1]
        self._nf = {}

    def _scaled(self, i, j, extra=None):
        key = (i, j, extra)
        if key in self._nf:
            return self._nf[key]
        R = self.R
        if extra is not None:
            P, c = self._scaled(i, j)
            Q, c2 = R.nf_scaled(P * self.ys[extra], self.G)
        elif i == 0 and j == 0:
            Q, c2 = R.nf_scaled(R.ctx.from_dict({R.one_key: 1}), self.G)
            c = 1
        elif i > 0:
            P, c = self._scaled(i - 1, j)
            Q, c2 = R.nf_scaled(P * self.u, self.G)
        else:
            P, c = self._scaled(i, j - 1)
            Q, c2 = R.nf_scaled(P * self.v, self.G)
        c = c * c2
        g = math.gcd(abs(int(Q.content())) if not Q.is_zero() else c, c)
        if g > 1:
            Q = R.ctx.from_dict({m: int(v) // g for m, v in Q.to_dict().items()})
            c //= g
        self._nf[key] = (Q, c)
        return self._nf[key]

    def nf_monomial(self, i, j, extra=None):
        P, c = self._scaled(i, j, extra)
        n = self.R.n
        return {m[:n]: Fraction(int(v), c) for m, v in P.to_dict().items() if v != 0}

    def poly_uv(self, d: Dict[Tuple[int, int], Fraction]):
        den = 1
        for c in d.values():
            den = den * Fraction(c).denominator // math.gcd(den, Fraction(c).denominator)
        return sum((int(Fraction(c) * den) * self.u ** i * self.v ** j for (i, j), c in d.items()), self.R.zero()), den


def eliminant(P: Projection, dmax=40):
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
            vec = ker[0]
            return {mons[k]: vec[k] for k in range(len(mons)) if vec[k] != 0}
    raise GBFail("no eliminant up to degree %d" % dmax)


def lift_relations(P: Projection, k: int, emax=40):
    for e in range(0, emax + 1):
        monsA = monomials_uv(e)
        monsB = monomials_uv(e + 1)
        vecs = [P.nf_monomial(i, j, k) for (i, j) in monsA] + [P.nf_monomial(i, j) for (i, j) in monsB]
        rels = []
        for vec in _kernel(vecs):
            A = {monsA[t]: vec[t] for t in range(len(monsA)) if vec[t] != 0}
            B = {monsB[t]: -vec[len(monsA) + t] for t in range(len(monsB)) if vec[len(monsA) + t] != 0}
            if A:
                rels.append((A, B))
        if rels:
            yield e, rels
