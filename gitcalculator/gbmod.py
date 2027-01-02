"""Modular normal forms for the Groebner kernel (gitcalculator/gb4.py, gbn.py): the same eliminants and lift
relations, found modulo primes and certified over Q.

The exact kernel computes the normal forms of u^i v^j over Q, and on large polar curves their coefficients
grow until a cap ends the attempt.  Here the basis G (computed and autoreduced over Q) is reduced modulo a
62-bit prime p that divides none of its leading coefficients, and every normal form is taken modulo p by
flint's division with remainder (nmod_mpoly), one basis element at a time until nothing changes: no
coefficient growth at all.

* The least degree d with a linear dependency among NF_p(u^i v^j), i + j <= d, and the reduced echelon basis
  of those dependencies, are computed for several primes; primes whose echelon shape differs from the
  smallest one seen are dropped (a bad prime can only enlarge the kernel or change its pivots).
* The residues are combined by the Chinese remainder theorem and turned into rationals by rational
  reconstruction, and a candidate is accepted once one more prime leaves it unchanged.
* Nothing found here is trusted: the caller certifies every eliminant h and every relation A y - B by reducing
  it to 0 modulo G over Q (gb4.in_ideal / Ring.in_ideal).  A bad prime, an unlucky reduction or a wrong
  reconstruction can therefore only cost time, never give a wrong curve.

Whether G modulo p is a Groebner basis of the ideal it generates modulo p does not matter for correctness
(only the certification over Q does); for all but finitely many p it is, and then the dependencies modulo p
are the reductions of those over Q.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple

import flint

from .gb4 import GBFail, _next_primes, _ratrec, monomials_uv

MOD_MAX_MONOMIALS = 12000          # columns of the modular linear algebra
MOD_MAX_PRIMES = 40                # about 2500 bits of reconstructed coefficients
MOD_MAX_TERMS = 60000              # a normal form modulo p larger than this ends the attempt


class _OnePrime:
    """The normal forms of u^i v^j (and of y_k u^i v^j) modulo one prime p."""

    def __init__(self, gdicts: Sequence[Dict], M: Sequence[Sequence[int]], n: int, p: int):
        self.p, self.n = p, n
        names = tuple("x%d" % (k + 1) for k in range(n))
        self.ctx = flint.nmod_mpoly_ctx.get(names, ordering="degrevlex", modulus=p)
        G = []
        for d in gdicts:
            g = self.ctx.from_dict({m[:n]: int(c) % p for m, c in d.items() if int(c) % p})
            lead = max(d, key=lambda m: (sum(m[:n]),) + tuple(-e for e in reversed(m[:n])))
            if int(d[lead]) % p == 0:
                raise ValueError("p divides a leading coefficient")
            G.append(g)
        self.G = G
        gens = self.ctx.gens()
        self.ys = [sum((int(c) % p * gens[k] for k, c in enumerate(row) if c % p), self.ctx.from_dict({}))
                   for row in M]
        self._nf = {}

    def nf(self, f):
        G = self.G
        changed = True
        while changed:
            changed = False
            for g in G:
                if f.is_zero():
                    return f
                r = f % g
                if r != f:
                    f = r
                    changed = True
            if len(f) > MOD_MAX_TERMS:
                raise GBFail("a modular normal form grew over its limits (%d terms)" % len(f))
        return f

    def mono(self, i, j, extra=None):
        key = (i, j, extra)
        if key in self._nf:
            return self._nf[key]
        if extra is not None:
            out = self.nf(self.mono(i, j) * self.ys[extra])
        elif i == 0 and j == 0:
            out = self.nf(self.ctx.from_dict({(0,) * self.n: 1}))
        elif i > 0:
            out = self.nf(self.mono(i - 1, j) * self.ys[0])
        else:
            out = self.nf(self.mono(i, j - 1) * self.ys[1])
        self._nf[key] = out
        return out


def _rref_kernel(vectors, p):
    """(rank, pivots, rows) of the reduced echelon basis of the dependencies among the nmod_mpoly vectors."""
    cols = {}
    for v in vectors:
        for m in v.monoms():
            if m not in cols:
                cols[m] = len(cols)
    if len(cols) > MOD_MAX_MONOMIALS:
        raise GBFail("modular normal forms too large for the linear algebra (%d monomials)" % len(cols))
    n = len(vectors)
    rows = max(len(cols), 1)
    entries = [0] * (rows * n)
    for jj, v in enumerate(vectors):
        for m, c in zip(v.monoms(), v.coeffs()):
            entries[cols[m] * n + jj] = int(c)
    A = flint.nmod_mat(rows, n, entries, p)
    X, nul = A.nullspace()
    if nul == 0:
        return 0, (), []
    B = flint.nmod_mat(nul, n, [int(X[r, c]) for c in range(nul) for r in range(n)], p)
    R, rk = B.rref()
    piv, out = [], []
    for r in range(rk):
        row = [int(R[r, c]) for c in range(n)]
        piv.append(next(c for c in range(n) if row[c] != 0))
        out.append(row)
    return rk, tuple(piv), out


class ModProjection:
    """y = M x for an integer matrix M (n x n): u = y1, v = y2, lifts of y3, ..., yn, all modulo primes."""

    def __init__(self, gdicts: Sequence[Dict], M, n: int):
        self.gdicts, self.M, self.n = list(gdicts), M, n
        self._primes = []          # list of _OnePrime, in the order used
        self._gen = _next_primes()

    def prime(self, k):
        while len(self._primes) <= k:
            p = next(self._gen)
            try:
                self._primes.append(_OnePrime(self.gdicts, self.M, self.n, p))
            except ValueError:
                continue
        return self._primes[k]


def _reconstruct(per_prime, ncols):
    """CRT the residue rows (all of one echelon shape) and reconstruct rationals, or None."""
    vals, modulus = None, 1
    for p, rows in per_prime:
        if vals is None:
            vals, modulus = [r[:] for r in rows], p
            continue
        inv = pow(modulus, -1, p)
        for r in range(len(vals)):
            for c in range(ncols):
                a, b = vals[r][c], rows[r][c]
                vals[r][c] = a + modulus * (((b - a) * inv) % p)
        modulus *= p
    out = []
    for r in range(len(vals)):
        vec = []
        for c in range(ncols):
            q = _ratrec(vals[r][c], modulus)
            if q is None:
                return None
            vec.append(q)
        out.append(vec)
    return out


def _stable_kernel(P: ModProjection, build, ncols):
    """The kernel (as rational vectors) of the vectors build(prime) for one shape, by enough primes that the
    reconstruction stops changing."""
    best, acc, last = None, [], None
    for k in range(MOD_MAX_PRIMES):
        Pk = P.prime(k)
        rk, piv, rows = _rref_kernel(build(Pk), Pk.p)
        if rk == 0:
            # a prime with no kernel at all: over Q there is none either (the kernel modulo p contains the
            # reduction of the kernel over Q for every p dividing no denominator), unless p is bad; a second
            # such prime settles it
            if best is None and k >= 1:
                return []
            continue
        key = (rk, piv)
        if best is None or rk < best[0]:
            best, acc, last = key, [], None
        if key != best:
            continue
        acc.append((Pk.p, rows))
        cand = _reconstruct(acc, ncols)
        if cand is not None and cand == last:
            return cand
        last = cand
    raise GBFail("modular reconstruction did not settle in %d primes" % MOD_MAX_PRIMES)


def eliminant(P: ModProjection, dmax=40):
    """A nonzero h(u, v) (as {(i, j): coefficient}) that lies in I modulo several primes, of least degree;
    the caller certifies it over Q."""
    for d in range(1, dmax + 1):
        mons = monomials_uv(d)
        # cheap test on two primes before reconstructing
        has = 0
        for k in range(2):
            Pk = P.prime(k)
            rk, _, _ = _rref_kernel([Pk.mono(i, j) for (i, j) in mons], Pk.p)
            has += rk > 0
        if has == 0:
            continue
        ker = _stable_kernel(P, lambda Pk: [Pk.mono(i, j) for (i, j) in mons], len(mons))
        for vec in ker:
            h = {mons[k]: vec[k] for k in range(len(mons)) if vec[k] != 0}
            if h:
                return h
    raise GBFail("no eliminant up to degree %d" % dmax)


def lift_relations(P: ModProjection, k: int, emax=40):
    """Relations A(u, v) y_k - B(u, v), from the least degree e that has any with A != 0; yields (e, [(A, B)]),
    each to be certified by the caller."""
    for e in range(0, emax + 1):
        monsA = monomials_uv(e)
        monsB = monomials_uv(e + 1)
        nA = len(monsA)

        def build(Pk):
            return [Pk.mono(i, j, k) for (i, j) in monsA] + [Pk.mono(i, j) for (i, j) in monsB]

        Pk = P.prime(0)
        rk, piv, _ = _rref_kernel(build(Pk), Pk.p)
        if rk == 0 or all(c >= nA for c in piv):
            continue          # no relation with A != 0 modulo the first prime
        ker = _stable_kernel(P, build, nA + len(monsB))
        rels = []
        for vec in ker:
            A = {monsA[t]: vec[t] for t in range(nA) if vec[t] != 0}
            B = {monsB[t]: -vec[nA + t] for t in range(len(monsB)) if vec[nA + t] != 0}
            if A:
                rels.append((A, B))
        if rels:
            yield e, rels
