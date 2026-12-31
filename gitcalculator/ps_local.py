"""Step 1 of the certified power-series route (docs/RESEARCH_COMPLETE_ND.md, PR 83): local equations of a curve
germ at 0 and their exact local multiplicity.

Given generators ``gens`` of an ideal I in Q[x_1..x_n] whose zero set near 0 is (expected to be) a curve, this
module picks n - 1 equations g_1..g_{n-1} in I and certifies, by exact linear algebra only:

(C1) every component of the germ (V(g), 0) has dimension exactly 1, so (V(I), 0) is a union of components of
     (V(g), 0) (both are curves, V(I) is inside V(g));
(C2) for a linear form l (by default each coordinate x_a), the local intersection number

         mu_l = dim_Q  Q[x]_(x) / (g_1, ..., g_{n-1}, l),

     which is finite exactly when no branch of (V(g), 0) lies in l = 0.

Why this is what step 4 needs.  n - 1 equations in n variables: every component of V(g) through 0 has
dimension >= 1 (Krull), and mu_l < oo gives dimension <= 1.  So A = O/(g) (O the local ring at 0, analytic or
algebraic) is a one-dimensional complete intersection, hence Cohen-Macaulay, l is a non-zerodivisor on A, and
the associativity formula for multiplicities gives

         mu_l = length(A / l A) = e(l; A) = sum over the branches P of (V(g), 0) over C of  length(A_P) * ord_t(l o gamma_P),

where gamma_P(t) is a primitive parametrization of the branch P and length(A_P) is the multiplicity of the
scheme V(g) along P (1 for a reduced branch).  Step 4 compares this number with the branches it found: if the
certified distinct branches gamma_1..gamma_r of V(g) satisfy sum ord_t(l o gamma_i) >= mu_l, there are no
other branches (and every branch is reduced).  Branches of V(g) that are not on V(I) (a residual of the
n - 1 equations) are counted in mu_l too, and are dropped afterwards by testing all generators of I along them.

How mu_l is computed.  Substituting l = 0 (x_a = -(sum_{i != a} c_i x_i) / c_a) leaves n - 1 equations g' in
n - 1 variables and mu_l = dim Q[x']_(x') / (g').  Write m for the maximal ideal at 0 and
h(k) = dim Q[x'] / ((g') + m^k) (finite linear algebra: the rows x^alpha g'_i truncated to degree < k of the
Macaulay matrix).  h is non-decreasing, h(k) <= mu_l, and if h(k) = h(k + 1) then m^k is inside (g') + m^(k+1),
so by Nakayama m^k O is inside (g') O and mu_l = h(k).  All h(k), k <= K, are read off one echelon form of the
Macaulay matrix of degree K with columns in ascending degree (the number of pivots of the projection to degrees
< k is the number of pivots in those columns).

Certification, in two halves:

* upper bound (always): over F_p the same integer matrix has rank <= its rank over Q, so h_p(k) >= h_Q(k) for
  every k; if h_p stabilizes at k0 (all monomials of degree k0 are pivots) then m^k0 is inside (g') + m^(k0+1)
  over F_p, h_p is constant from k0 on, and mu_l = lim h_Q(k) <= h_p(k0).  This alone gives (C1).
* equality (``exact=True``): mu_l >= h_Q(k0) >= the number of linearly independent rational vectors v with
  M_k0 v = 0.  The kernel of the mod-p echelon, lifted to Q by CRT over several primes and rational
  reconstruction, is checked exactly (every row of M_k0, integer arithmetic).  When the check passes,
  h_Q(k0) >= h_p(k0) >= mu_l >= h_Q(k0), so mu_l = h_p(k0) exactly.  A failed lift only leaves the upper bound
  (``exact`` False), never a wrong value.

Choice of equations (``local_curve_equations``):

* ``rows=(grad F, grad G)`` given (the polar case) and some entry G_j(0) (or F_j(0)) is not 0: the n - 1
  minors m_ij = F_i G_j - F_j G_i (i != j) generate the ideal of all 2 x 2 minors in O, by the Plucker relation
  G_j m_ik = m_ij G_k - m_kj G_i (checked exactly here), so (V(g), 0) = (V(minors), 0) as schemes: no residual
  branch at all.  The same holds after a common factor of all minors is divided out.
* otherwise: small random integer combinations of ``gens`` (n - 1 of them), keeping the one with the smallest
  mu (over the coordinates) among ``tries`` trials.  Any combination of elements of I is valid; extra branches
  only enlarge mu.

Only the standard library is required; numpy (tests_numeric) makes the linear algebra mod p fast.
Polynomials are dicts {exponent tuple: Fraction or int}.

Interface for steps 2-4:  ``lc = local_curve_equations(gens, n, rows=..., common=...)`` returns a LocalCurve:
``lc.eqs`` (n - 1 polys), ``lc.combo`` (integer matrix, eqs = combo . gens, or the minor indices in the pivot
case), ``lc.mu[a]`` (a LocalLength for l = x_a, or None where x_a vanishes on a branch / no certificate),
``lc.best`` (coordinate with the least mu).  ``local_length(eqs, n, ell)`` computes one LocalLength.
"""

from __future__ import annotations

import itertools
import math
import random
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple, Union

try:                                  # optional: fast dense linear algebra mod p
    import numpy as _np
except ImportError:                   # pragma: no cover - the standard-library suite
    _np = None

Exp = Tuple[int, ...]
Poly = Dict[Exp, Fraction]


class NotCertified(Exception):
    """mu could not be shown finite within the degree cap (a cost cap; it may still be finite)."""


# --------------------------------------------------------------------------------------------------------------
# polynomials as dicts

def normalize(f, n: int) -> Poly:
    out: Poly = {}
    for e, c in f.items():
        e = tuple(int(v) for v in e)
        if len(e) != n:
            raise ValueError("exponent %r has %d entries, expected %d" % (e, len(e), n))
        try:
            c = Fraction(c)
        except TypeError:                 # flint fmpz / fmpq, pari t_INT / t_FRAC: through their string form
            c = Fraction(str(c))
        if c:
            out[e] = out.get(e, Fraction(0)) + c
    return {e: c for e, c in out.items() if c}


def padd(f: Poly, g: Poly, s=1) -> Poly:
    out = dict(f)
    for e, c in g.items():
        v = out.get(e, 0) + s * c
        if v:
            out[e] = v
        else:
            out.pop(e, None)
    return out


def pmul(f: Poly, g: Poly) -> Poly:
    out: Dict[Exp, Fraction] = {}
    for e1, c1 in f.items():
        for e2, c2 in g.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def pscale(f: Poly, c) -> Poly:
    return {e: v * c for e, v in f.items() if v * c}


def deriv(f: Poly, i: int) -> Poly:
    out = {}
    for e, c in f.items():
        if e[i]:
            e2 = list(e)
            e2[i] -= 1
            out[tuple(e2)] = c * e[i]
    return out


def order(f: Poly) -> Optional[int]:
    """Total degree of the lowest-degree terms (None for 0)."""
    return min((sum(e) for e in f), default=None)


def value_at_0(f: Poly):
    for e, c in f.items():
        if not any(e):
            return c
    return Fraction(0)


def exact_div(f: Poly, g: Poly) -> Poly:
    """f / g when g divides f exactly (lexicographic division); ValueError otherwise."""
    if not g:
        raise ZeroDivisionError
    lg = max(g)
    cg = g[lg]
    q: Poly = {}
    r = dict(f)
    while r:
        lr = max(r)
        d = tuple(a - b for a, b in zip(lr, lg))
        if min(d) < 0:
            raise ValueError("not divisible")
        c = r[lr] / cg
        q[d] = q.get(d, 0) + c
        r = padd(r, pmul({d: c}, g), -1)
    return q


def integer_primitive(f: Poly) -> Dict[Exp, int]:
    """f times a positive rational, with coprime integer coefficients."""
    if not f:
        return {}
    den = 1
    for c in f.values():
        den = den * Fraction(c).denominator // math.gcd(den, Fraction(c).denominator)
    ints = {e: int(Fraction(c) * den) for e, c in f.items()}
    g = 0
    for v in ints.values():
        g = math.gcd(g, v)
    return {e: v // g for e, v in ints.items()}


def polar_minors(F: Poly, G: Poly, n: int, common: Optional[Poly] = None):
    """The 2 x 2 minors m_ij = F_i G_j - F_j G_i (i < j) of [grad F; grad G], each divided by ``common``."""
    gF = [deriv(F, i) for i in range(n)]
    gG = [deriv(G, i) for i in range(n)]
    out = {}
    for i, j in itertools.combinations(range(n), 2):
        m = padd(pmul(gF[i], gG[j]), pmul(gF[j], gG[i]), -1)
        if common is not None:
            m = exact_div(m, common)
        out[(i, j)] = m
    return out, gF, gG


# --------------------------------------------------------------------------------------------------------------
# primes and rational reconstruction

def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):    # deterministic for n < 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_below(bound: int = 2 ** 31, count: int = 1, skip: int = 0) -> List[int]:
    out, p = [], bound - 1
    while len(out) < count + skip:
        if _is_prime(p):
            out.append(p)
        p -= 1
    return out[skip:]


def rational_reconstruct(a: int, M: int) -> Optional[Fraction]:
    """The fraction r/s with |r|, s <= sqrt(M/2) and r = a s mod M, if any."""
    a %= M
    bound = math.isqrt(M // 2)
    r0, r1, s0, s1 = M, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if math.gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1)


# --------------------------------------------------------------------------------------------------------------
# the Macaulay matrix of (g') + m^K in m variables, columns in ascending degree

def monomials_below(m: int, K: int) -> List[Exp]:
    out = []
    for d in range(K):
        for c in itertools.combinations_with_replacement(range(m), d):
            e = [0] * m
            for i in c:
                e[i] += 1
            out.append(tuple(e))
    return out


def macaulay_rows(eqs: Sequence[Dict[Exp, int]], m: int, K: int):
    """Sparse rows {column: int} of x^alpha g truncated to degree < K, and the column monomials."""
    mons = monomials_below(m, K)
    idx = {e: i for i, e in enumerate(mons)}
    rows = []
    for g in eqs:
        low = {e: c for e, c in g.items() if sum(e) < K}
        if not low:
            continue
        o = min(sum(e) for e in low)
        for a in monomials_below(m, K - o):
            da = sum(a)
            row = {}
            for e, c in low.items():
                if da + sum(e) < K:
                    row[idx[tuple(x + y for x, y in zip(a, e))]] = c
            if row:
                rows.append(row)
    return rows, mons


def _dense(rows, ncols, p):
    A = _np.zeros((len(rows), ncols), dtype=_np.int64)
    for r, row in enumerate(rows):
        for c, v in row.items():
            A[r, c] = v % p
    return A


COL_BUDGET = 8000                     # most columns of a Macaulay matrix (a cost cap: beyond it NotCertified)
USE_NUMPY = True                      # set False to force the pure-Python elimination (tests compare both)


def echelon_mod_p(rows, ncols: int, p: int, full: bool = False):
    """Row echelon form mod p (pivot = leftmost column).  Returns (pivot columns, reduced rows, original row of
    each pivot row).  With full=True the form is reduced (zeros above pivots too), rows as numpy array or dicts."""
    if _np is not None and USE_NUMPY:
        return _echelon_np(rows, ncols, p, full)
    return _echelon_py(rows, ncols, p, full)


def _echelon_np(rows, ncols, p, full):
    A = _dense(rows, ncols, p)
    R = A.shape[0]
    perm = list(range(R))
    piv = []
    r = 0
    for c in range(ncols):
        if r >= R:
            break
        col = A[r:, c]
        nz = _np.flatnonzero(col)
        if nz.size == 0:
            continue
        k = r + int(nz[0])
        if k != r:
            A[[r, k]] = A[[k, r]]
            perm[r], perm[k] = perm[k], perm[r]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv) % p
        f = A[r + 1:, c]
        nzr = _np.flatnonzero(f)
        if nzr.size:
            idx = nzr + r + 1
            A[idx, c:] = (A[idx, c:] - _np.outer(A[idx, c], A[r, c:])) % p
        if full and r:
            nzr = _np.flatnonzero(A[:r, c])
            if nzr.size:
                A[nzr, c:] = (A[nzr, c:] - _np.outer(A[nzr, c], A[r, c:])) % p
        piv.append(c)
        r += 1
        if r % 64 == 0 and r < R:           # drop rows that became zero
            keep = _np.flatnonzero(A[r:].any(axis=1)) + r
            if keep.size < R - r:
                A = _np.concatenate([A[:r], A[keep]])
                perm = perm[:r] + [perm[int(i)] for i in keep]
                R = A.shape[0]
    return piv, A[:r], perm[:r]


def _echelon_py(rows, ncols, p, full):
    pivrows: Dict[int, Dict[int, int]] = {}
    origin: Dict[int, int] = {}
    for ri, row in enumerate(rows):
        v = {c: x % p for c, x in row.items() if x % p}
        while v:
            c = min(v)
            if c in pivrows:
                f = v[c]
                for cc, x in pivrows[c].items():
                    y = (v.get(cc, 0) - f * x) % p
                    if y:
                        v[cc] = y
                    else:
                        v.pop(cc, None)
            else:
                inv = pow(v[c], p - 2, p)
                pivrows[c] = {cc: x * inv % p for cc, x in v.items()}
                origin[c] = ri
                break
    piv = sorted(pivrows)
    if full:
        for c in reversed(piv):
            for c2 in piv:
                if c2 < c and c in pivrows[c2]:
                    f = pivrows[c2][c]
                    for cc, x in pivrows[c].items():
                        y = (pivrows[c2].get(cc, 0) - f * x) % p
                        if y:
                            pivrows[c2][cc] = y
                        else:
                            pivrows[c2].pop(cc, None)
    return piv, [pivrows[c] for c in piv], [origin[c] for c in piv]


# --------------------------------------------------------------------------------------------------------------
# local length

@dataclass
class LocalLength:
    """mu_l = dim Q[x]_(x) / (g, l), with its certificate."""
    ell: Optional[Tuple[int, ...]]    # the linear form l (integer coefficients); None: dim Q[x]_(x)/(g) itself
    mu: int                           # the value (exact if ``exact``, else a certified upper bound)
    k0: int                           # m^k0 is inside (g, l) in the local ring (and k0 is the least such over F_p)
    prime: int                        # the prime of the upper bound
    exact: bool                       # equality certified over Q (kernel of M_k0 lifted and checked exactly)
    h: List[int] = field(default_factory=list)    # h_p(1..k0+1)
    standard: List[Exp] = field(default_factory=list)   # monomials not leading in (g') at 0 (over F_p), in x'
    primes_used: int = 0
    seconds: float = 0.0
    note: str = ""

    def as_dict(self):
        return {"ell": None if self.ell is None else list(self.ell), "mu": self.mu, "k0": self.k0, "prime": self.prime, "exact": self.exact,
                "h": self.h, "primes_used": self.primes_used, "seconds": round(self.seconds, 3), "note": self.note}


def restrict_to_hyperplane(eqs: Sequence[Poly], n: int, ell: Sequence[int], K: int) -> List[Dict[Exp, int]]:
    """The equations on l = 0, in the n - 1 coordinates other than x_a (a = first index with l_a != 0),
    truncated to degree < K, with integer coefficients."""
    ell = [int(v) for v in ell]
    a = next(i for i, v in enumerate(ell) if v)
    others = [i for i in range(n) if i != a]
    sub = {}
    for i in others:                       # x_a = sum_i  s_i x_i
        if ell[i]:
            e = [0] * (n - 1)
            e[others.index(i)] = 1
            sub[tuple(e)] = Fraction(-ell[i], ell[a])
    out = []
    for g in eqs:
        res: Poly = {}
        for e, c in g.items():
            if sum(e) >= K:
                continue
            base = tuple(e[i] for i in others)
            if e[a] == 0:
                res[base] = res.get(base, 0) + Fraction(c)
                continue
            if not sub:
                continue
            pw = {(0,) * (n - 1): Fraction(1)}
            for _ in range(e[a]):
                pw = pmul(pw, sub)
            for e2, c2 in pw.items():
                ee = tuple(x + y for x, y in zip(base, e2))
                res[ee] = res.get(ee, 0) + Fraction(c) * c2
        res = {e: c for e, c in res.items() if c}
        out.append(integer_primitive(res))
    return out


def _upper_bound(eqs_l, m, K, p):
    rows, mons = macaulay_rows(eqs_l, m, K)
    piv, _, origin = echelon_mod_p(rows, len(mons), p)
    pivset = set(piv)
    N = [math.comb(d + m - 1, m - 1) for d in range(K)]
    P = [0] * K
    for c in piv:
        P[sum(mons[c])] += 1
    h, acc = [], 0
    for d in range(K):
        acc += N[d] - P[d]
        h.append(acc)                       # h[d] = h_p(d + 1)
    for k in range(K):
        if N[k] == P[k]:
            std = [mons[c] for c in range(len(mons)) if sum(mons[c]) < k and c not in pivset]
            return k, h[k - 1] if k else 0, h[:k + 1], std
    return None, None, h, None


def _exact_check(eqs_l, m, k0, mu, p_ref, deadline, max_primes):
    """Lift the kernel of M_k0 (columns of degree < k0) to Q and check it exactly.  True when certified."""
    if mu == 0:
        return True, 0
    rows, mons = macaulay_rows(eqs_l, m, k0)
    C = len(mons)
    piv_ref, _, origin = echelon_mod_p(rows, C, p_ref)
    if C - len(piv_ref) != mu:
        return False, 0
    sel = [rows[i] for i in origin]         # independent over F_p, hence over Q
    free = [c for c in range(C) if c not in set(piv_ref)]
    pivpos = {c: i for i, c in enumerate(piv_ref)}
    modulus, acc = 1, None                   # acc[f][c] residues for kernel vector of free column f
    used = 0
    for p in primes_below(2 ** 31, max_primes, skip=1):
        if time.time() > deadline:
            break
        piv, E, _ = echelon_mod_p(sel, C, p, full=True)
        if piv != piv_ref:
            continue
        used += 1
        # kernel vector for free column f: v_f = 1, v_c = -E[row(c), f] for pivot columns c
        if not isinstance(E, list):
            vals = [[int(x) for x in (-E[:, f]) % p] for f in free]
        else:
            vals = [[(-E[i].get(f, 0)) % p for i in range(len(piv))] for f in free]
        if acc is None:
            acc = vals
            modulus = p
        else:
            M2 = modulus * p
            inv = pow(modulus, -1, p)
            acc = [[(a + modulus * ((b - a) * inv % p)) % M2 for a, b in zip(ra, rb)] for ra, rb in zip(acc, vals)]
            modulus = M2
        if used % 2 and used > 1:
            continue
        vecs = []
        ok = True
        for fi, f in enumerate(free):
            v = {f: Fraction(1)}
            for i, c in enumerate(piv_ref):
                a = acc[fi][i]
                if a == 0:
                    continue
                q = rational_reconstruct(a, modulus)
                if q is None:
                    ok = False
                    break
                v[c] = q
            if not ok:
                break
            vecs.append(v)
        if not ok:
            continue
        if _verify_kernel(rows, vecs):
            return True, used
    return False, used


def _verify_kernel(rows, vecs) -> bool:
    for v in vecs:
        den = 1
        for q in v.values():
            den = den * q.denominator // math.gcd(den, q.denominator)
        iv = {c: int(q * den) for c, q in v.items()}
        for row in rows:
            s = 0
            for c, x in row.items():
                y = iv.get(c)
                if y:
                    s += x * y
            if s:
                return False
    return True                              # the vectors are independent: each has a 1 at its own free column


def local_length(eqs: Sequence[Poly], n: int, ell: Sequence[int], *, kmax: int = 60, exact: bool = True,
                 prime: Optional[int] = None, exact_seconds: float = 600.0, max_primes: int = 400,
                 k_start: Optional[int] = None, mu_cap: Optional[int] = None,
                 col_budget: int = COL_BUDGET) -> LocalLength:
    """mu_l = dim Q[x]_(x)/(eqs, l) for n - 1 (or more) equations vanishing at 0.  Raises NotCertified when no
    stabilization is found below degree kmax, or when h_p already exceeds mu_cap (cost caps: mu may still be
    finite; since k0 <= mu when mu is finite, kmax = mu_cap + 1 loses nothing below the cap)."""
    t0 = time.time()
    eqs = [normalize(g, n) for g in eqs]
    ell = None if ell is None else tuple(int(v) for v in ell)
    p = prime or primes_below(2 ** 31, 1)[0]
    if any(value_at_0(g) for g in eqs):
        return LocalLength(ell, 0, 0, p, True, [0], [], 0, time.time() - t0, "0 is not on V(g)")
    m = n if ell is None else n - 1
    while kmax > 2 and math.comb(kmax + m - 1, m) > col_budget:     # monomials of degree < kmax + 1 in m variables
        kmax -= 1

    def restrict(K1):
        if ell is None:
            return [integer_primitive({e: c for e, c in g.items() if sum(e) < K1}) for g in eqs]
        return restrict_to_hyperplane(eqs, n, ell, K1)
    if k_start is None:
        # m^k0 is inside (g, l) from k0 = sum of (order - 1) + 1 on when the initial forms are a regular sequence
        # (Macaulay), and k0 <= mu always; the product of the orders (a lower bound for mu) can be far larger
        # (five variables: orders 2, 2, 2, 3 give 26 against 5), and the cost of M_K grows like K^m, so the
        # search starts at the Macaulay degree and grows; any start gives the same k0, h and mu
        ords = sorted(order(g) for g in eqs if g)
        start = kmax
        if len(ords) >= m:
            start = sum(o - 1 for o in ords[:m]) + 2
        k_start = max(4, min(kmax, start))
    K = k_start
    while True:
        eqs_l = restrict(K + 1)
        k0, mu, h, std = _upper_bound(eqs_l, m, K + 1, p)
        if k0 is not None:
            break
        if mu_cap is not None and h and h[-1] > mu_cap:
            raise NotCertified("h_p(%d) = %d > mu_cap = %d (l = %r)" % (K + 1, h[-1], mu_cap, ell))
        if K >= kmax:
            raise NotCertified("no stabilization of h below degree %d (l = %r): h = %r" % (kmax, ell, h))
        K = min(kmax, max(K + 4, (3 * K) // 2))
    ex, used = False, 0
    note = "upper bound mod %d" % p
    if exact:
        eqs_k = restrict(k0)
        ex, used = _exact_check(eqs_k, m, k0, mu, p, time.time() + exact_seconds, max_primes)
        note = "exact: kernel of M_%d lifted from %d primes and checked over Z" % (k0, used) if ex else \
            "upper bound mod %d (kernel lift not certified after %d primes)" % (p, used)
    return LocalLength(ell, mu, k0, p, ex, h, std, used, time.time() - t0, note)


# --------------------------------------------------------------------------------------------------------------
# the choice of n - 1 equations

@dataclass
class LocalCurve:
    eqs: List[Poly]                    # n - 1 equations in I
    combo: List[List[int]]             # eqs[r] = sum_s combo[r][s] * gens[s] (up to the positive scalar of eqs)
    how: str
    exact_ideal: bool                  # (g) O = I O: the germ of V(g) is the germ of V(I) as a scheme
    mu: Dict[Tuple[int, ...], Optional[LocalLength]] = field(default_factory=dict)   # form l -> mu_l (None: no
    best: Optional[Tuple[int, ...]] = None                                           # certificate under the caps)
    mu_ideal: Dict[Tuple[int, ...], Optional[LocalLength]] = field(default_factory=dict)  # dim O/(I, l), all gens
    point_length: Optional[LocalLength] = None   # dim O/I when finite: (V(I), 0) is the point 0, no branch at all
    trials: List[dict] = field(default_factory=list)
    seconds: float = 0.0

    def as_dict(self):
        return {"how": self.how, "exact_ideal": self.exact_ideal, "combo": self.combo,
                "mu": [[list(a), (L.as_dict() if L else None)] for a, L in self.mu.items()],
                "best": list(self.best) if self.best else None,
                "mu_ideal": [[list(a), (L.as_dict() if L else None)] for a, L in self.mu_ideal.items()],
                "point_length": self.point_length.as_dict() if self.point_length else None,
                "trials": self.trials, "seconds": round(self.seconds, 3)}


def plucker_check(minors, gG, n: int, j: int) -> bool:
    """G_j m_ik == m_ij G_k - m_kj G_i for all i < k (both != j), exactly (m_ab = -m_ba)."""
    def mm(a, b):
        return minors[(a, b)] if a < b else pscale(minors[(b, a)], -1)
    for i, k in itertools.combinations([t for t in range(n) if t != j], 2):
        lhs = pmul(gG[j], mm(i, k))
        rhs = padd(pmul(mm(i, j), gG[k]), pmul(mm(k, j), gG[i]), -1)
        if padd(lhs, rhs, -1):
            return False
    return True


def _mu_all(eqs, n, coords, exact, kmax, prime, exact_seconds, mu_cap=None, first_pass=20):
    """mu for l = x_a, a in coords.  A first pass follows every coordinate up to degree ``first_pass``; once one
    coordinate has a finite mu, the others are followed only while h_p stays at most 2 mu_best + 4 (they
    matter to steps 2-4 only when they are small).  Only when no coordinate is finite in the first pass are
    they followed up to kmax."""
    out = {a: None for a in coords}
    best = None
    # generic forms first: they are finite whenever any form is, and their mu then caps the coordinates
    order_ = [a for a in coords if sum(1 for v in a if v) > 1] + [a for a in coords if sum(1 for v in a if v) <= 1]
    for limit in (min(first_pass, kmax), kmax):
        for a in order_:
            if out[a] is not None:
                continue
            ell = list(a)
            cap = mu_cap
            if best is not None:
                cap = 2 * best + 4 if cap is None else min(cap, 2 * best + 4)
            km = limit if cap is None else min(limit, cap + 1)
            try:
                out[a] = local_length(eqs, n, ell, kmax=km, exact=exact, prime=prime,
                                      exact_seconds=exact_seconds, mu_cap=cap)
                best = out[a].mu if best is None else min(best, out[a].mu)
            except NotCertified:
                pass
        if best is not None or limit == kmax:
            break
    return out


def _best(mu):
    ok = [(L.mu, a) for a, L in mu.items() if L is not None]
    return min(ok)[1] if ok else None


def default_forms(n: int, seed: int = 0, generic: int = 1) -> List[Tuple[int, ...]]:
    """The coordinates x_1..x_n, then ``generic`` linear forms with small random integer coefficients (a branch
    may lie in every coordinate hyperplane, e.g. the coordinate axes; a generic form vanishes on none)."""
    rng = random.Random(1000 + seed)
    out = [tuple(int(i == a) for i in range(n)) for a in range(n)]
    for _ in range(generic):
        out.append(tuple(rng.choice([-3, -2, -1, 1, 2, 3]) for _ in range(n)))
    return out


def local_curve_equations(gens: Sequence[Poly], n: int, *, rows: Optional[Tuple[Sequence[Poly], Sequence[Poly]]] = None,
                          common: Optional[Poly] = None, tries: int = 8, seed: int = 0, forms=None,
                          exact: bool = True, kmax: int = 40, exact_seconds: float = 600.0,
                          coeff_range: int = 3, trial_kmax: int = 18, ideal: bool = True,
                          point_kmax: int = 12) -> LocalCurve:
    """n - 1 equations in the ideal (gens) cutting out a curve germ at 0 that contains (V(gens), 0), with the
    local multiplicities mu_{x_a}.  ``rows`` = (grad F, grad G) when gens are the 2 x 2 minors of [grad F; grad G]
    (divided by ``common``), to use the exact local generators when an entry of grad G or grad F is a unit at 0."""
    t0 = time.time()
    gens = [normalize(g, n) for g in gens]
    coords = default_forms(n, seed) if forms is None else [tuple(int(v) for v in f) for f in forms]
    p = primes_below(2 ** 31, 1)[0]
    if rows is not None:
        gF, gG = [[normalize(g, n) for g in r] for r in rows]
        for name, A, B in (("G", gF, gG), ("F", gG, gF)):
            units = [j for j in range(n) if value_at_0(B[j])]
            if not units:
                continue
            # prefer the unit entry whose minors have the least orders
            minors, _, _ = _minors_from_rows(A, B, n, common)
            j = min(units, key=lambda j: (sum(order(minors[tuple(sorted((i, j)))]) or 0 for i in range(n) if i != j), j))
            if not plucker_check(minors, B, n, j):
                raise AssertionError("Plucker relation failed")      # cannot happen
            keys = [tuple(sorted((i, j))) for i in range(n) if i != j]
            eqs = [minors[k] for k in keys]
            mu = _mu_all(eqs, n, coords, exact, kmax, p, exact_seconds)
            how = ("the %d minors with column %d (%s_%d(0) = %s is a unit): they generate the ideal of all minors "
                   "at 0 (Plucker relation checked exactly)" % (n - 1, j + 1, name, j + 1, value_at_0(B[j])))
            idx = {k: s for s, k in enumerate(itertools.combinations(range(n), 2))}
            sign = 1 if name == "G" else -1          # with the rows swapped the minors change sign
            combo = [[(sign if idx.get(k) == s else 0) for s in range(len(idx))] for k in keys]
            return LocalCurve(eqs, combo, how, True, mu, _best(mu), mu_ideal=dict(mu), seconds=time.time() - t0)
    if len(gens) == n - 1:
        mu = _mu_all(gens, n, coords, exact, kmax, p, exact_seconds)
        combo = [[int(r == s) for s in range(len(gens))] for r in range(n - 1)]
        return LocalCurve(list(gens), combo, "the given n - 1 generators", True, mu, _best(mu), mu_ideal=dict(mu),
                          seconds=time.time() - t0)
    rng = random.Random(seed)
    best = None
    trials = []
    probe = [coords[-1]]                    # trials are compared on one form (the generic one by default)
    for t in range(tries):
        combo = [[rng.randint(-coeff_range, coeff_range) for _ in gens] for _ in range(n - 1)]
        eqs = []
        for row in combo:
            e: Poly = {}
            for c, g in zip(row, gens):
                if c:
                    e = padd(e, g, c)
            eqs.append(e)
        if any(not e for e in eqs):
            continue
        cap = best[0] - 1 if best else None
        mu = _mu_all(eqs, n, probe, False, min(kmax, trial_kmax), p, 0, mu_cap=cap,
                     first_pass=min(kmax, trial_kmax))
        L0 = mu[probe[0]]
        trials.append({"combo": combo, "mu": L0.mu if L0 else None})
        if L0 is None:
            continue
        if best is None or L0.mu < best[0]:
            best = (L0.mu, combo, eqs)
    if best is None:
        raise NotCertified("no combination of the generators gave a certified curve at 0")
    _, combo, eqs = best
    mu = _mu_all(eqs, n, coords, exact, kmax, p, exact_seconds, first_pass=min(kmax, trial_kmax))
    how = "random integer combinations of the %d generators (best of %d trials by the least mu)" % (len(gens), tries)
    mu_I = _mu_all(gens, n, coords, exact, kmax, p, exact_seconds, first_pass=min(kmax, trial_kmax)) if ideal else {}
    pt = None
    if ideal and len(gens) >= n:
        # (V(I), 0) may be the point 0 alone (then mu_I(l) <= dim O/I for every l, and V(g) is all residual)
        try:                                 # degree cap point_kmax (12) in n variables: a diagnostic, cheap or skipped
            pt = local_length(gens, n, None, kmax=min(kmax, point_kmax), exact=exact, prime=p,
                              exact_seconds=exact_seconds)
        except NotCertified:
            pt = None
    return LocalCurve(eqs, combo, how, False, mu, _best(mu), mu_ideal=mu_I, point_length=pt, trials=trials,
                      seconds=time.time() - t0)


def _minors_from_rows(A, B, n, common):
    out = {}
    for i, j in itertools.combinations(range(n), 2):
        m = padd(pmul(A[i], B[j]), pmul(A[j], B[i]), -1)
        if common is not None:
            m = exact_div(m, common)
        out[(i, j)] = m
    return out, A, B


def polar_local_curve(F: Poly, G: Poly, n: int, common: Optional[Poly] = None, **kw) -> LocalCurve:
    """The polar curve of (F, G) at 0: gens = minors of [grad F; grad G] (divided by ``common``)."""
    F, G = normalize(F, n), normalize(G, n)
    minors, gF, gG = polar_minors(F, G, n, common)
    gens = [minors[k] for k in itertools.combinations(range(n), 2)]
    return local_curve_equations(gens, n, rows=(gF, gG), common=common, **kw)


# --------------------------------------------------------------------------------------------------------------
# a linear form as the first coordinate

def unimodular_with_first_row(ell: Sequence[int]):
    """(A, U): integer matrices, A U = 1 (so det = +-1), A[0] = ell / gcd(ell)."""
    v = [int(c) for c in ell]
    n = len(v)
    g = 0
    for c in v:
        g = math.gcd(g, c)
    if g == 0:
        raise ValueError("the zero form")
    v = [c // g for c in v]
    U = [[int(i == j) for j in range(n)] for i in range(n)]     # columns ops: v U = e_0 at the end
    w = list(v)

    def colop(i, j, a, b, c, d):          # (col_i, col_j) <- (a col_i + b col_j, c col_i + d col_j), ad - bc = +-1
        for M in (U,):
            for r in range(n):
                xi, xj = M[r][i], M[r][j]
                M[r][i], M[r][j] = a * xi + b * xj, c * xi + d * xj
        wi, wj = w[i], w[j]
        w[i], w[j] = a * wi + b * wj, c * wi + d * wj

    for j in range(1, n):
        if w[j] == 0:
            continue
        a0, b0 = w[0], w[j]
        # extended gcd: s a0 + t b0 = gg
        old_r, r = a0, b0
        old_s, s_ = 1, 0
        old_t, t = 0, 1
        while r:
            q = old_r // r
            old_r, r = r, old_r - q * r
            old_s, s_ = s_, old_s - q * s_
            old_t, t = t, old_t - q * t
        gg, s0, t0 = old_r, old_s, old_t
        # new col0 = s0 col0 + t0 col_j (entry gg), new col_j = -(b0/gg) col0 + (a0/gg) col_j (entry 0)
        colop(0, j, s0, t0, -(b0 // gg), a0 // gg)
    if w[0] < 0:
        for r in range(n):
            U[r][0] = -U[r][0]
        w[0] = -w[0]
    assert w[0] == 1 and all(x == 0 for x in w[1:])
    # A = U^{-1} (integer, det +-1): solve exactly
    Fm = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(U)]
    for c in range(n):
        piv = next(r for r in range(c, n) if Fm[r][c])
        Fm[c], Fm[piv] = Fm[piv], Fm[c]
        pv = Fm[c][c]
        Fm[c] = [x / pv for x in Fm[c]]
        for r in range(n):
            if r != c and Fm[r][c]:
                f = Fm[r][c]
                Fm[r] = [x - f * y for x, y in zip(Fm[r], Fm[c])]
    A = [[int(x) for x in row[n:]] for row in Fm]
    assert A[0] == v
    return A, U


def substitute_linear(f: Poly, U: Sequence[Sequence[int]], n: int) -> Poly:
    """f(U y): x_i = sum_j U[i][j] y_j."""
    lin = [{tuple(int(k == j) for k in range(n)): Fraction(U[i][j]) for j in range(n) if U[i][j]} for i in range(n)]
    cache = {}

    def power(i, k):
        if (i, k) not in cache:
            cache[(i, k)] = {(0,) * n: Fraction(1)} if k == 0 else pmul(power(i, k - 1), lin[i])
        return cache[(i, k)]
    out: Poly = {}
    for e, c in f.items():
        term = {(0,) * n: Fraction(c)}
        for i, k in enumerate(e):
            if k:
                term = pmul(term, power(i, k))
        out = padd(out, term)
    return out


def with_first_coordinate(eqs: Sequence[Poly], n: int, ell: Sequence[int]):
    """The equations in coordinates y = A x with y_1 = l(x) / gcd(l) (A integer, det +-1): returns
    (eqs in y, A, U) with x = U y.  mu_{y_1} of the new equations is mu_l of the old ones."""
    A, U = unimodular_with_first_row(ell)
    return [substitute_linear(normalize(g, n), U, n) for g in eqs], A, U
