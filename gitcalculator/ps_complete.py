"""Step 4 of the power-series route: is a list of curve branches at 0 complete?  Counted over C.

Setting (docs/RESEARCH_PS_COMPLETENESS.md).  Polynomials g_1, ..., g_r in Q[x_0, ..., x_{n-1}] vanish at 0,
and for a coordinate x_a the local multiplicity

    e = dim_C  C{x} / (g_1, ..., g_r, x_a)

is finite (step 1 of the route computes it).  Step 3 hands over branches of V(g) at 0 as exact truncated power
series.  This module decides, exactly, whether those branches are *all* the branches of V(g) at 0:

  * a branch is given as a **Galois orbit** (`BranchOrbit`): series with coefficients in K = Q[alpha]/(m),
    m monic, with x_a = c t^n (c a unit of K), in the normal form of Lemma N (over the branch's field of
    definition; `normal_form` scales any primitive parametrization there and handles fields of definition Q).  The orbit stands for the d = deg m complex branches
    obtained by sending alpha to each complex root of m.  Real and complex branches are treated alike; the
    real ones are those from the real roots of m (`real_roots`).
  * Lemma D (distinctness): let L be a rational linear form in the coordinates other than x_a and F(x, y)
    the monic polynomial over Q[[x]] whose roots are the D = sum(d n) Puiseux series L(branch) over x = x_a,
    one per embedding of K and n-th root of unity.  If disc_y F is not 0, the D series are distinct, every
    parametrization is primitive (it is the normalization of its branch), and the orbits give distinct
    complex branches beta with sum over them of n_beta = D, where n_beta = ord_t x_a(beta(t)).
    disc_y F is the Hankel determinant det(P_{i+j}) of the power sums P_k of the roots, and the power sums
    are traces, so the whole test is exact linear algebra over Q[[x]] (done modulo a prime p: a nonzero
    reduction proves a nonzero determinant).
  * Lemma C (counting): e >= sum over all complex branches beta of V(g) at 0 of m_beta n_beta, with
    m_beta >= 1 the multiplicity of the component, and equality when the local ring is Cohen-Macaulay
    (always when r = n - 1).  So D = e proves that the list is complete (and that every branch is reduced).
  * When D < e the module says what is missing: with r = n - 1 equations and every listed branch certified
    reduced (a maximal minor of the Jacobian is not 0 along it, Lemma R), at least one branch is missing,
    of total weight e - D.  Otherwise a branch may be missing, a listed branch may be non-reduced, or the ring
    may have an embedded component; the module does not decide which.
  * D > e with certified distinct branches is impossible: the inputs are inconsistent (ValueError).

Standard library only (Fractions and Python integers), plus gitcalculator.realalg for the real roots of m.
Nothing here trusts the branches: membership in V(g) is step 3's certificate.  When the equations are given,
each orbit is checked against them below its precision (a nonzero term proves the orbit wrong and raises).
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple, Union

from . import realalg as RA

Q = Fraction
Elem = Union[int, Fraction, Sequence]      # an element of K: a rational, or coefficients of 1, alpha, ...
Poly = Dict[Tuple[int, ...], Fraction]     # exponent tuple -> coefficient

# Primes for the modular steps; each is > any degree used here.  A step that needs a prime takes the first
# one that divides no denominator of the data.
PRIMES = (2 ** 61 - 1, 2 ** 31 - 1, 1000000007, 998244353, 2 ** 127 - 1)


# ------------------------------------------------------------------------------------------------ input

@dataclass
class BranchOrbit:
    """Branches at 0 of a curve in C^nvars, given by series over K = Q[alpha]/(minpoly).

    a        projection coordinate; along the branch x_a = c t^n exactly (c a unit of K).
    n        ramification of x_a on the branch (n >= 1).
    series   one entry per coordinate: the coefficients of t^0, t^1, ... (each a rational or a list of d
             rationals: coefficients of 1, alpha, ..., alpha^(d-1)).  Entry a may be None (then c t^n).
    prec     every series is exact modulo t^prec (default: the shortest list given).
    minpoly  monic, lowest degree first; default [0, 1] (alpha = 0, so K = Q).  Should be irreducible over Q
             (or at least the series must be branches at every root of minpoly): the orbit stands for one
             branch per complex root.
    c        x_a = c t^n, a rational or an element of K (nonzero at every root of minpoly).  Give each
             branch in its normal form (Lemma N of the note): over its field of definition, with c in that
             field, which always exists.  y^2 = 2 x^3: x = 2 t^2, y = 4 t^3 over Q, not x = t^2,
             y = sqrt(2) t^3 over Q(sqrt 2), whose two embeddings are one branch (t -> -t): the
             distinctness test refuses that form, and `check_completeness` names the orbit.
    label    free text, carried into the result.
    """
    a: int
    n: int
    series: Sequence[Optional[Sequence[Elem]]]
    prec: Optional[int] = None
    minpoly: Sequence = (0, 1)
    c: Elem = Q(1)
    label: str = ""

    def __post_init__(self):
        self.minpoly = [Q(x) for x in self.minpoly]
        if len(self.minpoly) < 2 or self.minpoly[-1] != 1:
            raise ValueError("minpoly must be monic of degree >= 1 (lowest degree first)")
        if self.n < 1:
            raise ValueError("n must be >= 1")
        d = self.d
        self.c = _as_elem(self.c, d)
        self.cinv = _kinv(self.c, self.minpoly)      # raises unless c is a unit of K
        ser = []
        for j, s in enumerate(self.series):
            if j == self.a and s is None:
                ser.append(None)
                continue
            if s is None:
                raise ValueError("coordinate %d has no series" % j)
            ser.append([_as_elem(x, d) for x in s])
        lens = [len(s) for j, s in enumerate(ser) if s is not None]
        N = self.prec if self.prec is not None else (min(lens) if lens else 0)
        if N < 1:
            raise ValueError("precision must be >= 1")
        if any(L < N for L in lens):
            raise ValueError("a series is shorter than prec")
        xa = [[Q(0)] * d for _ in range(N)]
        if self.n < N:
            xa[self.n] = list(self.c)
        if ser[self.a] is not None and [list(v) for v in ser[self.a][:N]] != xa:
            raise ValueError("series of x_a is not c t^n")
        ser[self.a] = xa
        self.series = [s[:N] for s in ser]
        self.prec = N
        for j, s in enumerate(self.series):
            if any(v != 0 for v in s[0]):
                raise ValueError("coordinate %d does not vanish at t = 0: not a branch at 0" % j)

    @property
    def d(self) -> int:
        return len(self.minpoly) - 1

    @property
    def nvars(self) -> int:
        return len(self.series)

    @property
    def weight(self) -> int:
        """sum of n_beta over the complex branches of the orbit, when they are distinct: d n."""
        return self.d * self.n


def _kinv(c: Sequence[Fraction], m: Sequence[Fraction]) -> List[Fraction]:
    """1/c in Q[alpha]/(m), by the extended Euclidean algorithm over Q; ValueError if c is not a unit
    (zero at some root of m)."""
    d = len(m) - 1
    r0, r1 = RA.trim(list(m)), RA.trim(list(c))
    s0, s1 = [], [Q(1)]                     # Bezout coefficients of c: s_i c = r_i mod m
    if not r1:
        raise ValueError("c must be nonzero")
    while len(r1) > 1:
        qt, rem = RA.pdivmod(r0, r1)
        r0, r1 = r1, RA.trim(rem)
        s0, s1 = s1, RA.trim(RA.padd(s0, RA.pscale(RA.pmul(qt, s1), -1)))
        if not r1:
            raise ValueError("c is not a unit of K (it vanishes at a root of minpoly)")
    inv = RA.pscale(s1, 1 / r1[0])
    inv = RA.trim(RA.pdivmod(inv, RA.trim(list(m)))[1]) if len(inv) > d else inv
    return [Q(x) for x in inv] + [Q(0)] * (d - len(inv))


def _as_elem(x, d) -> List[Fraction]:
    if isinstance(x, (int, Fraction)):
        return [Q(x)] + [Q(0)] * (d - 1)
    v = [Q(y) for y in x]
    if len(v) > d:
        raise ValueError("field element longer than deg minpoly")
    return v + [Q(0)] * (d - len(v))


# ------------------------------------------------------------------------------------------------ mod p

def _red(q: Fraction, p: int) -> int:
    q = Q(q)
    if q.denominator % p == 0:
        raise ZeroDivisionError
    return q.numerator * pow(q.denominator, -1, p) % p


class _KP:
    """F_p[alpha]/(m mod p): elements are lists of d ints."""

    def __init__(self, m: Sequence[Fraction], p: int):
        self.p = p
        self.d = len(m) - 1
        self.m = [_red(c, p) for c in m]
        d = self.d
        # traces of alpha^i (Newton's identities; no division): s_0 = d,
        # s_k = -(k a_{d-k} + sum_{j=1}^{k-1} a_{d-j} s_{k-j}),  m = alpha^d + a_{d-1} alpha^{d-1} + ...
        a = self.m
        s = [d % p]
        for k in range(1, d):
            v = k * a[d - k]
            for j in range(1, k):
                v += a[d - j] * s[k - j]
            s.append(-v % p)
        self.tr = s

    def zero(self):
        return [0] * self.d

    def one(self):
        return [1 % self.p] + [0] * (self.d - 1)

    def add(self, x, y):
        p = self.p
        return [(u + v) % p for u, v in zip(x, y)]

    def mul(self, x, y):
        p, d, m = self.p, self.d, self.m
        if d == 1:
            return [x[0] * y[0] % p]
        r = [0] * (2 * d - 1)
        for i, u in enumerate(x):
            if u:
                for j, v in enumerate(y):
                    r[i + j] += u * v
        for k in range(2 * d - 2, d - 1, -1):
            c = r[k] % p
            if c:
                for j in range(d):
                    r[k - d + j] -= c * m[j]
        return [v % p for v in r[:d]]

    def scale(self, x, c):
        p = self.p
        return [u * c % p for u in x]

    def trace(self, x) -> int:
        return sum(u * s for u, s in zip(x, self.tr)) % self.p

    def is_zero(self, x) -> bool:
        return not any(x)


def _ser_mul(K: _KP, A, B, N):
    out = [K.zero() for _ in range(N)]
    for i, u in enumerate(A[:N]):
        if not any(u):
            continue
        for j in range(min(len(B), N - i)):
            v = B[j]
            if any(v):
                out[i + j] = K.add(out[i + j], K.mul(u, v))
    return out


def _ser_add(K: _KP, A, B):
    return [K.add(u, v) for u, v in zip(A, B)]


def _orbit_mod_p(orb: BranchOrbit, p: int):
    K = _KP(orb.minpoly, p)
    ser = [[[_red(c, p) for c in v] for v in s] for s in orb.series]
    return K, ser


def _good_prime(orbits: Sequence[BranchOrbit], extra=(), start=0):
    """The first prime (from position start) that divides no denominator, no c and no extra rational."""
    for p in PRIMES[start:]:
        try:
            for o in orbits:
                for c in o.minpoly:
                    _red(c, p)
                for c in list(o.c) + list(o.cinv):
                    _red(c, p)
                for s in o.series:
                    for v in s:
                        for c in v:
                            _red(c, p)
            for q in extra:
                _red(q, p)
        except ZeroDivisionError:
            continue
        return p
    return None


# ------------------------------------------------------------------------ truncated series over F_p[[x]]

def _val(s, M) -> int:
    for i in range(M):
        if s[i]:
            return i
    return M


def _smul(a, b, M, p):
    out = [0] * M
    for i in range(M):
        u = a[i]
        if u:
            for j in range(M - i):
                v = b[j]
                if v:
                    out[i + j] += u * v
    return [v % p for v in out]


def _sinv(u, M, p):
    """1/u mod x^M, u[0] != 0."""
    inv0 = pow(u[0], -1, p)
    w = [0] * M
    w[0] = inv0
    for k in range(1, M):
        acc = 0
        for j in range(1, min(k, len(u) - 1) + 1):
            acc += u[j] * w[k - j]
        w[k] = -acc * inv0 % p
    return w


def det_order(H, M, p) -> Optional[int]:
    piv = det_pivots(H, M, p)
    return None if piv is None else sum(piv)


def det_pivots(H, M, p) -> Optional[List[int]]:
    """ord_x det H for a square matrix over F_p[[x]] known modulo x^M (entries: lists of M ints), or None
    when the precision does not settle it.  Gaussian elimination with a pivot of least valuation in the
    whole remaining block keeps every entry exact modulo x^M; if every pivot has valuation < M then
    det H = +- x^(sum of valuations) * unit (see the note, Lemma H), so det H != 0."""
    D = len(H)
    A = [[list(e[:M]) + [0] * (M - len(e)) for e in row] for row in H]
    pivots = []
    for k in range(D):
        best = None
        for i in range(k, D):
            for j in range(k, D):
                v = _val(A[i][j], M)
                if best is None or v < best[0]:
                    best = (v, i, j)
                    if v == 0:
                        break
            if best[0] == 0:
                break
        v, i0, j0 = best
        if v >= M:
            return None
        A[k], A[i0] = A[i0], A[k]
        for row in A:
            row[k], row[j0] = row[j0], row[k]
        uinv = _sinv(A[k][k][v:], M - v, p)
        for i in range(k + 1, D):
            if _val(A[i][k], M) >= M:
                continue
            f = _smul(A[i][k][v:], uinv, M - v, p) + [0] * v     # (A_ik / x^v) / unit, exact mod x^(M-v)
            for j in range(k, D):
                prod = _smul(f, A[k][j], M, p)                    # A_kj has valuation >= v: exact mod x^M
                A[i][j] = [(x - y) % p for x, y in zip(A[i][j], prod)]
            A[i][k] = [0] * M
        pivots.append(v)
    return pivots


# ------------------------------------------------------------------------------- Lemma D: distinctness

def _power_sums(orbits, a, form, kmax, M, p):
    """P_k mod x^M (k = 0..kmax): power sums of the D roots of F (Puiseux series y = L(branch) over x = x_a).
    For one orbit, P_k = Tr_{K((t))/Q((x))}(psi^k) with psi = L(branch), t^n = x / c, and
    Tr_{K((t))/K((x))}(b t^j) = n b c^(-j/n) x^(j/n) if n | j, else 0 (c in K, so c^(-i) is in K)."""
    P = [[0] * M for _ in range(kmax + 1)]
    for orb in orbits:
        K, ser = _orbit_mod_p(orb, p)
        n = orb.n
        Nn = n * (M - 1) + 1                       # coefficients t^0 .. t^(n(M-1)) are needed
        psi = [K.zero() for _ in range(Nn)]
        for j, s in enumerate(ser):
            if j == a or form[j] == 0:
                continue
            lam = _red(form[j], p)
            for k in range(min(Nn, len(s))):
                psi[k] = K.add(psi[k], K.scale(s[k], lam))
        ci = [_red(x, p) for x in orb.cinv]
        cpow = [K.one()]
        for i in range(1, M):
            cpow.append(K.mul(cpow[-1], ci))
        pw = [K.one()] + [K.zero() for _ in range(Nn - 1)]
        for k in range(kmax + 1):
            if k:
                pw = _ser_mul(K, pw, psi, Nn)
            row = P[k]
            for i in range(M):
                v = pw[n * i]
                if any(v):
                    tr = K.trace(K.mul(v, cpow[i]))
                    row[i] = (row[i] + n * tr) % p
    return P


def _forms(nvars, a, tries, seed=20261229):
    others = [j for j in range(nvars) if j != a]
    out = []
    base = [[1] * len(others), list(range(1, len(others) + 1)), [1, 3, 7, 13, 29, 41][:len(others)]]
    rng = random.Random(seed)
    while len(base) < tries:
        base.append([rng.randint(-50, 50) or 1 for _ in others])
    for b in base[:tries]:
        if len(b) < len(others):
            b = b + [1] * (len(others) - len(b))
        f = [0] * nvars
        for j, c in zip(others, b):
            f[j] = c
        out.append(f)
    return out


@dataclass
class Distinctness:
    distinct: bool
    D: int
    disc_order: Optional[int] = None     # ord_x disc_y F (when certified)
    max_pivot: Optional[int] = None      # the precision used was enough because M > max_pivot
    form: Optional[List[int]] = None
    prime: Optional[int] = None
    precision: int = 0                   # M: F known modulo x^M
    tried: List[Tuple[List[int], int, Optional[int]]] = field(default_factory=list)


def distinct_branches(orbits: Sequence[BranchOrbit], forms=None, tries=4) -> Distinctness:
    """Lemma D: certify that the orbits give D = sum(d n) distinct complex branches with primitive
    parametrizations (so that n_beta = n for each).  Not certified (distinct=False) does not mean equal:
    a repeated branch, a non-primitive parametrization, an unlucky form or too few series terms."""
    orbits = list(orbits)
    if not orbits:
        return Distinctness(True, 0, 0)
    a = orbits[0].a
    nv = orbits[0].nvars
    if any(o.a != a or o.nvars != nv for o in orbits):
        raise ValueError("all orbits must use the same projection coordinate and number of variables")
    D = sum(o.weight for o in orbits)
    M = min(-(-o.prec // o.n) for o in orbits)      # ceil(N/n): F is exact modulo x^M
    forms = forms if forms is not None else _forms(nv, a, tries)
    res = Distinctness(False, D, precision=M)
    for f in forms:
        start = 0
        for _attempt in range(2):                   # a second prime only guards against an unlucky one
            p = _good_prime(orbits, extra=[Q(c) for c in f], start=start)
            if p is None:
                break
            P = _power_sums(orbits, a, f, 2 * D - 2, M, p)
            H = [[P[i + j] for j in range(D)] for i in range(D)]
            piv = det_pivots(H, M, p)
            v = None if piv is None else sum(piv)
            res.tried.append((list(f), p, v))
            if piv is not None:
                res.distinct, res.disc_order, res.form, res.prime = True, v, list(f), p
                res.max_pivot = max(piv) if piv else 0
                return res
            start = PRIMES.index(p) + 1
    return res


# ------------------------------------------------------------------- equations along a branch (mod p)

def _poly(g, nvars=None) -> Poly:
    out = {tuple(e): Q(c) for e, c in g.items() if c != 0}
    if nvars is not None and any(len(e) != nvars for e in out):
        raise ValueError("an equation's exponents do not have %d entries" % nvars)
    return out


def _deriv(g: Poly, j: int) -> Poly:
    out = {}
    for e, c in g.items():
        if e[j]:
            e2 = list(e)
            e2[j] -= 1
            out[tuple(e2)] = out.get(tuple(e2), Q(0)) + c * e[j]
    return {e: c for e, c in out.items() if c != 0}


def _var_power(K: _KP, ser, j, k, N, cache):
    """x_j(t)^k modulo t^N, cached per (j, k)."""
    key = (j, k)
    hit = cache.get(key)
    if hit is not None:
        return hit
    if k == 1:
        r = [list(v) for v in ser[j][:N]] + [K.zero() for _ in range(N - len(ser[j]))]
    else:
        h = k // 2
        r = _ser_mul(K, _var_power(K, ser, j, h, N, cache), _var_power(K, ser, j, k - h, N, cache), N)
    cache[key] = r
    return r


def _eval_along(g: Poly, K: _KP, ser, N, p, cache):
    """g(series) in (F_p[alpha]/m)[t] / t^N (exact below t^N when the series are)."""
    out = [K.zero() for _ in range(N)]
    for e, c in g.items():
        mon = None
        for j, k in enumerate(e):
            if k:
                term = _var_power(K, ser, j, k, N, cache)
                mon = term if mon is None else _ser_mul(K, mon, term, N)
        cc = _red(c, p)
        if mon is None:
            out[0] = K.add(out[0], K.scale(K.one(), cc))
        else:
            out = [K.add(u, K.scale(v, cc)) for u, v in zip(out, mon)]
    return out


def _pgcd_p(f, g, p):
    def trim(x):
        x = [v % p for v in x]
        while x and x[-1] == 0:
            x.pop()
        return x
    f, g = trim(f), trim(g)
    while g:
        inv = pow(g[-1], -1, p)
        while len(f) >= len(g) and f:
            c = f[-1] * inv % p
            sh = len(f) - len(g)
            for i, v in enumerate(g):
                f[sh + i] = (f[sh + i] - c * v) % p
            f = trim(f)
        f, g = g, f
    return f


def _nonzero_at_every_root(elems, K: _KP) -> bool:
    """True when for every root of m some element of the list is nonzero there: gcd(m, elems) = 1 mod p
    (a common factor over Q would survive reduction mod p, m being monic and p-integral)."""
    g = list(K.m)
    for x in elems:
        if any(x):
            g = _pgcd_p(g, list(x), K.p)
            if len(g) == 1:
                return True
    return len(g) == 1


def _det_ser(K, mat, N):
    """Determinant (Laplace expansion, no division) of a small matrix of truncated series."""
    k = len(mat)
    if k == 1:
        return mat[0][0]
    out = [K.zero() for _ in range(N)]
    for j in range(k):
        minor = [row[:j] + row[j + 1:] for row in mat[1:]]
        t = _ser_mul(K, mat[0][j], _det_ser(K, minor, N), N)
        if j % 2:
            t = [K.scale(v, K.p - 1) for v in t]
        out = _ser_add(K, out, t)
    return out


def check_on_curve(orb: BranchOrbit, equations: Sequence[Poly], p=None) -> None:
    """Consistency check (not a proof of membership): every equation vanishes along the orbit below its
    precision, modulo p.  A nonzero term proves that the orbit is not in V(g): ValueError."""
    eqs = [_poly(g, orb.nvars) for g in equations]
    p = p or _good_prime([orb], extra=[c for g in eqs for c in g.values()])
    K, ser = _orbit_mod_p(orb, p)
    cache = {}
    for i, g in enumerate(eqs):
        v = _eval_along(g, K, ser, orb.prec, p, cache)
        if any(any(x) for x in v):
            k = next(k for k, x in enumerate(v) if any(x))
            raise ValueError("orbit %r: equation %d has a nonzero term t^%d along it: not a branch of V(g)"
                             % (orb.label, i, k))


def certified_reduced(orb: BranchOrbit, equations: Sequence[Poly], p=None, max_minors=200) -> bool:
    """Lemma R: True when some (nvars-1)-minor of the Jacobian of the equations is a nonzero series along
    every branch of the orbit (then V(g) is reduced along it: m_beta = 1).  False = not certified."""
    nv = orb.nvars
    eqs = [_poly(g, nv) for g in equations]
    if len(eqs) < nv - 1:
        return False
    p = p or _good_prime([orb], extra=[c for g in eqs for c in g.values()])
    K, ser = _orbit_mod_p(orb, p)
    N = orb.prec
    cache = {}
    J = [[_eval_along(_deriv(g, j), K, ser, N, p, cache) for j in range(nv)] for g in eqs]
    import itertools
    coeffs = []
    count = 0
    for rows in itertools.combinations(range(len(eqs)), nv - 1):
        for drop in range(nv):
            cols = [j for j in range(nv) if j != drop]
            det = _det_ser(K, [[J[r][j] for j in cols] for r in rows], N)
            coeffs += [x for x in det if any(x)]
            if coeffs and _nonzero_at_every_root(coeffs, K):
                return True
            count += 1
            if count >= max_minors:
                return False
    return False


# ----------------------------------------------------------------------- Lemma N: canonical scaling

def _kmul_exact(x, y, m):
    d = len(m) - 1
    r = [Q(0)] * (2 * d - 1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            r[i + j] += u * v
    for k in range(2 * d - 2, d - 1, -1):
        c = r[k]
        if c:
            for j in range(d):
                r[k - d + j] -= c * m[j]
    return r[:d]


def _kpow_exact(x, e, m):
    d = len(m) - 1
    if e < 0:
        x, e = _kinv(x, m), -e
    out = [Q(1)] + [Q(0)] * (d - 1)
    while e:
        if e & 1:
            out = _kmul_exact(out, x, m)
        x = _kmul_exact(x, x, m)
        e >>= 1
    return out


def _bezout(nums):
    """Integers u with sum u_i nums_i = gcd(nums)."""
    g, u = nums[0], [1] + [0] * (len(nums) - 1)
    for i in range(1, len(nums)):
        a, b = g, nums[i]
        x0, x1, y0, y1 = 1, 0, 0, 1
        while b:
            q = a // b
            a, b = b, a - q * b
            x0, x1 = x1, x0 - q * x1
            y0, y1 = y1, y0 - q * y1
        u = [v * x0 for v in u]
        u[i] = y0
        g = a
    return g, u


def normal_form(orb: BranchOrbit) -> Tuple[BranchOrbit, bool]:
    """Lemma N's canonical scaling t = lambda s of an orbit, and whether it came out over Q.

    lambda = c^(-u_0) prod a_i^(-u_i), with a_i the coefficients of exponents k_i (first ones, in any
    coordinate, until gcd(n, k_1, ...) = 1) and u_0 n + sum u_i k_i = 1.  The scaled series do not depend on
    which of the n parametrizations t -> zeta t was given, so their coefficients lie in the branch's field of
    definition.  When they are all rational the orbit is returned over Q (one branch, not d copies);
    otherwise it is returned over K, scaled, and finding the smaller field is left to the caller (step 3 has
    PARI).  Returns (orb, False) unchanged when the parametrization looks non-primitive below prec or a
    coefficient used is not a unit of K."""
    m, d, n, N = orb.minpoly, orb.d, orb.n, orb.prec
    picks = []
    g = n
    for k in range(1, N):
        if g == 1:
            break
        for j, s in enumerate(orb.series):
            if j == orb.a or not any(s[k]):
                continue
            if math.gcd(g, k) < g:
                picks.append((k, s[k]))
                g = math.gcd(g, k)
            break
    if g != 1:
        return orb, False
    _, u = _bezout([n] + [k for k, _ in picks])
    try:
        lam = _kpow_exact(orb.c, -u[0], m)
        for (k, a), ui in zip(picks, u[1:]):
            lam = _kmul_exact(lam, _kpow_exact(a, -ui, m), m)
    except ValueError:
        return orb, False
    lp = [[Q(1)] + [Q(0)] * (d - 1)]
    for _ in range(1, N):
        lp.append(_kmul_exact(lp[-1], lam, m))
    ser = []
    for j, s in enumerate(orb.series):
        if j == orb.a:
            ser.append(None)
            continue
        ser.append([_kmul_exact(v, lp[k], m) for k, v in enumerate(s)])
    c2 = _kmul_exact(orb.c, _kpow_exact(lam, n, m), m)
    rational = not any(x for x in c2[1:]) and all(not any(v[1:]) for s in ser if s is not None for v in s)
    if rational:
        return BranchOrbit(a=orb.a, n=n, prec=N, c=c2[0], label=orb.label,
                           series=[None if s is None else [v[0] for v in s] for s in ser]), True
    return BranchOrbit(a=orb.a, n=n, prec=N, c=c2, minpoly=m, label=orb.label, series=ser), False


# ---------------------------------------------------------------------------------------- real branches

def real_roots(m: Sequence) -> List[RA.RealAlg]:
    """The real roots of m (isolating intervals): the orbit's real branches are alpha = each of these."""
    m = RA.trim([Q(c) for c in m])
    if len(m) == 2:
        return [RA.RealAlg.rational(-m[0] / m[1])]
    sq = RA.squarefree(m)
    B = 1 + max(abs(c / sq[-1]) for c in sq[:-1])
    lo, hi = -B - 1, B + 1
    seq = RA.sturm(sq)
    out = []
    stack = [(Q(lo), Q(hi))]
    while stack:
        l, h = stack.pop()
        k = RA.count_roots(sq, l, h, seq)
        if k == 0:
            continue
        if k == 1:
            out.append(RA.RealAlg(sq, l, h))
            continue
        mid = (l + h) / 2
        if RA.ev(sq, mid) == 0:
            out.append(RA.RealAlg.rational(mid))
            eps = (h - l) / 1024
            while RA.count_roots(sq, mid - eps, mid + eps, seq) > 1 or RA.ev(sq, mid - eps) == 0 or RA.ev(sq, mid + eps) == 0:
                eps /= 2
            stack += [(l, mid - eps), (mid + eps, h)]
        else:
            stack += [(l, mid), (mid, h)]
    return sorted(out)


# ------------------------------------------------------------------------------- the completeness check

def _diagnose(orbits, forms, tries, max_pairs=66):
    """Which orbits fail Lemma D alone, and which pairs of individually certified orbits fail together."""
    alone = [i for i, o in enumerate(orbits) if not distinct_branches([o], forms=forms, tries=tries).distinct]
    good = [i for i in range(len(orbits)) if i not in alone]
    pairs = []
    count = 0
    for x in range(len(good)):
        for y in range(x + 1, len(good)):
            count += 1
            if count > max_pairs:
                return alone, pairs
            i, j = good[x], good[y]
            if not distinct_branches([orbits[i], orbits[j]], forms=forms, tries=tries).distinct:
                pairs.append((i, j))
    return alone, pairs


@dataclass
class Completeness:
    status: str                    # "complete" | "incomplete" | "not_certified_distinct"
    complete: bool
    e: int                         # local multiplicity dim C{x}/(g, x_a)
    D: int                         # sum of n over the listed complex branches (when distinct)
    deficit: Optional[int]         # e - D
    missing_certified: bool        # D < e and a branch is certainly missing (Proposition O)
    distinct: Distinctness
    orbits: List[dict]
    real_branches: int             # number of real complex-branches among the listed ones
    reason: str
    repeated_orbits: List[int] = field(default_factory=list)       # not certified distinct on their own
    clashing_pairs: List[Tuple[int, int]] = field(default_factory=list)  # each fine alone, not together


def check_completeness(orbits: Sequence[BranchOrbit], e: int, equations: Optional[Sequence[Poly]] = None,
                       forms=None, tries=4) -> Completeness:
    """Decide whether the listed branch orbits are all the complex branches of V(g) at 0.

    e          the local multiplicity dim_C C{x}/(g_1, ..., g_r, x_a), from step 1 (must be finite).
    equations  optional g_1..g_r (dicts exponent tuple -> rational): used for the consistency check of
               each orbit and, when D < e, to say whether a branch is certainly missing.
    Returns a Completeness record; complete=True is a proof (given e and that each orbit consists of
    branches of V(g), step 3's certificate).  Raises ValueError on inconsistent inputs (D > e with distinct
    branches, or an orbit off V(g))."""
    orbits = list(orbits)
    e = int(e)
    if e < 0:
        raise ValueError("e must be >= 0")
    if equations is not None:
        for o in orbits:
            check_on_curve(o, equations)
    dist = distinct_branches(orbits, forms=forms, tries=tries)
    info = []
    nreal = 0
    for o in orbits:
        rr = len(real_roots(o.minpoly))
        nreal += rr
        info.append({"label": o.label, "d": o.d, "n": o.n, "weight": o.weight, "real": rr, "prec": o.prec})
    D = dist.D
    if not dist.distinct:
        alone, pairs = _diagnose(orbits, forms, tries)
        why = ("the listed branches are not certified distinct and primitive (F is known modulo x^%d)"
               % dist.precision)
        if alone:
            why += ("; orbits %s fail on their own: an orbit not in normal form (over a field larger than its "
                    "branch's field of definition, e.g. x = t^2, y = sqrt(2) t^3 over Q(sqrt 2) for "
                    "x = 2 t^2, y = 4 t^3 over Q), a non-primitive parametrization, or too few terms"
                    % [orbits[i].label or i for i in alone])
        if pairs:
            why += ("; pairs %s fail together: the same branch listed twice (e.g. Galois conjugates as two "
                    "orbits), or two branches that agree beyond the precision"
                    % [(orbits[i].label or i, orbits[j].label or j) for i, j in pairs])
        return Completeness("not_certified_distinct", False, e, D, None, False, dist, info, nreal, why,
                            alone, pairs)
    if D > e:
        raise ValueError("inconsistent inputs: %d distinct branch weights exceed the local multiplicity %d "
                         "(step 1's e or step 3's branches are wrong)" % (D, e))
    if D == e:
        return Completeness("complete", True, e, D, 0, False, dist, info, nreal,
                            "sum of n over %d distinct complex branches = local multiplicity %d: no branch is "
                            "missing and every branch is reduced (Lemma C)" % (sum(o.d for o in orbits), e))
    missing = False
    why = "D = %d < e = %d: " % (D, e)
    if equations is not None:
        red = [certified_reduced(o, equations) for o in orbits]
        for row, r in zip(info, red):
            row["reduced"] = r
        nv = orbits[0].nvars if orbits else None
        ci = nv is not None and len(equations) == nv - 1
        if ci and all(red):
            missing = True
            why += ("a complete intersection (Cohen-Macaulay) with every listed branch reduced: branches of "
                    "total weight sum(m n) = %d are missing (Proposition O)" % (e - D))
        else:
            why += ("a branch may be missing, a listed branch may be non-reduced%s, or the local ring may have "
                    "an embedded component%s" % (
                        "" if all(red) else " (not certified reduced: %s)" % [i for i, r in enumerate(red) if not r],
                        "" if ci else " (%d equations in %s variables: Cohen-Macaulay not known)" % (len(equations), nv)))
    else:
        why += "a branch may be missing, non-reduced, or the ring not Cohen-Macaulay (no equations given)"
    return Completeness("incomplete", False, e, D, e - D, missing, dist, info, nreal, why)
