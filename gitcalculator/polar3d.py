"""Exact decision of the law of a cornered germ in 1, 2 or 3 variables by polar curves (Theorem PC).

Used by ``python -m gitcalculator germ3d`` (see docs/GERM3D.md).  Unlike the rest of the calculator this
module needs PARI/GP through ``cypari2`` (and ``python-flint`` for the direct check); the command fails
closed, with no verdict, when they are missing.

Setting.  C = cone(r_1, ..., r_m) is a pointed polyhedral cone in R^3 (rays given in
cyclic order, rational), D, R are polynomials with rational coefficients, D(0) = R(0) = 0
and D > 0 on C minus 0 near 0.  Put

    rho(t)   = sup { R(x) : x in C, |x| small, D(x) <= t },
    Delta(s) = sup { s R(x) - D(x) : x in C, |x| small }.

Theorem PC (docs/RESEARCH_COMPLETE_3D.md) says that rho is 0 for small t or
rho(t) = B t^q (1 + o(1)) with q rational and B > 0 algebraic, and that (q, B) is the best
pair over the finitely many real half-branches at 0 of any curve that contains the polar
curves

    P_F = { x in relint F : grad_F D(x), grad_F R(x) are linearly dependent }

of the faces F of C (with the substitutes of section 3 of the note when a polar set is a
surface).  Along a half-branch, D ~ a tau^alpha and R ~ b tau^beta; the branch offers the
exponent beta/alpha and the constant b / a^(beta/alpha) when b > 0.

Everything below is exact: PARI number fields for the Puiseux coefficients, exact zero
tests, and real embeddings only to read signs.  Requires cypari2 (PARI/GP).

This module does not use the calculator, Theorem 3, covers, or any claim of the
cover-rule note.
"""

from __future__ import annotations

import itertools
import random
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import List, Optional, Sequence, Tuple

import cypari2

from .realalg import RealAlg, count_roots, ev as _ev, primitive as _primitive, squarefree as _sqfree, sturm as _sturm

pari = cypari2.Pari()
pari.allocatemem(3 * 10**9, silent=True) if hasattr(pari, "allocatemem") else None
# Variable priorities (highest first).  w (number-field generator) must be the lowest.
pari("[t,X,Y,P2,P1,Z,x1,x2,x3,aa,bb,lam]")
pari('w = varlower("w")')
pari.set_real_precision(300)

def ty(x):
    """PARI type name as a Python string."""
    return str(pari.type(x))


T = pari("t")
Yv = pari("Y")
P1 = pari("P1")
P2 = pari("P2")
Zv = pari("Z")
Xv = pari("X")
W = pari("w")
X1, X2, X3 = pari("x1"), pari("x2"), pari("x3")
AA, BB = pari("aa"), pari("bb")


# ---------------------------------------------------------------------------
# Real number fields
# ---------------------------------------------------------------------------

def _frac(c) -> Fraction:
    """A PARI rational (t_INT or t_FRAC) as a Fraction."""
    c = pari(c)
    return Fraction(int(pari.numerator(c)), int(pari.denominator(c)))


def _pcoeffs(f, var) -> List[Fraction]:
    """Coefficients (low to high) of a PARI polynomial in var with rational coefficients."""
    if ty(f) != "t_POL" or pari.variable(f) != var:
        return [_frac(f)]
    d = int(pari.poldegree(f, var))
    return [_frac(pari.polcoef(f, k, var)) for k in range(d + 1)]


def _to_real(x: Fraction):
    return pari(x.numerator) * pari("1.") / pari(x.denominator)


def _dec(x) -> Fraction:
    """A PARI real as an exact Fraction (its binary value)."""
    k = 900
    return Fraction(int(pari.round(x * pari(2) ** k)), 2**k)


def _ienc(coeffs: Sequence[Fraction], lo: Fraction, hi: Fraction) -> Tuple[Fraction, Fraction]:
    """An interval that contains p(x) for every x in [lo, hi] (exact interval Horner)."""
    L = U = Fraction(0)
    for c in reversed(coeffs):
        cands = (L * lo, L * hi, U * lo, U * hi)
        L, U = min(cands) + c, max(cands) + c
    return L, U


ROOT_PRECISIONS = (1100, 2200, 4400, 8800)   # bits for polrootsreal before the exact bisection
BISECTION_MAX_COUNTS = 40000                  # caps of the exact bisection (then the step is UNDECIDED)
BISECTION_MAX_SECONDS = 120


class RootIsolationCap(ArithmeticError):
    """The exact bisection reached its cap: a computation limit, never a verdict."""


def _isolate_by_bisection(cs, lo: Fraction, hi: Fraction, seq) -> List[RealAlg]:
    """All roots of the squarefree polynomial cs in (lo, hi], isolated by exact Sturm bisection.
    Terminates because the roots are distinct (the depth is about log2 of width / separation)."""
    out = []
    stack = [(lo, hi)]
    t0 = time.time()
    counts = 0
    while stack:
        a, b = stack.pop()
        counts += 1
        if counts > BISECTION_MAX_COUNTS or time.time() - t0 > BISECTION_MAX_SECONDS:
            raise RootIsolationCap("exact root isolation stopped at its cap (%d Sturm counts, %.0f s): roots "
                                   "closer than 2^-%d" % (counts, time.time() - t0, ROOT_PRECISIONS[-1] - 200))
        n = count_roots(cs, a, b, seq)
        if n == 0:
            continue
        if n == 1 and _ev(cs, a) != 0 and _ev(cs, b) != 0:
            out.append(RealAlg(cs, a, b))
            continue
        m = (a + b) / 2
        if _ev(cs, m) == 0:
            # an exact rational root: give it a small interval of its own
            w = (b - a) / 4
            while count_roots(cs, m - w, m + w, seq) != 1 or _ev(cs, m - w) == 0 or _ev(cs, m + w) == 0:
                w /= 2
            out.append(RealAlg(cs, m - w, m + w))
            stack.append((a, m - w))
            stack.append((m + w, b))
            continue
        stack.append((a, m))
        stack.append((m, b))
    return out


def real_roots_certified(f, var) -> List[RealAlg]:
    """All real roots of a polynomial with rational coefficients (its squarefree part), each with an
    isolating interval, exactly.  PARI's polrootsreal gives approximations; a Sturm count on a Cauchy
    bound proves that none is missing and each interval holds exactly one root.  When the approximations
    cannot separate the roots (roots closer than the working precision), the roots are isolated by exact
    Sturm bisection instead, which never depends on a precision."""
    cs = _primitive(_sqfree(_pcoeffs(f, var)))
    if len(cs) <= 1:
        return []
    seq = _sturm(cs)
    bound = 1 + max(abs(c / cs[-1]) for c in cs[:-1])
    total = count_roots(cs, -bound, bound, seq)
    if total == 0:
        return []
    # approximations at rising precision (polrootsreal isolates correctly at any precision; only their
    # rounding limits how close two roots may be), each certified by Sturm counts
    fx = pari.subst(f, var, Xv)
    for bits in ROOT_PRECISIONS:
        try:
            approx = list(pari.polrootsreal(fx, precision=bits))
            k = bits - 200
            out = [RealAlg.root_near(cs, Fraction(int(pari.round(r * pari(2) ** k)), 2**k),
                                     radius=Fraction(1, 2**(k - 20))) for r in approx]
            out.sort(key=lambda r: r.lo)
            if len(out) == total and all(a.hi <= b.lo for a, b in zip(out, out[1:])):
                return out
        except (ValueError, ArithmeticError, cypari2.PariError):
            pass
    out = _isolate_by_bisection(cs, -bound, bound, seq)
    out.sort(key=lambda r: r.lo)
    if len(out) != total:
        raise ArithmeticError("real root isolation did not certify")
    return out


class NF:
    """Q (mod is None) or Q(theta) = Q[w]/(mod) with a chosen real embedding theta -> theta0.

    The embedding is fixed exactly by an isolating interval of a real root of mod (`iso`); theta0 is a
    300-digit value inside it, used only to print numbers and to evaluate rounded series.  Signs and
    real values of field elements are decided exactly from the interval (`sign`, `real_alg`).
    """

    def __init__(self, mod=None, theta0=None, ra: Optional[RealAlg] = None):
        self.mod = mod
        self.theta0 = theta0
        self._ra = ra

    def is_q(self):
        return self.mod is None

    def ra(self) -> RealAlg:
        if self._ra is None:
            self._ra = RealAlg.root_near(_pcoeffs(self.mod, W), _dec(self.theta0), radius=Fraction(1, 2**880))
        return self._ra

    def real(self, e):
        """Real value (PARI t_REAL, 300 digits) of an element of the field under the embedding."""
        if ty(e) == "t_POLMOD":
            e = pari.lift(e)
        if ty(e) == "t_POL":
            return pari.subst(e, W, self.theta0) * pari("1.")
        return e * pari("1.")

    def _wcoeffs(self, e):
        if ty(e) == "t_POLMOD":
            e = pari.lift(e)
        if ty(e) == "t_POL":
            return _pcoeffs(e, W)
        return [_frac(e)]

    def sign(self, e):
        """Exact sign of a field element under the embedding (interval evaluation on a shrinking
        isolating interval of theta; it stops because e is exactly nonzero)."""
        if e == 0:
            return 0
        cs = self._wcoeffs(e)
        if len(cs) == 1:
            return 1 if cs[0] > 0 else -1
        ra = self.ra()
        for _ in range(4000):
            L, U = _ienc(cs, ra.lo, ra.hi)
            if L > 0:
                return 1
            if U < 0:
                return -1
            ra.refine(8)
        raise ArithmeticError("sign not resolved")

    def real_alg(self, e) -> RealAlg:
        """The exact real value of a field element: its minimal polynomial over Q and an isolating
        interval (the enclosure of e(theta) on a shrinking interval of theta)."""
        cs = self._wcoeffs(e)
        if len(cs) == 1:
            return RealAlg.rational(cs[0])
        el = pari.Mod(pari.lift(e) if ty(e) == "t_POLMOD" else e, self.mod)
        fac = pari.factor(pari.charpoly(el, "X"))
        mu = None
        for r in range(int(pari.matsize(fac)[0])):
            g = fac[r, 0]
            if pari.subst(g, Xv, el) == 0:
                mu = _pcoeffs(g, Xv)
                break
        if len(mu) == 2:
            return RealAlg.rational(-mu[0] / mu[1])
        ra = self.ra()
        for _ in range(4000):
            L, U = _ienc(cs, ra.lo, ra.hi)
            if L < U and _ev(mu, L) != 0 and _ev(mu, U) != 0 and count_roots(_primitive(mu), L, U) == 1:
                return RealAlg(mu, L, U)
            ra.refine(8)
        raise ArithmeticError("real value not isolated")

    def embed_poly(self, f):
        """Substitute theta0 into a polynomial whose coefficients lie in the field."""
        if self.is_q():
            return f
        return pari.subst(pari.liftall(f), W, self.theta0)


def _monic_integral(phi_x):
    """phi in Q[X] irreducible -> (M(w) monic integral, image of X as poly in w)."""
    phi = phi_x / pari.pollead(phi_x)
    n = pari.poldegree(phi, Xv)
    den = pari.denominator(pari.content(phi))
    # X = y / den  makes den^n phi(y/den) monic integral
    M = pari.subst(phi, Xv, Xv / den) * den**n
    M = pari.subst(M, Xv, W)
    return M, W / den


def real_roots_over(K: NF, phi):
    """Nonzero real roots of phi(X) (coefficients in K) under K's embedding, decided exactly.

    Returns a list of (L, mapK, c, multiplicity): L the field containing the root, mapK a
    function sending elements of K into L, c the root as an element of L.  For an irreducible factor g
    of degree >= 2, the real roots of g are in bijection with the real roots w of the absolute
    polynomial of K(c) whose image of theta is K's theta (checked by interval enclosure); the roots of a
    polynomial over Q are isolated exactly (real_roots_certified).
    """
    out = []
    if K.is_q():
        phi = pari.liftall(phi)
        fac = pari.factor(phi)
    else:
        fac = pari.nffactor(K.mod, phi)
    nrows = pari.matsize(fac)[0]
    for r in range(nrows):
        g = fac[r, 0]
        mult = int(fac[r, 1])
        d = int(pari.poldegree(g, Xv))
        if d == 0:
            continue
        if d == 1:
            c = -pari.polcoef(g, 0, Xv) / pari.polcoef(g, 1, Xv)
            if c == 0:
                continue
            out.append((K, lambda e: e, c, mult))
            continue
        if K.is_q():
            gq = pari.liftall(g)
            M, ximg = _monic_integral(gq)
            den = _frac(pari.denominator(pari.content(gq / pari.pollead(gq))))
            for rc in real_roots_certified(gq, Xv):
                ra = RealAlg(_pcoeffs(M, W), den * rc.lo, den * rc.hi)
                L = NF(M, _to_real((ra.lo + ra.hi) / 2), ra)
                out.append((L, (lambda e: e), pari.Mod(ximg, M), mult))
            continue
        # K = Q(theta) proper; absolute field via rnfequation: w = c + k theta, theta = a(w)
        res = pari.rnfequation(K.mod, g, 1)
        absX, a_img, k = res[0], res[1], res[2]
        M = pari.subst(absX, Xv, W)
        a_w = pari.subst(pari.lift(a_img), Xv, W)  # theta as poly in new w
        acs = _pcoeffs(a_w, W)
        tra = K.ra()
        for rw in real_roots_certified(absX, Xv):
            keep = None
            for _ in range(4000):
                Lo, Up = _ienc(acs, rw.lo, rw.hi)
                if tra.lo < Lo and Up < tra.hi:
                    keep = True   # a(w) is a root of K.mod inside theta's isolating interval: a(w) = theta
                    break
                if Up < tra.lo or Lo > tra.hi:
                    keep = False
                    break
                # refine w's interval faster when the enclosure of a(w) is wider than theta's interval (a(w)
                # can have large coefficients); equal steps on both would keep that ratio and never decide
                ratio = (Up - Lo) / (tra.hi - tra.lo) if tra.hi > tra.lo else 1
                extra = max(0, ratio.numerator.bit_length() - ratio.denominator.bit_length()) if ratio > 1 else 0
                rw.refine(8 + extra)
                tra.refine(2)
            if keep is None:
                raise ArithmeticError("embedding of the extension not decided")
            if not keep:
                continue
            ra = RealAlg(_pcoeffs(M, W), rw.lo, rw.hi)
            L = NF(M, _to_real((ra.lo + ra.hi) / 2), ra)
            a_mod = pari.Mod(a_w, M)

            def mapK(e, a_mod=a_mod, M=M):
                return pari.subst(pari.liftall(e), W, a_mod) if ty(e) in ("t_POL", "t_POLMOD") else e

            c = pari.Mod(W, M) - k * a_mod
            out.append((L, mapK, c, mult))
    return out


def map_poly(f, mapK):
    """Apply a field map coefficientwise to a PARI polynomial with field coefficients."""
    try:
        return mapK(f)
    except Exception:
        raise


# ---------------------------------------------------------------------------
# Real Newton-Puiseux for f(t, Y), t > 0
# ---------------------------------------------------------------------------

@dataclass
class Branch:
    """y(z) with t = z^n; field K; exact pieces composed lazily to a given precision."""
    K: NF
    n: int
    chain: list           # list of (q, p, c) from the top level down
    tail: Optional[object]  # polynomial g(t, Y) for the IFT stage, or None (tail = 0)

    def series(self, N: int):
        """Y as a PARI series in t = z (the final parameter) with O(t^N) at least."""
        if self.tail is None:
            S = pari("0") + pari("O(t^%d)" % N)
        else:
            S = ift_solve(self.tail, N)
        # compose backwards
        Q = 1
        for (q, p, c) in reversed(self.chain):
            S = T ** (Q * p) * (c + S)
            Q *= q
        return S


def _trunc_coeffs(f, N):
    """f(t, Y) as a list of the coefficients of Y^j, each a series in t truncated to O(t^N), j < N."""
    dy = int(pari.poldegree(f, Yv))
    out = []
    for j in range(min(dy, N) + 1):
        cj = pari.polcoef(f, j, Yv)
        out.append(cj + pari("O(t^%d)" % N))
    return out


def _horner(cs, y):
    acc = cs[-1]
    for c in reversed(cs[:-1]):
        acc = acc * y + c
    return acc


def ift_solve(g, N):
    """Power series root Y(t) of g(t, Y) = 0 with Y(0) = 0 and g_Y(0, 0) != 0, to O(t^N).

    Newton's iteration with doubling precision, on the coefficients of g truncated at each precision
    (Y = O(t) and t-degrees >= the precision cannot matter)."""
    gY = pari.deriv(g, Yv)
    y = pari("0") + pari("O(t^1)")
    prec = 1
    while True:
        prec = min(2 * prec, N)
        cs = _trunc_coeffs(g, prec + 1)
        ds = _trunc_coeffs(gY, prec + 1)
        y = pari.truncate(y) + pari("O(t^%d)" % prec)
        for _ in range(2):
            y = y - _horner(cs, y) / _horner(ds, y)
        if prec >= N:
            break
    return y + pari("O(t^%d)" % N)


def _terms(f):
    """dict (i, j) -> coefficient for f in t (main) and Y."""
    d = {}
    if f == 0:
        return d
    dt = int(pari.poldegree(f, T))
    for i in range(dt + 1):
        ci = pari.polcoef(f, i, T)
        if ci == 0:
            continue
        dy = int(pari.poldegree(ci, Yv))
        for j in range(dy + 1):
            a = pari.polcoef(ci, j, Yv)
            if a != 0:
                d[(i, j)] = a
    return d


def newton_puiseux(f, K: NF, chain=None, depth=0) -> List[Branch]:
    """All real half-branches Y -> 0 of f(t, Y) = 0 with t -> 0+, f squarefree in K[t, Y]."""
    if chain is None:
        chain = []
    out: List[Branch] = []
    # remove powers of t
    terms = _terms(f)
    if not terms:
        raise ValueError("zero polynomial")
    imin = min(i for (i, j) in terms)
    if imin:
        f = f / T**imin
        terms = {(i - imin, j): a for (i, j), a in terms.items()}
    j0s = [j for (i, j) in terms if i == 0]
    j0 = min(j0s)
    if j0 == 0:
        return out  # f(0, 0) != 0
    # trivial branch Y = 0
    if not any(j == 0 for (i, j) in terms):
        out.append(Branch(K, _n_of(chain), list(chain), None))
        f = f / Yv
        terms = {(i, j - 1): a for (i, j), a in terms.items()}
        j0 -= 1
        if j0 == 0:
            return out
    # walk the lower hull from (0, j0)
    cur = (0, j0)
    while cur[1] > 0:
        cands = [(Fraction(i - cur[0], cur[1] - j), (i, j)) for (i, j) in terms if j < cur[1]]
        mu = min(c[0] for c in cands)
        on = [(i, j) for (i, j) in terms if Fraction(i) + mu * j == Fraction(cur[0]) + mu * cur[1]]
        jmin = min(j for (i, j) in on)
        nxt = [(i, j) for (i, j) in on if j == jmin][0]
        p, q = mu.numerator, mu.denominator
        phi = sum((terms[(i, j)] * Xv ** (j - jmin) for (i, j) in on), pari("0"))
        for (L, mapK, c, mult) in real_roots_over(K, phi):
            fL = mapK(f) if L is not K else f
            chainL = [(qq, pp, mapK(cc)) for (qq, pp, cc) in chain] if L is not K else list(chain)
            m = q * cur[0] + p * cur[1]
            g = pari.substvec(fL, [T, Yv], [T**q, T**p * (c + Yv)])
            g = g / T**m
            g = pari.simplify(g)
            if L is not K and not L.is_q():
                g = pari.Mod(pari.liftall(g), L.mod) if False else _reduce_mod(g, L)
            newchain = chainL + [(q, p, c)]
            if mult == 1:
                # g(0, Y) has a simple root at 0
                out.append(Branch(L, _n_of(newchain), newchain, g))
            else:
                out.extend(newton_puiseux(g, L, newchain, depth + 1))
        cur = nxt
    return out


def _reduce_mod(g, L: NF):
    """Make every coefficient of g a polmod of L (coefficients given as polys in w)."""
    return pari.liftall(g) * pari.Mod(1, L.mod)


def _n_of(chain):
    n = 1
    for (q, p, c) in chain:
        n *= q
    return n


def plane_half_branches(h, sigmas=(1, -1)):
    """Real half-branches at 0 of h(P1, P2) = 0 (h in Q[P1, P2], squarefree), not on P1 = 0.

    Each is (sigma, Branch): P1 = sigma * tau^n, P2 = branch.series(N) in tau.
    """
    out = []
    for s in sigmas:
        f = pari.substvec(h, [P1, P2], [s * T, Yv])
        if f == 0:
            continue
        for b in newton_puiseux(f, NF()):
            out.append((s, b))
    return out


# ---------------------------------------------------------------------------
# Series helpers
# ---------------------------------------------------------------------------

def lead(S, K: NF):
    """(order, coefficient) of a series in t, or None if it is O(t^prec) only."""
    if S == 0:
        return None
    if ty(S) != "t_SER":
        # polynomial or constant
        S = S + pari("O(t^400)")
    v = int(pari.valuation(S, T))
    prec = int(pari.serprec(S, T))
    for k in range(v, prec):
        c = pari.polcoef(S, k, T)
        if c != 0:
            return k, c
    return None


def serprec(S):
    if ty(S) != "t_SER":
        return 10**9
    return int(pari.serprec(S, T))


# ---------------------------------------------------------------------------
# Problems
# ---------------------------------------------------------------------------

def P(s: str):
    """Parse a polynomial in x1, x2, x3 (PARI syntax, ^ for powers)."""
    return pari(s.replace("**", "^"))


@dataclass
class ArcData:
    face: str
    alpha: int
    a: object
    beta: Optional[int]
    b: object
    K: NF
    n: int
    note: str = ""
    x: object = None        # the arc itself: three series in T over K (for independent checks)

    def offers(self):
        """(q, B_real) offered by this arc, or None when R <= 0 along it (B_real: 300 digits, for display)."""
        if self.beta is None:
            return None
        if self.K.sign(self.b) <= 0:
            return None
        q = Fraction(self.beta, self.alpha)
        Bv = self.K.real(self.b) / self.K.real(self.a) ** (pari(q.numerator) / q.denominator)
        return q, Bv

    def B_exact(self) -> RealAlg:
        """B = b / a^q exactly: B^v = b^v / a^u in K, its real value isolated, then the v-th root."""
        q = Fraction(self.beta, self.alpha)
        u, v = q.numerator, q.denominator
        e = self.b ** v / self.a ** u
        return self.K.real_alg(e).power(Fraction(1, v))


@dataclass
class Result:
    law: str                 # "power" or "zero"
    q: Optional[Fraction]
    B: Optional[object]      # PARI real
    B_minpoly: Optional[object]
    arcs: List[ArcData]
    notes: List[str] = field(default_factory=list)
    B_exact: Optional[RealAlg] = None

    @property
    def zero_response(self):
        return self.law == "zero" or (self.q is not None and self.q >= 1)

    def C(self):
        if self.q is None or self.q >= 1:
            return pari("0.")
        q = pari(self.q.numerator) / self.q.denominator
        return (1 - q) * q ** (q / (1 - q)) * self.B ** (1 / (1 - q))

    def gamma(self):
        if self.q is None or self.q >= 1:
            return None
        return 1 / (1 - self.q)


def _cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


class HypothesisFails(ValueError):
    """(H) is shown to fail by an exact certificate (D <= 0 along an arc of the cone): the germ is outside the
    theorem.  Every other exception means that a step could not be computed."""


def _proportional(u, v):
    """u = c v with c > 0."""
    if any(u[i] * v[j] != u[j] * v[i] for i in range(3) for j in range(3)):
        return False
    return sum(a * b for a, b in zip(u, v)) > 0


def _check_distinct_rays(rays):
    """A 3-dimensional cone needs at least three rays, none zero and no two positive multiples of each other
    (a repeated ray gives a zero facet normal, which would make every interior arc look outside the cone)."""
    if len(rays) < 2:
        raise ValueError("a cone in three variables needs at least two rays")
    for i, r in enumerate(rays):
        if all(c == 0 for c in r):
            raise ValueError("ray %d is zero" % i)
        for j in range(i):
            if _proportional(r, rays[j]):
                raise ValueError("rays %d and %d are the same ray (positive multiples): list each ray once" % (j, i))


def _check_pointed_rays(rays, normals):
    """Every facet normal nonzero, and a linear form positive on every ray (the sum of the normals): otherwise
    two neighbours are opposite or the rays span a cone containing a line."""
    for i, nu in enumerate(normals):
        if all(c == 0 for c in nu):
            raise ValueError("rays %d and %d are proportional: the facet between them is degenerate" % (i, (i + 1) % len(rays)))
    c = [sum(nu[k] for nu in normals) for k in range(3)]
    if any(_dot(c, r) <= 0 for r in rays):
        raise ValueError("the rays do not span a pointed cone (it contains a line, or is not 3-dimensional)")


class Germ:
    def __init__(self, D, R, rays, seed=12345, name=""):
        self.D = P(D) if isinstance(D, str) else D
        self.R = P(R) if isinstance(R, str) else R
        self.rays = [[Fraction(c) for c in r] for r in rays]
        self.rays_in = [tuple(r) for r in self.rays]
        self.seed = seed
        self.dim = len(self.rays[0])
        if any(len(r) != self.dim for r in self.rays) or self.dim not in (1, 2, 3):
            raise ValueError("rays must all have 1, 2 or 3 coordinates")
        if self.dim < 3:
            # pad to three coordinates: the polynomials do not involve the missing variables
            self.rays = [r + [Fraction(0)] * (3 - self.dim) for r in self.rays]
            if self.dim == 1 and len(self.rays) != 1:
                raise ValueError("a cone in one variable is one ray")
            if self.dim == 2 and (len(self.rays) != 2 or self.rays[0][0] * self.rays[1][1] - self.rays[0][1] * self.rays[1][0] == 0):
                raise ValueError("a pointed cone in two variables is spanned by two independent rays")
        self.name = name
        self.rng = random.Random(seed)
        m = len(self.rays)
        self.normals = []
        if self.dim < 3:
            return
        _check_distinct_rays(self.rays)
        for i in range(m):
            nu = _cross(self.rays[i], self.rays[(i + 1) % m])
            other = [self.rays[k] for k in range(m) if k not in (i, (i + 1) % m)]
            if other and _dot(nu, other[0]) < 0:
                nu = [-c for c in nu]
            self.normals.append(nu)
        for i, nu in enumerate(self.normals):
            for r in self.rays:
                if _dot(nu, r) < 0:
                    raise ValueError("rays not in cyclic order / cone not convex")
        if m == 2:
            # a 2-dimensional cone in space (used for the Polya fan and for faces): independent rays suffice
            if all(c == 0 for c in _cross(self.rays[0], self.rays[1])):
                raise ValueError("the two rays are proportional")
        else:
            _check_pointed_rays(self.rays, self.normals)

    # -- faces ---------------------------------------------------------------

    def ray_arcs(self) -> List[ArcData]:
        out = []
        for i, r in enumerate(self.rays):
            sub = [pari(str(c)) * T for c in r]
            Dt = pari.substvec(self.D, [X1, X2, X3], sub)
            Rt = pari.substvec(self.R, [X1, X2, X3], sub)
            ld = lead(Dt, NF())
            if ld is None:
                raise HypothesisFails("D vanishes on ray %d" % i)
            lr = lead(Rt, NF())
            out.append(ArcData("ray%d" % i, ld[0], ld[1], lr[0] if lr else None,
                               lr[1] if lr else None, NF(), 1, x=sub))
        return out

    def facet_arcs(self, Nstart=16) -> List[ArcData]:
        """The 2D faces; for a cone in two variables, its interior (the one sector)."""
        out = []
        m = len(self.rays)
        if self.dim == 1:
            return out
        for i in range(m if self.dim == 3 else 1):
            u, v = self.rays[i], self.rays[(i + 1) % m]
            sub = [pari(str(u[k])) * AA + pari(str(v[k])) * BB for k in range(3)]
            DF = pari.substvec(self.D, [X1, X2, X3], sub)
            RF = pari.substvec(self.R, [X1, X2, X3], sub)
            J = pari.deriv(DF, AA) * pari.deriv(RF, BB) - pari.deriv(DF, BB) * pari.deriv(RF, AA)
            note = ""
            if J == 0:
                # Lemma N (b): every level component of D_F in the open facet reaches its boundary rays
                # with R constant on it, so a maximizer there is matched by one on a ray: no curve needed.
                continue
            Jp = pari.simplify(pari.substvec(J, [AA, BB], [P1, P2]))
            fac = pari.factor(Jp)
            for r in range(int(pari.matsize(fac)[0])):
                h = fac[r, 0]
                if ty(h) != "t_POL" or _total_degree(h) == 0:
                    continue
                if pari.substvec(h, [P1, P2], [0, 0]) != 0:
                    continue
                if pari.poldegree(h, P2) == 0 or pari.poldegree(h, P1) == 0:
                    continue  # a = 0 or b = 0 (an irreducible factor through 0): a boundary ray
                for (s, br) in plane_half_branches(h, sigmas=(1,)):
                    arc = self._eval_plane_arc("facet%d" % i, br, DF, RF, h, Nstart, note)
                    if arc is not None:
                        arc.x = [pari.substvec(c, [AA, BB], arc.x) for c in sub]
                        out.append(arc)
        return out

    def _eval_plane_arc(self, face, br: Branch, DF, RF, h, N, note):
        K = br.K
        n = br.n
        while True:
            bs = br.series(N)
            ab = [T**n, bs]
            # inside the open sector: b > 0
            lb = lead(bs, K)
            if lb is None:
                if _vanishes_plane(P2, h):
                    return None
                N *= 2
                if N > 4096:
                    raise RuntimeError("precision guard in %s (b-series)" % face)
                continue
            if K.sign(lb[1]) <= 0:
                return None
            Ds = pari.substvec(DF, [AA, BB], ab)
            ld = lead(Ds, K)
            if ld is None:
                N *= 2
                if N > 4096:
                    raise ValueError("D appears to vanish on a polar branch of %s" % face)
                continue
            if K.sign(ld[1]) <= 0:
                raise HypothesisFails("D < 0 along a branch in %s: hypothesis D > 0 fails" % face)
            Rs = pari.substvec(RF, [AA, BB], ab)
            lr = lead(Rs, K)
            if lr is None:
                if _vanishes_plane(pari.substvec(RF, [AA, BB], [P1, P2]), h):
                    return ArcData(face, ld[0], ld[1], None, None, K, n, note, x=ab)
                N *= 2
                if N > 4096:
                    raise RuntimeError("precision guard in %s (R-series)" % face)
                continue
            return ArcData(face, ld[0], ld[1], lr[0], lr[1], K, n, note, x=ab)

    def interior_arcs(self, Nstart=16, tries=12) -> List[ArcData]:
        if self.dim < 3:
            return []
        D, R = self.D, self.R
        gD = [pari.deriv(D, v) for v in (X1, X2, X3)]
        gR = [pari.deriv(R, v) for v in (X1, X2, X3)]
        minors = [gD[i] * gR[j] - gD[j] * gR[i] for (i, j) in ((0, 1), (0, 2), (1, 2))]
        curves = []
        if all(mm == 0 for mm in minors):
            # Lemma N (a): R is constant on every level component of D in the open cone, and each
            # component reaches the boundary, so the faces of lower dimension carry the law.
            pass
        else:
            g = pari.gcd(pari.gcd(minors[0], minors[1]), minors[2])
            if ty(g) == "t_POL" and _total_degree(g) > 0:
                mp = [pari.simplify(mm / g) for mm in minors]
                curves.append(("polar curve (surface part removed)", mp))
                fac = pari.factor(pari.simplify(g))
                for r in range(int(pari.matsize(fac)[0])):
                    gi = fac[r, 0]
                    if ty(gi) != "t_POL" or _total_degree(gi) == 0:
                        continue
                    if pari.substvec(gi, [X1, X2, X3], [0, 0, 0]) != 0:
                        continue  # the surface does not pass through the apex
                    gg = [pari.deriv(gi, v) for v in (X1, X2, X3)]
                    for ell in ([pari(1), pari(0), pari(0)], [pari(0), pari(1), pari(0)], [pari(0), pari(0), pari(1)]):
                        # det is linear in ell: if g_i divides it for x1, x2 and x3 it divides it for all ell
                        det = _det3([gg, gD, ell])
                        if det != 0 and not _divides(gi, det):
                            curves.append(("polar surface: level curves", [gi, det]))
                            break
                    else:
                        # grad D is normal to V(g_i) along it, so D is constant (= 0) on the complex
                        # surface V(g_i): by (H) it has no real points in C minus 0 near 0.
                        continue
                    if _total_degree(gi) > 1:
                        curves.append(("polar surface: singular curve", [gi] + gg))
            else:
                curves.append(("polar curve", minors))
        out = []
        for (label, eqs) in curves:
            out.extend(self._space_curve_arcs(label, eqs, Nstart, tries))
        return out

    def _space_curve_arcs(self, label, eqs, N0, tries):
        # V(e_1, ..., e_r) is the same set as V(sqfree(e_1), ...); squarefree parts keep the
        # multiplicity of the components (and so the order of the lifting subresultant) low
        eqs = [e for e in eqs if e != 0]
        if any(ty(e) != "t_POL" for e in eqs):
            return []  # a nonzero constant among the equations: the set is empty
        # Only the germ at 0 matters: an irreducible factor that does not vanish at 0 is a unit near 0 and
        # can be dropped; an equation with no factor through 0 makes the set empty near 0; an equation
        # that is a multiple of another adds nothing (V(e_i) is inside V(e_j) when e_i divides e_j).
        eqs = [_local_part(e) for e in eqs]
        if any(ty(e) != "t_POL" for e in eqs):
            return []
        eqs = sorted(set(str(e) for e in eqs), key=len)
        eqs = [pari(e) for e in eqs]
        kept = []
        for e in sorted(eqs, key=_total_degree):
            if not any(_divides(k, e) for k in kept):
                kept.append(e)
        eqs = kept
        # pairs of the equations themselves, lowest degrees first: V(e_i, e_j) is a curve containing the
        # set when gcd(e_i, e_j) = 1 (extra components are allowed: superset principle), and its
        # resultant has much lower degree than that of random combinations of all equations
        pairs = [(i, j) for i in range(len(eqs)) for j in range(i + 1, len(eqs))]
        pairs.sort(key=lambda ij: _total_degree(eqs[ij[0]]) * _total_degree(eqs[ij[1]]))
        pairs = [ij for ij in pairs if _total_degree(pari.gcd(eqs[ij[0]], eqs[ij[1]])) == 0][:3]
        last_err = None
        for (i, j) in pairs:
            for _ in range(4):
                try:
                    return self._space_curve_arcs_once(label, eqs, N0, 3, pair=(i, j))
                except _Retry as e:
                    last_err = e
        # Every acceptance test below is exact, so any accepted projection is correct; Theorem T only
        # needs the sequence of draws to leave every proper Zariski closed set, which draws from growing
        # ranges do.  The code stops after tries + extra draws (then the caller reports no verdict).
        extra = 48
        for attempt in range(tries + extra):
            width = 3 if attempt < tries else 4 + (attempt - tries) // 3
            try:
                return self._space_curve_arcs_once(label, eqs, N0, width)
            except _Retry as e:
                last_err = e
                continue
        raise RuntimeError("projection kept failing for %s after %d draws: %s" % (label, tries + extra, last_err))

    def _space_curve_arcs_once(self, label, eqs, N0, width=3, pair=None):
        rng = self.rng
        # random rational change x = A y
        while True:
            A = [[pari(rng.randint(-width, width)) for _ in range(3)] for _ in range(3)]
            # the projection direction (third column): nonzero entries of distinct sizes, so that it is
            # not along the special lines (axes, diagonals) that structured inputs tend to contain
            col = [rng.choice([1, -1]) * v for v in rng.sample(range(1, 4 * width + 1), 3)]
            for k in range(3):
                A[k][2] = pari(col[k])
            if pari.matdet(pari.matrix(3, 3, [c for row in A for c in row])) != 0:
                break
        sub = [A[k][0] * P1 + A[k][1] * P2 + A[k][2] * Zv for k in range(3)]
        E = [pari.substvec(e, [X1, X2, X3], sub) for e in eqs]
        if len(E) == 1:
            raise ValueError("a curve needs two equations")
        al = [pari(rng.randint(-width - 2, width + 2)) for _ in E]
        be = [pari(rng.randint(-width - 2, width + 2)) for _ in E]
        if pair is not None:
            a, b = E[pair[0]], E[pair[1]]
        else:
            a = sum((c * e for c, e in zip(al, E)), pari(0))
            b = sum((c * e for c, e in zip(be, E)), pari(0))
        if a == 0 or b == 0:
            raise _Retry("zero combination")
        gab = pari.gcd(a, b)
        if ty(gab) == "t_POL" and _total_degree(gab) > 0:
            raise _Retry("combinations share a factor")
        if pari.poldegree(a, Zv) == 0 or pari.poldegree(b, Zv) == 0:
            raise _Retry("combination free of Z")
        a0 = pari.substvec(a, [P1, P2], [0, 0])
        b0 = pari.substvec(b, [P1, P2], [0, 0])
        if a0 == 0 and b0 == 0:
            raise _Retry("vertical line in the curve")
        res = pari.polresultant(a, b, Zv)
        if res == 0:
            raise _Retry("zero resultant")
        lift = _Lift(a, b)
        fac = pari.factor(pari.simplify(res))
        out = []
        for r in range(int(pari.matsize(fac)[0])):
            hi = fac[r, 0]
            if ty(hi) != "t_POL" or _total_degree(hi) == 0:
                continue
            if pari.substvec(hi, [P1, P2], [0, 0]) != 0:
                continue
            lca = pari.polcoef(a, int(pari.poldegree(a, Zv)), Zv)
            lcb = pari.polcoef(b, int(pari.poldegree(b, Zv)), Zv)
            if _mod_h_zero(lca, hi) and _mod_h_zero(lcb, hi):
                raise _Retry("both leading coefficients vanish on a component")
            den, num = lift.for_component(hi)
            if pari.poldegree(hi, P2) == 0:
                # hi = P1: the branches (0, +-tau) of the line P1 = 0
                halves = [(0, Branch(NF(), 1, [(1, 1, pari(sg))], None)) for sg in (1, -1)]
            else:
                halves = plane_half_branches(hi)
            for (sg, br) in halves:
                arc = self._eval_space_arc(label, sg, br, A, den, num, hi, N0)
                if arc is not None:
                    out.append(arc)
        return out

    def _eval_space_arc(self, label, sg, br: Branch, A, s1p, s0p, hi, N):
        K, n = br.K, br.n
        while True:
            if N > 4096:
                # every doubling below ends mathematically (the proof of Theorem T); this caps them all
                raise RuntimeError("precision guard on an interior arc (%s): more than 4096 terms" % label)
            y2 = br.series(N)
            y1 = sg * T**n + pari("O(t^%d)" % (N + n)) if sg else pari("O(t^%d)" % (N + n))
            s1s = pari.substvec(s1p, [P1, P2], [y1, y2])
            s0s = pari.substvec(s0p, [P1, P2], [y1, y2])
            l1 = lead(s1s, K)
            if l1 is None:
                N *= 2
                if N > 512:
                    # s1 vanishes on this branch (or to very high order): a non-generic projection
                    raise _Retry("first subresultant vanishes along a branch")
                continue
            z = -s0s / s1s
            if ty(z) == "t_SER" and int(pari.valuation(z, T)) <= 0:
                lz = lead(z, K)
                if lz is not None and lz[0] <= 0:
                    return None  # lift does not go to 0
                if lz is None:
                    N *= 2
                    continue
            if serprec(z) < 4:
                N *= 2
                continue
            x = [A[k][0] * y1 + A[k][1] * y2 + A[k][2] * z for k in range(3)]
            # inside the open cone
            inside = True
            redo = False
            for nu in self.normals:
                lin = sum((pari(str(nu[k])) * x[k] for k in range(3)), pari(0))
                ll = lead(lin, K)
                if ll is None:
                    num = sum((pari(str(nu[k])) * (A[k][0] * P1 + A[k][1] * P2) for k in range(3)), pari(0))
                    numz = sum((pari(str(nu[k])) * A[k][2] for k in range(3)), pari(0))
                    if _mod_h_zero(num * s1p - numz * s0p, hi):
                        inside = False
                        break
                    redo = True
                    break
                if K.sign(ll[1]) <= 0:
                    inside = False
                    break
            if redo:
                N *= 2
                continue
            if not inside:
                return None
            Ds = pari.substvec(self.D, [X1, X2, X3], x)
            ld = lead(Ds, K)
            if ld is None:
                N *= 2
                if N > 4096:
                    raise ValueError("D appears to vanish on an interior arc")
                continue
            if K.sign(ld[1]) <= 0:
                raise HypothesisFails("D < 0 along an interior arc: hypothesis D > 0 fails")
            Rs = pari.substvec(self.R, [X1, X2, X3], x)
            lr = lead(Rs, K)
            if lr is None:
                if self._R_vanishes_on(hi, A, s0p, s1p):
                    return ArcData("interior", ld[0], ld[1], None, None, K, n, label, x=x)
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, n, label, x=x)

    def _R_vanishes_on(self, hi, A, s0, s1):
        sub = [A[k][0] * P1 + A[k][1] * P2 + A[k][2] * Zv for k in range(3)]
        Rz = pari.substvec(self.R, [X1, X2, X3], sub)
        if Rz == 0:
            return True
        d = int(pari.poldegree(Rz, Zv))
        s0m = pari.Mod(s0, hi)
        s1m = pari.Mod(s1, hi)
        acc = pari.Mod(0, hi)
        for k in range(d + 1):
            acc += pari.Mod(pari.polcoef(Rz, k, Zv), hi) * (-s0m) ** k * s1m ** (d - k)
        return acc == 0

    # -- the law -------------------------------------------------------------

    def decide(self, Nstart=16, check=True) -> Result:
        """The law by Theorem PC.  With check=True the hypotheses are tested first: D(0) = R(0) = 0 and
        (H) by check_H.  HypothesisFails (a ValueError) when (H) is shown to fail; any other exception from the
        test of (H) is a failure to compute, not a verdict."""
        z = [pari(0)] * 3
        if pari.substvec(self.D, [X1, X2, X3], z) != 0 or pari.substvec(self.R, [X1, X2, X3], z) != 0:
            raise ValueError("D(0) = R(0) = 0 is required")
        if check:
            ok, _, why = check_H(str(self.D), self.rays_in, seed=self.seed)
            if not ok:
                raise HypothesisFails("hypothesis (H) fails: %s" % why)
        if self.R == 0:
            return Result("zero", None, None, None, [], ["R = 0: rho = 0"])
        arcs = self.ray_arcs() + self.facet_arcs(Nstart) + self.interior_arcs(Nstart)
        best_q = None
        best = []
        for arc in arcs:
            off = arc.offers()
            if off is None:
                continue
            q, Bv = off
            if best_q is None or q < best_q:
                best_q, best = q, [arc]
            elif q == best_q:
                best.append(arc)
        if best_q is None:
            return Result("zero", None, None, None, arcs, ["no arc with R > 0: rho = 0"])
        # the largest B at the smallest q, compared exactly
        Bs = [(arc.B_exact(), arc) for arc in best]
        for (b, a) in Bs:
            a.B_exact_value = b
        Bx, arc = Bs[0]
        for (b, a) in Bs[1:]:
            if b > Bx:
                Bx, arc = b, a
        mp = _minpoly_of(Bx)
        Bv = arc.offers()[1]
        res = Result("power", best_q, Bv, mp, arcs)
        res.B_exact = Bx
        return res


class _Retry(Exception):
    pass


class _LazySubres:
    """s1, s0 of the first subresultant of a, b in Z as polynomials, computed on first use only."""

    def __init__(self, a, b):
        self.a, self.b, self.val = a, b, None

    def get(self):
        if self.val is None:
            self.val = _subres1(self.a, self.b)
        return self.val


def _total_degree(f):
    if ty(f) != "t_POL":
        return 0
    L = pari("lam")
    vs = list(pari.variables(f))
    g = pari.substvec(f, vs, [v * L for v in vs])
    return int(pari.poldegree(g, L))


def _local_part(h):
    """The product of the distinct irreducible factors of h that vanish at 0 (h's germ at 0 up to a unit);
    a nonzero constant when there is none."""
    fac = pari.factor(h)
    out = pari(1)
    for r in range(int(pari.matsize(fac)[0])):
        g = fac[r, 0]
        if ty(g) == "t_POL" and pari.substvec(g, [X1, X2, X3], [0, 0, 0]) == 0:
            out *= g
    return out


def _squarefree_part(h):
    fac = pari.factor(h)
    out = pari(1)
    for r in range(int(pari.matsize(fac)[0])):
        g = fac[r, 0]
        if ty(g) == "t_POL":
            out *= g
    return out


def _strip_coordinate_factors(h, vs):
    for v in vs:
        while h != 0 and pari.substvec(h, [v], [0]) == 0:
            h = pari.simplify(h / v)
    return h


def _divides(g, f):
    """Does the polynomial g divide f in Q[variables]?"""
    if f == 0:
        return True
    q = pari.simplify(f / g)
    if ty(q) in ("t_INT", "t_FRAC"):
        return True
    return _is_polynomial(q)


def _is_polynomial(q):
    k = ty(q)
    if k in ("t_INT", "t_FRAC"):
        return True
    if k != "t_POL":
        return False
    v = pari.variable(q)
    return all(_is_polynomial(pari.polcoef(q, i, v)) for i in range(int(pari.poldegree(q, v)) + 1))


def _vanishes_plane(F, h):
    """Does h divide F (both in Q[P1, P2])?"""
    return _divides(h, F)


def _mod_h_zero(F, h):
    """F vanishes on V(h): exact reduction in Q(P1)[P2]/(h)."""
    return pari.Mod(F, h) == 0


def _det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def _subres(a, b, k, Zv=Zv):
    """Coefficients [s_k0, ..., s_kk] of the k-th subresultant S_k of a, b in Z (Bareiss determinants)."""
    m = int(pari.poldegree(a, Zv))
    n = int(pari.poldegree(b, Zv))
    if n > m:
        a, b, m, n = b, a, n, m
    if k > n:
        raise _Retry("subresultant of too high order")
    if k == n:
        # S_n is lc(b)^(m-n-1) b (b itself when m = n); the constant does not matter here
        return [pari.polcoef(b, j, Zv) for j in range(n + 1)]
    top = m + n - k - 1          # degree of the highest row
    rows = []
    for r in range(n - k):
        sh = n - k - 1 - r
        rows.append([pari.polcoef(a, d - sh, Zv) if d - sh >= 0 else pari(0) for d in range(top, -1, -1)])
    for r in range(m - k):
        sh = m - k - 1 - r
        rows.append([pari.polcoef(b, d - sh, Zv) if d - sh >= 0 else pari(0) for d in range(top, -1, -1)])
    size = m + n - 2 * k
    if size <= 0:
        raise _Retry("subresultant of too high order")
    base = list(range(0, size - 1))   # columns Z^top .. Z^(k+1)
    out = []
    for j in range(k + 1):
        cols = base + [top - j]
        entries = [rows[r][c] for r in range(size) for c in cols]
        out.append(_det_interp(entries, size, (n - k) * _deg_in(a, P1) + (m - k) * _deg_in(b, P1)))
    return out


def _deg_in(f, v):
    d = pari.poldegree(f, v)
    return max(int(d), 0) if f != 0 else 0


def _det_interp(entries, size, dP1):
    """det of a size x size matrix with entries in Q[P1, P2] (or with series entries): for polynomial
    entries, evaluate P1 at dP1 + 1 integers, take univariate Bareiss determinants and interpolate."""
    if any(ty(e) == "t_SER" for e in entries) or not any(
            ty(e) == "t_POL" and pari.poldegree(e, P1) > 0 for e in entries):
        return pari.matdet(pari.matrix(size, size, entries), 1)
    xs = list(range(dP1 + 1))
    vals = []
    for v in xs:
        ev = [pari.substvec(e, [P1], [v]) for e in entries]
        vals.append(pari.matdet(pari.matrix(size, size, ev), 1))
    # interpolate each coefficient in P2
    dP2 = max((int(pari.poldegree(vv, P2)) for vv in vals if vv != 0), default=0)
    res = pari(0)
    xv = pari.vector(len(xs), xs)
    for e in range(dP2 + 1):
        ys = pari.vector(len(xs), [pari.polcoef(vv, e, P2) for vv in vals])
        poly = pari.polinterpolate(xv, ys, P1)
        res += poly * P2**e
    return res


def _subres1(a, b, Zv=Zv):
    """(s1, s0) of the first subresultant S_1 = s1 Z + s0."""
    s = _subres(a, b, 1, Zv)
    return s[1], s[0]


class _Lift:
    """Z on a component V(h) of the projection: the root of the first nonzero subresultant S_k,
    accepted only when S_k is s_kk (Z - z)^k on V(h) (checked exactly)."""

    def __init__(self, a, b):
        self.a, self.b, self.cache = a, b, {}

    def sub(self, k):
        if k not in self.cache:
            self.cache[k] = _subres(self.a, self.b, k)
        return self.cache[k]

    def for_component(self, h, kmax=None):
        if kmax is None:
            kmax = int(min(pari.poldegree(self.a, Zv), pari.poldegree(self.b, Zv)))
        for k in range(1, kmax + 1):
            s = self.sub(k)
            if not _mod_h_zero(s[k], h):
                skk, skm = s[k], s[k - 1]
                for j in range(k - 1):
                    lhs = s[j] * (k * skk) ** (k - j)
                    rhs = skk * pari.binomial(k, j) * skm ** (k - j)
                    if not _mod_h_zero(lhs - rhs, h):
                        raise _Retry("two lifts over one plane component")
                return k * skk, skm   # Z = -skm / (k skk)
        raise _Retry("no subresultant of order <= %d is nonzero on a component" % kmax)


def _minpoly_of(x: RealAlg):
    """The minimal polynomial over Q (in X, integer coefficients) of a real algebraic number: the
    irreducible factor of its defining polynomial with a root in its isolating interval (Sturm, exact)."""
    f = sum((pari(Fraction(c).numerator) / pari(Fraction(c).denominator) * Xv ** k
             for k, c in enumerate(x.p)), pari(0))
    fac = pari.factor(f)
    for r in range(int(pari.matsize(fac)[0])):
        g = fac[r, 0]
        if pari.poldegree(g, Xv) < 1:
            continue
        cs = _primitive(_pcoeffs(g, Xv))
        if count_roots(cs, x.lo, x.hi) == 1:
            return g / pari.content(g)
    raise ArithmeticError("no factor has the root")


def lowest_form_positive(D, rays, Nmax=64):
    """A fast sufficient test of (H): the lowest homogeneous part D_d of D is > 0 on the closed cone minus 0.

    The cone is split into simplicial cones (a fan from the first ray); on each, D_d(a r0 + b r1 + c r2) is a
    form H in barycentric coordinates, and by Polya's theorem H > 0 on the closed simplex iff for some N every
    coefficient of (a + b + c)^N H is > 0.  All arithmetic is exact.  Returns (d, N) when certified, else None.
    If it holds, D >= c|x|^d on the cone near 0 and no smaller exponent works (D = O(|x|^d)).
    """
    Germ("x1^2+x2^2+x3^2", "x1", rays)    # refuses rays that are not in cyclic order: the fan needs it
    f = pari(D)
    lam = pari("lam")
    g = pari.substvec(f, [X1, X2, X3], [X1 * lam, X2 * lam, X3 * lam])
    if g == 0:
        return None
    d = int(pari.valuation(g, lam))
    Dd = pari.polcoef(g, d, lam)
    rays = [tuple(r) + (0,) * (3 - len(r)) for r in rays]
    m = len(rays)
    if m == 1:
        simplices = [(rays[0],)]
    elif m == 2:
        simplices = [(rays[0], rays[1])]
    else:
        simplices = [(rays[0], rays[i], rays[i + 1]) for i in range(1, m - 1)]
    U = [pari("pa"), pari("pb"), pari("pc")]
    Nmax_used = 0
    for sx in simplices:
        k = len(sx)
        u = U[:k]
        sub = [sum((pari(str(sx[j][c])) * u[j] for j in range(k)), pari(0)) for c in range(3)]
        H = pari.substvec(Dd, [X1, X2, X3], sub)
        ssum = sum(u, pari(0))
        N, ok = 0, False
        while N <= Nmax:
            P = H * ssum ** N
            tot = d + N
            ok, hopeless = True, False
            if k == 1:
                c = pari.polcoef(P, tot, u[0])
                ok = c > 0
                hopeless = not ok
            else:
                for i in range(tot + 1):
                    Pi = pari.polcoef(P, i, u[0])
                    rng = [tot - i] if k == 2 else range(tot - i + 1)
                    for j in rng:
                        c = pari.polcoef(Pi, j, u[1])
                        if k == 3:
                            c = pari.polcoef(c, tot - i - j, u[2])
                        if not c > 0:
                            ok = False
                            # a vertex coefficient is the value at that vertex: no N can help
                            if i == tot or (k == 2 and i == 0) or (k == 3 and i == 0 and j in (0, tot)):
                                hopeless = True
                            break
                    if not ok:
                        break
            if ok or hopeless:
                break
            N = 1 if N == 0 else 2 * N
        if not ok:
            return None
        Nmax_used = max(Nmax_used, N)
    return d, Nmax_used


def positive_linear_form(rays) -> List[Fraction]:
    """A linear form c . x with c . r > 0 for every ray r of the pointed cone (so c . x > 0 on C minus 0).

    3 variables: the sum of the inward facet normals (a ray lies on exactly two facets, and every other
    normal is > 0 on it).  2 variables: the sum of the two inward normals of the rays.  1 variable: the ray."""
    R = [[Fraction(c) for c in r] + [Fraction(0)] * (3 - len(r)) for r in rays]
    dim = len(rays[0])
    if dim == 1 or len(R) == 1:
        c = R[0]
    elif dim == 2 or len(R) == 2:
        (a1, b1, _), (a2, b2, _) = R[0], R[1]
        n1 = [-b1, a1, Fraction(0)]
        if n1[0] * a2 + n1[1] * b2 < 0:
            n1 = [-x for x in n1]
        n2 = [-b2, a2, Fraction(0)]
        if n2[0] * a1 + n2[1] * b1 < 0:
            n2 = [-x for x in n2]
        c = [n1[k] + n2[k] for k in range(3)]
    else:
        m = len(R)
        c = [Fraction(0)] * 3
        for i in range(m):
            nu = _cross(R[i], R[(i + 1) % m])
            other = [R[k] for k in range(m) if k not in (i, (i + 1) % m)]
            if _dot(nu, other[0]) < 0:
                nu = [-x for x in nu]
            c = [c[k] + nu[k] for k in range(3)]
    if any(sum(c[k] * r[k] for k in range(3)) <= 0 for r in R):
        raise ValueError("no positive linear form found: is the cone pointed?")
    return c


def check_H(D, rays, seed=5, method="linear", polya=True):
    """Exact test of (H): D > 0 on C minus 0 near 0, and the Lojasiewicz exponent L of D on C.

    First a Polya certificate that D's lowest form is > 0 on the cone.  Otherwise (Proposition H') take a
    linear form l > 0 on C minus 0 (positive_linear_form): the slices C cap {l = r} are compact, and
    min{D : x in C, l(x) = r} is attained on the polar curves of (l, D) in the faces (Lemma M with an
    equality constraint; grad of l on a face never vanishes).  So (H) holds iff D has a positive leading
    coefficient along every half-branch of those curves, and then D >= c |x|^L on C near 0 with
    L = max over the half-branches of ord D / ord l (l is comparable to |x| on C), and no smaller L works.
    method="sphere" uses |x|^2 in place of l (the original Proposition H; higher degrees, kept for checks).
    Returns (holds, L as Fraction or None, reason).
    """
    # the cone first: Germ refuses rays that are not in cyclic order (the Polya fan relies on the order)
    Germ("x1^2+x2^2+x3^2", D, rays, seed=seed)
    fast = lowest_form_positive(D, rays) if polya else None
    if fast is not None:
        d, Np = fast
        return True, Fraction(d), "the lowest form of D (degree %d) is > 0 on the cone (Polya certificate, N = %d)" % (d, Np)
    if method == "sphere":
        N, scale, what = "x1^2+x2^2+x3^2", 2, "(|x|^2, D) (Proposition H)"
    else:
        c = positive_linear_form(rays)
        N = "+".join("(%s)*%s" % (c[k], v) for k, v in enumerate(("x1", "x2", "x3")) if c[k] != 0)
        scale, what = 1, "(l, D) with l = %s (Proposition H')" % N
    g = Germ(N, D, rays, seed=seed)
    # No exception here is a finding about D: the engine's own checks speak of its first function, which
    # is l or |x|^2, positive on C minus 0.  A failure to compute propagates (germ3d: UNDECIDED); the
    # findings about D are the two tests below.
    try:
        arcs = g.ray_arcs() + g.facet_arcs() + g.interior_arcs()
    except HypothesisFails as e:
        # about the first function (l or |x|^2), which is > 0 on C minus 0: not a finding about D
        raise RuntimeError("the test of (H) failed to compute: %s" % e) from e
    L = Fraction(0)
    for a in arcs:
        if a.beta is None:
            return False, None, "D vanishes identically on a polar arc in %s" % a.face
        if a.K.sign(a.b) <= 0:
            return False, None, "D < 0 along a polar arc in %s" % a.face
        L = max(L, Fraction(scale * a.beta, a.alpha))
    return True, L, "D > 0 along every polar arc of " + what


def _main(argv):
    import argparse
    ap = argparse.ArgumentParser(description="Exact law of a 3D cornered germ by polar curves (Theorem PC).")
    ap.add_argument("D", help="polynomial in x1, x2, x3, PARI syntax, e.g. '(x1-x3^2)^2+x2^2+x3^6'")
    ap.add_argument("R")
    ap.add_argument("--rays", default="1,1,1;-1,1,1;-1,-1,1;1,-1,1",
                    help="rays of the cone in cyclic order, 'a,b,c;d,e,f;...' (default: the square pyramid)")
    a = ap.parse_args(argv)
    rays = [tuple(Fraction(c) for c in r.split(",")) for r in a.rays.split(";")]
    ok, L, why = check_H(a.D, rays)
    if not ok:
        print("hypothesis (H) fails:", why)
        return 1
    res = Germ(a.D, a.R, rays).decide(check=False)
    print("D >= c|x|^%s on the cone" % L)
    if res.q is None:
        print("rho = 0 near 0: zero response (Delta = 0 for small s)")
    elif res.q >= 1:
        print("q = %s >= 1: zero response (Delta = 0 for small s); B = %s, minimal polynomial %s"
              % (res.q, pari.precision(res.B, 20), res.B_minpoly))
    else:
        print("q = %s, B = %s (minimal polynomial %s)" % (res.q, pari.precision(res.B, 20), res.B_minpoly))
        print("Delta(s) ~ C s^%s with C = %s" % (res.gamma(), pari.precision(res.C(), 20)))
    return 0


if __name__ == "__main__":
    import sys as _sys
    raise SystemExit(_main(_sys.argv[1:]))
