"""Exact real algebraic numbers, standard library only.

A number is a squarefree polynomial with integer coefficients and an open rational interval (lo, hi)
that contains exactly one of its real roots (and no root at the ends), or an exact Fraction.  Order,
equality, sums, products and positive rational powers are exact: equality is decided by a gcd,
order by refining intervals until they separate, and sums and products by resultants.

Used by gitcalculator.cone_site to compare and glue laws (q, B) exactly, and by the germ3d receipts.
"""

from __future__ import annotations

import math
from fractions import Fraction
from functools import total_ordering
from typing import List, Sequence, Union

Q = Fraction
Poly = List[Fraction]   # coefficients, lowest degree first


# ---------------------------------------------------------------------- polynomials over Q

def trim(p: Sequence) -> Poly:
    p = [Q(c) for c in p]
    while p and p[-1] == 0:
        p.pop()
    return p


def deg(p: Poly) -> int:
    return len(p) - 1


def ev(p: Poly, x: Fraction) -> Fraction:
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def padd(p: Poly, q: Poly) -> Poly:
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def pscale(p: Poly, c) -> Poly:
    return trim([c * a for a in p])


def pmul(p: Poly, q: Poly) -> Poly:
    if not p or not q:
        return []
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return trim(out)


def pdivmod(p: Poly, q: Poly):
    p = list(p)
    if not q:
        raise ZeroDivisionError
    out = [Q(0)] * max(len(p) - len(q) + 1, 1)
    lq = q[-1]
    while len(p) >= len(q) and p:
        k = len(p) - len(q)
        c = p[-1] / lq
        out[k] = c
        for i, b in enumerate(q):
            p[i + k] -= c * b
        p = trim(p)
    return trim(out), p


def pgcd(p: Poly, q: Poly) -> Poly:
    """Monic gcd; each remainder is scaled to integer coefficients with gcd 1 (no growth over Q)."""
    p, q = trim(p), trim(q)
    while q:
        p, q = q, _positive_normal(pdivmod(p, q)[1])
    if not p:
        return []
    return pscale(p, 1 / p[-1])


def deriv(p: Poly) -> Poly:
    return trim([i * p[i] for i in range(1, len(p))])


_SQF_CACHE: dict = {}


def squarefree(p: Poly) -> Poly:
    """The squarefree part, primitive (cached: RealAlg and root isolation ask for it repeatedly)."""
    p = trim(p)
    key = tuple(p)
    hit = _SQF_CACHE.get(key)
    if hit is not None:
        return list(hit)
    g = pgcd(p, deriv(p))
    out = primitive(p) if deg(g) <= 0 else primitive(pdivmod(p, g)[0])
    if len(_SQF_CACHE) >= 64:
        _SQF_CACHE.pop(next(iter(_SQF_CACHE)))
    _SQF_CACHE[key] = tuple(out)
    _SQF_CACHE.setdefault(tuple(out), tuple(out))
    return out


def primitive(p: Poly) -> Poly:
    """Integer coefficients with gcd 1 and positive leading coefficient."""
    p = trim(p)
    if not p:
        return p
    den = 1
    for c in p:
        den = den * c.denominator // math.gcd(den, c.denominator)
    ints = [int(c * den) for c in p]
    g = 0
    for c in ints:
        g = math.gcd(g, c)
    s = 1 if ints[-1] > 0 else -1
    return [Q(s * c // g) for c in ints]


def resultant(p: Poly, q: Poly) -> Fraction:
    p, q = trim(p), trim(q)
    if not p or not q:
        return Q(0)
    m, n = deg(p), deg(q)
    if n == 0:
        return q[0] ** m
    if m == 0:
        return p[0] ** n
    r = pdivmod(p, q)[1]
    if not r:
        return Q(0)
    k = deg(r)
    sign = -1 if (m * n) % 2 else 1
    return sign * q[-1] ** (m - k) * resultant(q, r)


def interpolate(xs: Sequence[Fraction], ys: Sequence[Fraction]) -> Poly:
    """The polynomial of degree < len(xs) through the points (Newton form)."""
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    p: Poly = [coef[-1]]
    for i in range(n - 2, -1, -1):
        p = padd(pmul(p, [-xs[i], Q(1)]), [coef[i]])
    return trim(p)


def taylor_shift_neg(q: Poly, x: Fraction) -> Poly:
    """q(x - y) as a polynomial in y."""
    out: Poly = []
    base = [x, Q(-1)]
    pw: Poly = [Q(1)]
    for c in q:
        out = padd(out, pscale(pw, c))
        pw = pmul(pw, base)
    return out


def _positive_normal(p: Poly) -> Poly:
    """p times a positive rational: integer coefficients with gcd 1 (the sign is kept, so a Sturm sequence
    stays one)."""
    p = trim(p)
    if not p:
        return p
    den = 1
    for c in p:
        den = den * c.denominator // math.gcd(den, c.denominator)
    ints = [int(c * den) for c in p]
    g = 0
    for c in ints:
        g = math.gcd(g, c)
    return [Q(c // g) for c in ints]


_STURM_CACHE: dict = {}
_STURM_CACHE_SIZE = 64


def sturm(p: Poly) -> List[Poly]:
    """The Sturm sequence of p, each member scaled by a positive constant to integer coefficients with gcd 1
    (which keeps the sign changes, and keeps the coefficients from growing like raw remainders over Q).
    Cached: isolating several roots of one polynomial builds its sequence once."""
    key = tuple(trim(p))
    hit = _STURM_CACHE.get(key)
    if hit is not None:
        return hit
    seq = [_positive_normal(p), _positive_normal(deriv(p))]
    while seq[-1]:
        r = pdivmod(seq[-2], seq[-1])[1]
        if not r:
            break
        seq.append(_positive_normal(pscale(r, -1)))
    if len(_STURM_CACHE) >= _STURM_CACHE_SIZE:
        _STURM_CACHE.pop(next(iter(_STURM_CACHE)))
    _STURM_CACHE[key] = seq
    return seq


def _changes(seq, x) -> int:
    vals = [ev(s, x) for s in seq]
    vals = [v for v in vals if v != 0]
    return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))


def count_roots(p: Poly, lo: Fraction, hi: Fraction, seq=None) -> int:
    """Number of distinct real roots of p in (lo, hi]."""
    seq = seq or sturm(p)
    return _changes(seq, lo) - _changes(seq, hi)


# ---------------------------------------------------------------------- numbers

Number = Union["RealAlg", Fraction, int]


@total_ordering
class RealAlg:
    __slots__ = ("p", "lo", "hi", "_exact")

    def __init__(self, p: Poly, lo: Fraction, hi: Fraction):
        self.p = primitive(squarefree(p))
        self.lo, self.hi = Q(lo), Q(hi)
        self._exact = None
        if self.lo >= self.hi:
            raise ValueError("empty interval")
        if ev(self.p, self.lo) == 0 or ev(self.p, self.hi) == 0 or count_roots(self.p, self.lo, self.hi) != 1:
            raise ValueError("the interval must hold exactly one root, none at its ends")
        if deg(self.p) == 1:
            self._exact = -self.p[0] / self.p[1]

    # constructors -------------------------------------------------------
    @staticmethod
    def rational(x) -> "RealAlg":
        x = Q(x)
        return RealAlg([-x, Q(1)], x - 1, x + 1)

    @staticmethod
    def root_near(p: Sequence, approx: Union[str, float, Fraction], radius: Fraction = Q(1, 10**30)) -> "RealAlg":
        """The root of p closest to approx (decimal string, float or Fraction)."""
        p = primitive(squarefree(trim(p)))
        c = Q(approx) if not isinstance(approx, float) else Q(approx)
        seq = sturm(p)
        r = Q(radius)
        for _ in range(400):
            lo, hi = c - r, c + r
            if ev(p, lo) != 0 and ev(p, hi) != 0:
                n = count_roots(p, lo, hi, seq)
                if n == 1:
                    return RealAlg(p, lo, hi)
                if n > 1:
                    r /= 2
                    continue
            r *= 2
        raise ValueError("no root of the polynomial near %s" % approx)

    # basics ---------------------------------------------------------------
    def is_rational(self):
        return self._exact is not None

    def exact(self):
        return self._exact

    def refine(self, steps: int = 1):
        for _ in range(steps):
            if self._exact is not None:
                e = self._exact
                w = (self.hi - self.lo) / 4
                self.lo, self.hi = e - w, e + w
                continue
            mid = (self.lo + self.hi) / 2
            v = ev(self.p, mid)
            if v == 0:
                self._exact = mid
                self.p = [-mid, Q(1)]
                self.lo, self.hi = mid - (self.hi - self.lo) / 4, mid + (self.hi - self.lo) / 4
                continue
            if (ev(self.p, self.lo) > 0) != (v > 0):
                self.hi = mid
            else:
                self.lo = mid

    def width(self):
        return self.hi - self.lo

    def interval(self, width: Fraction):
        while self.width() > width:
            self.refine(4)
        return self.lo, self.hi

    def __float__(self):
        if self._exact is not None:
            return float(self._exact)
        self.interval(Q(1, 2**60) * (abs(self.lo) + 1))
        return float((self.lo + self.hi) / 2)

    def decimal(self, digits: int = 20) -> str:
        if self._exact is not None and self._exact.denominator == 1:
            return str(self._exact.numerator)
        lo, hi = self.interval(Q(1, 10**(digits + 2)))
        mid = (lo + hi) / 2
        s = "-" if mid < 0 else ""
        mid = abs(mid)
        ip = int(mid)
        fp = mid - ip
        dig = str(int(fp * 10**digits)).rjust(digits, "0")
        return "%s%d.%s" % (s, ip, dig)

    def sign(self) -> int:
        if self._exact is None and self.lo < 0 < self.hi and ev(self.p, Q(0)) == 0:
            return 0          # 0 is a root in the interval, hence the isolated root
        if self._exact is not None:
            return (self._exact > 0) - (self._exact < 0)
        while self.lo < 0 < self.hi:
            self.refine()
        return 1 if self.lo >= 0 else -1

    # order -------------------------------------------------------------------
    def _cmp(self, other: "RealAlg") -> int:
        if self._exact is not None and other._exact is not None:
            return (self._exact > other._exact) - (self._exact < other._exact)
        g = pgcd(self.p, other.p)
        if deg(g) >= 1:
            lo, hi = max(self.lo, other.lo), min(self.hi, other.hi)
            if lo < hi:
                if ev(g, lo) != 0 and ev(g, hi) != 0 and count_roots(g, lo, hi) >= 1:
                    return 0
        for _ in range(100000):
            if self.hi <= other.lo:
                return -1
            if other.hi <= self.lo:
                return 1
            self.refine()
            other.refine()
        raise ArithmeticError("comparison did not separate")

    def __eq__(self, other):
        return self._cmp(as_alg(other)) == 0

    def __lt__(self, other):
        return self._cmp(as_alg(other)) < 0

    def __hash__(self):
        return hash(tuple(self.p))

    # arithmetic --------------------------------------------------------------
    def __add__(self, other):
        return _binary(self, as_alg(other), "+")

    __radd__ = __add__

    def __mul__(self, other):
        return _binary(self, as_alg(other), "*")

    __rmul__ = __mul__

    def __neg__(self):
        return RealAlg([c * (-1) ** i for i, c in enumerate(self.p)], -self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_alg(other))

    def inverse(self) -> "RealAlg":
        if self.sign() == 0:
            raise ZeroDivisionError
        while self.lo < 0 < self.hi:
            self.refine()
        lo, hi = sorted((1 / self.lo, 1 / self.hi)) if self.lo != 0 and self.hi != 0 else (None, None)
        if lo is None:
            self.refine(4)
            return self.inverse()
        return _isolate(list(reversed(self.p)), lo, hi, lambda: self._narrow_inv())

    def _narrow_inv(self):
        self.refine(2)
        return sorted((1 / self.lo, 1 / self.hi))

    def __truediv__(self, other):
        return self * as_alg(other).inverse()

    def power(self, e: Fraction) -> "RealAlg":
        """self ** e for a positive number and a rational e."""
        e = Q(e)
        if self.sign() <= 0:
            raise ValueError("powers are taken of positive numbers only")
        if e < 0:
            return self.power(-e).inverse()
        if e == 0:
            return RealAlg.rational(1)
        a, b = e.numerator, e.denominator
        if self._exact is not None:
            r = self._exact ** a
            root = _rational_root(r, b)
            if root is not None:
                return RealAlg.rational(root)
            st = {"extra": 0}

            def narrower():
                st["extra"] += 64
                return _root_bounds(r, r, b, st["extra"])
            l, h = _root_bounds(r, r, b)
            return _isolate([-r] + [Q(0)] * (b - 1) + [Q(1)], l, h, narrower)
        # z = x^a: resultant of p(y) and z - y^a in y, by interpolation over z
        dz = deg(self.p)
        zs = [Q(k) for k in range(dz + 1)]
        ys = [resultant(self.p, [Q(z)] + [Q(0)] * (a - 1) + [Q(-1)]) for z in zs]
        pz = interpolate(zs, ys)
        # y^b = z
        py: Poly = []
        for i, c in enumerate(pz):
            py = padd(py, [Q(0)] * (i * b) + [c])
        while self.lo <= 0:
            self.refine()

        def bounds():
            lo_a, hi_a = self.lo ** a, self.hi ** a
            w = hi_a - lo_a
            # resolve the b-th roots finer than the current width, so the bounds keep shrinking
            extra = max(0, w.denominator.bit_length() - w.numerator.bit_length()) // b + 8
            return _root_bounds(lo_a, hi_a, b, extra)
        lo, hi = bounds()
        return _isolate(py, lo, hi, lambda: (self.refine(8), bounds())[1])


def as_alg(x) -> RealAlg:
    if isinstance(x, RealAlg):
        return x
    return RealAlg.rational(Q(x))


def _rational_root(r: Fraction, b: int):
    def iroot(n):
        if n < 0:
            return None
        k = int(round(n ** (1.0 / b))) if n < 2**1000 else int(math.isqrt(n)) if b == 2 else None
        if k is None:
            return None
        for c in (k - 1, k, k + 1):
            if c >= 0 and c**b == n:
                return c
        return None
    n, d = iroot(r.numerator), iroot(r.denominator)
    if n is None or d is None:
        return None
    return Q(n, d)


def _iroot_floor(n: int, b: int) -> int:
    """floor(n^(1/b)) for an integer n >= 0 (exact integer Newton iteration)."""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + b - 1) // b)
    while True:
        y = ((b - 1) * x + n // x ** (b - 1)) // b
        if y >= x:
            break
        x = y
    while x ** b > n:
        x -= 1
    while (x + 1) ** b <= n:
        x += 1
    return x


def _root_bounds(lo: Fraction, hi: Fraction, b: int, extra: int = 0):
    """Rationals l <= lo^(1/b) and h >= hi^(1/b) (0 <= lo < hi), exactly, with about 200 + extra
    significant bits whatever the size of lo and hi."""
    def bits_for(x):
        if x <= 0:
            return 200 + extra
        mag = (x.denominator.bit_length() - x.numerator.bit_length()) // b
        return max(0, mag) + 200 + extra
    k = bits_for(lo)
    l = Q(0) if lo <= 0 else Q(_iroot_floor(lo.numerator * 2 ** (b * k) // lo.denominator, b), 2**k)
    k = bits_for(hi)
    h = Q(_iroot_floor(-(-hi.numerator * 2 ** (b * k) // hi.denominator), b) + 1, 2**k)
    return l, h


def _isolate(p: Poly, lo: Fraction, hi: Fraction, narrower) -> RealAlg:
    p = primitive(squarefree(trim(p)))
    seq = sturm(p)
    for _ in range(2000):
        if lo < hi and ev(p, lo) != 0 and ev(p, hi) != 0 and count_roots(p, lo, hi, seq) == 1:
            return _snap(RealAlg(p, lo, hi))
        lo, hi = narrower()
    raise ArithmeticError("could not isolate the result")


def _snap(x: RealAlg) -> RealAlg:
    """Replace x by an exact Fraction when it is one with a small denominator (a cheap exact test)."""
    if x._exact is not None:
        return x
    x.interval(Q(1, 10**24))
    mid = (x.lo + x.hi) / 2
    for bound in (10, 10**3, 10**6, 10**9):
        r = mid.limit_denominator(bound)
        if x.lo < r < x.hi and ev(x.p, r) == 0:
            return RealAlg.rational(r)
    return x


def _binary(x: RealAlg, y: RealAlg, op: str) -> RealAlg:
    if x._exact is not None and y._exact is not None:
        return RealAlg.rational(x._exact + y._exact if op == "+" else x._exact * y._exact)
    dx, dy = deg(x.p), deg(y.p)
    n = dx * dy
    zs = [Q(k) for k in range(n + 1)]
    vals = []
    for z in zs:
        if op == "+":
            q = taylor_shift_neg(y.p, z)                   # y.p(z - t) in t
        else:
            # t^dy * y.p(z / t) in t
            q = [y.p[dy - i] * z ** (dy - i) for i in range(dy + 1)]
            q = list(reversed(q))
            q = [y.p[k] * z ** k for k in range(dy + 1)][::-1]
        vals.append(resultant(x.p, q))
    pz = interpolate(zs, vals)
    if not pz:
        raise ArithmeticError("degenerate resultant")

    def bounds():
        if op == "+":
            return x.lo + y.lo, x.hi + y.hi
        cs = [a * b for a in (x.lo, x.hi) for b in (y.lo, y.hi)]
        return min(cs), max(cs)

    def narrower():
        x.refine(2)
        y.refine(2)
        return bounds()
    lo, hi = bounds()
    return _isolate(pz, lo, hi, narrower)
