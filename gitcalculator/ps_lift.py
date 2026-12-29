"""Exact Hensel lifting of candidate branches of a local curve (standard library only).

Step 3 of the certified power-series route of docs/RESEARCH_COMPLETE_ND.md.  Input: n - 1 polynomial
equations f = (f_1, ..., f_{n-1}) in Q[x_1, ..., x_n] whose zero set near 0 is a curve (step 1), and a
candidate branch at 0 (step 2): an index a, an integer L >= 1, a constant c in a number field K, and
truncated series y_b(tau) in K[tau] for the other coordinates b, meaning

    x_a = c tau^L,     x_b = y_b(tau)     (b != a).

Output: a LiftedBranch whose coefficients are exact to as many terms as asked for, with a certificate
that the series is the Taylor expansion of a true analytic arc of V(f) through 0, and that this arc is an
irreducible component (a branch) of the germ V(f)_0 along which V(f) is reduced.

The certificate (Newton-Tougeron form of Hensel's lemma in the complete DVR A = K[[tau]])
------------------------------------------------------------------------------------------
Put F_i(tau, y) = f_i(c tau^L, y) in A[y], y = (y_b)_{b != a}, J(y) = det(dF_i/dy_b).  For y0 in A^(n-1),
let m = min_i v(F_i(tau, y0)) and e = v(J(y0)) (v = order in tau).  If

    m >= 2e + 1,                                                                         (T)

there is exactly one y* in A^(n-1) with F(tau, y*) = 0 and v(y* - y0) >= e + 1, and it satisfies
v(y* - y0) >= m - e.  Proof: Newton's step y1 = y0 - adj(J) F(y0) / J(y0) is in A^(n-1) because
v(adj(J) F) >= m > e; v(y1 - y0) >= m - e >= e + 1, so J(y1) = J(y0) mod tau^(e+1) and v(J(y1)) = e; and
by Taylor's formula F(y1) = F(y0) + DF(y0)(y1 - y0) + O(|y1 - y0|^2) = O(tau^(2(m - e))), so (T) holds
again with m1 >= 2(m - e) > m.  The steps converge (their orders tend to infinity) to y* with
v(y* - y0) >= m - e.  Uniqueness: two solutions y, y' in the ball differ by w with
0 = DF(y) w + O(w^2), so w = -DF(y)^(-1) O(w^2) has order >= 2 v(w) - e > v(w) unless w = 0.

Consequences used here (each checked exactly in K, nothing numerical):
* the first m - e coefficients of y0 are those of y* ("exact terms");
* y*(0) = 0 when y0(0) = 0 (an arc through the origin), since m - e >= 1;
* y* is algebraic over K(tau) (an isolated, unramified point of the generic fibre, as J(y*) != 0), hence
  convergent: tau -> (c tau^L, y*(tau)) is an analytic arc in V(f);
* J(y*) != 0 means rank DF = n - 1 at the arc's points tau != 0 near 0: V(f) is a smooth curve there, so
  the arc is not inside a component of dimension >= 2; it is a branch of V(f)_0 and V(f) is reduced along
  it (Jacobian criterion);
* primitivity is decided exactly: for a prime p | L and zeta a primitive p-th root of 1, y*(zeta tau) is
  the unique solution near y0(zeta tau) (x_a is unchanged).  If every exponent k <= e with a nonzero
  coefficient is divisible by p, then y0(zeta tau) is in the uniqueness ball of y0, so y*(zeta tau) =
  y*(tau) and y* is a series in tau^p: the parametrization is reduced to L / p.  Otherwise the two series
  differ at an exact term, and the parametrization is not invariant under zeta.  So L is the multiplicity of
  the branch's projection to x_a (its contribution, counted over C, to the local degree of x_a on V(f));
* "not a branch" is certified too, when the candidate says that its first P0 terms are exact if it is a
  branch (e.g. plane Puiseux series of the coordinate eliminants): then a true branch y' has
  v(y' - y0) >= P0, so v(F(y0)) >= P0; a computed v(F(y0)) < P0 proves that the candidate is no branch.

Fields
------
K = Q[w]/(mod) with mod squarefree (irreducible is not needed: a zero divisor met while inverting splits
mod, and the factor carrying the embedded root is kept, decided exactly by Sturm counts for a real
embedding).  Elements are tuples of d Fractions (coefficients of w^0..w^(d-1)).  The embedding is
("real", lo, hi): the unique root of mod in (lo, hi), rational ends; ("complex", re, im): a numerical
label only (no zero divisors may be met then); or None (Q, or an abstract field).

Polynomials are dicts {exponent tuple: coefficient (int, Fraction, or str)} as in experiments/complete_4d.

Interface with the other steps
------------------------------
* Step 1 gives eqs: n - 1 polynomials (dicts, n = 4: three; n = 5: four), whose zero set near 0 is a curve.
* Step 2 gives each candidate as Candidate(n, a, L, c, K, series, exact_terms, label): K = Field(mod,
  embedding, irreducible=True) with mod the minimal polynomial (lowest degree first) of the generator of
  the coefficient field and embedding ("real", lo, hi) or ("complex", re, im); c = +-1 (real half-branch
  x_a = sigma tau^L, tau > 0) or 1 (a branch over C); series[b] the coefficients of tau^0, tau^1, ... of x_b
  (each a rational or a coefficient list in w).  exact_terms (optional) lets a wrong candidate be rejected
  with a certificate.  Any number of terms will do: too few just costs Newton steps, and if Hensel's
  condition cannot be reached, NotCertified says how far it got (m, e).
* lift / lift_all return LiftedBranch objects: br.series(N) gives exact coefficients of every coordinate to
  order N (lifting further on demand), br.L is the multiplicity of x_a on the branch (primitive), br.cert
  the numbers of the certificate, verify(eqs, br) re-checks it.  Step 4 counts sum(L * [K:Q]) over the
  distinct branches against the local multiplicity (see same_branch for the tau -> zeta tau symmetry).
* For the law (polar4d._eval_combo), the series in tau of each coordinate are exact to any order, so the
  leading terms of F, G and of the facet forms along the arc are read off exactly; the engine only needs
  to convert br.series(N) into its own series type.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

from .realalg import count_roots, pdivmod, pgcd, trim

Q = Fraction


class LiftError(Exception):
    """Base class of the outcomes that are not a certified branch."""


class NotCertified(LiftError):
    """Hensel's hypothesis (T) could not be reached within the caps.  Nothing is claimed."""

    def __init__(self, msg, m=None, e=None, prec=None):
        super().__init__(msg)
        self.m, self.e, self.prec = m, e, prec


class NotABranch(LiftError):
    """Certified: the candidate is not a branch of V(f) at 0 (its claimed-exact terms fail an equation,
    or it does not go through 0)."""

    def __init__(self, msg, order=None):
        super().__init__(msg)
        self.order = order


class FieldSplit(Exception):
    """Internal: a zero divisor of K was met; K is replaced by the factor of its modulus that carries
    the embedded root."""

    def __init__(self, factor):
        super().__init__("modulus splits")
        self.factor = factor


# ---------------------------------------------------------------------------------- number fields

def _q(c) -> Fraction:
    if isinstance(c, Fraction):
        return c
    if isinstance(c, int):
        return Fraction(c)
    return Fraction(str(c))


class Field:
    """Q[w]/(mod), mod squarefree of degree d >= 1 (None: Q).  See the module docstring."""

    def __init__(self, mod: Optional[Sequence] = None, embedding=None, name: str = "w",
                 irreducible: bool = False):
        if mod is None:
            mod = [0, 1]                      # Q = Q[w]/(w)
            embedding = embedding or ("real", Q(-1), Q(1))
        mod = trim([_q(c) for c in mod])
        if len(mod) < 2:
            raise ValueError("modulus of degree >= 1 needed")
        lc = mod[-1]
        self.mod = [c / lc for c in mod]      # monic
        self.d = len(self.mod) - 1
        self.embedding = embedding
        self.name = name
        # mod not known irreducible: every element found nonzero is tested for a common factor with mod
        # (a zero divisor), which splits the field (FieldSplit), so that "nonzero" always means nonzero
        # at the embedded root
        self.irreducible = irreducible or self.d == 1
        self._units = set()
        if embedding is not None and embedding[0] == "real":
            lo, hi = _q(embedding[1]), _q(embedding[2])
            if count_roots(self.mod, lo, hi) != 1:
                raise ValueError("the real embedding interval must hold exactly one root of the modulus")
            self.embedding = ("real", lo, hi)
        d = self.d
        # red[k] = w^k reduced, for k = d .. 2d - 2
        self._red = {}
        cur = [-c for c in self.mod[:d]]       # w^d
        for k in range(d, 2 * d - 1):
            self._red[k] = tuple(cur)
            # multiply by w
            top = cur[-1]
            nxt = [Q(0)] + cur[:-1]
            cur = [nxt[i] - top * self.mod[i] for i in range(d)]
        self._red_int = None
        if all(c.denominator == 1 for r in self._red.values() for c in r):
            self._red_int = {k: tuple(int(c) for c in r) for k, r in self._red.items()}
        self.zero = tuple([Q(0)] * d)
        self.one = tuple([Q(1)] + [Q(0)] * (d - 1))

    def is_q(self):
        return self.d == 1

    def __repr__(self):
        if self.d == 1:
            return "Field(Q)"
        return "Field(mod=%s, embedding=%s)" % ([str(c) for c in self.mod], self.embedding)

    # elements --------------------------------------------------------------------------------

    def elt(self, x) -> tuple:
        """An element from a rational, a coefficient list in w (any length, reduced mod mod), or an
        element already."""
        if isinstance(x, tuple) and len(x) == self.d and all(isinstance(c, Fraction) for c in x):
            return x
        if isinstance(x, (list, tuple)):
            p = trim([_q(c) for c in x])
            if len(p) > self.d:
                p = pdivmod(p, self.mod)[1]
            p = list(p) + [Q(0)] * (self.d - len(p))
            return tuple(p)
        return tuple([_q(x)] + [Q(0)] * (self.d - 1))

    def gen(self) -> tuple:
        return self.elt([0, 1])

    def add(self, x, y):
        return tuple(a + b for a, b in zip(x, y))

    def sub(self, x, y):
        return tuple(a - b for a, b in zip(x, y))

    def neg(self, x):
        return tuple(-a for a in x)

    def scal(self, q, x):
        return tuple(q * a for a in x)

    def is_zero(self, x):
        """Exact: x = 0 in the field (raises FieldSplit when x is a zero divisor of Q[w]/(mod))."""
        if not any(x):
            return True
        if not self.irreducible and x not in self._units:
            g = pgcd(trim(list(x)), self.mod)
            if len(g) > 1:
                raise FieldSplit(g)
            self._units.add(x)
        return False

    def mul(self, x, y):
        d = self.d
        if d == 1:
            return (x[0] * y[0],)
        z = [Q(0)] * (2 * d - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        z[i + j] += a * b
        for k in range(2 * d - 2, d - 1, -1):
            c = z[k]
            if c:
                r = self._red[k]
                for i in range(d):
                    z[i] += c * r[i]
        return tuple(z[:d])

    def _reduce_int(self, z):
        """Reduce an integer vector z (coefficients of w^0..w^(2d-2)) mod the modulus: d Fractions
        (integers when the modulus is integral)."""
        d = self.d
        ri = self._red_int
        if ri is not None:
            z = list(z)
            for t in range(2 * d - 2, d - 1, -1):
                c = z[t]
                if c:
                    rr = ri[t]
                    for i in range(d):
                        z[i] += c * rr[i]
            return z[:d]
        z = [Q(c) for c in z]
        for t in range(2 * d - 2, d - 1, -1):
            c = z[t]
            if c:
                rr = self._red[t]
                for i in range(d):
                    z[i] += c * rr[i]
        return z[:d]

    def inv(self, x):
        if self.d == 1:
            if not x[0]:
                raise ZeroDivisionError("division by 0 in Q")
            return (1 / x[0],)
        p = trim(list(x))
        if not p:
            raise ZeroDivisionError("division by 0 in K")
        if not self.irreducible:
            self.is_zero(x)
        # extended Euclid: s p + t mod = g
        r0, r1 = list(self.mod), p
        s0, s1 = [], [Q(1)]
        while r1:
            qq, rr = pdivmod(r0, r1)
            r0, r1 = r1, rr
            s0, s1 = s1, _psub(s0, _pmul(qq, s1))
        g = r0
        if len(g) > 1:
            raise FieldSplit([c / g[-1] for c in g])
        return self.elt([c / g[0] for c in s0])

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def power(self, x, k):
        out = self.one
        b = x
        while k:
            if k & 1:
                out = self.mul(out, b)
            k >>= 1
            if k:
                b = self.mul(b, b)
        return out

    def poly(self, x) -> List[Fraction]:
        return trim(list(x))

    def to_str(self, x) -> str:
        p = self.poly(x)
        if not p:
            return "0"
        terms = []
        for i, c in enumerate(p):
            if c:
                terms.append(str(c) if i == 0 else "(%s)*%s^%d" % (c, self.name, i))
        return " + ".join(terms)

    # real embedding --------------------------------------------------------------------------

    def sign(self, x) -> int:
        """Exact sign of x under the real embedding."""
        if self.is_zero(x):
            return 0
        if self.d == 1:
            return 1 if x[0] > 0 else -1
        if self.embedding is None or self.embedding[0] != "real":
            raise ValueError("sign needs a real embedding")
        p = trim(list(x))
        g = pgcd(p, self.mod)
        if len(g) > 1:
            lo, hi = self.embedding[1], self.embedding[2]
            if count_roots(g, lo, hi) == 1:
                return 0          # x vanishes at the embedded root (mod is reducible)
        lo, hi = self.embedding[1], self.embedding[2]
        while True:
            a, b = _interval_eval(p, lo, hi)
            if a > 0:
                return 1
            if b < 0:
                return -1
            mid = (lo + hi) / 2
            if count_roots(self.mod, lo, mid) == 1:
                hi = mid
            else:
                lo = mid
            self.embedding = ("real", lo, hi)

    def split(self, factor) -> "Field":
        """The field Q[w]/(g) for the factor g of mod (or mod/g) that carries the embedded root."""
        other = pdivmod(self.mod, factor)[0]
        if self.embedding is not None and self.embedding[0] == "real":
            lo, hi = self.embedding[1], self.embedding[2]
            g = factor if count_roots(factor, lo, hi) == 1 else other
            return Field(g, ("real", lo, hi), self.name)
        raise NotCertified("the modulus is reducible and the embedding is not real: pass an irreducible "
                           "modulus")

    def reduce_from(self, other: "Field", x) -> tuple:
        """Map an element of the field `other` (whose modulus is a multiple of ours, same w) into this
        field."""
        return self.elt(list(x))


def _pmul(p, q):
    if not p or not q:
        return []
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return trim(out)


def _psub(p, q):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(n)])


def _interval_eval(p, lo, hi):
    """Rational bounds of p on [lo, hi] (Horner in interval arithmetic)."""
    a = b = Q(0)
    for c in reversed(p):
        prods = (a * lo, a * hi, b * lo, b * hi)
        a, b = min(prods) + c, max(prods) + c
    return a, b


# ---------------------------------------------------------------------------- truncated series

def _naive_mul(K, A, B, r):
    out = [K.zero] * r
    for i, x in enumerate(A):
        if any(x):
            for j in range(r - i):
                y = B[j]
                if any(y):
                    out[i + j] = K.add(out[i + j], K.mul(x, y))
    return out


def _common_den(vecs):
    den = 1
    for v in vecs:
        for q in v:
            dq = q.denominator
            if dq != 1 and den % dq:
                den = den * dq // math.gcd(den, dq)
    return den


def _pack(ints, nbytes):
    """sum_i ints[i] 2^(8 nbytes i) for signed ints with |ints[i]| < 2^(8 nbytes - 1): biased digits,
    one bytes join (linear time), then the bias removed."""
    half = 1 << (8 * nbytes - 1)
    raw = b"".join((v + half).to_bytes(nbytes, "little") for v in ints)
    return int.from_bytes(raw, "little") - _bias(len(ints), nbytes)


_BIAS = {}


def _bias(count, nbytes):
    key = (count, nbytes)
    v = _BIAS.get(key)
    if v is None:
        half = (1 << (8 * nbytes - 1)).to_bytes(nbytes, "little")
        v = int.from_bytes(half * count, "little")
        if len(_BIAS) > 256:
            _BIAS.clear()
        _BIAS[key] = v
    return v


def _unpack(C, count, nbytes):
    """Inverse of _pack for the first count digits of C (each |digit| < 2^(8 nbytes - 1))."""
    half = 1 << (8 * nbytes - 1)
    total = count * nbytes
    C = (C + _bias(count, nbytes)) & ((1 << (8 * total)) - 1)
    raw = C.to_bytes(total, "little")
    fb = int.from_bytes
    return [fb(raw[i:i + nbytes], "little") - half for i in range(0, total, nbytes)]


def _kronecker_mul(K, A, Bv, r):
    """The first r coefficients of the product, by one big-integer product (Kronecker substitution in
    tau and w), then reduction mod K's modulus.  Exact."""
    d = K.d
    stride = 2 * d - 1 if d > 1 else 1
    da, db = _common_den(A), _common_den(Bv)
    ia = [q.numerator * (da // q.denominator) for v in A for q in v]
    ib = [q.numerator * (db // q.denominator) for v in Bv for q in v]
    ma = max(abs(v) for v in ia)
    mb = max(abs(v) for v in ib)
    if ma == 0 or mb == 0:
        return [K.zero] * r
    bits = ma.bit_length() + mb.bit_length() + (r * d).bit_length() + 2
    nb = (bits + 7) // 8
    if stride > d:
        pad = [0] * (stride - d)
        ia = [x for k in range(r) for x in ia[k * d:(k + 1) * d] + pad]
        ib = [x for k in range(r) for x in ib[k * d:(k + 1) * d] + pad]
    C = _pack(ia, nb) * _pack(ib, nb)
    slots = _unpack(C, r * stride, nb)
    den = da * db
    out = []
    for k in range(r):
        z = slots[k * stride:(k + 1) * stride]
        if d > 1:
            z = K._reduce_int(z)
        out.append(tuple(Fraction(c, den) for c in z))
    return out


class Series:
    """Truncated power series over a Field: coefficients of tau^0 .. tau^(prec-1)."""

    __slots__ = ("K", "c", "prec")

    def __init__(self, K: Field, coeffs, prec: int):
        self.K = K
        cs = list(coeffs[:prec])
        cs += [K.zero] * (prec - len(cs))
        self.c = cs
        self.prec = prec

    @staticmethod
    def zero(K, prec):
        return Series(K, [], prec)

    def val(self) -> Optional[int]:
        """Order (None when zero to this precision)."""
        isz = self.K.is_zero
        for k, x in enumerate(self.c):
            if not isz(x):
                return k
        return None

    def trunc(self, prec):
        return Series(self.K, self.c[:prec], min(prec, self.prec))

    def __add__(self, o):
        p = min(self.prec, o.prec)
        add = self.K.add
        return Series(self.K, [add(x, y) for x, y in zip(self.c[:p], o.c[:p])], p)

    def __sub__(self, o):
        p = min(self.prec, o.prec)
        sub = self.K.sub
        return Series(self.K, [sub(x, y) for x, y in zip(self.c[:p], o.c[:p])], p)

    def __mul__(self, o):
        p = min(self.prec, o.prec)
        K = self.K
        a, b = self.c[:p], o.c[:p]
        # skip leading zeros (orders add)
        va = next((i for i, x in enumerate(a) if any(x)), None)
        vb = next((i for i, x in enumerate(b) if any(x)), None)
        if va is None or vb is None or va + vb >= p:
            return Series(K, [], p)
        r = p - va - vb                       # number of product coefficients to compute
        A, Bv = a[va:va + r], b[vb:vb + r]
        if r * r * K.d * K.d <= 64:
            prod = _naive_mul(K, A, Bv, r)
        else:
            prod = _kronecker_mul(K, A, Bv, r)
        return Series(K, [K.zero] * (va + vb) + prod, p)

    def scale(self, x):
        mul = self.K.mul
        return Series(self.K, [mul(x, y) for y in self.c], self.prec)

    def neg(self):
        return Series(self.K, [self.K.neg(y) for y in self.c], self.prec)

    def shift_down(self, e):
        """Divide by tau^e (the first e coefficients must be 0)."""
        assert all(self.K.is_zero(x) for x in self.c[:e])
        return Series(self.K, self.c[e:], self.prec - e)

    def inverse(self):
        """1 / self for a unit (nonzero constant term)."""
        K = self.K
        a0inv = K.inv(self.c[0])
        out = [a0inv]
        for k in range(1, self.prec):
            s = K.zero
            for j in range(1, k + 1):
                if any(self.c[j]) and any(out[k - j]):
                    s = K.add(s, K.mul(self.c[j], out[k - j]))
            out.append(K.neg(K.mul(s, a0inv)))
        return Series(K, out, self.prec)


# ---------------------------------------------------------------------------- polynomial systems

def _poly_dict(f, n) -> Dict[tuple, Fraction]:
    items = f.items() if isinstance(f, dict) else f
    out: Dict[tuple, Fraction] = {}
    for m, c in items:
        m = tuple(int(e) for e in m)
        if len(m) != n:
            raise ValueError("monomial %r has %d exponents, expected %d" % (m, len(m), n))
        c = _q(c)
        if c:
            out[m] = out.get(m, Q(0)) + c
    return {m: c for m, c in out.items() if c}


class _System:
    """F_i(tau, y) = f_i(c tau^L, y) and its Jacobian in y, as nested Horner trees over tau-polynomials."""

    def __init__(self, eqs, n, a, L, c, K: Field):
        self.n, self.a, self.L, self.K = n, a, L, K
        self.ys = [b for b in range(n) if b != a]
        k = n - 1
        self.k = k
        cpow = {}

        def sub(f):
            # {y-exponent: {tau-degree: K element}}
            out: Dict[tuple, Dict[int, tuple]] = {}
            for mon, coef in f.items():
                ea = mon[self.a]
                if ea not in cpow:
                    cpow[ea] = K.power(c, ea)
                ym = tuple(mon[b] for b in self.ys)
                t = out.setdefault(ym, {})
                x = K.scal(coef, cpow[ea])
                deg = L * ea
                t[deg] = K.add(t.get(deg, K.zero), x)
            return {ym: {dg: x for dg, x in t.items() if any(x)} for ym, t in out.items()}

        self.F = [sub(f) for f in eqs]
        self.DF = [[self._deriv(Fi, j) for j in range(k)] for Fi in self.F]
        self.maxdeg = [0] * k
        for Fi in self.F:
            for ym in Fi:
                for j in range(k):
                    self.maxdeg[j] = max(self.maxdeg[j], ym[j])

    def _deriv(self, Fi, j):
        K = self.K
        out = {}
        for ym, t in Fi.items():
            e = ym[j]
            if e == 0:
                continue
            nm = list(ym)
            nm[j] -= 1
            out[tuple(nm)] = {dg: K.scal(Q(e), x) for dg, x in t.items()}
        return out

    def _tau_series(self, t, prec):
        cs = [self.K.zero] * prec
        for dg, x in t.items():
            if dg < prec:
                cs[dg] = x
        return Series(self.K, cs, prec)

    def _eval_poly(self, P, pw, prec):
        """Horner in y_0, then y_1, ...: P is {y-exponent: tau-poly}; pw[j][e] = y_j^e."""
        if not P:
            return Series.zero(self.K, prec)
        return self._horner(list(P.items()), 0, pw, prec)

    def _horner(self, items, j, pw, prec):
        if j == self.k:
            acc = Series.zero(self.K, prec)
            for _, t in items:
                acc = acc + self._tau_series(t, prec)
            return acc
        groups: Dict[int, list] = {}
        for ym, t in items:
            groups.setdefault(ym[j], []).append((ym, t))
        degs = sorted(groups, reverse=True)
        acc = None
        prev = None
        for e in degs:
            val = self._horner(groups[e], j + 1, pw, prec)
            if acc is None:
                acc = val
            else:
                acc = acc * pw[j][prev - e] + val
            prev = e
        if prev:
            acc = acc * pw[j][prev]
        return acc

    def powers(self, y: List[Series], prec):
        pw = []
        for j in range(self.k):
            row = [None] * (self.maxdeg[j] + 1)
            row[0] = Series(self.K, [self.K.one], prec)
            for e in range(1, self.maxdeg[j] + 1):
                row[e] = row[e - 1] * y[j]
            pw.append(row)
        return pw

    def evaluate(self, y: List[Series], prec, jac=True, prec_j=None):
        """F(tau, y) mod tau^prec and, if jac, the Jacobian matrix mod tau^prec_j (default prec)."""
        y = [s.trunc(prec) if s.prec >= prec else Series(self.K, s.c, prec) for s in y]
        pw = self.powers(y, prec)
        f = [self._eval_poly(Fi, pw, prec) for Fi in self.F]
        if not jac:
            return f, None
        pj = prec if prec_j is None else min(prec_j, prec)
        if pj < prec:
            pw = [[s.trunc(pj) for s in row] for row in pw]
        J = [[self._eval_poly(Dij, pw, pj) for Dij in row] for row in self.DF]
        return f, J


def _det(M):
    k = len(M)
    if k == 1:
        return M[0][0]
    if k == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    acc = None
    for j in range(k):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        t = M[0][j] * _det(minor)
        if acc is None:
            acc = t
        elif j % 2:
            acc = acc - t
        else:
            acc = acc + t
    return acc


def _adj_times(M, v):
    """adj(M) v, with adj(M)[i][j] = (-1)^(i+j) det(M without row j, column i)."""
    k = len(M)
    if k == 1:
        return [v[0]]
    out = []
    for i in range(k):
        acc = None
        for j in range(k):
            minor = [row[:i] + row[i + 1:] for r, row in enumerate(M) if r != j]
            t = _det(minor) * v[j]
            if (i + j) % 2:
                t = t.neg()
            acc = t if acc is None else acc + t
        out.append(acc)
    return out


# ---------------------------------------------------------------------------- candidates and branches

class Candidate:
    """x_a = c tau^L, x_b = series[b] (b != a), coefficients in K.

    series: dict b -> list of coefficients (tau^0, tau^1, ...) or dict {k: coefficient}; coefficients are
    rationals, coefficient lists in w, or K elements.  exact_terms: if given, the first exact_terms
    coefficients of each series are claimed to be those of the true branch if the candidate is a branch
    (used only to certify NotABranch).  label: free text."""

    def __init__(self, n, a, L, c, K: Field, series, exact_terms=None, label=""):
        self.n, self.a, self.L, self.K = int(n), int(a), int(L), K
        if self.L < 1:
            raise ValueError("L >= 1")
        self.c = K.elt(c)
        if K.is_zero(self.c):
            raise ValueError("c must be nonzero")
        self.series = {}
        for b in range(self.n):
            if b == self.a:
                continue
            s = series.get(b, [])
            if isinstance(s, dict):
                top = max(s) + 1 if s else 0
                s = [s.get(k, 0) for k in range(top)]
            self.series[b] = [K.elt(x) for x in s]
        self.exact_terms = exact_terms
        self.label = label

    def length(self):
        return max([len(s) for s in self.series.values()] + [1])


class LiftedBranch:
    """A certified branch tau -> (x_a = c tau^L, x_b = y_b(tau)) of V(f) at 0.

    exact: the number E of leading coefficients known exactly (E >= e + 1).  cert: the numbers of the last
    exact check of (T): m (a lower bound for the order of F(tau, y)), e = v(det J), prec (evaluation
    precision).  series(N) lifts further as needed and returns the exact coefficients of tau^0..tau^(N-1)
    of every coordinate (x_a included).  primitive: L is the multiplicity of the projection to x_a."""

    def __init__(self, system: _System, eqs, cand: Candidate, y: List[Series], m, e, prec, steps):
        self._sys = system
        self._eqs = eqs
        self.n, self.a, self.L, self.c, self.K = cand.n, cand.a, system.L, cand.c, system.K
        self.label = cand.label
        self._y = y
        self.m, self.e, self.prec = m, e, prec
        self.exact = m - e
        self.newton_steps = steps
        self.primitive = None
        self.reduced_from = None

    @property
    def cert(self):
        return {"m": self.m, "e": self.e, "prec": self.prec, "exact": self.exact, "L": self.L,
                "newton_steps": self.newton_steps, "primitive": self.primitive}

    def coords(self) -> List[int]:
        return self._sys.ys

    def series(self, N) -> Dict[int, List[tuple]]:
        """Exact coefficients tau^0..tau^(N-1) of every coordinate."""
        if self.exact < N:
            self._extend(N)
        out = {}
        K = self.K
        xa = [K.zero] * N
        if self.L < N:
            xa[self.L] = self.c
        out[self.a] = xa
        for j, b in enumerate(self._sys.ys):
            cs = self._y[j].c[:N]
            out[b] = cs + [K.zero] * (N - len(cs))
        return out

    def _extend(self, N, cap=1 << 14):
        while True:
            try:
                y, m, e, prec, steps = _newton(self._sys, self._y, self.m, self.e, self.prec, N, cap)
                break
            except FieldSplit as fs:
                # a zero divisor of Q[w]/(mod): continue in the factor that carries the embedded root;
                # every element tested nonzero so far stays nonzero there, so (m, e) still hold
                K2 = self.K.split(fs.factor)
                self.c = K2.elt(list(self.c))
                self._y = [Series(K2, [K2.elt(list(x)) for x in s.c], s.prec) for s in self._y]
                self.K = K2
                self._sys = _System([_poly_dict(f, self.n) for f in self._eqs], self.n, self.a, self.L,
                                    self.c, K2)
        self._y, self.m, self.e, self.prec = y, m, e, prec
        self.exact = m - e
        self.newton_steps += steps

    def leading(self, b, N=None):
        """(order, coefficient) of coordinate b, or None if zero below the exact terms."""
        if b == self.a:
            return self.L, self.c
        N = N or self.exact
        cs = self.series(N)[b]
        for k, x in enumerate(cs):
            if not self.K.is_zero(x):
                return k, x
        return None

    def as_dict(self, N=None):
        N = N or self.exact
        S = self.series(N)
        return {"a": self.a, "L": self.L, "c": self.K.to_str(self.c), "field": repr(self.K),
                "cert": self.cert,
                "series": {b: [self.K.to_str(x) for x in S[b]] for b in sorted(S)}}


def _ival(f: List[Series], prec):
    vs = [s.val() for s in f]
    vs = [prec if v is None else v for v in vs]
    return min(vs)


def _newton_step(sysm: _System, y, f, J, m, e, t):
    """y - adj(J) F / det J, correct to order t (the coefficients of tau^0..tau^(t-1)).

    With F = tau^m F' and det J = tau^e u: delta = tau^(m-e) adj(J) F' u^(-1), so it needs F mod
    tau^(t+e) and J mod tau^(t - m + 2e) (for t = 2(m - e): F to 2m - e, J only to m)."""
    r = t - (m - e)                    # terms of adj(J) F' u^(-1) needed
    if r <= 0:
        return [s.trunc(t) for s in y]
    if any(s.prec < m + r for s in f) or any(x.prec < r + e for row in J for x in row):
        raise AssertionError("Newton step called with too little precision")
    Jr = [[x.trunc(r + e) for x in row] for row in J]
    d = _det(Jr)
    if d.val() != e:
        raise AssertionError("det J order differs from e")
    u = d.shift_down(e).trunc(r).inverse()
    Jadj = [[x.trunc(r) for x in row] for row in Jr]
    fs = [s.shift_down(m).trunc(r) for s in f]
    num = _adj_times(Jadj, fs)
    out = []
    K = sysm.K
    for j in range(sysm.k):
        dl = (num[j] * u).c[:r]
        delta = Series(K, [K.zero] * (m - e) + dl, t)
        yj = Series(K, y[j].c[:t], t)
        out.append(yj - delta)
    return out


def _check_jac_order(sysm, y, e, need):
    """Exact v(det J(y)), evaluated to precision need (> e expected)."""
    _, J = sysm.evaluate(y, need, prec_j=need)
    return _det(J).val()


def _newton(sysm: _System, y, m, e, prec, N, cap):
    """Newton steps from y, where (T) holds with (m, e) (m the order of F(tau, y) when m < prec, a lower
    bound when m == prec), until m - e >= N.  Returns (y, m, e, prec)."""
    steps = 0
    T = max(N + e, 2 * e + 1)              # the order of F that gives N exact terms
    while m < T:
        t = min(2 * (m - e), T)            # order reached by this step
        pf, pj = t + e, t - m + 2 * e
        if pf > cap:
            raise NotCertified("precision cap %d reached while lifting" % cap, m, e, prec)
        f, J = sysm.evaluate(y, pf, prec_j=pj)
        m_now = _ival(f, pf)
        if m_now < m:
            raise AssertionError("order of F dropped when the precision was raised")
        if m_now > m:
            m, prec = m_now, pf            # m was a lower bound: use the true order
            continue
        y = _newton_step(sysm, y, f, J, m, e, t)
        steps += 1
        # the following step's precisions, or the final check at T
        t2 = min(2 * (t - e), T)
        pf2 = max(t2 + e, t) if t < T else T
        pf2 = min(pf2, cap)
        f2, J2 = sysm.evaluate(y, pf2, prec_j=e + 1)
        m2 = _ival(f2, pf2)
        e2 = _det(J2).val()
        if e2 != e:
            # impossible when (T) held (J(y1) = J(y0) mod tau^(e+1)); a bug if it happens
            raise AssertionError("Jacobian order changed in a certified Newton step")
        if m2 < min(t, pf2):
            raise AssertionError("Newton step did not reach order %d" % t)
        m, prec = m2, pf2
    return y, m, e, prec, steps


def lift(eqs, cand: Candidate, N: int = 0, max_prec: int = 1 << 12, max_uncertified_steps: int = 8,
         min_prec: int = 8) -> LiftedBranch:
    """Certify the candidate as a branch of V(eqs) at 0 and lift it to at least N exact terms.

    eqs: n - 1 polynomials in n variables.  Raises NotABranch (certified), NotCertified (nothing
    claimed).  A zero divisor of K is handled by splitting K (real embedding) and starting again."""
    while True:
        try:
            return _lift(eqs, cand, N, max_prec, max_uncertified_steps, min_prec)
        except FieldSplit as fs:
            K2 = cand.K.split(fs.factor)
            cand = Candidate(cand.n, cand.a, cand.L, list(cand.c), K2,
                             {b: [list(x) for x in s] for b, s in cand.series.items()},
                             cand.exact_terms, cand.label)


def _lift(eqs, cand: Candidate, N, max_prec, max_unc, min_prec):
    n = cand.n
    if len(eqs) != n - 1:
        raise ValueError("need n - 1 = %d equations, got %d" % (n - 1, len(eqs)))
    polys = [_poly_dict(f, n) for f in eqs]
    K = cand.K
    sysm = _System(polys, n, cand.a, cand.L, cand.c, K)
    k = n - 1
    for b, s in cand.series.items():
        if s and not K.is_zero(s[0]):
            raise NotABranch("coordinate x%d of the candidate does not vanish at tau = 0" % (b + 1), 0)
    P0 = cand.length()
    y = [Series(K, cand.series[b], max(P0, 1)) for b in sysm.ys]
    # certified rejection from claimed-exact terms
    if cand.exact_terms:
        pe = int(cand.exact_terms)
        yt = [Series(K, s.c[:pe], pe) for s in y]
        f, _ = sysm.evaluate(yt, pe, jac=False)
        mv = _ival(f, pe)
        if mv < pe:
            raise NotABranch("an equation has a nonzero term of order %d < %d along the claimed-exact "
                             "terms" % (mv, pe), mv)
    prec = max(2 * P0, min_prec)
    unc = 0
    while True:
        f, J = sysm.evaluate(y, prec)
        m = _ival(f, prec)
        e = _det(J).val()
        if e is None:
            if prec >= max_prec:
                raise NotCertified("det of the Jacobian vanishes to order >= %d along the candidate: the "
                                   "equations may not be reduced along it" % prec, m, None, prec)
            prec = min(2 * prec, max_prec)
            continue
        if m >= 2 * e + 1:
            break
        if m == prec and prec < max_prec:
            prec = min(max(2 * prec, 2 * e + 2), max_prec)
            continue
        if m <= e or unc >= max_unc or m == prec:
            raise NotCertified("Hensel's condition fails: order of F is %d, order of det J is %d (need "
                               "%d); more candidate terms are needed" % (m, e, 2 * e + 1), m, e, prec)
        if prec < 4 * (m - e) + e:
            prec = min(4 * (m - e) + e, max_prec)
            continue
        # uncertified Newton step at the full precision (the result is certified afterwards, or not at
        # all; without (T) the order of F need not double)
        y = _newton_step(sysm, y, f, J, m, e, prec - e)
        unc += 1
        prec = max(prec, 2 * e + 2)
    # (T) holds at (y, m, e, prec)
    br = LiftedBranch(sysm, eqs, cand, y, m, e, prec, unc)
    if unc:
        br.moved = _moved(cand, br)
    else:
        br.moved = None
    br = _make_primitive(eqs, br, max_prec)
    if N:
        br.series(N)
    return br


def _moved(cand, br):
    """When uncertified steps were taken: the first order at which the certified branch differs from the
    candidate's given terms (None: it agrees with all of them)."""
    S = br.series(min(br.exact, cand.length()))
    for b, s in cand.series.items():
        for kk, x in enumerate(s[:br.exact]):
            if not br.K.is_zero(br.K.sub(S[b][kk], x)):
                return kk
    return None


def _primes(L):
    out, p = [], 2
    while p * p <= L:
        if L % p == 0:
            out.append(p)
            while L % p == 0:
                L //= p
        p += 1
    if L > 1:
        out.append(L)
    return out


def _make_primitive(eqs, br: LiftedBranch, max_prec):
    """Reduce L while the exact series is invariant under tau -> zeta tau (zeta of prime order p | L),
    which is decided by the exponents <= e (module docstring)."""
    while True:
        S = br.series(br.e + 1)
        supp = [kk for b in br.coords() for kk, x in enumerate(S[b]) if not br.K.is_zero(x)]
        for p in _primes(br.L):
            if all(kk % p == 0 for kk in supp):
                break
        else:
            br.primitive = True
            return br
        # y* is a series in tau^p: take every p-th coefficient
        E = br.exact
        S = br.series(E)
        ser = {b: S[b][::p] for b in br.coords()}
        cand = Candidate(br.n, br.a, br.L // p, br.c, br.K, ser, None, br.label)
        nb = _lift(eqs, cand, 0, max_prec, 0, 8)
        nb.reduced_from = (br.L, p)
        br = nb


def verify(eqs, br: LiftedBranch) -> dict:
    """Independent re-check of a branch's certificate from its stored truncated series: recompute F and
    det J exactly at the stored precision and check (T).  Returns the numbers; raises on failure."""
    n = br.n
    polys = [_poly_dict(f, n) for f in eqs]
    sysm = _System(polys, n, br.a, br.L, br.c, br.K)
    f, J = sysm.evaluate(br._y, br.prec)
    m = _ival(f, br.prec)
    e = _det(J).val()
    if e is None or m < 2 * e + 1:
        raise AssertionError("certificate fails: m=%s e=%s" % (m, e))
    for s in br._y:
        if not br.K.is_zero(s.c[0]):
            raise AssertionError("not through 0")
    return {"m": m, "e": e, "prec": br.prec, "exact": m - e}


def same_branch(A: LiftedBranch, B: LiftedBranch, zetas=None) -> bool:
    """Exactly: are A and B the same branch?  Both must use the same coordinate a, field, c and L.  The
    parametrizations are compared up to tau -> zeta tau for the given zetas (elements of K with
    zeta^L = 1; default 1, and -1 when L is even)."""
    if (A.a, A.L) != (B.a, B.L) or A.K is not B.K or A.c != B.c:
        return False
    K = A.K
    if zetas is None:
        zetas = [K.one] + ([K.neg(K.one)] if A.L % 2 == 0 else [])
    N = max(A.e, B.e) + 1
    SA, SB = A.series(N), B.series(N)
    for z in zetas:
        if K.power(z, A.L) != K.one:
            raise ValueError("zeta^L != 1")
        ok = True
        for b in A.coords():
            zp = K.one
            for kk in range(N):
                if not K.is_zero(K.sub(K.mul(zp, SA[b][kk]), SB[b][kk])):
                    ok = False
                    break
                zp = K.mul(zp, z)
            if not ok:
                break
        if ok:
            return True
    return False


def lift_all(eqs, cands: Sequence[Candidate], N: int = 0, **kw):
    """Lift every candidate.  Returns (branches, rejected, uncertified): branches with duplicates
    (same_branch with the default zetas) removed; rejected = [(candidate, NotABranch)];
    uncertified = [(candidate, NotCertified)]."""
    branches, rejected, unc = [], [], []
    for cd in cands:
        try:
            br = lift(eqs, cd, N, **kw)
        except NotABranch as ex:
            rejected.append((cd, ex))
            continue
        except NotCertified as ex:
            unc.append((cd, ex))
            continue
        if any(same_branch(o, br) for o in branches):
            continue
        branches.append(br)
    return branches, rejected, unc


def orbit_data(br: LiftedBranch, N: Optional[int] = None) -> dict:
    """Keyword arguments for step 4's ps_complete.BranchOrbit: a, n = L, series (entry a = None), prec,
    minpoly (monic, lowest degree first), c (rational), label.

    The certificate holds at every complex root of the modulus at once: it was checked in the ring
    Q[w]/(mod), and every element found nonzero there was checked to be a unit (no common factor with mod),
    so it stays nonzero at each root.  So the orbit (one branch per root) is certified as a whole."""
    N = N or br.exact
    if br.K.d > 1 and any(br.c[1:]):
        raise ValueError("c must be rational for an orbit")
    S = br.series(N)
    ser = []
    for b in range(br.n):
        if b == br.a:
            ser.append(None)
        else:
            ser.append([list(x) if br.K.d > 1 else x[0] for x in S[b]])
    return {"a": br.a, "n": br.L, "series": ser, "prec": N, "minpoly": list(br.K.mod), "c": br.c[0],
            "label": br.label}
