"""Seeded comparisons behind the feasible-germ research note.

Run from the repository root: python experiments/feasible_germ_check.py

Uses only the standard library. Newton-polyhedron quantities, the sign
conditions of Theorem 3, the linear programs, the chart substitutions and the
local intersection numbers are exact rational computations. The one
floating-point step is the direct maximization that Theorem 3 is compared
against; it uses no weights or Newton polyhedra. Fixed seeds make every run
choose the same cases. The proofs are in docs/RESEARCH_FEASIBLE_GERM_LAW.md;
agreement here is evidence about the statements and this code, not a proof.
"""

import argparse
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, gcd, inf, log
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

MARKER = "All feasible-germ comparisons passed."


class CheckFailed(AssertionError):
    """Raised explicitly, so every check also runs under python -O."""


def require(condition, message):
    if not condition:
        raise CheckFailed(message)


# --------------------------------------------------------------- polynomials
# A polynomial is a dict {exponent tuple: Fraction} in edge-chart coordinates.

def dot(w, m):
    return sum(a * b for a, b in zip(w, m))


def part(f, w):
    """Weighted order and lowest-weight part of f."""
    low = min(dot(w, m) for m in f)
    return low, {m: c for m, c in f.items() if dot(w, m) == low}


# ----------------------------------------------- exact signs in one variable
# A univariate polynomial is a list of Fractions, constant term first.

def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def derivative(p):
    return trim([k * p[k] for k in range(1, len(p))])


def subtract(p, q):
    size = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
                 for i in range(size)])


def divide(a, b):
    """Quotient and remainder of a by a nonzero b."""
    a, b = trim(a), trim(b)
    quotient = [Q(0)] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b):
        shift, factor = len(a) - len(b), a[-1] / b[-1]
        quotient[shift] = factor
        for i, coefficient in enumerate(b):
            a[i + shift] -= factor * coefficient
        a = trim(a)
    return trim(quotient), a


def monic_gcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, divide(a, b)[1]
    return [c / a[-1] for c in a]


def positive_roots(p):
    """Number of distinct roots of p in (0, oo), by Sturm's theorem; p(0) != 0."""
    chain = [trim(p), derivative(p)]
    while chain[-1]:
        chain.append([-c for c in divide(chain[-2], chain[-1])[1]])
    chain = [q for q in chain if q]

    def changes(values):
        signs = [v > 0 for v in values if v]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return changes([q[0] for q in chain]) - changes([q[-1] for q in chain])


def squarefree_factors(p):
    """Yun's algorithm: pairs (factor, multiplicity), p = lc * prod factor**multiplicity."""
    a = monic_gcd(p, derivative(p))
    b = divide(p, a)[0]
    d = subtract(divide(derivative(p), a)[0], derivative(b))
    factors, multiplicity = [], 1
    while len(b) > 1:
        a = monic_gcd(b, d)
        b = divide(b, a)[0]
        d = subtract(divide(d, a)[0], derivative(b))
        factors.append((a, multiplicity))
        multiplicity += 1
    return factors


# ------------------------------------------------------- signs of face parts

def _segment(f):
    """The univariate polynomial of a part whose exponents lie on one lattice line, or None.

    With z = c^step along the line the part is c^first * p(z), and z runs over (0, oo)
    as c runs over the open orthant, so p decides the signs exactly."""
    monomials = sorted(f)
    first, last = monomials[0], monomials[-1]
    steps = 0
    for a, b in zip(first, last):
        steps = gcd(steps, abs(b - a))
    step = tuple((b - a) // steps for a, b in zip(first, last))
    p = [Q(0)] * (steps + 1)
    for m, c in f.items():
        k = next((m[i] - first[i]) // step[i] for i in range(len(m)) if step[i])
        if tuple(a + k * d for a, d in zip(first, step)) != m:
            return None
        p[k] = c
    return p


def _univariate_signs(p):
    """(positive somewhere, has a zero) on (0, oo) for a polynomial p with p(0) != 0."""
    odd = sum(positive_roots(a) for a, k in squarefree_factors(p) if k % 2)
    return p[0] > 0 or odd > 0, positive_roots(p) > 0


def face_signs_2d(f):
    """(positive somewhere, has a zero) on the open quadrant, decided exactly.

    A face part in two variables is a monomial or lies on a lattice segment.
    With z = x^a y^b along the segment it becomes a polynomial in z > 0. It is
    positive somewhere iff it is positive near z = 0 or changes sign, and it
    changes sign exactly at roots of odd multiplicity."""
    if len(f) == 1:
        return next(iter(f.values())) > 0, False
    p = _segment(f)
    require(p is not None, "a face part in two variables must lie on a segment")
    return _univariate_signs(p)


DIRECTIONS = [d for d in product(range(-3, 4), repeat=3) if any(d)]


def _positive_blocks(f):
    """True if f > 0 on the open orthant, shown by splitting f into lattice-segment parts that are
    each positive there (decided exactly in one variable) plus monomials with positive coefficients.

    Greedy and only sufficient: False means "not shown", not "f has a zero"."""
    left = dict(f)
    for m in sorted(f):
        if m not in left or left[m] > 0:
            continue
        for other in sorted(left):
            if other == m:
                continue
            step = tuple(b - a for a, b in zip(m, other))
            line = {k: c for k, c in left.items()
                    if all(step[i] * (k[j] - m[j]) == step[j] * (k[i] - m[i])
                           for i in range(len(m)) for j in range(len(m)))}
            p = _segment(line)
            if p is not None and _univariate_signs(p) == (True, False):
                for k in line:
                    del left[k]
                break
        else:
            return False
    return all(c > 0 for c in left.values())


# --------------------------------------- polygon parts: two variables, exactly
# A face part of a three-variable polynomial at a positive weight is a vertex, a
# segment or a polygon. On a polygon the exponents are m0 + k1 b1 + k2 b2 for a
# basis (b1, b2) of their lattice, and c -> (c^b1, c^b2) maps the open orthant
# onto the open quadrant, so the part has the signs of g(x, y) = sum c x^k1 y^k2
# there. g is decided by a cylindrical decomposition over the x axis:
# subresultants of g and g_y (by evaluation and interpolation), exact sample
# points between the critical x values, Sturm counts on each vertical line, and,
# at a critical x value, the multiple roots of g(x, .), which the first nonzero
# subresultant gives in closed form when it has degree 1 or 2. Anything else is
# left undecided.

def _mul(p, q):
    if not p or not q:
        return []
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return trim(out)


def _peval(p, x):
    value = Q(0)
    for c in reversed(p):
        value = value * x + c
    return value


def _strip_x(p):
    p = trim(p)
    k = 0
    while k < len(p) and p[k] == 0:
        k += 1
    return p[k:]


# Univariate work below is in integers: a rational polynomial is scaled to a primitive
# integer one (same roots), Sturm chains use primitive pseudo-remainders, and signs at a
# rational point n/d are signs of d^deg p(n/d). This keeps the browser port fast too.

def _integer(p):
    """A primitive integer polynomial with the roots of p and the sign of its lead (ints)."""
    p = trim(p)
    if not p:
        return []
    scale = 1
    for c in p:
        scale = scale * Q(c).denominator // gcd(scale, Q(c).denominator)
    q = [int(Q(c) * scale) for c in p]
    content = 0
    for c in q:
        content = gcd(content, c)
    return [c // content for c in q]


def _sign_value(p, x):
    """Sign of the integer polynomial p at x (a Fraction), or of its lead at x = None (+oo)."""
    if not p:
        return 0
    if x is None:
        return (p[-1] > 0) - (p[-1] < 0)
    x = Q(x)
    n, d, k = x.numerator, x.denominator, len(p) - 1
    v = 0
    for i, c in enumerate(p):
        v += c * n ** i * d ** (k - i)
    return (v > 0) - (v < 0)


def _prem_step(a, b):
    """One pseudo-division step loop: returns r with |lc b|^k a = q b + r, k >= 0."""
    a = list(a)
    lead, sign_b = abs(b[-1]), (1 if b[-1] > 0 else -1)
    while len(a) >= len(b) and a:
        shift, top = len(a) - len(b), a[-1]
        a = [c * lead for c in a]
        for i, c in enumerate(b):
            a[i + shift] -= top * sign_b * c
        while a and a[-1] == 0:
            a.pop()
    return a


def _primitive_int(p):
    content = 0
    for c in p:
        content = gcd(content, c)
    return [c // content for c in p] if content else []


def _sturm_chain(p):
    p = _integer(p)
    chain = [p, _primitive_int([k * p[k] for k in range(1, len(p))])]
    while chain[-1]:
        r = _prem_step(chain[-2], chain[-1])
        chain.append(_primitive_int([-c for c in r]))
    return [q for q in chain if q]


def _count(p, lo, hi):
    """Distinct roots of p in (lo, hi]; hi None is +oo."""
    chain = _sturm_chain(p)

    def changes(x):
        signs = [s for s in (_sign_value(q, x) for q in chain) if s]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return changes(lo) - changes(hi)


def _int_gcd(a, b):
    a, b = _integer(a), _integer(b)
    while b:
        a, b = b, _primitive_int(_prem_step(a, b))
    return [c if a[-1] > 0 else -c for c in a] if a else []


def _int_divide(a, b):
    """a / b for integer polynomials when b divides a (rational coefficients in general)."""
    return divide([Q(c) for c in a], [Q(c) for c in b])[0]


def _squarefree(p):
    p = _integer(p)
    if len(p) <= 1:
        return p
    g = _int_gcd(p, [k * p[k] for k in range(1, len(p))])
    return _integer(_int_divide(p, g)) if len(g) > 1 else p


def _root_intervals(p):
    """Isolating intervals (lo, hi] of the roots of p in (0, oo), sorted, with 0 < lo and
    no root at an end, or (r, r) for a rational root. p squarefree, p(0) != 0."""
    p = _integer(p)
    if len(p) <= 1:
        return []
    bound = 1 + max(Q(abs(c), abs(p[-1])) for c in p[:-1])
    out, stack = [], [(Q(0), Q(bound))]
    while stack:
        lo, hi = stack.pop()
        n = _count(p, lo, hi)
        if n == 0:
            continue
        if n == 1 and lo > 0:
            out.append((lo, hi))
            continue
        mid = (lo + hi) / 2
        if _sign_value(p, mid) == 0:
            out.append((mid, mid))
            eps = (hi - lo) / 1024
            while (_count(p, mid - eps, mid + eps) > 1 or _sign_value(p, mid - eps) == 0
                   or _sign_value(p, mid + eps) == 0):
                eps /= 2
            stack += [(lo, mid - eps), (mid + eps, hi)]
        else:
            stack += [(lo, mid), (mid, hi)]
    return sorted(out)


def _samples(intervals):
    """A rational point in every open gap of (0, oo) between the isolated roots."""
    points, previous = [], Q(0)
    for lo, hi in intervals:
        points.append((previous + lo) / 2 if lo > previous else lo)
        previous = hi
    points.append(previous + 1)
    return points


def _sign_at(P, interval, crit):
    """Sign of P at the root of crit that interval isolates."""
    P = _integer(P)
    if not P:
        return 0
    crit = _integer(crit)
    lo, hi = interval
    if lo == hi:
        return _sign_value(P, lo)
    common = _int_gcd(P, crit)
    if len(common) > 1 and _count(common, lo, hi) > 0:
        return 0
    while _count(P, lo, hi) > 0 or _sign_value(P, hi) == 0:
        mid = (lo + hi) / 2
        if _sign_value(crit, mid) == 0:
            return _sign_value(P, mid)
        lo, hi = (lo, mid) if _count(crit, lo, mid) else (mid, hi)
    return _sign_value(P, hi)


def _line_signs(u):
    """(positive somewhere, has a zero) on (0, oo) for u with u(0) != 0, in integers."""
    u = _integer(u)
    sq = _squarefree(u)
    zero = _count(sq, Q(0), None) > 0
    if u[0] > 0:
        return True, zero
    return any(_sign_value(u, s) > 0 for s in _samples(_root_intervals(sq))), zero


def _det(M):
    """Determinant of an integer matrix, by fraction-free (Bareiss) elimination."""
    require(all(Q(v).denominator == 1 for row in M for v in row), "integer matrix expected")
    M = [[int(v) for v in row] for row in M]
    n, sign, previous = len(M), 1, 1
    for c in range(n - 1):
        pivot = next((r for r in range(c, n) if M[r][c]), None)
        if pivot is None:
            return Q(0)
        if pivot != c:
            M[c], M[pivot] = M[pivot], M[c]
            sign = -sign
        for r in range(c + 1, n):
            for k in range(c + 1, n):
                M[r][k] = (M[r][k] * M[c][c] - M[r][c] * M[c][k]) // previous
            M[r][c] = 0
        previous = M[c][c]
    return Q(sign * M[n - 1][n - 1]) if n else Q(1)


def _interpolate(xs, ys):
    coef = list(ys)
    for j in range(1, len(xs)):
        for i in range(len(xs) - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    p = []
    for k in range(len(xs) - 1, -1, -1):
        p = subtract(_mul(p, [-xs[k], Q(1)]), [-coef[k]])
    return trim(p)


def _subresultant_minor(P, R, j, i):
    """det of the j-th subresultant matrix of P, R (coefficients constant first, formal
    degrees p >= r) with the column of y^i: the coefficient of y^i in S_j."""
    p, r = len(P) - 1, len(R) - 1
    width = p + r - j
    rows = []
    for shift, poly, count in ((None, P, r - j), (None, R, p - j)):
        for k in range(count - 1, -1, -1):
            row = [Q(0)] * width
            for e, c in enumerate(poly):
                row[width - 1 - (e + k)] = c
            rows.append(row)
    columns = list(range(p + r - 2 * j - 1)) + [width - 1 - i]
    return _det([[row[c] for c in columns] for row in rows])


def _subresultant(G, H, j, i, _memo={}):
    """The polynomial in x that is the coefficient of y^i in S_j(G, H), G and H given as
    lists over the power of y of integer polynomials in x; by evaluation at integers and
    interpolation."""
    key = (tuple(map(tuple, G)), tuple(map(tuple, H)), j, i)
    if key in _memo:
        return _memo[key]
    p, r = len(G) - 1, len(H) - 1
    degree = lambda B: max((len(c) - 1 for c in B if c), default=0)
    bound = (r - j) * degree(G) + (p - j) * degree(H)
    xs = [Q(k) for k in range(bound + 1)]
    ys = [_subresultant_minor([_peval(c, x) for c in G], [_peval(c, x) for c in H], j, i) for x in xs]
    if len(_memo) > 4096:
        _memo.clear()
    _memo[key] = out = _interpolate(xs, ys)
    return out


def _pseudo_quotient(A, B):
    A = [list(c) for c in A]
    lead_b, m, quotient = B[-1], len(B) - 1, []
    while len(A) - 1 >= m and any(A):
        d, lead = len(A) - 1, A[-1]
        A = [_mul(lead_b, c) for c in A]
        for i, c in enumerate(B):
            A[d - m + i] = subtract(A[d - m + i], _mul(lead, c))
        quotient = [_mul(lead_b, c) for c in quotient]
        while len(quotient) <= d - m:
            quotient.append([])
        quotient[d - m] = subtract(quotient[d - m], [-c for c in lead])
        while A and not trim(A[-1]):
            A.pop()
    return quotient


def _primitive_part(B):
    content = []
    for a in B:
        if trim(a):
            content = trim(a) if not content else monic_gcd(content, a)
    return [divide(a, content)[0] for a in B]


def _bivariate_signs(f, transposed=False):
    """(positive somewhere, has a zero) of g = sum f[(i, j)] x^i y^j on the open quadrant;
    the zero may be None (undecided) when positive somewhere; None if undecided."""
    out = _bivariate_signs_once(f)
    if (out is None or out[1] is None) and not transposed:
        other = _bivariate_signs({(j, i): c for (i, j), c in f.items()}, True)
        if other is not None and other[1] is not None:
            return other
    return out


def _bivariate_signs_once(f):
    low_i, low_j = min(i for i, _ in f), min(j for _, j in f)
    f = {(i - low_i, j - low_j): c for (i, j), c in f.items() if c}
    dx, dy = max(i for i, _ in f), max(j for _, j in f)
    if dx == 0 or dy == 0:
        k = 1 if dx == 0 else 0
        p = [Q(0)] * (max(m[k] for m in f) + 1)
        for m, c in f.items():
            p[m[k]] = c
        return _line_signs(p)
    scale = 1
    for c in f.values():
        scale = scale * c.denominator // gcd(scale, c.denominator)
    G = [[Q(0)] * (dx + 1) for _ in range(dy + 1)]
    for (i, j), c in f.items():
        G[j][i] = c * scale              # integer coefficients: the same signs and zeros
    G = [trim(c) for c in G]
    Gy = [[k * a for a in G[k]] for k in range(1, dy + 1)]
    content = []
    for c in G:
        content = c if not content else monic_gcd(content, c)
    content = _strip_x(content)
    zero_line = len(content) > 1 and _count(_squarefree(content), Q(0), None) > 0
    k = next(j for j in range(dy) if _subresultant(G, Gy, j, j))
    psc = _subresultant(G, Gy, k, k)
    crit = _squarefree(_strip_x(_mul(_mul(G[-1], G[0]), psc)))
    intervals = _root_intervals(crit)
    lines = [trim([_peval(c, s) for c in G]) for s in _samples(intervals)]
    pos = any(_line_signs(u)[0] for u in lines)
    if zero_line:
        return pos, True
    if k > 0:
        # g is not squarefree in y: its zeros are those of g / gcd(g, g_y) = g / S_k
        quotient = _primitive_part([trim(c) for c in
                                    _pseudo_quotient(G, [trim(_subresultant(G, Gy, k, i)) for i in range(k + 1)])])
        while quotient and not trim(quotient[-1]):
            quotient.pop()
        reduced = {(i, j): c for j, col in enumerate(quotient) for i, c in enumerate(col) if c}
        sub = _bivariate_signs(reduced, True) if reduced else None
        if sub is None or sub[1] is None:
            return (True, None) if pos else None
        return pos, sub[1]
    if any(_line_signs(u)[1] for u in lines):
        return pos, True
    # No vertical line between critical values meets a zero, so a zero at a critical x
    # value is a multiple root of g(x, .), a root of the first subresultant that does
    # not vanish there.
    for interval in intervals:
        if _sign_at(G[-1], interval, crit) == 0:
            return (True, None) if pos else None
        kk = next((j for j in range(dy) if _sign_at(_subresultant(G, Gy, j, j), interval, crit)), None)
        if kk == 0:
            continue
        if kk == 1:
            s0, s1 = (_subresultant(G, Gy, 1, i) for i in range(2))
            if _sign_at(s0, interval, crit) * _sign_at(s1, interval, crit) < 0:
                return pos, True
            continue
        if kk == 2:
            a0, a1, a2 = (_subresultant(G, Gy, 2, i) for i in range(3))
            c02 = _sign_at(_mul(a0, a2), interval, crit)
            c12 = _sign_at(_mul(a1, a2), interval, crit)
            disc = _sign_at(subtract(_mul(a1, a1), [4 * c for c in _mul(a0, a2)]), interval, crit)
            if c02 < 0 or (c02 == 0 and c12 < 0) or (c02 > 0 and disc >= 0 and c12 < 0):
                return pos, True
            continue
        return (True, None) if pos else None
    return pos, False


def _lattice_basis(vectors):
    """An integer basis (Hermite form) of the lattice that integer vectors generate."""
    rows = [list(v) for v in vectors if any(v)]
    basis, col = [], 0
    n = len(vectors[0]) if vectors else 0
    while rows and col < n:
        while True:
            nonzero = [r for r in rows if r[col]]
            if len(nonzero) <= 1:
                break
            nonzero.sort(key=lambda r: abs(r[col]))
            pivot = nonzero[0]
            for r in nonzero[1:]:
                factor = r[col] // pivot[col]
                for k in range(n):
                    r[k] -= factor * pivot[k]
            rows = [r for r in rows if any(r)]
        nonzero = [r for r in rows if r[col]]
        if nonzero:
            basis.append(nonzero[0])
            rows = [r for r in rows if r is not nonzero[0]]
        col += 1
    return basis


def _polygon(f):
    """g(x, y) for a part whose exponents span a two-dimensional lattice, or None."""
    monomials = sorted(f)
    first = monomials[0]
    basis = _lattice_basis([tuple(a - b for a, b in zip(m, first)) for m in monomials[1:]])
    if len(basis) != 2:
        return None
    b1, b2 = basis
    # Lagrange-Gauss reduction: short basis vectors keep the degrees of g small
    while True:
        n1, n2 = dot(b1, b1), dot(b2, b2)
        if n2 < n1:
            b1, b2, n1 = b2, b1, n2
        mu = Q(dot(b1, b2), n1)
        k = (mu.numerator * 2 + mu.denominator) // (2 * mu.denominator)    # nearest integer
        if k == 0:
            break
        b2 = [y - k * x for x, y in zip(b1, b2)]
    pair = next(((i, j) for i in range(3) for j in range(i + 1, 3)
                 if b1[i] * b2[j] - b1[j] * b2[i]), None)
    i, j = pair
    det2 = b1[i] * b2[j] - b1[j] * b2[i]
    g = {}
    for m, c in f.items():
        d = [a - b for a, b in zip(m, first)]
        k1 = Q(d[i] * b2[j] - d[j] * b2[i], det2)
        k2 = Q(b1[i] * d[j] - b1[j] * d[i], det2)
        if k1.denominator != 1 or k2.denominator != 1 or any(
                k1 * x + k2 * y != e for x, y, e in zip(b1, b2, d)):
            return None
        g[(int(k1), int(k2))] = c
    return g


def face_signs_3d(f):
    """(positive somewhere, has a zero) on the open orthant, or None if undecided.

    Every decided answer is exact. A part whose coefficients share one sign never
    vanishes there. A part whose exponents lie on one lattice segment (an edge of
    the Newton polytope, e.g. a binary form in two of the coordinates) is decided
    exactly like a two-variable part, whatever its signs. A polygon part is
    decided by a cylindrical decomposition in two variables (above), which
    leaves only a few degenerate critical points undecided. Failing that, a
    positive coefficient at a vertex of the part's Newton polytope, certified by
    an integer direction that isolates it, makes the part positive along a
    monomial curve; whether it also vanishes is then left open. Anything else is
    undecided, and the case is skipped."""
    signs = {c > 0 for c in f.values()}
    if len(signs) == 1:
        return signs.pop(), False
    p = _segment(f)
    if p is not None:
        return _univariate_signs(p)
    if _positive_blocks(f):
        return True, False
    if _positive_blocks({m: -c for m, c in f.items()}):
        return False, False
    g = _polygon(f)
    if g is not None:
        signs = _bivariate_signs(g)
        if signs is not None and signs[1] is not None:
            return signs
        if signs is not None and signs[0]:
            return True, None
    for m, c in f.items():
        if c > 0 and any(all(dot(d, m) < dot(d, other) for other in f if other != m)
                         for d in DIRECTIONS):
            return True, None
    return None


# ------------------------------------------------------- Theorem 3, exactly

def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def candidate_rays(D, R):
    """Primitive weights in the closed orthant normal to two exponent differences.

    In two variables one difference suffices. The set contains every ray of the
    common refinement of the two normal fans and every facet normal of either
    Newton polyhedron, compact or not."""
    n = len(next(iter(D)))
    vectors = {tuple(a - b for a, b in zip(p, q))
               for f in (D, R) for p, q in combinations(sorted(f), 2)}
    vectors |= {tuple(int(i == j) for j in range(n)) for i in range(n)}
    vectors = sorted(vectors)
    if n == 2:
        normals = [(d[1], -d[0]) for d in vectors]
    else:
        normals = [cross(a, b) for a, b in combinations(vectors, 2)]
    rays = set()
    for w in normals:
        if all(x <= 0 for x in w):
            w = tuple(-x for x in w)
        if any(x < 0 for x in w) or not any(w):
            continue
        g = 0
        for x in w:
            g = gcd(g, x)
        rays.add(tuple(x // g for x in w))
    return rays


def theorem3_rows(D, R):
    """The rows behind Theorem 3: (r(w), R_w, signs of R_w, signs of D_w) for every sampled weight,
    or None when the three-variable sign test cannot settle a part."""
    n = len(next(iter(D)))
    for i in range(n):
        require(any(m[i] and sum(m) == m[i] for m in D),
                "the base must contain a pure power of every coordinate")
    rays = candidate_rays(D, R)
    weights = {w for w in rays if min(w) > 0}
    if n > 2:
        # A sum of two rays lies inside every two-dimensional cone of the common
        # refinement, so every face part of D and of R is sampled.
        sums = (tuple(x + y for x, y in zip(a, b)) for a, b in combinations(sorted(rays), 2))
        weights |= {w for w in sums if min(w) > 0}
    signs = face_signs_2d if n == 2 else face_signs_3d
    cache, rows = {}, []
    for w in sorted(weights):
        (order_d, d_part), (order_r, r_part) = part(D, w), part(R, w)
        keys = (("D", frozenset(d_part.items())), ("R", frozenset(r_part.items())))
        for key in keys:
            if key not in cache:
                cache[key] = signs(dict(key[1]))
        d_sign, r_sign = cache[keys[0]], cache[keys[1]]
        if d_sign is None or r_sign is None or d_sign[1] is None:
            return None
        rows.append((Q(order_r, order_d), r_part, r_sign, d_sign))
    return rows


def rows_q_all(rows):
    return min((r for r, _, r_sign, _ in rows if r_sign[0]), default=None)


def zero_below(rows, cut):
    """True when some part of R with a zero on the open orthant sits at a ratio below `cut`."""
    # (N2) constrains every weight with r < cut, not only the sampled ones. Each
    # face of R_u is the part of R at weights near u, where r < cut still holds,
    # and a cone on which r dips below cut has a sampled ray u with r(u) < cut in
    # its closure, with that cone's part of R a face of R_u. So (N2) fails exactly
    # when a part of R with a zero is a face of R_u for a sampled u with r(u) < cut.
    zeros = [set(r_part) for _, r_part, r_sign, _ in rows if r_sign[1]]
    if not zeros:
        return False
    low = [set(r_part) for r, r_part, _, _ in rows if r < cut]
    return any(zero <= face for zero in zeros for face in low)


def decide(D, R):
    """Theorem 3 in exact arithmetic, for two or three variables.

    Returns (status, q_all). The status is 'law' (q = q_all < 1), 'zero'
    (q_all >= 1, so no response for small s), 'unresolved' ((N2) fails),
    'base' ((N1) fails; q_all then only bounds q above) or 'undecided'
    (a sign question the three-variable test cannot settle)."""
    rows = theorem3_rows(D, R)
    if rows is None:
        return "undecided", None
    q_all = rows_q_all(rows)
    if any(d_sign[1] for *_, d_sign in rows):
        return "base", q_all
    cut = 1 if q_all is None else min(q_all, 1)
    if zero_below(rows, cut):
        return "unresolved", q_all
    return ("law", q_all) if q_all is not None and q_all < 1 else ("zero", q_all)


# ----------------------------------------------- direct maximization (float)

def gain_function(D, R, L, face):
    """log(e^-L R - D) in log coordinates on one face of the orthant, or None."""
    n = len(next(iter(D)))

    def inside(m):
        return all(m[i] == 0 for i in range(n) if i not in face)

    terms = [([m[i] for i in face], log(abs(c)) - L, 1 if c > 0 else -1)
             for m, c in R.items() if inside(m)]
    if not any(sign > 0 for *_, sign in terms):
        return None
    terms += [([m[i] for i in face], log(abs(c)), -1 if c > 0 else 1)
              for m, c in D.items() if inside(m)]
    signs = [sign for *_, sign in terms]
    rows = [(*m, lc) for m, lc, _ in terms]
    if len(face) == 1:
        def linear(u):
            x, = u
            return [lc + a * x for a, lc in rows]
    elif len(face) == 2:
        def linear(u):
            x, y = u
            return [lc + a * x + b * y for a, b, lc in rows]
    else:
        def linear(u):
            x, y, z = u
            return [lc + a * x + b * y + c * z for a, b, c, lc in rows]

    def gain(u):
        if max(u) > 0:
            return -inf
        values = linear(u)
        top = max(values)
        total = sum(s * exp(v - top) for s, v in zip(signs, values))
        return top + log(total) if total > 1e-12 else -inf

    return gain


def nelder_mead(gain, start, step, iterations=400):
    """Maximize gain from start with a plain Nelder-Mead simplex."""
    n = len(start)
    simplex = [list(start)] + [[x + (step if i == j else 0.0) for j, x in enumerate(start)]
                               for i in range(n)]
    values = [gain(p) for p in simplex]
    for _ in range(iterations):
        order = sorted(range(n + 1), key=lambda i: values[i], reverse=True)
        simplex, values = [simplex[i] for i in order], [values[i] for i in order]
        size = max(abs(a - b) for p in simplex[1:] for a, b in zip(p, simplex[0]))
        if values[0] - values[-1] < 1e-12 and size < 1e-9:
            break
        centroid = [sum(p[j] for p in simplex[:-1]) / n for j in range(n)]

        def toward(t):
            return [c + t * (w - c) for c, w in zip(centroid, simplex[-1])]

        reflected = toward(-1.0)
        value = gain(reflected)
        if value > values[0]:
            expanded = toward(-2.0)
            other = gain(expanded)
            simplex[-1], values[-1] = (expanded, other) if other > value else (reflected, value)
        elif value > values[-2]:
            simplex[-1], values[-1] = reflected, value
        else:
            inner = value <= values[-1]
            contracted = toward(0.5 if inner else -0.5)
            other = gain(contracted)
            if other > (values[-1] if inner else value):
                simplex[-1], values[-1] = contracted, other
            else:
                best = simplex[0]
                simplex = [best] + [[b + 0.5 * (x - b) for x, b in zip(p, best)]
                                    for p in simplex[1:]]
                values = [values[0]] + [gain(p) for p in simplex[1:]]
    i = max(range(n + 1), key=lambda i: values[i])
    return values[i], simplex[i]


SAMPLES = {2: {1: 300, 2: 20000}, 3: {1: 300, 2: 5000, 3: 30000}}
# Search boxes in units of L = log(1/s). They are fixed in advance, so the
# predicted exponent never steers the search; a box too small for a case
# would show up as a disagreement, not be hidden.
SPAN = {2: 12.0, 3: 10.0}


def direct_maximum(D, R, L, span, rng, starts=4):
    """log of max over [0,1]^n of (e^-L R - D); -inf when no gain is found.

    Random samples in log coordinates on every face of the orthant, then
    Nelder-Mead from the best of them. No weight or Newton polyhedron is used."""
    n = len(next(iter(D)))
    best = -inf
    for size in range(1, n + 1):
        for face in combinations(range(n), size):
            gain = gain_function(D, R, L, face)
            if gain is None:
                continue
            points = [[-span * L * rng.random() ** 1.4 for _ in face]
                      for _ in range(SAMPLES[n][size])]
            scored = sorted(((gain(u), u) for u in points), key=lambda pair: pair[0],
                            reverse=True)
            for value, u in scored[:starts]:
                if value == -inf:
                    break
                for step in (15.0, 3.0, 0.7):
                    value, u = nelder_mead(gain, u, step)
                best = max(best, value)
    return best


def measured_exponent(D, R, scales, span, rng):
    """Slope of log Delta(e^-L) between two scales: the numerical exponent."""
    first, second = (direct_maximum(D, R, L, span, rng) for L in scales)
    if first == -inf or second == -inf:
        return None
    return (first - second) / (scales[1] - scales[0])


# --------------------------------------------------------------- comparisons

def worked_examples(rng):
    """The note's examples: an exact decision, then each response checked."""
    from categorical_polytope.curved_reduction import reduce_quadratic_channel
    x6y6 = {(6, 0): Q(1), (0, 6): Q(1)}
    audit = {(2, 0): Q(-1), (1, 2): Q(1)}

    def family(k):
        return {(2, 0): Q(-1), (1, 2): Q(1), (0, 4): -k, (0, 5): Q(1)}

    cases = [
        ("audit example", x6y6, audit, "law", Q(2, 3)),
        ("coefficient family, kappa = 1/5", x6y6, family(Q(1, 5)), "law", Q(2, 3)),
        ("coefficient family, kappa = 1/4", x6y6, family(Q(1, 4)), "unresolved", None),
        ("coefficient family, kappa = 3/10", x6y6, family(Q(3, 10)), "zero", None),
        ("simplex corner", {(4, 0): Q(1), (0, 2): Q(1)}, {(1, 0): Q(1)}, "law", Q(1, 4)),
        ("box corner", {(2, 0): Q(1), (1, 1): Q(2), (0, 2): Q(1), (4, 0): Q(1)},
         {(1, 0): Q(1)}, "law", Q(1, 2)),
        ("base condition fails", {(2, 0): Q(1), (1, 1): Q(-2), (0, 2): Q(1), (4, 0): Q(1)},
         {(1, 0): Q(1)}, "base", Q(1, 2)),
        ("nonzero gradient", {(1, 0): Q(1), (0, 2): Q(1)}, {(0, 1): Q(1)}, "law", Q(1, 2)),
        ("base outside V.22's order condition", {(2, 0): Q(1), (0, 6): Q(1)}, audit,
         "law", Q(5, 6)),
    ]
    lines = []
    for name, D, R, status, q in cases:
        got, q_all = decide(D, R)
        require(got == status and (q is None or q_all == q),
                f"{name}: expected {status} {q}, got {got} {q_all}")
        if status == "law":
            gamma = 1 / (1 - q)
            slope = measured_exponent(D, R, (30.0, 60.0), SPAN[2], rng)
            require(slope is not None and abs(slope - float(gamma)) < 0.02,
                    f"{name}: exponent {gamma} but measured {slope}")
            lines.append(f"  {name}: q = {q}, exponent {gamma}; measured slope {slope:.4f}")
        elif status == "zero":
            require(direct_maximum(D, R, 60.0, SPAN[2], rng) == -inf, f"{name}: unexpected gain")
            lines.append(f"  {name}: no response for small s; no gain found at s = e^-60")
        elif status == "unresolved":
            exponent = reduce_quadratic_channel(D, R).exponent
            require(exponent == 6, f"{name}: V.22 gives exponent {exponent}")
            lines.append(f"  {name}: Theorem 3 abstains; V.22's exact certificate gives "
                         f"exponent {exponent}")
        else:
            # (N1) fails, so q_all = 1/2 only bounds q above. D >= x^4 with equality
            # on x = y, and 3t^4 - (4t^3 x - x^4) = (x - t)^2 (x^2 + 2tx + 3t^2), a
            # quartic identity checked at eight points, so Delta(4t^3) = 3t^4.
            for t in (Q(1, 2), Q(1, 10), Q(1, 1000)):
                for x in (Q(k, 7) for k in range(8)):
                    require(3 * t**4 - (4 * t**3 * x - x**4)
                            == (x - t)**2 * (x**2 + 2 * t * x + 3 * t**2),
                            f"{name}: the exact upper bound fails")
            lines.append(f"  {name}: Theorem 3 gives only q <= {q_all}; exactly, "
                         f"Delta(4t^3) = 3t^4 for 0 < t <= 1, exponent 4/3")
    return lines


def random_pair_2d(rng):
    D = {(rng.randint(2, 6), 0): Q(rng.randint(1, 3)), (0, rng.randint(2, 6)): Q(rng.randint(1, 3))}
    for _ in range(rng.choice([0, 1, 1, 2])):
        D[(rng.randint(1, 3), rng.randint(1, 3))] = Q(rng.randint(1, 3))
    R = {}
    for _ in range(rng.randint(1, 5)):
        m = (rng.randint(0, 4), rng.randint(0, 4))
        if any(m):
            R[m] = Q(rng.choice([-3, -2, -1, -1, 1, 2, 3]))
    return D, R


def random_pair_3d(rng):
    D = {tuple(rng.randint(2, 6) if i == j else 0 for j in range(3)): Q(rng.randint(1, 3))
         for i in range(3)}
    for _ in range(rng.randint(0, 2)):
        m = tuple(rng.randint(0, 2) for _ in range(3))
        if sum(m) > 1:
            D[m] = Q(1)
    R = {}
    for _ in range(rng.randint(2, 5)):
        m = tuple(rng.randint(0, 3) for _ in range(3))
        if any(m):
            R[m] = Q(rng.choice([-3, -2, -1, -1, 1, 2, 3]))
    return D, R


def compare_with_direct(n, laws, zeros, cases, search):
    """Theorem 3 against direct maximization on seeded random pairs."""
    make, limit = (random_pair_2d, Q(3, 4)) if n == 2 else (random_pair_3d, Q(7, 10))
    scales = (30.0, 60.0) if n == 2 else (40.0, 80.0)
    seen = dict(law=0, zero=0, unresolved=0, undecided=0)
    signed = cross_terms = 0
    worst = 0.0
    while seen["law"] < laws or seen["zero"] < zeros:
        D, R = make(cases)
        if not R:
            continue
        status, q = decide(D, R)
        require(status != "base", "positive bases always satisfy (N1)")
        if status in ("unresolved", "undecided"):
            seen[status] += 1
            continue
        if status == "law":
            if q > limit or seen["law"] >= laws:
                continue
            gamma = float(1 / (1 - q))
            slope = measured_exponent(D, R, scales, SPAN[n], search)
            require(slope is not None and abs(slope - gamma) < 0.05,
                    f"disagreement: D={D}, R={R}, q={q}, measured {slope}")
            worst = max(worst, abs(slope - gamma))
            signed += any(c < 0 for c in R.values())
            cross_terms += len(D) > n
        else:
            if seen["zero"] >= zeros:
                continue
            require(direct_maximum(D, R, 60.0, SPAN[n], search) == -inf,
                    f"disagreement: D={D}, R={R} has gain but q_all={q}")
        seen[status] += 1
    return seen, signed, cross_terms, worst


def versus_v22(count, rng):
    """Theorem 3 against the repository's exact V.22 certificates."""
    from categorical_polytope.curved_reduction import (ReductionNotApplicable,
                                                       reduce_quadratic_channel)
    agree = abstain = on_square = outside = 0
    while agree + abstain < count:
        p, q, r = rng.randint(2, 9), rng.randint(2, 9), rng.randint(1, 4)
        D = {(p, 0): Q(rng.randint(1, 4)), (0, q): Q(rng.randint(1, 4))}
        R = {(2, 0): Q(-rng.randint(1, 4)), (1, r): Q(rng.randint(1, 4))}
        if rng.random() < 0.4:
            R[(1, r + 1)] = Q(rng.randint(-3, 3))
        for k in range(1, 9):
            if rng.random() < 0.35:
                R[(0, k)] = Q(rng.randint(-4, 4), rng.choice([1, 2, 4]))
        square = -R[(1, r)] ** 2 / (4 * -R[(2, 0)])
        if rng.random() < 0.35:
            R[(0, 2 * r)] = square      # exactly on the cancellation wall
        R = {m: c for m, c in R.items() if c}
        try:
            certificate = reduce_quadratic_channel(D, R)
        except ReductionNotApplicable:
            outside += 1
            continue
        status, q_all = decide(D, R)
        if status == "unresolved":
            abstain += 1
            on_square += R.get((0, 2 * r)) == square
            continue
        require(status == "law" and 1 / (1 - q_all) == certificate.exponent,
                f"V.22 disagreement: D={D}, R={R}, {status} {q_all}, {certificate.exponent}")
        agree += 1
    return agree, abstain, on_square, outside


def versus_v16(count, rng):
    """Positive coefficients and a diagonal base: q_all is V.16's least degree."""
    for _ in range(count):
        a, b = rng.randint(2, 8), rng.randint(2, 8)
        R = {}
        while not R:
            R = {m: Q(rng.randint(1, 3))
                 for m in {(rng.randint(0, 5), rng.randint(0, 5)) for _ in range(4)} if any(m)}
        degree = min(Q(i, a) + Q(j, b) for i, j in R)
        status, q_all = decide({(a, 0): Q(1), (0, b): Q(2)}, R)
        require(status == ("law" if degree < 1 else "zero") and q_all == degree,
                f"V.16 disagreement: {a}, {b}, {R}")
    return count


def lp_value(columns, rhs):
    """Exact max of sum(x) subject to sum_j x_j columns[j] <= rhs, x >= 0.

    Dense simplex tableau with Bland's rule; rhs >= 0, so the slack basis is
    feasible, and every column is nonzero and nonnegative, so it is bounded."""
    n, m = len(rhs), len(columns)
    rows = [[Q(columns[j][i]) for j in range(m)] + [Q(int(i == k)) for k in range(n)]
            + [Q(rhs[i])] for i in range(n)]
    objective = [Q(-1)] * m + [Q(0)] * (n + 1)
    basis = [m + i for i in range(n)]
    while True:
        entering = next((j for j in range(m + n) if objective[j] < 0), None)
        if entering is None:
            return objective[-1]
        ratios = [(rows[i][-1] / rows[i][entering], basis[i], i)
                  for i in range(n) if rows[i][entering] > 0]
        require(ratios, "the linear program is unbounded")
        leaving = min(ratios)[2]
        pivot = rows[leaving][entering]
        rows[leaving] = [x / pivot for x in rows[leaving]]
        for i in range(n):
            if i != leaving and rows[i][entering]:
                factor = rows[i][entering]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[leaving])]
        factor = objective[entering]
        objective = [x - factor * y for x, y in zip(objective, rows[leaving])]
        basis[leaving] = entering


def lemma_rays(count, rng):
    """Lemma 4: the ray minimum equals max{lambda : N(R) in lambda N(D)}, exactly."""
    several = 0
    for _ in range(count):
        D, R = set(), set()
        while not R:
            D = {tuple(rng.randint(1, 7) if i == j else 0 for j in range(3)) for i in range(3)}
            D |= {m for m in (tuple(rng.randint(0, 4) for _ in range(3))
                              for _ in range(rng.randint(0, 4))) if any(m)}
            R = {m for m in (tuple(rng.randint(0, 5) for _ in range(3))
                             for _ in range(rng.randint(1, 5))) if any(m)}
        D, R = dict.fromkeys(D, Q(1)), dict.fromkeys(R, Q(1))
        rays = [w for w in candidate_rays(D, R) if min(w) > 0]
        ray_minimum = min(Q(part(R, w)[0], part(D, w)[0]) for w in rays)
        scale = min(lp_value(sorted(D), beta) for beta in R)
        require(ray_minimum == scale, f"Lemma 4 fails: D={sorted(D)}, R={sorted(R)}")
        several += len(rays) > 1
    return count, several


def truncated_product(p, q, w, bound):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b))
            if dot(w, m) <= bound:
                out[m] = out.get(m, 0) + x * y
    return {m: c for m, c in out.items() if c}


def chart_invariance(germs, weights_per_germ, rng):
    """Proposition 5: lowest-weight parts after a corner-preserving chart change."""
    compared = 0
    for _ in range(germs):
        n = rng.choice([2, 3])
        f = {}
        while not f:
            f = {m: Q(rng.choice([-3, -2, -1, 1, 2, 3]))
                 for m in (tuple(rng.randint(0, 4) for _ in range(n))
                           for _ in range(rng.randint(3, 8))) if any(m)}
        perm = list(range(n))
        rng.shuffle(perm)
        units = []
        for _ in range(n):
            u = {(0,) * n: Q(rng.randint(1, 3), rng.randint(1, 2))}
            for _ in range(rng.randint(1, 4)):
                m = tuple(rng.randint(0, 2) for _ in range(n))
                if any(m):
                    u[m] = Q(rng.randint(-3, 3), rng.randint(1, 2))
            units.append({m: c for m, c in u.items() if c})
        # Psi_i = c_perm(i) * u_i(c): it carries the orthant onto itself near 0.
        images = [{tuple(m[j] + (j == perm[i]) for j in range(n)): c
                   for m, c in units[i].items()} for i in range(n)]
        for _ in range(weights_per_germ):
            w = tuple(rng.randint(1, 7) for _ in range(n))
            pulled = [w[perm[i]] for i in range(n)]
            bound, lowest = part(f, pulled)
            total = {}
            for alpha, coefficient in lowest.items():
                term = {(0,) * n: coefficient}
                for i in range(n):
                    for _ in range(alpha[i]):
                        term = truncated_product(term, images[i], w, bound)
                for m, c in term.items():
                    total[m] = total.get(m, 0) + c
            # Terms of every other alpha have weight above the bound and are dropped.
            total = {m: c for m, c in total.items() if c}
            predicted = {}
            for alpha, coefficient in lowest.items():
                m = [0] * n
                value = coefficient
                for i in range(n):
                    m[perm[i]] += alpha[i]
                    value *= units[i][(0,) * n] ** alpha[i]
                predicted[tuple(m)] = value
            require(total == predicted, f"Proposition 5 fails: f={f}, perm={perm}, w={w}")
            require(all(dot(w, m) == bound for m in total), "order changed under the chart")
            compared += 1
    return germs, compared


def fulton(F, G):
    """Intersection number at the origin of two plane curves (Fulton, Algebraic Curves, 3.3)."""
    F = {m: c for m, c in F.items() if c}
    G = {m: c for m, c in G.items() if c}
    total = 0
    while (0, 0) not in F and (0, 0) not in G:
        require(F and G, "the curves share a component through the origin")
        f0 = {i: c for (i, j), c in F.items() if j == 0}
        g0 = {i: c for (i, j), c in G.items() if j == 0}
        r, s = max(f0, default=-1), max(g0, default=-1)
        if r > s:
            F, G, f0, g0, r, s = G, F, g0, f0, s, r
        if r == -1:
            require(s != -1, "the curves share the component y = 0")
            total += min(g0)                      # I(y, G) = order of G(x, 0)
            F = {(i, j - 1): c for (i, j), c in F.items()}
        else:
            reduced = {m: f0[r] * c for m, c in G.items()}
            for (i, j), c in F.items():
                key = (i + s - r, j)
                reduced[key] = reduced.get(key, 0) - g0[s] * c
            G = {m: c for m, c in reduced.items() if c}
    return total


def partial(f, i):
    out = {}
    for m, c in f.items():
        if m[i]:
            e = list(m)
            e[i] -= 1
            out[tuple(e)] = c * m[i]
    return out


def times(f, i):
    return {tuple(e + (k == i) for k, e in enumerate(m)): c for m, c in f.items()}


def milnor_counts(D):
    """Milnor number and the colength of (x D_x, y D_y), in two variables."""
    dx, dy = partial(D, 0), partial(D, 1)
    return fulton(dx, dy), fulton(times(dx, 0), times(dy, 1))


def milnor_checks(count, rng):
    """Hypothesis 2 bases: mu = prod(beta - 1); face count = prod(beta)."""
    require(milnor_counts({(4, 0): Q(1), (0, 2): Q(1)}) == (3, 8), "simplex corner counts")
    require(milnor_counts({(2, 0): Q(1), (1, 1): Q(2), (0, 2): Q(1), (4, 0): Q(1)}) == (3, 6),
            "box corner counts")
    for _ in range(count):
        b1, b2 = rng.randint(2, 7), rng.randint(2, 7)
        D = {(b1, 0): Q(rng.randint(1, 3)), (0, b2): Q(rng.randint(1, 3))}
        for _ in range(rng.randint(0, 4)):
            m = (rng.randint(0, 8), rng.randint(0, 8))
            if Q(m[0], b1) + Q(m[1], b2) > 1:
                D[m] = Q(rng.choice([-3, -2, -1, 1, 2, 3]))
        require(milnor_counts(D) == ((b1 - 1) * (b2 - 1), b1 * b2), f"Milnor counts: {D}")
    return count


# ------------------------------------------------------------------- report

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true",
                        help="a smaller seeded run, for smoke tests")
    args = parser.parse_args(argv)

    def size(full, quick):
        return quick if args.quick else full

    print("Feasible-germ comparisons. Exact unless marked numerical; seeds are fixed.")
    print()
    print("Worked examples of the note (slopes are numerical):")
    for line in worked_examples(random.Random(1)):
        print(line)
    print()
    for n, laws, zeros in ((2, size(100, 12), size(25, 4)), (3, size(40, 6), size(10, 2))):
        seen, signed, cross_terms, worst = compare_with_direct(
            n, laws, zeros, random.Random(20261210 + n), random.Random(5 + n))
        print(f"Theorem 3, {n} variables, against direct maximization:")
        print(f"  {seen['law']} power laws and {seen['zero']} zero responses compared; "
              f"{signed} perturbations signed, {cross_terms} bases with cross terms")
        print(f"  {seen['unresolved']} abstentions ((N2) fails) and {seen['undecided']} "
              f"undecided signs skipped along the way")
        print(f"  worst exponent error {worst:.4f} (numerical); 0 disagreements")
    agree, abstain, on_square, outside = versus_v22(size(600, 60), random.Random(22))
    print("Theorem 3 against V.22's exact certificates:")
    print(f"  {agree} agree; {abstain} abstain, {on_square} of them exactly on the cancelled "
          f"square; 0 disagree ({outside} random draws fell outside V.22)")
    print(f"V.16 as a special case: {versus_v16(size(400, 40), random.Random(16))} positive "
          f"diagonal models give V.16's least degree")
    count, several = lemma_rays(size(1500, 100), random.Random(11))
    print(f"Lemma 4: {count} random pairs in three variables ({several} with more than one "
          f"candidate ray inside the orthant); the ray minimum equals the exact "
          f"linear-program value every time")
    germs, compared = chart_invariance(size(400, 30), 25, random.Random(5))
    print(f"Proposition 5: {compared} lowest-weight parts of {germs} random germs after random "
          f"corner-preserving charts; no mismatch")
    count = milnor_checks(size(60, 8), random.Random(40))
    print(f"Milnor counts, two variables: {count} random bases under Hypothesis 2 give "
          f"mu = (b1-1)(b2-1) and colength b1*b2; simplex corner 3 and 8, box corner 3 and 6")
    print()
    print(MARKER)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CheckFailed as failure:
        print(f"CHECK FAILED: {failure}", file=sys.stderr)
        sys.exit(1)
