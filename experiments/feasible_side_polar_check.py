"""Exact check of the Proposition A table in the feasible-germ research note.

Run from the repository root: python experiments/feasible_side_polar_check.py

Uses only the standard library. For each row of the table "The examples" in
docs/RESEARCH_FEASIBLE_GERM_LAW.md it recomputes, in exact arithmetic over
Q(sqrt(d)):

- the Jacobian J = dR/dc0 dD/dc1 - dR/dc1 dD/dc0;
- the real half-branches of the cornered polar set with R > 0, by the
  Newton-Puiseux steps of the note (positive roots first, then either sign);
- the leading terms a tau^alpha of R and b tau^delta of D along each branch;
- q_Gamma, the constant B of Proposition A, and the response constant of
  Theorem 2, compared with the values the table states.

Only the shapes that the six rows need are implemented: every branch must be
reached by integer slides with roots in Q or a single Q(sqrt(d)). Anything else
raises Unsupported rather than guessing. An edge polynomial is solved by the
rational root theorem and the quadratic formula; a remainder of higher degree is
accepted only when Descartes' rule shows it has no root of the needed sign.

This checks the table entries and the procedure on these inputs. It does not
prove Proposition A, whose proof in the note is a sketch. The numerical
comparison on 30 random pairs is a separate script,
experiments/feasible_side_polar_numeric.py, which needs sympy and mpmath.
"""

from fractions import Fraction as Q
from math import gcd, isqrt
import sys

MARKER = "All Proposition A table rows match."
DEPTH_CAP = 12


class CheckFailed(AssertionError):
    """Raised explicitly, so every check also runs under python -O."""


class Unsupported(Exception):
    """The input needs a step this small checker does not implement."""


def require(condition, message):
    if not condition:
        raise CheckFailed(message)


# ------------------------------------------------------------ Q(sqrt(d)) numbers
def squarefree(n):
    """The squarefree part of a positive integer."""
    out, k = 1, 2
    while k * k <= n:
        while n % (k * k) == 0:
            n //= k * k
        if n % k == 0:
            out *= k
            n //= k
        k += 1
    return out * n


class Num:
    """a + b sqrt(d) with rational a, b and squarefree d >= 1 (d = 1: rational)."""

    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=1):
        self.a, self.b, self.d = Q(a), Q(b), d
        if d == 1:
            self.a, self.b = self.a + self.b, Q(0)

    def _join(self, other):
        if not isinstance(other, Num):
            other = Num(other)
        if self.d == other.d or other.d == 1 or self.b == 0:
            return max(self.d, other.d), other
        if other.b == 0:
            return self.d, other
        raise Unsupported("two different square roots in one computation")

    def __add__(self, other):
        d, other = self._join(other)
        return Num(self.a + other.a, self.b + other.b, d)

    __radd__ = __add__

    def __neg__(self):
        return Num(-self.a, -self.b, self.d)

    def __sub__(self, other):
        return self + (-other if isinstance(other, Num) else Num(-other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d, other = self._join(other)
        return Num(self.a * other.a + d * self.b * other.b,
                   self.a * other.b + self.b * other.a, d)

    __rmul__ = __mul__

    def inverse(self):
        norm = self.a * self.a - self.d * self.b * self.b
        require(norm != 0, "division by zero in Q(sqrt(d))")
        return Num(self.a / norm, -self.b / norm, self.d)

    def __truediv__(self, other):
        if not isinstance(other, Num):
            other = Num(other)
        return self * other.inverse()

    def __pow__(self, k):
        out = Num(1)
        for _ in range(k):
            out = out * self
        return out

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        """Exact sign of a + b sqrt(d)."""
        sa = (self.a > 0) - (self.a < 0)
        sb = (self.b > 0) - (self.b < 0)
        if sb == 0 or sa == sb:
            return sa or sb
        if sa == 0:
            return sb
        # opposite signs: compare a^2 with d b^2
        diff = self.a * self.a - self.d * self.b * self.b
        return sa if diff > 0 else (sb if diff < 0 else 0)

    def __eq__(self, other):
        return (self - other).is_zero()

    def __hash__(self):
        return hash((self.a, self.b, self.d))

    def __repr__(self):
        if self.b == 0:
            return str(self.a)
        return f"{self.a} + {self.b}*sqrt({self.d})"


# ----------------------------------------------------- bivariate polynomials
# A polynomial is a dict {(i, j): Num} meaning sum coef * x^i * y^j.
def clean(p):
    return {m: c for m, c in p.items() if not c.is_zero()}


def lift(p):
    return clean({m: Num(c) if not isinstance(c, Num) else c for m, c in p.items()})


def add(p, q):
    out = dict(p)
    for m, c in q.items():
        out[m] = out[m] + c if m in out else c
    return clean(out)


def mul(p, q):
    out = {}
    for (i1, j1), a in p.items():
        for (i2, j2), b in q.items():
            m = (i1 + i2, j1 + j2)
            out[m] = out[m] + a * b if m in out else a * b
    return clean(out)


def scale(p, c):
    return clean({m: c * v for m, v in p.items()})


def power(p, k):
    out = {(0, 0): Num(1)}
    for _ in range(k):
        out = mul(out, p)
    return out


def deriv(p, var):
    out = {}
    for (i, j), c in p.items():
        e = (i, j)[var]
        if e:
            m = (i - 1, j) if var == 0 else (i, j - 1)
            out[m] = c * e
    return clean(out)


def jacobian(D, R):
    return add(mul(deriv(R, 0), deriv(D, 1)), scale(mul(deriv(R, 1), deriv(D, 0)), Num(-1)))


def strip_monomial(p):
    """Divide by the largest monomial x^a y^b that divides p."""
    a = min(i for i, _ in p)
    b = min(j for _, j in p)
    return {(i - a, j - b): c for (i, j), c in p.items()}


def strip_y(p):
    """Divide by the largest power of y that divides p (keeps a factor u)."""
    b = min(j for _, j in p)
    return {(i, j - b): c for (i, j), c in p.items()}


def substitute(p, k, xi):
    """Substitute x = y^k (xi + u): returns a polynomial in (u, y)."""
    base = {(0, k): xi, (1, k): Num(1)}  # y^k xi + u y^k
    out = {}
    for (i, j), c in p.items():
        term = mul(power(base, i), {(0, j): c})
        out = add(out, term)
    return out


def lowest_in_y(p):
    """The lowest power of y in p and its coefficient, a polynomial in x (or u)."""
    e = min(j for _, j in p)
    return e, {i: c for (i, j), c in p.items() if j == e}


def lower_edges(p):
    """Lower Newton edges of p in the (i, j) plane, as (slope k, monomials).

    A branch x ~ xi y^k makes x^i y^j of order k i + j; an edge is a set of at
    least two monomials with distinct i that attain the minimum for some k > 0.
    """
    pts = sorted({m for m in p})
    best = {}
    for i, j in pts:
        best[i] = min(best.get(i, j), j)
    pts = sorted(best.items())
    hull = []
    for pt in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (pt[1] - y1) - (y2 - y1) * (pt[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(pt)
    edges = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        if y2 >= y1:
            break
        k = Q(y1 - y2, x2 - x1)
        order = k * x1 + y1
        edges.append((k, {m: c for m, c in p.items() if k * m[0] + m[1] == order}))
    return edges


# --------------------------------------------------- univariate root finding
def poly_eval(coeffs, x):
    out = Num(0)
    for c in reversed(coeffs):
        out = out * x + c
    return out


def poly_divide_linear(coeffs, r):
    """Divide sum coeffs[i] x^i by (x - r); returns the quotient."""
    n = len(coeffs) - 1
    out = [None] * n
    acc = Num(0)
    for i in range(n, 0, -1):
        acc = acc * r + coeffs[i]
        out[i - 1] = acc
    return out


def sign_changes(coeffs):
    signs = [c.sign() for c in coeffs if not c.is_zero()]
    return sum(1 for s, t in zip(signs, signs[1:]) if s != t)


def rational_candidates(coeffs):
    """Rational roots from the rational root theorem, for rational coefficients."""
    if any(c.b != 0 for c in coeffs):
        return []
    den = 1
    for c in coeffs:
        den = den * c.a.denominator // gcd(den, c.a.denominator)
    ints = [int(c.a * den) for c in coeffs]
    while ints and ints[0] == 0:
        ints = ints[1:]
    if len(ints) < 2:
        return []

    def divisors(n):
        n = abs(n)
        return [k for k in range(1, n + 1) if n % k == 0]

    cands = set()
    for p in divisors(ints[0]):
        for q in divisors(ints[-1]):
            cands.add(Q(p, q))
            cands.add(Q(-p, q))
    return sorted(cands)


def real_roots(coeffs, positive_only):
    """All real roots, with multiplicity, of sum coeffs[i] x^i, x != 0.

    Raises Unsupported when it cannot certify that it found all of them.
    """
    coeffs = list(coeffs)
    while coeffs and coeffs[-1].is_zero():
        coeffs.pop()
    while coeffs and coeffs[0].is_zero():
        coeffs = coeffs[1:]
    original = list(coeffs)
    roots = []
    for r in rational_candidates(coeffs):
        while len(coeffs) > 1 and poly_eval(coeffs, Num(r)).is_zero():
            roots.append(Num(r))
            coeffs = poly_divide_linear(coeffs, Num(r))
    deg = len(coeffs) - 1
    if deg == 1:
        roots.append(-coeffs[0] / coeffs[1])
    elif deg == 2:
        c, b, a = coeffs
        disc = b * b - 4 * a * c
        if disc.b != 0:
            raise Unsupported("nested square root")
        if disc.a > 0:
            num, den = disc.a.numerator * disc.a.denominator, disc.a.denominator
            sq = isqrt(num)
            if sq * sq == num:
                root_disc = Num(Q(sq, den))
            else:
                d = squarefree(num)
                root_disc = Num(0, Q(isqrt(num // d), den), d)
            for sgn in (1, -1):
                roots.append((-b + sgn * root_disc) / (2 * a))
        elif disc.a == 0:
            roots += [-b / (2 * a)] * 2
    elif deg > 2:
        # Descartes' rule on the original polynomial bounds the number of
        # positive (and, flipped, negative) roots counted with multiplicity.
        # If the roots already found reach that bound, none are missing.
        flipped = [c if i % 2 == 0 else -c for i, c in enumerate(original)]
        pos = sum(1 for r in roots if r.sign() > 0)
        neg = sum(1 for r in roots if r.sign() < 0)
        if pos != sign_changes(original) or (not positive_only and neg != sign_changes(flipped)):
            raise Unsupported("edge polynomial of degree > 2 with possible real roots")
    keep = [r for r in roots if r.sign() > 0 or (not positive_only and r.sign() < 0)]
    return keep


def multiplicity(roots, r):
    return sum(1 for s in roots if s == r)


# ------------------------------------------------------ the procedure itself
def leading(series):
    """(order, coefficient at u = 0) of the lowest y-term, or None if undetermined."""
    if not series:
        return "zero"
    e, part = lowest_in_y(series)
    c = part.get(0)
    if c is None or c.is_zero():
        return None
    return e, c


def branches(D, R):
    """Real half-branches of the cornered polar set with R > 0.

    Returns a list of (label, (alpha, a), (delta, b)).
    """
    out = []
    # the two half-axes
    for label, axis in (("axis c1=0", 1), ("axis c0=0", 0)):
        r_ax = {m[1 - axis]: c for m, c in R.items() if m[axis] == 0}
        d_ax = {m[1 - axis]: c for m, c in D.items() if m[axis] == 0}
        require(d_ax, f"{label}: D vanishes on the axis")
        if not r_ax:
            continue
        alpha = min(r_ax)
        if r_ax[alpha].sign() > 0:
            delta = min(d_ax)
            out.append((label, (alpha, r_ax[alpha]), (delta, d_ax[delta])))
    J = jacobian(D, R)
    require(J, "J vanishes identically; Proposition A part 3 does not apply")
    start = strip_monomial(J)

    def walk(P, Dp, Rp, label, positive_only, depth):
        if depth > DEPTH_CAP:
            raise Unsupported("branch not isolated within the depth cap")
        # an exact branch u = 0
        m = min(i for i, _ in P)
        if m > 0 and not positive_only:
            Rd = {j: c for (i, j), c in Rp.items() if i == 0}
            Dd = {j: c for (i, j), c in Dp.items() if i == 0}
            require(Dd, f"{label}: D vanishes on an exact branch")
            if Rd:
                alpha = min(Rd)
                if Rd[alpha].sign() > 0:
                    delta = min(Dd)
                    out.append((label + " exact", (alpha, Rd[alpha]), (delta, Dd[delta])))
            P = {(i - m, j): c for (i, j), c in P.items()}
        for k, edge in lower_edges(P):
            lo = min(i for i, _ in edge)
            hi = max(i for i, _ in edge)
            coeffs = [edge.get((i, int(k * (lo - i) + min(j for (ii, j) in edge if ii == lo))),
                               Num(0)) for i in range(lo, hi + 1)]
            roots = real_roots(coeffs, positive_only)
            if roots and k.denominator != 1:
                raise Unsupported("ramified branch")
            done = []
            for xi in roots:
                if any(xi == r for r in done):
                    continue
                done.append(xi)
                kk = int(k)
                Ps = strip_y(substitute(P, kk, xi))
                Ds = substitute(Dp, kk, xi)
                Rs = substitute(Rp, kk, xi)
                sub = f"{label} -> {xi}*T^{kk}"
                lr, ld = leading(Rs), leading(Ds)
                simple = multiplicity(roots, xi) == 1
                if simple and lr is not None and ld is not None:
                    if lr == "zero":
                        continue  # R vanishes identically on this branch
                    require(ld != "zero" and ld[1].sign() > 0, f"{sub}: D is not positive")
                    if lr[1].sign() > 0:
                        out.append((sub, lr, ld))
                    continue
                walk(Ps, Ds, Rs, sub, False, depth + 1)

    walk(start, D, R, "J", True, 0)
    return out


def evaluate(D, R):
    """q_Gamma and, when q_Gamma < 1, B^den(q) and C^(den(q)-num(q)).

    C is the constant in Delta(s) ~ C s^(1/(1-q)) from Theorem 2:
    C = (1-q) q^(q/(1-q)) B^(1/(1-q)). With q = p/r both powers are elements of
    Q(sqrt(d)), so the comparison is exact.
    """
    D, R = lift(D), lift(R)
    found = branches(D, R)
    if not found:
        return {"branches": [], "q": None}
    ratios = [Q(a[0], d[0]) for _, a, d in found]
    q = min(ratios)
    if q >= 1:
        return {"branches": found, "q": q}
    p, r = q.numerator, q.denominator
    best = None
    for (label, (alpha, a), (delta, b)), ratio in zip(found, ratios):
        if ratio != q:
            continue
        B_r = a ** r / b ** p           # (a b^-q)^r
        if best is None or (B_r - best).sign() > 0:
            best = B_r
    C_pow = Num(1 - q) ** (r - p) * Num(q) ** p * best
    return {"branches": found, "q": q, "B^r": best, "C^(r-p)": C_pow}


# --------------------------------------------------------------- the table
def poly(*terms):
    """poly((coef, i, j), ...) -> {(i, j): Fraction}."""
    out = {}
    for c, i, j in terms:
        out[(i, j)] = out.get((i, j), Q(0)) + Q(c)
    return {m: c for m, c in out.items() if c != 0}


SQRT_3_2 = Num(0, Q(1, 2), 6)  # sqrt(3/2) = sqrt(6)/2

# Each row: D, R, then the table's claims: the branches with R > 0 as
# (label, leading coefficient of the branch or None for an axis, ratio),
# q_Gamma, B^r with r the denominator of q_Gamma, and C^(r-p).
TABLE = {
    "Simplex": dict(
        D=poly((1, 4, 0), (1, 0, 2)), R=poly((1, 1, 0)),
        branches=[("axis c1=0", None, Q(1, 4))],
        q=Q(1, 4), B_r=Num(1), C_pow=Num(Q(27, 256))),          # 3 (s/4)^(4/3)
    "Box": dict(
        D=poly((1, 2, 0), (2, 1, 1), (1, 0, 2), (1, 4, 0)), R=poly((1, 1, 0)),
        branches=[("axis c1=0", None, Q(1, 2))],
        q=Q(1, 2), B_r=Num(1), C_pow=Num(Q(1, 4))),              # s^2 / 4
    "Base condition": dict(
        D=poly((1, 2, 0), (-2, 1, 1), (1, 0, 2), (1, 4, 0)), R=poly((1, 1, 0)),
        branches=[("axis c1=0", None, Q(1, 2)), ("J", Num(1), Q(1, 4))],
        q=Q(1, 4), B_r=Num(1), C_pow=Num(Q(27, 256))),           # 3 (s/4)^(4/3)
    "Coefficients, kappa=1/4": dict(
        D=poly((1, 6, 0), (1, 0, 6)),
        R=poly((-1, 2, 0), (1, 1, 2), (Q(-1, 4), 0, 4), (1, 0, 5)),
        branches=[("J", Num(Q(1, 2)), Q(5, 6))],
        q=Q(5, 6), B_r=Num(1), C_pow=Num(Q(3125, 46656))),       # 3125/46656 s^6
    "Audit": dict(
        D=poly((1, 6, 0), (1, 0, 6)), R=poly((-1, 2, 0), (1, 1, 2)),
        branches=[("J", Num(Q(1, 2)), Q(2, 3))],
        q=Q(2, 3), B_r=Num(Q(1, 64)), C_pow=Num(Q(1, 432))),     # B = 1/4, s^3/432
    "x^2 + y^6": dict(
        D=poly((1, 2, 0), (1, 0, 6)), R=poly((-1, 2, 0), (1, 1, 2)),
        branches=[("J", SQRT_3_2, Q(5, 6))],
        q=Q(5, 6), B_r=Num(Q(108, 3125)), C_pow=Num(Q(1, 432))),  # B^6 = 108/3125
}


def first_coefficient(label):
    """The leading coefficient xi of an interior branch label 'J -> xi*T^k ...'."""
    return label.split(" -> ")[1].split("*T^")[0]


def check_row(name, row):
    got = evaluate(row["D"], row["R"])
    found = got["branches"]
    claimed = row["branches"]
    require(len(found) == len(claimed),
            f"{name}: found {len(found)} branches with R > 0, table has {len(claimed)}")
    for label, xi, ratio in claimed:
        hits = []
        for flabel, (alpha, _), (delta, _) in found:
            if Q(alpha, delta) != ratio:
                continue
            if xi is None and flabel == label:
                hits.append(flabel)
            elif xi is not None and flabel.startswith("J -> ") and first_coefficient(flabel) == repr(xi):
                hits.append(flabel)
        require(hits, f"{name}: no branch {label} {xi} with ratio {ratio}; found {found}")
    require(got["q"] == row["q"], f"{name}: q_Gamma {got['q']} != {row['q']}")
    require(got["B^r"] == row["B_r"], f"{name}: B^r {got['B^r']} != {row['B_r']}")
    require(got["C^(r-p)"] == row["C_pow"], f"{name}: C^(r-p) {got['C^(r-p)']} != {row['C_pow']}")
    return got


def main():
    for name, row in TABLE.items():
        got = check_row(name, row)
        q = got["q"]
        labels = "; ".join(f"{lab} (ratio {Q(a[0], d[0])})" for lab, a, d in got["branches"])
        print(f"{name:26s} q_Gamma = {q}, gamma = {1 / (1 - q)}, B^{q.denominator} = "
              f"{got['B^r']}, C^{q.denominator - q.numerator} = {got['C^(r-p)']}")
        print(f"{'':26s} {labels}")
    print(MARKER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
