"""Proposition K: the constant of the feasible-germ law, beside Theorem 3.

Under the hypotheses of Theorem 3 of docs/RESEARCH_FEASIBLE_GERM_LAW.md, with
q = q_all < 1, Proposition K (docs/PROPOSITION_K.md) gives the leading
coefficient as well as the exponent:

    B = max over rays w of the common refinement, in the open orthant, with r(w) = q,
        of  sup over xi in (0, oo)^n of  R_w(xi) / D_w(xi)^q,

    rho(t) ~ B t^q,   Delta(s) ~ C s^gamma,   gamma = 1/(1 - q),
    C = (1 - q) q^(q/(1-q)) B^(1/(1-q)).

With q = a/b in lowest terms this reads C^(b-a) = ((b-a)/b)^(b-a) (a/b)^a B^b,
so C is exact whenever B^b is rational.

Two variables: R_w / D_w^q is constant along xi -> lambda^w xi, so the sup is a
one-variable problem on xi = (z, 1), written in y = z^g for the largest g the
exponents allow. Its candidates are the two ends y -> 0 and y -> oo and the
positive roots of the derivative's numerator, found by Sturm bisection in exact
rationals. A rational root is found exactly (the rational root theorem
bounds its denominator), so B^b and C^(b-a) are exact rationals there. At an
irrational root the value is computed from a 2^-100-wide bracket and reported
as numeric.

Three variables: the sup is numeric, a deterministic search on xi = (x, y, 1)
in log coordinates (a grid, then Nelder-Mead from its best points), which the
browser engine repeats step for step. The value is a lower estimate of the sup,
typically good to about twelve significant digits, and is not certified.

Standard library only; the weights and face parts come from the note's own
script, experiments/feasible_germ_check.py, as Theorem 3's do.
"""

from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Any, Callable, Mapping

SOURCE = ("Proposition K of docs/PROPOSITION_K.md (proved there and read by one reviewing session, "
          "not independently reviewed; it rests on Theorem 3, whose note is not independently reviewed either)")
DIGITS = 12
NUMERIC_3D = ("numeric: deterministic search in log coordinates on (0,∞)², a lower estimate of the sup, "
              "typically about 12 significant digits, not certified")
NUMERIC_2D = "numeric: the maximizer is an irrational root, so C is algebraic; 12 significant digits"
SPAN = 40.0          # log-coordinate box for the 3D search: e^-40 .. e^40
GRID = 25            # grid points per axis
POLISH = 6           # Nelder-Mead runs, from the best grid points
ITERATIONS = 400
TIE = 1e-9           # relative tolerance under which two numeric weights tie


class Infinite(ArithmeticError):
    """The inner sup is infinite, which Proposition K's hypotheses exclude."""


def text(value: float) -> str:
    """A float as twelve significant digits, the same string in Python and in the browser."""
    return format(value, f".{DIGITS}g")


# ----------------------------------------------------------------- one variable

def _mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1) if p and q else []
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return out


def _value(p, x):
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def _sturm(p, fgc):
    chain = [fgc.trim(p), fgc.derivative(p)]
    while chain[-1]:
        chain.append([-c for c in fgc.divide(chain[-2], chain[-1])[1]])
    return [q for q in chain if q]


def _changes(chain, x) -> int:
    signs = [v > 0 for v in (_value(q, x) for q in chain) if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def _simplest(lo: Q, hi: Q) -> Q:
    """The fraction with the least denominator in [lo, hi], 0 < lo < hi."""
    whole = lo.numerator // lo.denominator
    if whole == lo:
        return Q(whole)
    if whole + 1 <= hi:
        return Q(whole + 1)
    return whole + 1 / _simplest(1 / (hi - whole), 1 / (lo - whole))


def _roots(p, fgc) -> list[tuple[Q, Q, bool]]:
    """Positive roots of p: (r, r, True) for a rational root r, else (lo, hi, False), a bracket of width 2^-100·hi."""
    p = fgc.trim(p)
    while p and p[0] == 0:
        p = p[1:]
    if len(p) < 2:
        return []
    square_free = fgc.divide(p, fgc.monic_gcd(p, fgc.derivative(p)))[0]
    scale = math.lcm(*(c.denominator for c in square_free))
    lead = abs(square_free[-1] * scale)
    bound = 1 + max(abs(c / square_free[-1]) for c in square_free[:-1])
    chain = _sturm(square_free, fgc)

    def count(lo, hi):  # roots in (lo, hi); neither end is a root
        return _changes(chain, lo) - _changes(chain, hi)

    pending, found = [(Q(0), Q(bound))], []
    while pending:
        lo, hi = pending.pop()
        roots = count(lo, hi)
        if roots == 0:
            continue
        if roots > 1:
            mid = (lo + hi) / 2
            if _value(square_free, mid) == 0:  # keep the ends off roots: step aside until only mid is between
                found.append((mid, mid, True))
                gap = (hi - lo) / 4
                while _value(square_free, mid - gap) == 0 or _value(square_free, mid + gap) == 0 or count(mid - gap, mid + gap) > 1:
                    gap /= 2
                pending += [(mid + gap, hi), (lo, mid - gap)]
            else:
                pending += [(mid, hi), (lo, mid)]
            continue
        # One simple root in (lo, hi). A rational root has a denominator dividing the leading coefficient of
        # the integer polynomial, so once the bracket is narrower than 1/lead^2 it holds at most one such fraction.
        low_positive = _value(square_free, lo) > 0
        while hi - lo > Q(1, 2 * lead * lead) or hi - lo > Q(1, 2 ** 100) * max(hi, Q(1)):
            mid = (lo + hi) / 2
            v = _value(square_free, mid)
            if v == 0:
                lo = hi = mid
                break
            if (v > 0) == low_positive:
                lo = mid
            else:
                hi = mid
        if lo == hi:
            found.append((lo, lo, True))
            continue
        guess = _simplest(lo, hi)
        found.append((guess, guess, True) if _value(square_free, guess) == 0 else (lo, hi, False))
    return sorted(found)


def _reduce(r_part, d_part, a: int, b: int):
    """R_w^b / D_w^a on xi = (z, 1) as y^m F(y)^b / G(y)^a with y = z^g, g as large as the exponents allow.

    The substitution keeps a maximizer rational more often: R = 2z^2, D = z^4 + 1 has its maximizer at
    z^4 = 3/2, so z is irrational but y = z^4 is not."""
    f, g = {}, {}
    for part, out in ((r_part, f), (d_part, g)):
        for m, c in part.items():
            out[m[0]] = out.get(m[0], Q(0)) + c
    f = {e: c for e, c in f.items() if c}
    g = {e: c for e, c in g.items() if c}
    low_f, low_g = min(f), min(g)
    step = 0
    for e in f:
        step = math.gcd(step, e - low_f)
    for e in g:
        step = math.gcd(step, e - low_g)
    step = math.gcd(step, b * low_f - a * low_g)
    if step == 0:  # one term each and the powers cancel: the ratio is constant
        return 0, [f[low_f]], [g[low_g]]
    F = [Q(0)] * ((max(f) - low_f) // step + 1)
    for e, c in f.items():
        F[(e - low_f) // step] = c
    G = [Q(0)] * ((max(g) - low_g) // step + 1)
    for e, c in g.items():
        G[(e - low_g) // step] = c
    return (b * low_f - a * low_g) // step, F, G


def _radical(h, lo: Q, hi: Q, F, G, m: int, a: int, b: int, fgc):
    """At an irrational root y of h in (lo, hi): B^b = kappa * rho^(E/p) exactly, as (kappa, rho, E, p), or None.

    This holds when y^p = rho is rational (then y^p - rho, being irreducible for the least such p, divides h)
    and F(y), G(y) each reduce to a single power of y modulo y^p - rho."""
    for p in range(2, len(h)):
        rho = _simplest(lo ** p, hi ** p)
        binomial = [-rho] + [Q(0)] * (p - 1) + [Q(1)]
        if fgc.divide(h, binomial)[1]:
            continue
        reduced = []
        for P in (F, G):
            classes = {}
            for i, c in enumerate(P):
                if c:
                    classes[i % p] = classes.get(i % p, Q(0)) + c * rho ** (i // p)
            classes = {r: c for r, c in classes.items() if c}
            if len(classes) != 1:
                return None
            reduced.append(next(iter(classes.items())))
        (rf, cf), (rg, cg) = reduced
        return cf ** b / cg ** a, rho, m + b * rf - a * rg, p
    return None


def _sup_2d(d_part, r_part, a: int, b: int, fgc):
    """sup of R_w^b / D_w^a on the open quadrant, as (float, form) with form (kappa, rho, E, p) meaning
    kappa * rho^(E/p) exactly, or None where only the float is known; None where R_w <= 0 there."""
    m, F, G = _reduce(r_part, d_part, a, b)

    def at(y):
        return y ** m * _value(F, y) ** b / _value(G, y) ** a

    candidates = []
    # The ends y -> 0 and y -> oo, where F has the sign of its lowest and its highest coefficient.
    for top in (False, True):
        lead_f, lead_g = (F[-1], G[-1]) if top else (F[0], G[0])
        if lead_f <= 0:
            continue
        power = m + b * (len(F) - 1) - a * (len(G) - 1) if top else m
        if (power > 0) if top else (power < 0):
            raise Infinite("the ratio grows without bound at an end of the orthant")
        if power == 0:
            v = lead_f ** b / lead_g ** a
            candidates.append((float(v), (v, Q(1), 0, 1)))
    # Interior critical points: m F G + b y F' G - a y F G' = 0.
    dF, dG = fgc.derivative(F) or [Q(0)], fgc.derivative(G) or [Q(0)]
    h = fgc.subtract(fgc.subtract([m * c for c in _mul(F, G)], [0] + [-b * c for c in _mul(dF, G)]),
                     [0] + [a * c for c in _mul(F, dG)])
    roots = _roots(h, fgc) if h else [(Q(1), Q(1), True)]  # h = 0: the ratio is constant
    for lo, hi, exact in roots:
        y = lo if exact else (lo + hi) / 2
        if _value(F, y) > 0:
            v = at(y)
            form = (v, Q(1), 0, 1) if exact else _radical(h, lo, hi, F, G, m, a, b, fgc)
            candidates.append((float(v), form))
    if not candidates:
        return None
    return max(candidates, key=lambda c: c[0])


# ----------------------------------------------------------------- three variables

def nelder_mead(f: Callable[[float, float], float], start: tuple[float, float], step: float) -> tuple[float, float, float]:
    """Maximize f from start; the browser engine runs the same steps in the same order."""
    simplex = [[start[0], start[1]], [start[0] + step, start[1]], [start[0], start[1] + step]]
    values = [f(*p) for p in simplex]
    for _ in range(ITERATIONS):
        order = sorted(range(3), key=lambda i: -values[i])
        simplex, values = [simplex[i] for i in order], [values[i] for i in order]
        if abs(simplex[0][0] - simplex[2][0]) + abs(simplex[0][1] - simplex[2][1]) < 1e-13:
            break
        cx, cy = (simplex[0][0] + simplex[1][0]) / 2, (simplex[0][1] + simplex[1][1]) / 2
        rx, ry = 2 * cx - simplex[2][0], 2 * cy - simplex[2][1]
        fr = f(rx, ry)
        if fr > values[0]:
            ex, ey = 3 * cx - 2 * simplex[2][0], 3 * cy - 2 * simplex[2][1]
            fe = f(ex, ey)
            simplex[2], values[2] = ([ex, ey], fe) if fe > fr else ([rx, ry], fr)
        elif fr > values[1]:
            simplex[2], values[2] = [rx, ry], fr
        else:
            kx, ky = (cx + simplex[2][0]) / 2, (cy + simplex[2][1]) / 2
            fk = f(kx, ky)
            if fk > values[2]:
                simplex[2], values[2] = [kx, ky], fk
            else:
                for i in (1, 2):
                    simplex[i] = [(simplex[0][0] + simplex[i][0]) / 2, (simplex[0][1] + simplex[i][1]) / 2]
                    values[i] = f(*simplex[i])
    best = max(range(3), key=lambda i: values[i])
    return values[best], simplex[best][0], simplex[best][1]


def _clamp(x: float) -> float:
    return -SPAN if x < -SPAN else SPAN if x > SPAN else x


def _sup_3d(d_part, r_part, q: Q) -> float | None:
    qf = q.numerator / q.denominator
    dm = [(m[0], m[1], c.numerator / c.denominator) for m, c in sorted(d_part.items())]
    rm = [(m[0], m[1], c.numerator / c.denominator) for m, c in sorted(r_part.items())]

    def ratio(u: float, v: float) -> float:
        u, v = _clamp(u), _clamp(v)
        r = 0.0
        for i, j, c in rm:
            r += c * math.exp(i * u + j * v)
        if r <= 0:
            return 0.0
        d = 0.0
        for i, j, c in dm:
            d += c * math.exp(i * u + j * v)
        return r / d ** qf

    points = [-SPAN * 0.9 + 1.8 * SPAN * k / (GRID - 1) for k in range(GRID)]
    grid = sorted(((ratio(u, v), u, v) for u in points for v in points), key=lambda t: -t[0])
    if grid[0][0] <= 0:
        return None
    best = grid[0][0]
    for value, u, v in grid[:POLISH]:
        found = nelder_mead(ratio, (u, v), 1.8 * SPAN / (GRID - 1))
        best = max(best, found[0])
    return best


# ----------------------------------------------------------------- the constant

def constant(D: Mapping[tuple, Q], R: Mapping[tuple, Q], q: Q, fgc) -> dict[str, Any]:
    """Proposition K's C, given Theorem 3's law with q = q_all < 1."""
    n = len(next(iter(D)))
    a, b = q.numerator, q.denominator
    k = b - a
    rows = []
    for w in sorted(w for w in fgc.candidate_rays(D, R) if min(w) > 0):
        (order_d, d_part), (order_r, r_part) = fgc.part(D, w), fgc.part(R, w)
        if Q(order_r, order_d) != q:
            continue
        try:
            if n == 2:
                found = _sup_2d(d_part, r_part, a, b, fgc)
            else:
                value = _sup_3d(d_part, r_part, q)
                found = None if value is None else (value ** b, None)
        except Infinite as error:
            return {"status": "failed", "reason": str(error), "C": None, "C_power": None, "value": None,
                    "precision": None, "weights": [], "pairs": 0, "source": SOURCE}
        if found is not None:
            rows.append((w, d_part, r_part, found))
    if not rows:
        return {"status": "failed", "reason": "no ray with r(w) = q has R_w > 0 somewhere", "C": None, "C_power": None,
                "value": None, "precision": None, "weights": [], "pairs": 0, "source": SOURCE}
    best, form = max((row[3] for row in rows), key=lambda found: found[0])
    deciding = [row for row in rows if row[3][0] >= best * (1 - TIE)]
    weights = [list(row[0]) for row in deciding]
    pairs = len({(frozenset(row[1].items()), frozenset(row[2].items())) for row in deciding})
    factor = Q(k, b) ** k * q ** a  # C^k = factor * B^b
    if form is not None and all(row[3][1] is not None for row in deciding):
        kappa, rho, E, p = form
        d = math.gcd(E, p)
        p, E = p // d, E // d
        power = (factor * kappa) ** p * rho ** E  # C^(k p) = power
        N = k * p
        root = _root(power, N)
        value = math.exp((math.log(power.numerator) - math.log(power.denominator)) / N)
        return {"status": "exact", "C": str(root) if root is not None else f"({power})**(1/{N})",
                "C_power": {"k": N, "value": str(power)}, "value": text(value), "precision": "exact",
                "weights": weights, "pairs": pairs, "source": SOURCE}
    value = math.exp((math.log(float(factor)) + math.log(best)) / k)
    return {"status": "numeric", "C": None, "C_power": None, "value": text(value),
            "precision": NUMERIC_3D if n == 3 else NUMERIC_2D, "weights": weights, "pairs": pairs, "source": SOURCE}


def _iroot(n: int, k: int) -> int | None:
    """The integer k-th root of n >= 0, when n is a perfect k-th power."""
    lo, hi = 0, 1 << (n.bit_length() // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo if lo ** k == n else None


def _root(x: Q, k: int) -> Q | None:
    """x^(1/k) when it is rational, x > 0."""
    if k == 1:
        return x
    top, bottom = _iroot(x.numerator, k), _iroot(x.denominator, k)
    return Q(top, bottom) if top is not None and bottom is not None else None
