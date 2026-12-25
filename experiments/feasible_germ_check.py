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

def face_signs_2d(f):
    """(positive somewhere, has a zero) on the open quadrant, decided exactly.

    A face part in two variables is a monomial or lies on a lattice segment.
    With z = x^a y^b along the segment it becomes a polynomial in z > 0. It is
    positive somewhere iff it is positive near z = 0 or changes sign, and it
    changes sign exactly at roots of odd multiplicity."""
    if len(f) == 1:
        return next(iter(f.values())) > 0, False
    monomials = sorted(f)
    first, last = monomials[0], monomials[-1]
    steps = gcd(last[0] - first[0], abs(last[1] - first[1]))
    step = ((last[0] - first[0]) // steps, (last[1] - first[1]) // steps)
    p = [Q(0)] * (steps + 1)
    for m, c in f.items():
        k = (m[0] - first[0]) // step[0]
        require((first[0] + k * step[0], first[1] + k * step[1]) == m,
                 "a face part in two variables must lie on a segment")
        p[k] = c
    odd = sum(positive_roots(a) for a, k in squarefree_factors(p) if k % 2)
    return p[0] > 0 or odd > 0, positive_roots(p) > 0


DIRECTIONS = [d for d in product(range(-3, 4), repeat=3) if any(d)]
SAMPLE = [Q(1, 4), Q(1, 3), Q(1, 2), Q(2, 3), Q(1), Q(3, 2), Q(2), Q(3), Q(4)]
CIRCUIT_TRIES = 200


def face_signs_line(f):
    """(positive somewhere, has a zero) for a part whose exponents lie on one line.

    With z the monomial ratio along the line the part is a polynomial in z > 0,
    decided exactly as in two variables."""
    monomials = sorted(f)
    first, last = monomials[0], monomials[-1]
    diff = [b - a for a, b in zip(first, last)]
    steps = 0
    for d in diff:
        steps = gcd(steps, abs(d))
    step = [d // steps for d in diff]
    p = [Q(0)] * (steps + 1)
    for m, c in f.items():
        k = next((m[i] - first[i]) // step[i] for i in range(len(m)) if step[i])
        require(all(first[i] + k * step[i] == m[i] for i in range(len(m))), "not collinear")
        p[k] = c
    odd = sum(positive_roots(a) for a, k in squarefree_factors(p) if k % 2)
    return p[0] > 0 or odd > 0, positive_roots(p) > 0


def collinear(ms):
    first = ms[0]
    vs = [tuple(b - a for a, b in zip(first, m)) for m in ms[1:]]
    base = next((v for v in vs if any(v)), None)
    return base is None or all(cross(base, v) == (0, 0, 0) for v in vs)


def barycentric(alpha, support):
    """Weights lam > 0 with alpha = sum lam_i * support_i, sum lam_i = 1, or None."""
    if len(support) == 2:
        p, q = support
        k = next((i for i in range(3) if p[i] != q[i]), None)
        if k is None:
            return None
        lam = Q(alpha[k] - q[k], p[k] - q[k])
        if not 0 < lam < 1 or any(alpha[i] != lam * p[i] + (1 - lam) * q[i] for i in range(3)):
            return None
        return (lam, 1 - lam)
    p, q, r = support
    u = [p[i] - r[i] for i in range(3)]
    v = [q[i] - r[i] for i in range(3)]
    t = [alpha[i] - r[i] for i in range(3)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        det = u[i] * v[j] - u[j] * v[i]
        if det:
            a = Q(t[i] * v[j] - t[j] * v[i], det)
            b = Q(u[i] * t[j] - u[j] * t[i], det)
            lam = (a, b, 1 - a - b)
            if min(lam) <= 0 or any(t[k] != a * u[k] + b * v[k] for k in range(3)):
                return None
            return lam
    return None


def circuit_certificate(f, strict):
    """True when f > 0 (strict) or f >= 0 on the open orthant follows from AM-GM.

    Every negative term -b c^alpha is paid for by positive terms whose exponents
    have alpha inside their convex hull (two or three of them, weights lam):
    sum a_i c^(v_i) >= prod (a_i/lam_i)^lam_i * c^alpha, with each positive
    coefficient split equally among the negative terms that use it. The
    comparison prod (a_i/lam_i)^(N lam_i) vs b^N is exact; equality suffices for
    f > 0 when some positive term is left unused. A certificate is a proof; its
    absence decides nothing."""
    pos = sorted(m for m, c in f.items() if c > 0)
    neg = sorted(m for m, c in f.items() if c < 0)
    if not neg:
        return bool(pos)
    options = []
    for alpha in neg:
        found = []
        for size in (2, 3):
            for support in combinations(pos, size):
                lam = barycentric(alpha, support)
                if lam is not None:
                    found.append((support, lam))
        if not found:
            return False
        options.append(found)
    for tries, choice in enumerate(product(*options)):
        if tries >= CIRCUIT_TRIES:
            return False
        uses = {}
        for support, _ in choice:
            for m in support:
                uses[m] = uses.get(m, 0) + 1
        # an unused positive term keeps the sum strictly positive on the open orthant
        slack = any(m not in uses for m in pos)
        ok = True
        for alpha, (support, lam) in zip(neg, choice):
            N = 1
            for x in lam:
                N = N * x.denominator // gcd(N, x.denominator)
            lhs = Q(1)
            for m, x in zip(support, lam):
                lhs *= (f[m] / uses[m] / x) ** int(x * N)
            rhs = (-f[alpha]) ** N
            if not (lhs > rhs if strict and not slack else lhs >= rhs):
                ok = False
                break
        if ok:
            return True
    return False


def face_signs_3d(f):
    """(positive somewhere, has a zero) on the open orthant, or None if undecided.

    Every decided answer is exact. A part whose coefficients share one sign never
    vanishes there; a part on a line is decided as in two variables. Otherwise
    exact rational sample points (x, y, 1) give witnesses (a face part is
    weighted homogeneous, so fixing the last coordinate loses nothing): a
    positive and a negative value force a zero, and an exact zero is one.
    A positive coefficient at an isolated vertex of the part's Newton polytope
    makes it positive somewhere. An AM-GM certificate of f > 0 or -f > 0 rules
    out a zero, and of f >= 0 or -f >= 0 settles the sign. Anything else is
    undecided, and the case is skipped."""
    signs = {c > 0 for c in f.values()}
    if len(signs) == 1:
        return signs.pop(), False
    ms = sorted(f)
    if collinear(ms):
        return face_signs_line(f)
    pos = neg = zero = False
    for x in SAMPLE:
        for y in SAMPLE:
            v = sum(c * x ** m[0] * y ** m[1] for m, c in f.items())
            pos, neg, zero = pos or v > 0, neg or v < 0, zero or v == 0
    if not pos:
        pos = any(c > 0 and any(all(dot(d, m) < dot(d, other) for other in f if other != m)
                                for d in DIRECTIONS) for m, c in f.items())
    if pos and neg:
        return True, True
    minus = {m: -c for m, c in f.items()}
    if pos:
        if zero:
            return True, True
        return (True, False) if circuit_certificate(f, True) else (True, None)
    if circuit_certificate(minus, True):
        return False, False
    if zero and circuit_certificate(minus, False):
        return False, True
    return None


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


def decide(D, R):
    """Theorem 3 in exact arithmetic, for two or three variables.

    Returns (status, q_all). The status is 'law' (q = q_all < 1), 'zero'
    (q_all >= 1, so no response for small s), 'unresolved' ((N2) fails),
    'base' ((N1) fails; q_all then only bounds q above) or 'undecided'
    (a sign question the three-variable test cannot settle)."""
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
            return "undecided", None
        rows.append((Q(order_r, order_d), r_part, r_sign, d_sign))
    q_all = min((r for r, _, r_sign, _ in rows if r_sign[0]), default=None)
    if any(d_sign[1] for *_, d_sign in rows):
        return "base", q_all
    cut = 1 if q_all is None else min(q_all, 1)
    # (N2) constrains every weight with r < cut, not only the sampled ones. Each
    # face of R_u is the part of R at weights near u, where r < cut still holds,
    # and a cone on which r dips below cut has a sampled ray u with r(u) < cut in
    # its closure, with that cone's part of R a face of R_u. So (N2) fails exactly
    # when a part of R with a zero is a face of R_u for a sampled u with r(u) < cut.
    zeros = [set(r_part) for _, r_part, r_sign, _ in rows if r_sign[1]]
    if zeros:
        low = [set(r_part) for r, r_part, _, _ in rows if r < cut]
        if any(zero <= face for zero in zeros for face in low):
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
