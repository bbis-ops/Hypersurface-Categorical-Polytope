"""Numerical comparison for the two-variable polar rule (Proposition A, n = 2).

Setting: a simple vertex in the inward edge chart c = (c0, c1) >= 0, with
D = F(v) - F >= 0 vanishing only at c = 0, and R = G - G(v), R(0) = 0.
Delta(s) = max_{c >= 0} (s R - D).

Proposition A says the response exponent is decided by the cornered polar set
  Gamma = {c1 = 0, c0 > 0}  u  {c0 = 0, c1 > 0}  u  {J = 0} n (open quadrant),
  J = R_c0 D_c1 - R_c1 D_c0,
as q = min over real half-branches of Gamma with R > 0 of ord R / ord D, and the
constant B = max over the minimizing branches of a / b^q, where R ~ a tau^alpha
and D ~ b tau^delta along the branch. Then
  gamma = 1/(1-q),  Delta(s) ~ (1-q) q^(q/(1-q)) (B s)^(1/(1-q))   if q < 1,
  Delta(s) = 0 for small s                                           if q >= 1.

This script computes q and B by Newton-Puiseux on each irreducible factor of J:
  stage 0: edges of the Newton polygon of the factor, POSITIVE real roots xi of
           each edge polynomial (branch c1 ~ xi c0^(p/q)), then
  later:   slides c0 = T^q, c1 = T^p (xi + u), and real roots of either sign,
until the branch is isolated (simple root or an exact u = 0 component) and the
leading terms of R and D along it are known. It never needs (N1) or (N2).

It then checks every prediction against a direct maximization of s R - D that
uses no theory: for each c1 on a fine log grid the inner maximization over c0 is
solved exactly through the real roots of d/dc0 (s R - D), then the best c1 is
refined by golden search. A row agrees when the measured exponent is within
0.05 of gamma and Delta / (C s^gamma) at s = 1e-10 is within 1% of 1, or, for
no response, when Delta(1e-10) <= 1e-150. The 1% leaves room for the second
term of Delta: the row furthest off, "fastest t=1", is 0.3% off at s = 1e-10; its
correction decays only like s^(1/3). The exit status is 1 if any row disagrees.

Exact (sympy) arithmetic: J, its factorization, the divisibility test R mod f.
Numerical (mpmath, 120 digits): edge roots after the first slide, and signs.

Run from the repository root:
      python experiments/feasible_side_polar_numeric.py          (examples + 30 random pairs)
      python experiments/feasible_side_polar_numeric.py --quick  (examples + 10 random pairs)

Needs sympy and mpmath, which are not dependencies of this project, so it is
not part of the test suite. The table rows are checked exactly, with the
standard library only, by experiments/feasible_side_polar_check.py, which the
tests run. This script is numerical evidence: roots after the first slide are
floating point, and agreement on seeded cases is not a proof. See section 4 of
docs/RESEARCH_FEASIBLE_GERM_LAW.md.
"""
import inspect
import random
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 120

# The coefficient lists here run from the highest power down. mpmath 1.4
# deprecates that order unless asc= is given, and mpmath 1.3 has no asc=.
# These two call whichever form the installed mpmath has; 1.4 itself only
# reverses the list, so the arithmetic is the same either way.
_HAS_ASC = "asc" in inspect.signature(mp.polyroots).parameters


def polyroots_desc(coeffs, **kwargs):
    """mp.polyroots of coefficients listed from the highest power down."""
    if _HAS_ASC:
        return mp.polyroots(list(coeffs)[::-1], asc=True, **kwargs)
    return mp.polyroots(coeffs, **kwargs)


def polyval_desc(coeffs, x):
    """mp.polyval of coefficients listed from the highest power down."""
    if _HAS_ASC:
        return mp.polyval(list(coeffs)[::-1], x, asc=True)
    return mp.polyval(coeffs, x)

EPS = mp.mpf(10) ** -80
c0, c1 = sp.symbols("c0 c1", real=True)
Rat = sp.Rational


# ---------------------------------------------------------------- polynomials
def to_dict(expr):
    """Sympy polynomial in c0, c1 -> {(i, j): mpf}."""
    p = sp.Poly(sp.expand(expr), c0, c1)
    return {m: mp.mpf(sp.Rational(a).p) / sp.Rational(a).q for m, a in p.terms()}


def clean(P):
    """Drop coefficients that are zero up to rounding (relative to the largest)."""
    if not P:
        return P
    top = max(abs(a) for a in P.values())
    return {m: a for m, a in P.items() if abs(a) > EPS * top}


def slide(P, q, p, xi):
    """Substitute T -> T^q, u -> T^p (xi + u) in P(T, u); exponents stay integers."""
    out = {}
    for (i, j), a in P.items():
        base = q * i + p * j
        for l in range(j + 1):
            key = (base, l)
            out[key] = out.get(key, 0) + a * mp.binomial(j, l) * xi ** (j - l)
    return clean(out)


def leading(P):
    """Order and coefficient of P(T, u(T)) for ANY u = o(1) with u -> 0 like a
    positive power of T, if they are already determined; else None.
    Determined when the smallest T-exponent is attained only by the u^0 term."""
    imin = min(i for i, _ in P)
    if (imin, 0) in P and all(j == 0 for i, j in P if i == imin):
        return imin, P[(imin, 0)]
    return None


def lower_edges(P):
    """Edges of the local Newton polygon of P(T, u), from the point (0-normalized)
    with least T-exponent down to the T-axis. Returns [(q, p, [(i, j, a)...])],
    meaning u ~ xi T^(p/q) with gcd(p, q) = 1."""
    imin = min(i for i, _ in P)
    pts = {}
    for (i, j), a in P.items():
        pts[(i - imin, j)] = a
    k = min(j for i, j in pts if i == 0)
    jmin = min(j for _, j in pts)
    # start at (0, k); walk the lower hull towards smaller j
    edges, cur = [], (0, k)
    while cur[1] > jmin:
        best = None
        for (i, j) in pts:
            if j < cur[1]:
                slope = mp.mpf(i - cur[0]) / (cur[1] - j)   # T-exponent per unit u
                if best is None or slope < best[0] - mp.mpf(10) ** -30 or (
                        abs(slope - best[0]) < mp.mpf(10) ** -30 and j < best[1][1]):
                    best = (slope, (i, j))
        di, dj = best[1][0] - cur[0], cur[1] - best[1][1]
        g = sp.gcd(di, dj)
        theta_num, theta_den = di // g, dj // g     # theta = p/q
        on_edge = [(i, j, a) for (i, j), a in pts.items()
                   if (i - cur[0]) * dj == (cur[1] - j) * di and best[1][1] <= j <= cur[1]]
        edges.append((theta_den, theta_num, on_edge))
        cur = best[1]
    return k, jmin, edges


def real_roots(coeffs_by_deg):
    """Nonzero real roots with multiplicities of sum a_j z^j, by clustering."""
    lo, hi = min(coeffs_by_deg), max(coeffs_by_deg)
    poly = [coeffs_by_deg.get(d, mp.mpf(0)) for d in range(hi, lo - 1, -1)]
    if hi == lo:
        return []
    try:
        roots = polyroots_desc(poly, maxsteps=400, extraprec=600)
    except mp.mp.NoConvergence:
        # A k-fold root is accurate to only about 1/k of the working precision,
        # so the iteration stalls above its tolerance (seen with k = 4). Retry
        # with enough extra precision for a root of full multiplicity.
        deg = len(poly) - 1
        roots = polyroots_desc(poly, maxsteps=100 * deg + 400,
                               extraprec=600 + deg * mp.mp.prec)
    roots = list(roots)
    clusters = []
    for r in roots:
        for cl in clusters:
            if abs(r - cl[0]) < mp.mpf(10) ** -8 * max(1, abs(cl[0])):
                cl[1].append(r)
                break
        else:
            clusters.append((r, [r]))
    out = []
    for _, members in clusters:
        avg = sum(members) / len(members)
        if abs(mp.im(avg)) < mp.mpf(10) ** -25 * max(1, abs(avg)):
            out.append((mp.re(avg), len(members)))
    return out


# ------------------------------------------------------------ branch tracking
def branches_of_factor(f, Dd, Rd, depth_cap=40):
    """Real half-branches of {f = 0} in the open quadrant, with leading data of
    R and D along each. Returns list of (ord R, a, ord D, b) up to common scale."""
    found = []

    def walk(P, Dp, Rp, stage, depth):
        if depth > depth_cap:
            raise RuntimeError("branch did not resolve")
        k, jmin, edges = lower_edges(P)
        if stage > 0 and jmin >= 1:
            # exact component u = 0 (P divisible by u)
            dD = leading({m: a for m, a in Dp.items() if m[1] == 0})
            dR = leading({m: a for m, a in Rp.items() if m[1] == 0}) if any(
                m[1] == 0 for m in Rp) else None
            found.append((dR, dD))
        for q, p, on_edge in edges:
            jlow = min(j for _, j, _ in on_edge)
            phi = {j - jlow: a for _, j, a in on_edge}
            for xi, mult in real_roots(phi):
                if stage == 0 and xi <= 0:
                    continue
                P1 = slide(P, q, p, xi)
                D1 = slide(Dp, q, p, xi)
                R1 = slide(Rp, q, p, xi)
                lD, lR = leading(D1), leading(R1)
                if mult == 1 and lD is not None and lR is not None:
                    found.append((lR, lD))      # simple root: one real branch
                    continue
                walk(P1, D1, R1, stage + 1, depth + 1)

    walk(f, Dd, Rd, 0, 0)
    return found


def predict(D, R):
    """Return (q, B, branch list) of Proposition A, or ('abstain', reason)."""
    J = sp.expand(sp.diff(R, c0) * sp.diff(D, c1) - sp.diff(R, c1) * sp.diff(D, c0))
    data = []   # (label, ratio, coefficient a/b^ratio, sign of R)
    # one-dimensional faces: each is its own polar set
    for label, sub, var in (("face c1=0", {c1: 0}, c0), ("face c0=0", {c0: 0}, c1)):
        r = sp.Poly(R.subs(sub), var)
        d = sp.Poly(D.subs(sub), var)
        if r.is_zero:
            continue
        (al,), a = min(r.terms())
        (de,), b = min(d.terms())
        data.append((label, Rat(al, de), a, b))
    if J == 0:
        return "abstain", "J vanishes identically", data
    Dd, Rd = to_dict(D), to_dict(R)
    for f, _ in sp.factor_list(J)[1]:
        if f in (c0, c1) or sp.Poly(f, c0, c1).total_degree() == 0:
            continue
        if sp.rem(sp.Poly(R, c0, c1), sp.Poly(f, c0, c1)).is_zero:
            continue                      # R = 0 on this component
        for lR, lD in branches_of_factor(to_dict(f), Dd, Rd):
            if lR is None:
                continue
            data.append((f"J-branch of {sp.sstr(f)}", Rat(lR[0], lD[0]), lR[1], lD[1]))
    pos = [(lab, r, a, b) for lab, r, a, b in data if a > 0]
    if not pos:
        return None, None, data
    q = min(r for _, r, _, _ in pos)
    B = max(mp.mpf(a) * mp.mpf(b) ** (-mp.mpf(q.p) / q.q) for _, r, a, b in pos if r == q)
    return q, B, data


# ---------------------------------------------------------- direct maximization
def direct_delta(D, R, s):
    """max_{c >= 0} (s R - D), no theory: exact inner max over c0, search over c1."""
    with mp.workdps(90):
        return _direct_delta(D, R, s)


def _direct_delta(D, R, s):
    sv = mp.mpf(s.p) / s.q
    g = sp.expand(sp.Symbol("S") * R - D)
    P = sp.Poly(g, c0)
    coeff_funcs = [sp.lambdify((c1, "S"), cf, "mpmath") for cf in P.all_coeffs()]
    dP = sp.Poly(sp.diff(g, c0), c0)
    dcoeff_funcs = [sp.lambdify((c1, "S"), cf, "mpmath") for cf in dP.all_coeffs()]

    def inner(y):
        cs = [f(y, sv) for f in coeff_funcs]
        val = lambda x: polyval_desc(cs, x)
        best = val(mp.mpf(0))
        dcs = [f(y, sv) for f in dcoeff_funcs]
        while dcs and dcs[0] == 0:
            dcs = dcs[1:]
        while dcs and dcs[-1] == 0:      # roots at c0 = 0 are covered by val(0)
            dcs = dcs[:-1]
        if len(dcs) > 1:
            for r in polyroots_desc(dcs, maxsteps=2000, extraprec=400):
                if abs(mp.im(r)) < mp.mpf(10) ** -40 * (1 + abs(r)) and mp.re(r) > 0:
                    best = max(best, val(mp.re(r)))
        return best

    best, arg = inner(mp.mpf(0)), None
    grid = [mp.mpf(10) ** (-45 + 45 * mp.mpf(k) / 360) for k in range(361)]
    vals = [inner(y) for y in grid]
    k = max(range(len(grid)), key=lambda t: vals[t])
    if vals[k] > best:
        lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
        a, b = mp.log(lo), mp.log(hi)
        phi = (mp.sqrt(5) - 1) / 2
        for _ in range(90):
            m1, m2 = b - phi * (b - a), a + phi * (b - a)
            if inner(mp.e ** m1) > inner(mp.e ** m2):
                b = m2
            else:
                a = m1
        best = max(vals[k], inner(mp.e ** ((a + b) / 2)))
    return best


CONST_TOL = mp.mpf("0.01")   # Delta / predicted at the smallest s; see the docstring


def compare(name, D, R, svals=(Rat(1, 10**6), Rat(1, 10**8), Rat(1, 10**10))):
    q, B, data = predict(D, R)
    deltas = [direct_delta(D, R, s) for s in svals]
    if q == "abstain":
        return name, "abstain", B, None, None, True
    if q is None or q >= 1:
        ok = deltas[-1] <= mp.mpf(10) ** -150
        return name, "none", None, "none" if ok else f"gain {mp.nstr(deltas[-1], 5)}", None, ok
    gam = 1 / (1 - mp.mpf(q.p) / q.q)
    qq = mp.mpf(q.p) / q.q
    C = (1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq))
    if min(deltas) <= 0:
        return name, q, gam, "no gain found", None, False
    meas = (mp.log(deltas[-1]) - mp.log(deltas[-2])) / (mp.log(svals[-1]) - mp.log(svals[-2]))
    ratio = deltas[-1] / (C * (mp.mpf(svals[-1].p) / svals[-1].q) ** gam)
    ok = abs(meas - gam) < 0.05 and abs(ratio - 1) < CONST_TOL
    return name, q, gam, meas, ratio, ok


EXAMPLES = {
    "simplex": (c0**4 + c1**2, c0),
    "box": ((c0 + c1)**2 + c0**4, c0),
    "unit square": ((c0 - c1)**2 + c0**4, c0),
    "square, R=c0-c1": ((c0 - c1)**2 + c0**4, c0 - c1),
    "kappa=1/4": (c0**6 + c1**6, -c0**2 + c0*c1**2 - Rat(1, 4)*c1**4 + c1**5),
    "audit": (c0**6 + c1**6, -c0**2 + c0*c1**2),
    "fastest t=1": (c0**6 + c1**6, -c0**3 + c0*c1**3 + c1**5),
    # note, section 5, "what is not needed": exact s^6 / (432 (1+s)^3)
    "x^2+y^6": (c0**2 + c1**6, -c0**2 + c0*c1**2),
}


def random_base(rng):
    kind = rng.randrange(4)
    if kind == 0:     # cancelled square: (N1) fails on a ray
        lam = rng.choice([Rat(1), Rat(2), Rat(1, 2), Rat(3)])
        return (c0 - lam*c1)**2 + c0**rng.choice([3, 4]) + c1**rng.choice([3, 4])
    if kind == 1:     # curved lowest part c0^4 - c0^2 c1 + c1^2 (positive, so (N1) holds)
        return c0**4 - c0**2*c1 + c1**2 + c0**rng.choice([5, 6])
    if kind == 2:     # diagonal with positive extras
        return c0**rng.choice([2, 4]) + c1**rng.choice([2, 4]) + rng.choice([0, 1])*c0**2*c1**2
    return (c0 + rng.choice([1, 2])*c1)**2 + c0**4 + c1**4      # box-type square


def random_pair(rng, want_response):
    """A random (D, R). With want_response, resample until the rule predicts a
    power law with gamma <= 5; otherwise until it predicts no response. The
    direct maximization that checks the prediction never sees it."""
    mons = [(i, j) for i in range(5) for j in range(5) if 1 <= i + j <= 4]
    while True:
        D = sp.expand(random_base(rng))
        lead = rng.choice([(1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)])
        R = rng.choice([1, 2]) * c0**lead[0] * c1**lead[1]
        for i, j in rng.sample(mons, rng.choice([1, 2])):
            R += rng.choice([-2, -1, 1]) * c0**i * c1**j
        R = sp.expand(R)
        if R == 0:
            continue
        q = predict(D, R)[0]
        if want_response and isinstance(q, sp.Rational) and q <= Rat(4, 5):
            return D, R
        if not want_response and q is None:
            return D, R


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    rng = random.Random(20261213)
    print(f"{'case':28s} {'q':>6s} {'gamma':>8s} {'measured':>10s} {'Delta/pred':>11s}  ok")
    rows = [(n, *EXAMPLES[n]) for n in EXAMPLES]
    n = 10 if quick else 30
    rows += [(f"random {k:02d}", *random_pair(rng, k % 5 != 4)) for k in range(n)]
    bad, counts = 0, {"power": 0, "none": 0, "abstain": 0}
    for name, D, R in rows:
        name, q, gam, meas, ratio, ok = compare(name, D, R)
        if q == "abstain":
            counts["abstain"] += 1
        elif q == "none":
            counts["none"] += 1
        else:
            counts["power"] += 1
        bad += not ok
        fmt = lambda x: x if isinstance(x, str) else ("-" if x is None else mp.nstr(x, 6))
        print(f"{name:28s} {str(q):>6s} {fmt(gam):>8s} {fmt(meas):>10s} {fmt(ratio):>11s}  {'yes' if ok else 'NO'}")
        if name.startswith("random") and not ok:
            print("   D =", D, "  R =", R)
        elif name.startswith("random"):
            print("   D =", D, "  R =", R)
    print(f"\n{counts['power']} power laws, {counts['none']} zero responses, "
          f"{counts['abstain']} abstentions, {bad} disagreements")
    sys.exit(1 if bad else 0)
