"""A theory-free maximizer of s R - D on a 3D cone near its apex (standard library only).

Used only to check polar_decide.py.  It knows nothing about polar curves, Newton polygons or covers:
it searches x = x3 (u, v, 1) with (u, v) in the cone's polygon and x3 > 0 on a log scale, by a grid
and then Nelder-Mead from the best grid points, in floating point, and re-evaluates the best point it
found in exact rational arithmetic.  The returned value is therefore a certified LOWER bound for
Delta(s) (it is the value at an actual point of the cone); that it is close to the maximum is only
as good as the search.
"""

from __future__ import annotations

import math
from fractions import Fraction


def compile_poly(terms):
    """terms: {(i, j, k): Fraction}.  Returns a float function f(x1, x2, x3)."""
    parts = []
    for (i, j, k), c in terms.items():
        parts.append("%r*x1**%d*x2**%d*x3**%d" % (float(c), i, j, k))
    src = "lambda x1, x2, x3: " + (" + ".join(parts) if parts else "0.0")
    return eval(src)


def compile_poly_hp(terms, bits=320):
    """Like compile_poly, but evaluated in 320-bit ball arithmetic (python-flint) and returned as a
    float, so that cancellation inside expanded polynomials does not destroy tiny values."""
    import flint
    flint.ctx.prec = bits
    items = [((i, j, k), flint.arb(c.numerator) / c.denominator) for (i, j, k), c in terms.items()]

    def f(x1, x2, x3):
        a1, a2, a3 = flint.arb(x1), flint.arb(x2), flint.arb(x3)
        p1, p2, p3 = {}, {}, {}
        tot = flint.arb(0)
        for (i, j, k), c in items:
            if i not in p1:
                p1[i] = a1 ** i
            if j not in p2:
                p2[j] = a2 ** j
            if k not in p3:
                p3[k] = a3 ** k
            tot += c * p1[i] * p2[j] * p3[k]
        return tot
    return f


def exact_inside(polygon, u, v):
    """(u, v) in the closed polygon, exactly (Fractions)."""
    u, v = Fraction(u), Fraction(v)
    m = len(polygon)
    cx = sum(Fraction(p[0]) for p in polygon) / m
    cy = sum(Fraction(p[1]) for p in polygon) / m
    for i in range(m):
        (a, b), (c, d) = polygon[i], polygon[(i + 1) % m]
        nx, ny = Fraction(b - d), Fraction(c - a)
        off = nx * a + ny * b
        if nx * cx + ny * cy < off:
            nx, ny, off = -nx, -ny, -off
        if nx * u + ny * v < off:
            return False
    return True


def exact_eval(terms, x):
    tot = Fraction(0)
    for (i, j, k), c in terms.items():
        tot += c * x[0] ** i * x[1] ** j * x[2] ** k
    return tot


def _inside(poly_vertices):
    m = len(poly_vertices)
    edges = []
    for i in range(m):
        (a, b), (c, d) = poly_vertices[i], poly_vertices[(i + 1) % m]
        # inward normal of the edge for a counterclockwise polygon; orientation fixed below
        nx, ny = b - d, c - a
        cx = sum(p[0] for p in poly_vertices) / m
        cy = sum(p[1] for p in poly_vertices) / m
        off = nx * a + ny * b
        if nx * cx + ny * cy < off:
            nx, ny, off = -nx, -ny, -off
        edges.append((nx, ny, off))

    def inside(u, v):
        return all(nx * u + ny * v >= off - 1e-15 for nx, ny, off in edges)
    return inside


def nelder_mead(f, x0, step, iters=600, tol=1e-15):
    n = len(x0)
    pts = [list(x0)]
    for i in range(n):
        p = list(x0)
        p[i] += step[i]
        pts.append(p)
    vals = [f(p) for p in pts]
    for _ in range(iters):
        order = sorted(range(n + 1), key=lambda k: vals[k])
        pts = [pts[k] for k in order]
        vals = [vals[k] for k in order]
        if abs(vals[-1] - vals[0]) <= tol * (abs(vals[0]) + 1e-300):
            break
        cen = [sum(p[i] for p in pts[:-1]) / n for i in range(n)]
        xr = [cen[i] + (cen[i] - pts[-1][i]) for i in range(n)]
        fr = f(xr)
        if fr < vals[0]:
            xe = [cen[i] + 2 * (cen[i] - pts[-1][i]) for i in range(n)]
            fe = f(xe)
            if fe < fr:
                pts[-1], vals[-1] = xe, fe
            else:
                pts[-1], vals[-1] = xr, fr
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = [cen[i] + 0.5 * (pts[-1][i] - cen[i]) for i in range(n)]
            fc = f(xc)
            if fc < vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                for k in range(1, n + 1):
                    pts[k] = [pts[0][i] + 0.5 * (pts[k][i] - pts[0][i]) for i in range(n)]
                    vals[k] = f(pts[k])
    k = min(range(n + 1), key=lambda k: vals[k])
    return pts[k], vals[k]


def direct_delta(D, R, polygon, s, eps=0.5, lo=-35.0, nz=71, nuv=33, starts=12, hp=False):
    """Lower bound for Delta(s) = sup (s R - D) over x = x3 (u, v, 1), (u, v) in polygon, 0 < x3 <= eps."""
    s = Fraction(s)
    sf = float(s)
    if hp:
        import flint
        hD, hR = compile_poly_hp(D), compile_poly_hp(R)
        sa = flint.arb(s.numerator) / s.denominator

        def fD(a, b, c):
            return hD(a, b, c)

        def fR(a, b, c):
            return hR(a, b, c)
    else:
        fD, fR = compile_poly(D), compile_poly(R)
        sa = sf
    inside = _inside(polygon)
    us = [p[0] for p in polygon]
    vs = [p[1] for p in polygon]
    u0, u1, v0, v1 = min(us), max(us), min(vs), max(vs)
    hi = math.log(eps)

    def val(z, u, v):
        x3 = math.exp(z)
        return float(sa * fR(u * x3, v * x3, x3) - fD(u * x3, v * x3, x3))

    cands = []
    for a in range(nz):
        z = lo + (hi - lo) * a / (nz - 1)
        for b in range(nuv):
            u = u0 + (u1 - u0) * b / (nuv - 1)
            for c in range(nuv):
                v = v0 + (v1 - v0) * c / (nuv - 1)
                if inside(u, v):
                    cands.append((val(z, u, v), z, u, v))
    # also the axis-like points u = v = 0 when inside, and the polygon's vertices
    cands.sort(reverse=True)
    best = (0.0, None)

    def neg(p):
        z, u, v = p
        if z > hi or not inside(u, v):
            return 1e300
        return -val(z, u, v)

    # starts: the best grid points overall, and the best point of every few log-levels of x3
    # (near the apex every value is about 0, so the overall best alone all sit there)
    by_level = {}
    for (fv, z, u, v) in cands:
        if z not in by_level or fv > by_level[z][0]:
            by_level[z] = (fv, z, u, v)
    levels = sorted(by_level)
    picked = [by_level[z] for z in levels[::max(1, len(levels) // 14)]]
    seen = []
    for (fv, z, u, v) in cands[:starts] + picked:
        if any(abs(z - z2) < 0.25 and abs(u - u2) < 0.02 and abs(v - v2) < 0.02 for (z2, u2, v2) in seen):
            continue
        seen.append((z, u, v))
        p, fv2 = nelder_mead(neg, [z, u, v], [0.5, (u1 - u0) / 20, (v1 - v0) / 20])
        for _ in range(3):  # restarts with smaller steps
            p, fv2 = nelder_mead(neg, p, [0.05, (u1 - u0) / 400, (v1 - v0) / 400])
        if -fv2 > best[0]:
            best = (-fv2, p)
    if best[1] is None:
        return Fraction(0), None
    z, u, v = best[1]
    if not exact_inside(polygon, u, v):
        return Fraction(0), None   # the float search ended a hair outside the cone
    x3 = Fraction(math.exp(z))
    x = (Fraction(u) * x3, Fraction(v) * x3, x3)
    exact = s * exact_eval(R, x) - exact_eval(D, x)
    return max(exact, Fraction(0)), x


def direct_delta_closed(D, R, polygon, s, eps=0.25, hp=True, lo=-35.0):
    """Lower bound for Delta(s) over the closed cone: the interior search above, plus a search on each
    facet (x = x3((1 - l) p_i + l p_{i+1}, 1)) and on each ray.  Returns (value, point, where)."""
    s = Fraction(s)
    best = direct_delta(D, R, polygon, s, eps=eps, hp=hp, lo=lo)
    best = (best[0], best[1], "interior")
    if hp:
        import flint
        hD, hR = compile_poly_hp(D), compile_poly_hp(R)
        sa = flint.arb(s.numerator) / s.denominator
    else:
        hD, hR = compile_poly(D), compile_poly(R)
        sa = float(s)
    hi = math.log(eps)
    m = len(polygon)
    for i in range(m):
        (a0, b0), (a1, b1) = polygon[i], polygon[(i + 1) % m]

        def val(z, l):
            x3 = math.exp(z)
            u, v = (1 - l) * a0 + l * a1, (1 - l) * b0 + l * b1
            return float(sa * hR(u * x3, v * x3, x3) - hD(u * x3, v * x3, x3))

        def neg(p):
            z, l = p
            if z > hi or l < 0 or l > 1:
                return 1e300
            return -val(z, l)
        cands = []
        for a in range(71):
            z = lo + (hi - lo) * a / 70
            for b in range(41):
                cands.append((val(z, b / 40), z, b / 40))
        cands.sort(reverse=True)
        for (fv, z, l) in cands[:4]:
            p, fv2 = nelder_mead(neg, [z, l], [0.5, 0.05])
            for _ in range(3):
                p, fv2 = nelder_mead(neg, p, [0.05, 0.002])
            z, l = p
            x3 = Fraction(math.exp(z))
            lf = Fraction(l)
            x = (((1 - lf) * a0 + lf * a1) * x3, ((1 - lf) * b0 + lf * b1) * x3, x3)
            ex = s * exact_eval(R, x) - exact_eval(D, x)
            if ex > best[0]:
                best = (ex, x, "facet%d" % i)
        # the ray through p_i
        for a in range(281):
            z = lo + (hi - lo) * a / 280
            x3 = Fraction(math.exp(z))
            x = (a0 * x3, b0 * x3, x3)
            ex = s * exact_eval(R, x) - exact_eval(D, x)
            if ex > best[0]:
                best = (ex, x, "ray%d" % i)
    return best


def deep_direct(D, R, polygon, s, eps=0.25, samples=60000, starts=60, seed=1, lo=-35.0):
    """A slower, more thorough version of direct_delta (same theory-free idea): random log-scale samples
    in the cone, several best points per log-level as starts, Nelder-Mead from each, then the closed-cone
    search.  Returns the best exact lower bound found."""
    import random
    rng = random.Random(seed)
    s = Fraction(s)
    hD, hR = compile_poly_hp(D), compile_poly_hp(R)
    import flint
    sa = flint.arb(s.numerator) / s.denominator
    inside = _inside(polygon)
    us = [p[0] for p in polygon]
    vs = [p[1] for p in polygon]
    u0, u1, v0, v1 = min(us), max(us), min(vs), max(vs)
    hi = math.log(eps)

    def val(z, u, v):
        x3 = math.exp(z)
        return float(sa * hR(u * x3, v * x3, x3) - hD(u * x3, v * x3, x3))

    def neg(p):
        z, u, v = p
        if z > hi or not inside(u, v):
            return 1e300
        return -val(z, u, v)
    pts = []
    while len(pts) < samples:
        u, v = rng.uniform(u0, u1), rng.uniform(v0, v1)
        if inside(u, v):
            z = rng.uniform(lo, hi)
            pts.append((val(z, u, v), z, u, v))
    pts.sort(reverse=True)
    # several levels, several points per level
    nb = 20
    bins = {}
    for p in pts:
        b = int((p[1] - lo) / (hi - lo) * nb)
        bins.setdefault(b, []).append(p)
    st = pts[:starts // 2] + [p for b in sorted(bins) for p in bins[b][:max(1, starts // (2 * nb))]]
    best = (Fraction(0), None)
    for (_, z, u, v) in st:
        p, fv = nelder_mead(neg, [z, u, v], [0.3, (u1 - u0) / 30, (v1 - v0) / 30], iters=1500)
        for _ in range(4):
            p, fv = nelder_mead(neg, p, [0.03, (u1 - u0) / 3000, (v1 - v0) / 3000], iters=1500)
        z, u, v = p
        if not exact_inside(polygon, u, v):
            continue
        x3 = Fraction(math.exp(z))
        x = (Fraction(u) * x3, Fraction(v) * x3, x3)
        ex = s * exact_eval(R, x) - exact_eval(D, x)
        if ex > best[0]:
            best = (ex, x)
    closed = direct_delta_closed(D, R, polygon, s, eps=eps)
    if closed[0] > best[0]:
        return closed[0], closed[1], closed[2]
    return best[0], best[1], "interior (deep)"
