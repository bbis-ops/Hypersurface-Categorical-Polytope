"""Exact sup of R_w / D_w^q for a three-variable face pair, with sympy.

A face pair is weighted-homogeneous, so the sup over (0, oo)^3 equals the sup over (x, y, 1) with
x, y > 0. In log coordinates that is the whole plane, so the sup is either

* the value at an interior critical point, a common zero of
      F1 = b R_x D - a R D_x  and  F2 = b R_y D - a R D_y      (q = a/b),
  found from the two lexicographic Groebner eliminants (one in y, one in x), whose positive real
  roots are isolated exactly (sympy CRootOf); a pair (x0, y0) of such roots counts only where
  F1 and F2 vanish there to 50 digits; or
* a limit along a monomial direction (x, y) = (tau^u0 xi, tau^u1 eta), tau -> 0, where the ratio
  tends to the ratio of the initial forms. Only directions normal to an edge of the Newton polygon
  of R or of D (in x, y) give a non-monomial limit; inside the cones between them both initial
  forms are monomials, which one direction per cone covers. A finite limit is a one-variable
  problem, solved the same way exactly. A direction where R's initial form is positive somewhere
  and the ratio blows up raises ``Infinite``.

The value returned is R^b/D^a at the best candidate, an exact sympy number (rational, radical or
an expression in CRootOf). Tests compare it with closed forms to 50 digits.
"""
from __future__ import annotations

import itertools

import sympy as sp

x, y, t = sp.symbols("x y t", positive=True)


class Infinite(ArithmeticError):
    pass


def _expr(part):
    return sp.expand(sum(sp.Rational(c.numerator, c.denominator) * x ** m[0] * y ** m[1] for m, c in part.items()))


def _positive_somewhere(p):
    """p(t) > 0 for some t > 0 (exact)."""
    P = sp.Poly(p, t)
    if P.is_zero:
        return False
    roots = sorted({r for r in sp.real_roots(P) if r > 0}, key=lambda r: sp.N(r, 40))
    pts = []
    lo = sp.Integer(0)
    for r in roots:
        pts.append((lo + r) / 2)
        lo = r
    pts.append(lo + 1)
    return any(sp.N(P.as_expr().subs(t, s), 40) > 0 for s in pts)


def _sup_1d(r, d, a, b):
    cands = []
    pr, pd = sp.Poly(r, t), sp.Poly(d, t)
    for end in ("0", "oo"):
        if end == "0":
            mr = min(m[0] for m in pr.monoms()); cr = pr.coeff_monomial(t ** mr)
            md = min(m[0] for m in pd.monoms()); cd = pd.coeff_monomial(t ** md)
            e, bad = b * mr - a * md, (b * mr - a * md) < 0
        else:
            mr, cr, md, cd = pr.degree(), pr.LC(), pd.degree(), pd.LC()
            e, bad = b * mr - a * md, (b * mr - a * md) > 0
        if cr > 0 and bad:
            raise Infinite(f"ratio unbounded as t -> {end}")
        if e == 0 and cr > 0:
            cands.append(cr ** b / cd ** a)
    h = sp.Poly(sp.expand(b * sp.diff(r, t) * d - a * r * sp.diff(d, t)), t)
    if h.is_zero:
        cands.append((r ** b / d ** a).subs(t, 1))
    else:
        for root in sp.real_roots(h):
            if root > 0:
                rv = r.subs(t, root)
                if sp.N(rv, 50) > 0:
                    cands.append(rv ** b / d.subs(t, root) ** a)
    return cands


def _edge_normals(pts):
    pts = sorted(set(pts))
    out = set()
    for p, q in itertools.combinations(pts, 2):
        n = (q[1] - p[1], p[0] - q[0])
        side = [(r[0] - p[0]) * n[0] + (r[1] - p[1]) * n[1] for r in pts]
        if all(s >= 0 for s in side) or all(s <= 0 for s in side):
            g = sp.igcd(abs(n[0]), abs(n[1]))
            n = (n[0] // g, n[1] // g)
            out |= {n, (-n[0], -n[1])}
    return out


def _initial(poly, u):
    P = sp.Poly(poly, x, y)
    orders = {m: u[0] * m[0] + u[1] * m[1] for m in P.monoms()}
    o = min(orders.values())
    return sum(P.coeff_monomial(x ** m[0] * y ** m[1]) * x ** m[0] * y ** m[1]
               for m, v in orders.items() if v == o), o


def sup_ratio_exact(Rw, Dw, q):
    """(V, B) with V = sup R^b/D^a exactly (q = a/b) and B = V^(1/b); (None, None) if R <= 0."""
    a, b = q.numerator, q.denominator
    R, D = _expr(Rw), _expr(Dw)
    cands = []
    F1 = sp.expand(b * sp.diff(R, x) * D - a * R * sp.diff(D, x))
    F2 = sp.expand(b * sp.diff(R, y) * D - a * R * sp.diff(D, y))
    if F1 != 0 or F2 != 0:
        Gy = sp.groebner([F1, F2], x, y, order="lex")
        Gx = sp.groebner([F1, F2], y, x, order="lex")
        ey = [g for g in Gy.exprs if g.free_symbols <= {y} and g.free_symbols]
        ex = [g for g in Gx.exprs if g.free_symbols <= {x} and g.free_symbols]
        if ey and ex:
            ys = [r for r in sp.real_roots(sp.Poly(ey[-1], y)) if r > 0]
            xs = [r for r in sp.real_roots(sp.Poly(ex[-1], x)) if r > 0]
            for rx, ry in itertools.product(xs, ys):
                pt = {x: rx, y: ry}
                if abs(sp.N(F1.subs(pt), 60)) < 1e-45 and abs(sp.N(F2.subs(pt), 60)) < 1e-45:
                    rv = R.subs(pt)
                    if sp.N(rv, 50) > 0:
                        cands.append(rv ** b / D.subs(pt) ** a)
    else:  # the ratio is constant
        cands.append((R ** b / D ** a).subs({x: 1, y: 1}))
    pts = [m[:2] for m in Rw] + [m[:2] for m in Dw]
    normals = _edge_normals([m[:2] for m in Rw]) | _edge_normals([m[:2] for m in Dw]) | {(1, 0), (-1, 0), (0, 1), (0, -1)}
    order = sorted(normals, key=lambda v: float(sp.atan2(v[1], v[0])))
    dirs = set(order) | {(u[0] + v[0], u[1] + v[1]) for u, v in zip(order, order[1:] + order[:1])}
    for u in dirs - {(0, 0)}:
        iR, oR = _initial(R, u)
        iD, oD = _initial(D, u)
        e = b * oR - a * oD
        if u[1] != 0:
            r1, d1 = sp.expand(iR.subs({x: t, y: 1})), sp.expand(iD.subs({x: t, y: 1}))
        else:
            r1, d1 = sp.expand(iR.subs({x: 1, y: t})), sp.expand(iD.subs({x: 1, y: t}))
        if not _positive_somewhere(r1):
            continue
        if e < 0:
            raise Infinite(f"ratio unbounded along direction {u}")
        if e == 0:
            cands.extend(_sup_1d(r1, d1, a, b))
    vals = [c for c in cands if sp.N(c, 50) > 0]
    if not vals:
        return None, None
    best = max(vals, key=lambda c: sp.N(c, 60))
    return best, (sp.root(best, b) if b > 1 else best)


def exact_B(D, R, q, weights, face):
    """Exact max over the weights of the sup; returns (V = B^b, B)."""
    best = (None, None)
    for w in weights:
        V, B = sup_ratio_exact(face(R, w), face(D, w), q)
        if V is not None and (best[0] is None or sp.N(V, 60) > sp.N(best[0], 60)):
            best = (V, B)
    return best


def propk_constant_power(q, V):
    """C^(b-a) = ((b-a)/b)^(b-a) (a/b)^a B^b, exactly, with V = B^b (q = a/b < 1)."""
    a, b = q.numerator, q.denominator
    k = b - a
    return sp.Rational(k, b) ** k * sp.Rational(a, b) ** a * V
