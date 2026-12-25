"""Proposition V / Theorem E: the valley test at a zero direction theta of D's lowest form.

F(a, y) = D(a*theta + y1*e1 + y2*e2) with (e1, e2) spanning a plane transverse to theta. For every
weight (p on a, q on y) with q/p > 1, take the initial form F_{p,q} and test whether F_{p,q}(1, y) has a
zero y != 0 pointing into C (directions in `sectors`, each a pair of vectors (d1, d2) spanning an
angle < pi; their boundary rays included). Returns the first obstruction found, or None.
"""
from fractions import Fraction as Q
import sympy as sp
from exactsign import exact_signs

a, y1, y2, s, t = sp.symbols("a y1 y2 s t")


def F_poly(Dx, X, theta, e1, e2):
    sub = {X[i]: a * theta[i] + y1 * e1[i] + y2 * e2[i] for i in range(3)}
    return sp.Poly(sp.expand(Dx.subs(sub, simultaneous=True)), a, y1, y2)


def initial_forms(P):
    pts = {}
    for (i, j1, j2), c in P.terms():
        pts.setdefault((i, j1 + j2), []).append(((i, j1, j2), c))
    keys = sorted(pts)
    brk = set()
    for (i1, j1) in keys:
        for (i2, j2) in keys:
            if j1 != j2:
                r = sp.Rational(i2 - i1, j1 - j2)
                if r > 1:
                    brk.add(r)
    brk = sorted(brk)
    samples = []
    edges = [1] + brk
    for k in range(len(edges)):
        lo = edges[k]
        hi = edges[k + 1] if k + 1 < len(edges) else lo + 2
        samples.append((lo + hi) / 2)
    samples += brk
    out = []
    for rho in samples:
        val = {key: key[0] + rho * key[1] for key in keys}
        mn = min(val.values())
        g = sum(c * y1**j1 * y2**j2 for key in keys if val[key] == mn for (i, j1, j2), c in pts[key])
        out.append((rho, sp.expand(g)))
    return out


def zero_in_sector(g, d1, d2):
    h = sp.expand(g.subs({y1: s * d1[0] + t * d2[0], y2: s * d1[1] + t * d2[1]}, simultaneous=True))
    if h == 0:
        return True
    # boundary rays
    for ray in ((s, t), (t, s)):
        u = sp.Poly(h.subs(ray[1], 0), ray[0])
        if u.is_zero or any(r > 0 for r in sp.real_roots(u)):
            return True
    P = sp.Poly(h, s, t)
    f = {(int(m[0]), int(m[1])): Q(str(sp.Rational(c))) for m, c in P.terms()}
    if len(f) == 1:
        return False
    return exact_signs(f)[1]


def valley_obstruction(Dx, X, theta, e1, e2, sectors):
    P = F_poly(Dx, X, theta, e1, e2)
    for rho, g in initial_forms(P):
        for d1, d2 in sectors:
            if zero_in_sector(g, d1, d2):
                return dict(ratio_q_over_p=str(rho), initial_form=str(g), sector=(d1, d2))
    return None


ALL = [((1, 0), (0, 1)), ((0, 1), (-1, 0)), ((-1, 0), (0, -1)), ((0, -1), (1, 0))]
