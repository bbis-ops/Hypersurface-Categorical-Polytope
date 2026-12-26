"""Checks for docs/RESEARCH_COVER_RULE.md, section 7 (the R side and planar zero sets).

- `global_decide`: Proposition G, one cut min(q_hat, 1) for the whole cover, with exact signs.
- `valleys`: Theorem E' at a ray theta: every zero of an initial form F_rho(1, y), rho > 1, classified
  as nondegenerate, or degenerate (F_rho vanishes on the whole line through it).
- `canonical_ok`: the second test of Theorem E' and Theorem P at a ray with a wall direction: no
  initial form of D(a theta + y_par e_par + y_perp e_perp) at weights 1 < rho_par < rho_perp vanishes
  with a, y_par > 0 and y_perp on the given side.
- `r_valleys`: Theorem E_R: zeros of the R initial forms H_rho(1, y) whose ratio to D is below a cut.
- `transverse`: Theorem P's test on a planar wedge W of Z(D_d): the directions z of W where an edge
  polynomial of D(z + t n0) = sum_n t^n A_n(z) vanishes for some t on a given side ("arc" when they
  fill an interval).
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import combinations

import sympy as sp

from exactdecide import fgc, rows, signs  # noqa: F401
from exactsign import exact_signs
from open_items import X, chart
from propv import F_poly, a, initial_forms, s, t, y1, y2, zero_in_sector


# ------------------------------------------------------------------ Proposition G

def global_decide(Dx, Rx, pieces):
    """(status, q_hat, per-piece rows summary). status: 'base', 'unresolved', 'law' or 'zero'."""
    return global_decide_rows([piece_rows(Dx, Rx, rays) for rays in pieces])


def piece_rows(Dx, Rx, rays):
    """Theorem 3's rows of one piece's chart (empty when R vanishes on it)."""
    Dk, Rk = chart(Dx, rays), chart(Rx, rays)
    return rows(Dk, Rk) if Rk else []


def global_decide_rows(info):
    """Proposition G's decision from each piece's rows, as global_decide returns it."""
    def exempt(rs):   # no qualifying weight and no zero of R: R <= 0 near v, no (N1) needed (review, GC1)
        return not any(x["rs"][0] for x in rs) and not any(x["rs"][1] for x in rs)
    if any(x["ds"][1] for rs in info if not exempt(rs) for x in rs):
        return "base", None, info
    qs = [min((x["r"] for x in rs if x["rs"][0]), default=None) for rs in info]
    live = [q for q in qs if q is not None]
    q_hat = min(live, default=None)
    cut = Q(1) if q_hat is None else min(q_hat, Q(1))
    for rs in info:
        zeros = [set(x["Rw"]) for x in rs if x["rs"][1]]
        low = [set(x["Rw"]) for x in rs if x["r"] < cut]
        if any(z <= f for z in zeros for f in low):
            return "unresolved", q_hat, info
    return ("law" if q_hat is not None and q_hat < 1 else "zero"), q_hat, info


# ------------------------------------------------------------------ Theorem E': degenerate valleys

def _degenerate_directions(g):
    """Directions d (primitive integer, both signs) with g(s*d) = 0 for every s, where g = F_rho(1, y):
    the common linear factors of the homogeneous components of g in (y1, y2)."""
    P = sp.Poly(sp.expand(g), y1, y2)
    comps = {}
    for (i, j), c in P.terms():
        comps[i + j] = comps.get(i + j, 0) + c * y1**i * y2**j
    common = None
    for c in comps.values():
        common = c if common is None else sp.gcd(common, c)
    out = []
    if common is None or sp.Poly(common, y1, y2).total_degree() == 0:
        return out
    for fac, _ in sp.factor_list(common, y1, y2)[1]:
        fp = sp.Poly(fac, y1, y2)
        if fp.total_degree() == 1 and fp.is_homogeneous:
            p, q = fp.coeff_monomial(y1), fp.coeff_monomial(y2)
            g0 = sp.igcd(int(p), int(q))
            out += [(int(-q) // g0, int(p) // g0), (int(q) // g0, int(-p) // g0)]   # the line p*y1 + q*y2 = 0
    return out


def _cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def valleys(Dx, theta, e1=(1, 0, 0), e2=(0, 1, 0), sectors=None):
    """[(rho, F_rho(1, y), kind, where)], kind 'nondegenerate' (where = the sub-sector) or
    'degenerate' (where = the direction of the line on which F_rho vanishes identically)."""
    from propv import ALL
    sectors = sectors or ALL
    out = []
    for rho, g in initial_forms(F_poly(Dx, X, theta, e1, e2)):
        lines = _degenerate_directions(g)
        for d1, d2 in sectors:
            inside = [d for d in lines if _cross(d1, d) > 0 and _cross(d, d2) > 0]
            on_ends = [d for d in lines if _cross(d1, d) == 0 and (d1[0] * d[0] + d1[1] * d[1]) > 0] + \
                      [d for d in lines if _cross(d2, d) == 0 and (d2[0] * d[0] + d2[1] * d[1]) > 0]
            for d in inside + on_ends:
                out.append((rho, g, "degenerate", d))
            # sort the cut directions by angle from d1 (all inside an angle < pi)
            import functools
            inside.sort(key=functools.cmp_to_key(lambda p, q: -1 if _cross(p, q) > 0 else 1))
            bounds = [d1] + inside + [d2]
            for k in range(len(bounds) - 1):
                p, q = bounds[k], bounds[k + 1]
                keep = (k == 0 and not any(_cross(d1, d) == 0 and d1[0] * d[0] + d1[1] * d[1] > 0 for d in lines),
                        k == len(bounds) - 2 and not any(_cross(d2, d) == 0 and d2[0] * d[0] + d2[1] * d[1] > 0 for d in lines))
                if _zero_open_or_ends(g, p, q, keep):
                    out.append((rho, g, "nondegenerate", (p, q)))
    return out


def _zero_open_or_ends(g, d1, d2, ends):
    """A zero of g(y) with y = u d1 + v d2, u, v > 0 (and on the kept end rays)."""
    h = sp.expand(g.subs({y1: s * d1[0] + t * d2[0], y2: s * d1[1] + t * d2[1]}, simultaneous=True))
    if h == 0:
        return True
    for keep, (var, other) in zip(ends, ((s, t), (t, s))):
        if keep:
            u = sp.Poly(h.subs(other, 0), var)
            if u.is_zero or any(r > 0 for r in sp.real_roots(u)):
                return True
    P = sp.Poly(h, s, t)
    f = {(int(m[0]), int(m[1])): Q(str(sp.Rational(c))) for m, c in P.terms()}
    if len(f) <= 1:
        return False
    return exact_signs(f)[1]


# ------------------------------------------------------------------ the canonical second test

def canonical_ok(Dx, theta, e_par, e_perp, side=1):
    """No face part of G(a, p, n) = D(a theta + p e_par + side * n e_perp) at a weight with
    w_a < w_p < w_n has a zero with a, p, n > 0."""
    sub = {X[i]: a * theta[i] + y1 * e_par[i] + side * y2 * e_perp[i] for i in range(3)}
    P = sp.Poly(sp.expand(Dx.subs(sub, simultaneous=True)), a, y1, y2)
    G = {tuple(int(v) for v in m): Q(str(sp.Rational(c))) for m, c in P.terms()}
    rays = sorted(fgc.candidate_rays(G, G))
    ws = {r for r in rays if min(r) > 0}
    ws |= {tuple(x + y for x, y in zip(p, q)) for p, q in combinations(rays, 2)}
    ws |= {tuple(x + y + z for x, y, z in zip(p, q, r)) for p, q, r in combinations(rays, 3)}
    ws |= {(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)}
    seen = set()
    for w in ws:
        if not (0 < w[0] < w[1] < w[2]):
            continue
        _, part = fgc.part(G, w)
        key = frozenset(part.items())
        if key in seen:
            continue
        seen.add(key)
        if signs(part)[1]:
            return False, w
    return True, None


# ------------------------------------------------------------------ Theorem E_R

def _initial(Pab, rho):
    """(order, initial form) of a polynomial in a, y1, y2 for weight 1 on a and rho on y."""
    terms = [((i, j1, j2), c) for (i, j1, j2), c in Pab.terms()]
    order = min(i + rho * (j1 + j2) for (i, j1, j2), _ in terms)
    g = sum(c * a**i * y1**j1 * y2**j2 for (i, j1, j2), c in terms if i + rho * (j1 + j2) == order)
    return order, sp.expand(g)


def r_valleys(Dx, Rx, psi, cut, e1=(1, 0, 0), e2=(0, 1, 0), sectors=None):
    """[(rho, ratio, H_rho)] with ratio = ord H / ord F < cut and H_rho(1, y) = 0 for some y != 0 in
    a sector (directions into C)."""
    from propv import ALL
    sectors = sectors or ALL
    F, H = F_poly(Dx, X, psi, e1, e2), F_poly(Rx, X, psi, e1, e2)
    pts = {(i, j1 + j2) for (i, j1, j2), _ in list(F.terms()) + list(H.terms())}
    brk = {sp.Rational(i2 - i1, j1 - j2) for (i1, j1) in pts for (i2, j2) in pts if j1 != j2}
    brk = sorted(r for r in brk if r > 1)
    edges = [sp.Integer(1)] + brk
    samples = [(edges[k] + (edges[k + 1] if k + 1 < len(edges) else edges[k] + 2)) / 2 for k in range(len(edges))] + brk
    out = []
    for rho in samples:
        of, _ = _initial(F, rho)
        oh, g = _initial(H, rho)
        ratio = sp.Rational(oh) / sp.Rational(of)
        if ratio >= cut:
            continue
        g1 = sp.expand(g.subs(a, 1))
        if any(zero_in_sector(g1, d1, d2) for d1, d2 in sectors):
            out.append((rho, ratio, g1))
    return out


# ------------------------------------------------------------------ Theorem P: the transverse test

def transverse(Dx, nu, n0, w1, w2, side=1):
    """Theorem P (b) on the wedge cone(w1, w2) of the plane nu = 0, with transverse direction n0
    (nu(n0) = 1) and t = nu(x) of sign `side`. With z = w1 + u w2, D(k z + t n0) = sum_n t^n A_n(kz);
    a_n is the least degree in k and A_n^low its coefficient. For every lam > 1 the edge polynomial
    sum over n minimizing n*lam + a_n of t^n A_n^low(z) is tested for zeros t > 0 (times side).
    Returns ('arc', lam) if they fill an interval of u, else ('rays', sorted u values, None meaning
    the direction w2)."""
    u, tt, k = sp.symbols("u tt k")
    x = [k * (w1[i] + u * w2[i]) + tt * n0[i] for i in range(3)]
    P = sp.Poly(sp.expand(Dx.subs({X[i]: x[i] for i in range(3)}, simultaneous=True)), tt, k)
    low = {}
    for (n, deg), c in P.terms():
        if n not in low or deg < low[n][0]:
            low[n] = (deg, sp.expand(c))
    pts = sorted((n, d) for n, (d, _) in low.items())
    cand = sorted({sp.Rational(d2 - d1, n1 - n2) for (n1, d1) in pts for (n2, d2) in pts if n1 > n2} - {None})
    cand = [c for c in cand if c > 1]
    edges = [sp.Integer(1)] + cand
    samples = [(edges[i] + (edges[i + 1] if i + 1 < len(edges) else edges[i] + 2)) / 2 for i in range(len(edges))] + cand
    special = set()
    for L in samples:
        best = min(n * L + d for n, (d, _) in low.items())
        poly = sp.expand(sum((side * tt) ** n * c for n, (d, c) in low.items() if n * L + d == best))

        def has_root(expr):
            q = sp.Poly(sp.expand(expr), tt)
            if q.is_zero:
                return True
            if q.degree() == 0:
                return False
            return any(r > 0 for r in q.real_roots())

        Pt = sp.Poly(poly, tt)
        crit = set()
        polys = [Pt.all_coeffs()[0], Pt.all_coeffs()[-1]]
        if Pt.degree() > 1:
            polys.append(sp.discriminant(Pt.as_expr(), tt))
        if Pt.degree() == 0:
            polys = [poly]
        for c in polys:
            pc = sp.Poly(sp.expand(c), u)
            if pc.is_zero:
                continue
            if pc.degree() > 0:
                crit |= {r for r in pc.real_roots() if r > 0}
        crit = sorted(crit)
        grid = [sp.Integer(0)] + crit + [(crit[-1] + 1) if crit else sp.Integer(1)]
        if Pt.degree() > 0:
            for lo, hi in zip(grid, grid[1:]):
                if has_root(poly.subs(u, (lo + hi) / 2)):
                    return ("arc", L)
            if has_root(poly.subs(u, grid[-1] + 1)):
                return ("arc", L)
        for uu in [sp.Integer(0)] + crit:
            if (Pt.degree() == 0 and sp.expand(poly.subs(u, uu)) == 0) or (Pt.degree() > 0 and has_root(poly.subs(u, uu))):
                special.add(uu)
        top = sp.Poly(poly, u)
        lead = top.all_coeffs()[0] if top.degree() > 0 else poly
        if (top.degree() > 0 or Pt.degree() > 0) and (sp.Poly(lead, tt).degree() > 0 and has_root(lead)):
            special.add(None)
    return ("rays", sorted((x for x in special if x is not None), key=float) + ([None] if None in special else []))
