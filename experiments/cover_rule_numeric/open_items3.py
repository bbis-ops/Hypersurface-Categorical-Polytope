"""Checks for docs/RESEARCH_COVER_RULE.md, section 8: degenerate R valleys, several zero wedges,
a planar zero set of R's lowest form, and curved charts.

- `r_valleys_kinds`: Theorem E_R's R-valleys, each marked nondegenerate or degenerate (H_rho vanishes
  on the whole line through it).
- `r_canonical_ok`: the R canonical test at a ray with a wall direction (Theorem E'_R): no face part of
  R(a psi + p e_par + n e_perp) at a weight w_a < w_p < w_n vanishes on the open orthant while its
  order is below cut times the order of D's face part at that weight.
- `r_transverse`: Theorem P_R on a wedge of Z(R_e) that D_d does not vanish on: the directions where an
  R edge polynomial with ratio (n lam + b_n)/d below the cut has a zero t on a side.
- `square(eps)`: the square pyramid widened (eps > 0) or narrowed (eps < 0), for Proposition CC's
  sandwich.
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import combinations

import sympy as sp

from exactdecide import fgc, signs
from open_items import X
from open_items2 import _degenerate_directions, _initial
from propv import ALL, F_poly, a, y1, y2, zero_in_sector


def r_valleys_kinds(Dx, Rx, psi, cut, e1=(1, 0, 0), e2=(0, 1, 0), sectors=None):
    """[(rho, ratio, H_rho(1, y), kind, lines)] for every R-valley below `cut` at psi."""
    sectors = sectors or ALL
    F, H = F_poly(Dx, X, psi, e1, e2), F_poly(Rx, X, psi, e1, e2)
    pts = {(i, j1 + j2) for (i, j1, j2), _ in list(F.terms()) + list(H.terms())}
    brk = sorted(r for r in {sp.Rational(i2 - i1, j1 - j2) for (i1, j1) in pts for (i2, j2) in pts if j1 != j2} if r > 1)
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
        if not any(zero_in_sector(g1, d1, d2) for d1, d2 in sectors):
            continue
        lines = _degenerate_directions(g1)
        # nondegenerate: a zero off the degenerate lines (test g1 divided by their linear forms)
        rest = g1
        for d in lines[::2]:
            rest = sp.cancel(rest / (d[1] * y1 - d[0] * y2))
            while True:
                q, r = sp.div(sp.Poly(rest, y1, y2), sp.Poly(d[1] * y1 - d[0] * y2, y1, y2))
                if r.is_zero:
                    rest = q.as_expr()
                else:
                    break
        nondeg = any(zero_in_sector(sp.expand(rest), d1, d2) for d1, d2 in sectors) if sp.Poly(rest, y1, y2).total_degree() > 0 else False
        out.append((rho, ratio, g1, "nondegenerate" if nondeg or not lines else "degenerate", lines))
    return out


def _poly_dict(expr, gens):
    P = sp.Poly(sp.expand(expr), *gens)
    return {tuple(int(v) for v in m): Q(str(sp.Rational(c))) for m, c in P.terms()}


def r_canonical_ok(Dx, Rx, psi, e_par, e_perp, cut, side=1):
    """(True, None) or (False, w): a weight with w_a < w_p < w_n where R's face part has a zero on
    the open orthant at a ratio ord R / ord D below `cut` (D's face part there is positive)."""
    sub = {X[i]: a * psi[i] + y1 * e_par[i] + side * y2 * e_perp[i] for i in range(3)}
    G = _poly_dict(Dx.subs(sub, simultaneous=True), (a, y1, y2))
    H = _poly_dict(Rx.subs(sub, simultaneous=True), (a, y1, y2))
    rays = sorted(fgc.candidate_rays(G, H))
    ws = {r for r in rays if min(r) > 0}
    ws |= {tuple(x + y for x, y in zip(p, q)) for p, q in combinations(rays, 2)}
    ws |= {tuple(x + y + z for x, y, z in zip(p, q, r)) for p, q, r in combinations(rays, 3)}
    for w in sorted(ws):
        if not (0 < w[0] < w[1] < w[2]):
            continue
        od, _ = fgc.part(G, w)
        orr, rp = fgc.part(H, w)
        if Q(orr, od) >= cut:
            continue
        if signs(rp)[1]:
            return False, w
    return True, None


def r_transverse(Dx, Rx, n0, w1, w2, cut, side=1):
    """Theorem P_R on the wedge cone(w1, w2) of a plane through 0, transverse direction n0, for t of
    sign `side`. D_d must not vanish on the wedge, so D's face part at (m, m, Q) has order d*m.
    ('arc', lam) if an R edge polynomial with ratio below `cut` vanishes on an interval of directions
    z = w1 + u w2, else ('rays', u values where one vanishes)."""
    u, tt, k = sp.symbols("u tt k")
    x = [k * (w1[i] + u * w2[i]) + tt * n0[i] for i in range(3)]
    PD = sp.Poly(sp.expand(Dx.subs({X[i]: x[i] for i in range(3)}, simultaneous=True)), tt, k)
    d = min(m[1] for m, _ in PD.terms() if m[0] == 0)
    PR = sp.Poly(sp.expand(Rx.subs({X[i]: x[i] for i in range(3)}, simultaneous=True)), tt, k)
    low = {}
    for (n, deg), c in PR.terms():
        if n not in low or deg < low[n][0]:
            low[n] = (deg, sp.expand(c))
    pts = sorted((n, b) for n, (b, _) in low.items())
    cand = sorted(c for c in {sp.Rational(b2 - b1, n1 - n2) for (n1, b1) in pts for (n2, b2) in pts if n1 > n2} if c > 1)
    edges = [sp.Integer(1)] + cand
    samples = [(edges[i] + (edges[i + 1] if i + 1 < len(edges) else edges[i] + 2)) / 2 for i in range(len(edges))] + cand
    special = set()
    for L in samples:
        best = min(n * L + b for n, (b, _) in low.items())
        if sp.Rational(best) / d >= cut:
            continue
        poly = sp.expand(sum((side * tt) ** n * c for n, (b, c) in low.items() if n * L + b == best))
        Pt = sp.Poly(poly, tt)
        roots_at = lambda uu: (lambda q: q.is_zero or (q.degree() > 0 and any(r > 0 for r in q.real_roots())))(sp.Poly(sp.expand(poly.subs(u, uu)), tt))  # noqa: E731
        crit = set()
        polys = [Pt.all_coeffs()[0], Pt.all_coeffs()[-1]] + ([sp.discriminant(Pt.as_expr(), tt)] if Pt.degree() > 1 else [])
        if Pt.degree() == 0:
            polys = [poly]
        for c in polys:
            pc = sp.Poly(sp.expand(c), u)
            if not pc.is_zero and pc.degree() > 0:
                crit |= {r for r in pc.real_roots() if r > 0}
        crit = sorted(crit)
        if Pt.degree() > 0:
            grid = [sp.Integer(0)] + crit + [(crit[-1] + 1) if crit else sp.Integer(1)]
            for lo, hi in zip(grid, grid[1:]):
                if roots_at((lo + hi) / 2):
                    return ("arc", L)
            if roots_at(grid[-1] + 1):
                return ("arc", L)
            special |= {uu for uu in [sp.Integer(0)] + crit if roots_at(uu)}
        else:
            special |= {uu for uu in [sp.Integer(0)] + crit if sp.expand(poly.subs(u, uu)) == 0}
    return ("rays", sorted(special, key=float))


def square(eps):
    """The square pyramid |x1|, |x2| <= (1 + eps) x3."""
    r = 1 + Q(eps)
    return [(r, r), (-r, r), (-r, -r), (r, -r)]
