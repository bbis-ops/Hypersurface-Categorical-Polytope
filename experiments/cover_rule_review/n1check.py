"""Independent exact (N1) checker: enumerate every face part of D_sigma for positive weights
(arrangement of the lines <w, a-b> = 0 on the weight simplex), and decide exactly whether a
face part has a zero on the open orthant (dehomogenize c0 = 1, then vertical-line sweep with
exact real roots, plus singular points g = g_x = g_y = 0)."""
from fractions import Fraction as Fr
from itertools import combinations
import sympy as sp

c0, c1, c2 = sp.symbols('c0 c1 c2')
x1, x2, x3 = sp.symbols('x1 x2 x3')
X, Y = sp.symbols('X Y')

def chart(expr, rays):
    sub = {x1: sum(c * u[0] for c, u in zip((c0, c1, c2), rays)),
           x2: sum(c * u[1] for c, u in zip((c0, c1, c2), rays)),
           x3: sum(c * u[2] for c, u in zip((c0, c1, c2), rays))}
    return sp.Poly(sp.expand(expr.subs(sub, simultaneous=True)), c0, c1, c2)

def minimal(S):
    return [a for a in S if not any(b != a and all(bi <= ai for bi, ai in zip(b, a)) for b in S)]

def weights(S):
    """Sample weights (exact rationals, all > 0) hitting every face of N(S) of dim >= 1."""
    S = minimal(S)
    lines = set()
    for a, b in combinations(S, 2):
        d = tuple(ai - bi for ai, bi in zip(a, b))
        g = sp.igcd(*[abs(t) for t in d if t]) if any(d) else 1
        d = tuple(t // g for t in d)
        if d[0] < 0 or (d[0] == 0 and (d[1] < 0 or (d[1] == 0 and d[2] < 0))):
            d = tuple(-t for t in d)
        lines.add(d)
    lines = list(lines)
    # projective weights w = (w0, w1, 1 - w0 - w1); a line n.w = 0
    def on_simplex_points(n):
        # parametrize line n0 w0 + n1 w1 + n2 (1 - w0 - w1) = 0 inside the closed simplex
        a, b, c = n[0] - n[2], n[1] - n[2], n[2]   # a w0 + b w1 + c = 0
        pts = []
        # intersections with the three edges w0=0, w1=0, w0+w1=1
        if b != 0:
            w1 = Fr(-c, b)
            if 0 <= w1 <= 1: pts.append((Fr(0), w1))
        if a != 0:
            w0 = Fr(-c, a)
            if 0 <= w0 <= 1: pts.append((w0, Fr(0)))
        if a - b != 0:   # w1 = 1 - w0: a w0 + b - b w0 + c = 0
            w0 = Fr(-(b + c), a - b)
            if 0 <= w0 <= 1: pts.append((w0, 1 - w0))
        pts = sorted(set(pts))
        return (pts[0], pts[-1]) if pts else None
    out = set()
    segs = []
    for n in lines:
        e = on_simplex_points(n)
        if e is None or e[0] == e[1]:
            continue
        segs.append((n, e))
    for (n, (p, q)) in segs:
        ts = {Fr(0), Fr(1)}
        for (m, _) in segs:
            if m == n: continue
            # intersection of the two lines on this segment: point p + t (q - p)
            a = [n[0] - n[2], n[1] - n[2], n[2]]
            b = [m[0] - m[2], m[1] - m[2], m[2]]
            dx, dy = q[0] - p[0], q[1] - p[1]
            den = b[0] * dx + b[1] * dy
            if den == 0: continue
            t = -(b[0] * p[0] + b[1] * p[1] + b[2]) / den
            if 0 < t < 1: ts.add(t)
        ts = sorted(ts)
        cand = list(ts[1:-1]) + [(s + t) / 2 for s, t in zip(ts, ts[1:])]
        for t in cand:
            w0, w1 = p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])
            w = (w0, w1, 1 - w0 - w1)
            if min(w) > 0:
                out.add(w)
    return out

def face_part(P, w):
    terms = P.terms()
    o = min(sum(Fr(e) * wi for e, wi in zip(m, w)) for m, _ in terms)
    return o, sp.Add(*[c * c0**m[0] * c1**m[1] * c2**m[2] for m, c in terms
                       if sum(Fr(e) * wi for e, wi in zip(m, w)) == o])

def pos_roots(p, var):
    p = sp.Poly(p, var)
    if p.is_zero: return [sp.oo]
    return [r for r in sp.real_roots(p) if r > 0]

def has_zero(f):
    """Exact: does the polynomial f(c0,c1,c2), quasi-homogeneous for a positive weight, vanish on the open orthant?"""
    g = sp.expand(f.subs(c0, 1).subs({c1: X, c2: Y}))
    if g == 0: return True
    G = sp.Poly(g, X, Y)
    if G.degree(Y) <= 0:
        return bool(pos_roots(G.as_expr(), X)) if G.degree(X) > 0 else False
    if G.degree(X) <= 0:
        return bool(pos_roots(G.as_expr(), Y))
    # x-content: whole vertical zero lines
    cont, prim = sp.Poly(g, Y).terms_gcd()[1].as_expr(), None
    gp = sp.Poly(g, Y)
    content = sp.gcd_list([sp.Poly(cc, X).as_expr() for cc in gp.all_coeffs()])
    if sp.Poly(content, X).degree() > 0 and pos_roots(content, X):
        return True
    gq = sp.Poly(sp.sqf_part(g), X, Y).as_expr()
    lc = sp.Poly(gq, Y).LC()
    disc = sp.resultant(gq, sp.diff(gq, Y), Y)
    crit = sp.expand(lc * disc * gq.subs(Y, 0))
    xs = sorted(set(pos_roots(crit, X))) if sp.Poly(crit, X).degree() > 0 else []
    # rational samples strictly between critical values
    bounds = [sp.Integer(0)] + xs
    samples = []
    for a, b in zip(bounds, bounds[1:] + [None]):
        if b is None:
            s = sp.floor(sp.N(a, 30)) + 1
        else:
            lo, hi = sp.N(a, 40), sp.N(b, 40)
            s = sp.nsimplify((lo + hi) / 2, rational=True, tolerance=(hi - lo) / 10)
            if not (a < s < b):
                s = sp.Rational(sp.floor((lo + hi) / 2 * 10**12), 10**12)
        samples.append(s)
    for s in samples:
        if pos_roots(gq.subs(X, s), Y):
            return True
    # isolated zeros: singular points
    sol = sp.solve_poly_system([gq, sp.diff(gq, X), sp.diff(gq, Y)], X, Y)
    if sol:
        for xs_, ys_ in sol:
            if xs_.is_real and ys_.is_real and xs_ > 0 and ys_ > 0:
                return True
    return False

def n1(D, rays, verbose=False):
    P = chart(D, rays)
    S = [m for m, _ in P.terms()]
    seen = {}
    for w in weights(S):
        o, f = face_part(P, w)
        key = sp.srepr(f)
        if key not in seen:
            seen[key] = (w, f, has_zero(f))
    bad = [(w, f) for w, f, z in seen.values() if z]
    if verbose:
        for w, f in bad: print('   zero at w =', w, ':', sp.factor(f))
    return not bad, bad
