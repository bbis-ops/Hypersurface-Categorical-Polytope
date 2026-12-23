"""Numeric checks of the subdivision rule at a non-simple vertex.

Feasible set: the square pyramid P = {|x1| <= x3, |x2| <= x3, x3 <= 1}.
Its apex v = 0 is a NON-simple vertex: four facets are active in R^3.
Edges a=(1,1,1), b=(-1,1,1), c=(-1,-1,1), d=(1,-1,1); centre ray o=(0,0,1).

Three subdivisions of the tangent cone T_vP into simplicial cones:
  T_ac  : (a,b,c), (a,c,d)                 diagonal a-c, no new ray
  T_bd  : (a,b,d), (b,c,d)                 diagonal b-d, no new ray
  star  : (a,b,o), (b,c,o), (c,d,o), (d,a,o)   new ray o

For each example (D = F(v) - F, R = G - G(v)) this script
  1. computes Delta(s) = max_P (sR - D) by direct maximization that uses no
     theory: for each height x3 = h the cross-section is a square (or, for a
     piece, a triangle), sR - D is a quadratic in (x1, x2) there, and its exact
     maximum over the polygon is found in rational arithmetic from the finite
     list of KKT candidates (vertices, edge stationary points, interior
     stationary point). The height h is then searched on a log grid and
     refined by golden section.
  2. does the same on every piece P_k = P cap (v + C_k) of each subdivision,
     and checks Delta = max_k Delta_k;
  3. compares exponent and constant with the predictions in the note
     (q, B for P and for each piece, derived by hand there);
  4. scans integer weights in each piece's linear chart to show what the
     Newton rule of Theorem 3 would read per piece (q_all) and whether its
     sign conditions (N1), (N2) look satisfied. The scan is heuristic
     (weights up to 8, signs by sampling); the exact statements are in the note.

Standard library only. Run from the repository root:
    python experiments/degenerate_corner_check.py
It takes a few seconds. The note is docs/RESEARCH_DEGENERATE_CORNERS.md.

The exit status is 1, after the full report, if any of these fails:
  - the exponent of Delta on P at s = 1e-10 is within 1e-9 of 1 / (1 - q);
  - Delta / s^gamma at s = 1e-10, on P and on every piece with a prediction,
    is within a relative 1e-9 of the predicted constant;
  - max_k Delta_k = Delta at every s, to a relative 1e-9;
  - every piece predicted silent has Delta_k = 0 exactly (rational arithmetic).
The Newton scan is heuristic and is reported, not checked.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, log, exp, sqrt
import sys

# ------------------------------------------------------------- polynomials
# dict {(i, j, k): Fraction}, three variables


def padd(*ps):
    out = {}
    for p in ps:
        for m, a in p.items():
            out[m] = out.get(m, 0) + a
    return {m: a for m, a in out.items() if a != 0}


def pmul(p, r):
    out = {}
    for m1, a1 in p.items():
        for m2, a2 in r.items():
            m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
            out[m] = out.get(m, 0) + a1 * a2
    return {m: a for m, a in out.items() if a != 0}


def ppow(p, e):
    out = {(0, 0, 0): Q(1)}
    for _ in range(e):
        out = pmul(out, p)
    return out


def sc(p, k):
    return {m: Q(k) * a for m, a in p.items()}


X1 = {(1, 0, 0): Q(1)}
X2 = {(0, 1, 0): Q(1)}
X3 = {(0, 0, 1): Q(1)}


def lin(a1, a2, a3):
    return padd(sc(X1, a1), sc(X2, a2), sc(X3, a3))


def subst(p, rays):
    """Pull p(x) back along x = sum_i c_i rays[i]; result is a polynomial in c."""
    xs = []
    for j in range(3):
        xs.append(padd(*[{tuple(1 if t == i else 0 for t in range(3)): Q(rays[i][j])}
                         for i in range(3)]))
    out = {}
    for (i, j, k), a in p.items():
        out = padd(out, sc(pmul(pmul(ppow(xs[0], i), ppow(xs[1], j)), ppow(xs[2], k)), a))
    return out


def ev(p, x):
    return sum(a * x[0] ** m[0] * x[1] ** m[1] * x[2] ** m[2] for m, a in p.items())


# ---------------------------------------------------------- the pyramid
A, B_, C, D_, O = (1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1), (0, 0, 1)
NAMES = {A: "a", B_: "b", C: "c", D_: "d", O: "o"}
SQUARE = [A, B_, C, D_]
SUBDIVISIONS = {
    "T_ac": [(A, B_, C), (A, C, D_)],
    "T_bd": [(A, B_, D_), (B_, C, D_)],
    "star": [(A, B_, O), (B_, C, O), (C, D_, O), (D_, A, O)],
}


def piece_name(rays):
    return "(" + ",".join(NAMES[r] for r in rays) + ")"


# ---------------------------------------------- exact inner maximization
def quad_in_x12(p, h, s, Rp):
    """Coefficients of s*R - D at x3 = h as a polynomial in (x1, x2) of degree <= 2."""
    f = {}
    for (i, j, k), a in Rp.items():
        f[(i, j)] = f.get((i, j), 0) + s * a * h ** k
    for (i, j, k), a in p.items():
        f[(i, j)] = f.get((i, j), 0) - a * h ** k
    assert all(i + j <= 2 for (i, j), a in f.items() if a != 0), "inner problem not quadratic"
    return lambda i, j: f.get((i, j), 0)


def max_quadratic_on_polygon(cf, verts):
    """Exact max of a quadratic over a convex polygon (list of rational points, ccw)."""
    a20, a11, a02, a10, a01, a00 = cf(2, 0), cf(1, 1), cf(0, 2), cf(1, 0), cf(0, 1), cf(0, 0)

    def f(x, y):
        return a20 * x * x + a11 * x * y + a02 * y * y + a10 * x + a01 * y + a00

    cands = [f(*v) for v in verts]
    n = len(verts)
    for i in range(n):
        (x0, y0), (x1, y1) = verts[i], verts[(i + 1) % n]
        dx, dy = x1 - x0, y1 - y0
        # f(p + l d) = al l^2 + be l + const
        al = a20 * dx * dx + a11 * dx * dy + a02 * dy * dy
        be = 2 * a20 * x0 * dx + a11 * (x0 * dy + y0 * dx) + 2 * a02 * y0 * dy + a10 * dx + a01 * dy
        if al != 0:
            l = -be / (2 * al)
            if 0 < l < 1:
                cands.append(f(x0 + l * dx, y0 + l * dy))
    det = 4 * a20 * a02 - a11 * a11
    if det != 0:
        x = (-2 * a02 * a10 + a11 * a01) / det
        y = (-2 * a20 * a01 + a11 * a10) / det
        inside = True
        for i in range(n):
            (x0, y0), (x1, y1) = verts[i], verts[(i + 1) % n]
            if (x1 - x0) * (y - y0) - (y1 - y0) * (x - x0) < 0:
                inside = False
        if inside:
            cands.append(f(x, y))
    return max(cands)


def section(rays, h):
    """Cross-section at x3 = h of the cone over rays (all rays have x3 = 1), ccw."""
    pts = [(Q(r[0]) * h, Q(r[1]) * h) for r in rays]
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    import math
    pts.sort(key=lambda p: math.atan2(float(p[1] - cy), float(p[0] - cx)))
    return pts


def delta(Dp, Rp, s, rays):
    """Delta(s) = max over the truncated cone over `rays` of sR - D (value 0 at v)."""
    def g(h):
        return max_quadratic_on_polygon(quad_in_x12(Dp, h, s, Rp), section(rays, h))

    best_v, best_l = Q(0), None
    grid = [-30 + 30 * k / 150 for k in range(151)]       # log h from e^-30 to 1
    vals = [(g(Q(exp(l))), l) for l in grid]
    for v, l in vals:
        if v > best_v:
            best_v, best_l = v, l
    if best_l is None:
        return Q(0)
    lo, hi = best_l - 0.2, min(best_l + 0.2, 0.0)
    phi = (sqrt(5) - 1) / 2
    m1, m2 = hi - phi * (hi - lo), lo + phi * (hi - lo)
    g1, g2 = g(Q(exp(m1))), g(Q(exp(m2)))
    for _ in range(90):
        if g1 > g2:
            hi, m2, g2 = m2, m1, g1
            m1 = hi - phi * (hi - lo)
            g1 = g(Q(exp(m1)))
        else:
            lo, m1, g1 = m1, m2, g2
            m2 = lo + phi * (hi - lo)
            g2 = g(Q(exp(m2)))
    return max(best_v, g1, g2)


# ------------------------------------------------------ Newton weight scan
def face(p, w):
    o = min(sum(wi * mi for wi, mi in zip(w, m)) for m in p)
    return o, {m: a for m, a in p.items() if sum(wi * mi for wi, mi in zip(w, m)) == o}


SAMPLES = [10.0 ** e for e in range(-3, 4)] + [0.5, 2.0, 3.0]
PTS = list(product(SAMPLES, repeat=3))
_SIGN_CACHE = {}


def signs(p):
    key = tuple(sorted(p.items()))
    if key not in _SIGN_CACHE:
        terms = [(float(a), m) for m, a in p.items()]
        vals = [sum(a * x[0] ** m[0] * x[1] ** m[1] * x[2] ** m[2] for a, m in terms) for x in PTS]
        _SIGN_CACHE[key] = (any(v > 0 for v in vals), any(v < 0 for v in vals),
                            any(v == 0 for v in vals))
    return _SIGN_CACHE[key]


def newton_scan(Dc, Rc, W=8):
    """Heuristic Theorem-3 reading in one chart: q_all and whether (N1)/(N2) look OK."""
    ws = [w for w in product(range(1, W + 1), repeat=3) if gcd(gcd(w[0], w[1]), w[2]) == 1]
    data = []
    for w in ws:
        od, Dw = face(Dc, w)
        orr, Rw = face(Rc, w)
        pos, neg, zero = signs(Rw)
        dpos, dneg, dzero = signs(Dw)
        data.append((Q(orr, od), pos, pos and neg or zero, dzero, w))
    qual = [r for r, pos, _, _, _ in data if pos]
    q_all = min(qual) if qual else None
    n1 = not any(dz for _, _, _, dz, _ in data)
    m = min(q_all, 1) if q_all is not None else 1
    n2 = not any(rz for r, _, rz, _, _ in data if r < m)
    return q_all, n1, n2


# ------------------------------------------------------------- examples
def C_of(q, B):
    return (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))


SQ2 = 1 / sqrt(2)
INF = None   # silent piece: Delta_k = 0 for small s
EXAMPLES = {
    # name: (D, R, (q, B) for P, {subdivision: [(q_k, B_k) per piece]})
    "E1 interior ray": (
        padd(ppow(X1, 2), ppow(X2, 2), ppow(X3, 4)), X3,
        (1 / 4, 1.0),
        {"T_ac": [(1 / 4, 1.0), (1 / 4, 1.0)],
         "T_bd": [(1 / 4, 1.0), (1 / 4, 1.0)],
         "star": [(1 / 4, 1.0)] * 4}),
    "E2 tie-break of B": (
        padd(ppow(X1, 2), ppow(X2, 2), ppow(X3, 4)), X2,
        (1 / 2, 1.0),
        {"T_ac": [(1 / 2, 1.0), (1 / 2, SQ2)],
         "T_bd": [(1 / 2, 1.0), (1 / 2, SQ2)],
         "star": [(1 / 2, 1.0), (1 / 2, SQ2), INF, (1 / 2, SQ2)]}),
    "E3 edge channel": (
        padd(ppow(X3, 4), ppow(lin(1, -1, 0), 2)),
        padd(lin(1, 1, -2), ppow(X3, 2)),
        (1 / 2, 1.0),
        {"T_ac": [(1 / 2, 1.0), (1 / 2, 1.0)],
         "T_bd": [(1 / 2, 1.0), INF],
         "star": [(1 / 2, 1.0), INF, INF, (1 / 2, 1.0)]}),
    "E4 curved channel on a wall": (
        padd(ppow(X3, 6), ppow(lin(1, -1, 0), 2)),
        padd(sc(ppow(lin(Q(1, 2), Q(1, 2), 0), 2), -1),
             pmul(lin(Q(1, 2), Q(1, 2), 0), ppow(X3, 2))),
        (2 / 3, 0.25),
        {"T_ac": [(2 / 3, 0.25), (2 / 3, 0.25)],
         "T_bd": [(2 / 3, 0.25), INF],
         "star": [(2 / 3, 0.25), INF, INF, (2 / 3, 0.25)]}),
}

SVALS = [Q(1, 10 ** 6), Q(1, 10 ** 8), Q(1, 10 ** 10)]


def fmt(x):
    return "inf" if x is None else ("%.4g" % float(x))


import functools
print = functools.partial(print, flush=True)


TOL = 1e-9


def main():
    worst_g, worst_c, worst_split = 0.0, 0.0, 0.0
    loud_silent = []           # (example, subdivision, piece) predicted silent but Delta_k != 0
    for name, (Dp, Rp, (q, B), subs) in EXAMPLES.items():
        print("=" * 78)
        print(name)
        gpred = 1 / (1 - q)
        Cp = C_of(q, B)
        dP = [delta(Dp, Rp, s, SQUARE) for s in SVALS]
        sl = [log(float(dP[i + 1] / dP[i])) / log(float(SVALS[i + 1] / SVALS[i])) for i in range(2)]
        cs = [float(d) / float(s) ** gpred for d, s in zip(dP, SVALS)]
        print("  P (whole pyramid): predicted gamma %.6f, C %.7g" % (gpred, Cp))
        print("    direct: local slopes %s ; Delta/s^gamma %s" %
              (", ".join("%.6f" % x for x in sl), ", ".join("%.7g" % x for x in cs)))
        worst_g = max(worst_g, abs(sl[-1] - gpred))
        worst_c = max(worst_c, abs(cs[-1] / Cp - 1))
        for sub, preds in subs.items():
            pieces = SUBDIVISIONS[sub]
            dk = [[delta(Dp, Rp, s, rays) for s in SVALS] for rays in pieces]
            split = max(abs(float(max(d[i] for d in dk) / dP[i]) - 1) for i in range(len(SVALS)))
            worst_split = max(worst_split, split)
            print("  %s: max_k Delta_k / Delta - 1 = %.1e" % (sub, split))
            for rays, d, pr in zip(pieces, dk, preds):
                Dc, Rc = subst(Dp, rays), subst(Rp, rays)
                q_all, n1, n2 = newton_scan(Dc, Rc)
                tag = "Newton scan: q_all=%s, N1 %s, N2 %s" % (fmt(q_all), "ok" if n1 else "FAILS",
                                                              "ok" if n2 else "FAILS")
                if pr is None:
                    print("    %-10s predicted silent; direct Delta_k = %s   [%s]" %
                          (piece_name(rays), ", ".join("%.3g" % float(x) for x in d), tag))
                    if any(x != 0 for x in d):
                        loud_silent.append((name, sub, piece_name(rays)))
                    continue
                qk, Bk = pr
                gk = 1 / (1 - qk)
                ck = [float(x) / float(s) ** gk for x, s in zip(d, SVALS)]
                print("    %-10s predicted q=%.4g B=%.4g C=%.7g; direct Delta_k/s^gamma %s   [%s]" %
                      (piece_name(rays), qk, Bk, C_of(qk, Bk), ", ".join("%.7g" % x for x in ck), tag))
                worst_c = max(worst_c, abs(ck[-1] / C_of(qk, Bk) - 1))
    print("=" * 78)
    print("worst exponent error (P, at s=1e-10 slope): %.2e" % worst_g)
    print("worst relative constant error (P and pieces, at s=1e-10): %.2e" % worst_c)
    print("worst |max_k Delta_k / Delta - 1|: %.2e" % worst_split)
    print("pieces predicted silent with Delta_k != 0: %d" % len(loud_silent))
    failures = []
    if not worst_g <= TOL:
        failures.append("exponent error %.2e > %.0e" % (worst_g, TOL))
    if not worst_c <= TOL:
        failures.append("constant error %.2e > %.0e" % (worst_c, TOL))
    if not worst_split <= TOL:
        failures.append("max_k Delta_k differs from Delta by %.2e > %.0e" % (worst_split, TOL))
    for name, sub, piece in loud_silent:
        failures.append("%s, %s, piece %s: predicted silent, Delta_k != 0" % (name, sub, piece))
    if failures:
        print("DISAGREEMENT:")
        for f in failures:
            print("  " + f)
        return 1
    print("all checks agree")
    return 0


if __name__ == "__main__":
    sys.exit(main())
