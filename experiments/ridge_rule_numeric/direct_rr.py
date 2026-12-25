"""Theory-free check of Theorem RR (docs/RESEARCH_RIDGE_RULE.md): everything in scaled coordinates c = s^a x
(a = 1/(d - e)), so the objective g(x) = (s R - D)(s^a x) / s^gamma is O(1) at every s.
For each s: a global float search (one coordinate eliminated exactly by polynomial roots, a 81x81
log grid over the other two, Nelder-Mead from the 6 best cells), then a Newton polish of the full
gradient in mpmath at 60 digits. Two extra starts are added and the best value kept: the previous
scale's optimum (continuation) and the point of the ridge {F = M/2} above Z's optimum. Extra starts
can only raise the value found, so they cannot make an upper bound look true.
Delta_Z (the ridge rule's value, all terms of Pt) is computed on Z's parametrization."""
import sys, json, itertools
import numpy as np, sympy as sp, mpmath as mp
from scipy.optimize import minimize
mp.mp.dps = 60
c0, c1, c2, s, u, v, t = sp.symbols("c0 c1 c2 s u v t", positive=True)
X = (c0, c1, c2)
r = sp.Rational
cases = {
 # D, F, M, P, eliminated coordinate, Z param (u, v), ridge lift (z -> c), C, gamma, a
 "C1": (c0**6+c1**6+c2**6, c0*c2-c1**2, 0, c1**5, c0, (u**2, u*v, v**2), None, r(3125, 11337408), 6, 1),
 "C2": (c0**10+c1**10+c2**10, c0*c2-c1**2, c1**3, c1**7, c0, (u**2, u*v, v**2), "graph", sp.sqrt(5)/2000, r(5, 2), r(1, 4)),
 "C3": (c0**6+c1**6+c2**6, c0**2+c1**2-2*c2**2, 0, c0*c1*c2**3, c2, (u, v, sp.sqrt((u**2+v**2)/2)), None, r(3125, 11337408), 6, 1),
 "C4": (c0**10+c1**10+c2**10, c0**2+c1**2-2*c2**2, c0*c2**2, c1**7, c2, (u, v, sp.sqrt((u**2+v**2)/2)), "quad", None, r(5, 2), r(1, 4)),
 "K3": (c0**8+c1**8+c2**8, c0*c2-c1**2, 0, c1**5, c0, (u**2, u*v, v**2), None, None, r(8, 3), r(1, 3)),
}
CONST = {"C4": mp.mpf("0.0012923357491287562347"), "K3": mp.mpf("0.027455490406957980822")}

def run(name, svals, grid_n=81, n_cells=6, verbose=False):
    D, Fz, M, P, elim, zpar, lift, Cex, gam, a = cases[name]
    C = mp.mpf(sp.N(Cex, 70)) if Cex is not None else CONST[name]
    R = -Fz**2 + Fz*M + P
    Pt = P + M**2/4
    others = [x for x in X if x != elim]
    # scaled objective
    g = sp.expand(((s*R - D).subs({x: s**a * x for x in X}, simultaneous=True)) / s**gam)
    poly = sp.Poly(g, elim)
    cfs = [sp.lambdify((others[0], others[1], s), cf, "numpy") for cf in poly.all_coeffs()]
    gmp = sp.lambdify(X + (s,), g, "mpmath")
    grad = [sp.lambdify(X + (s,), sp.diff(g, x), "mpmath") for x in X]
    gz = sp.expand(((s*Pt - D).subs({x: s**a * x for x in X}, simultaneous=True)) / s**gam)
    gz = gz.subs(dict(zip(X, zpar)), simultaneous=True)
    gzmp = sp.lambdify((u, v, s), gz, "mpmath")
    gzf = sp.lambdify((u, v, s), gz, "numpy")
    gzg = [sp.lambdify((u, v, s), sp.diff(gz, y), "mpmath") for y in (u, v)]
    out, prev = [], None
    for sv in svals:
        S = mp.mpf(sv); sf = float(S)
        def inner(o):
            cf = np.array([f(o[0], o[1], sf) for f in cfs], dtype=float)
            cand = [0.0] + [z.real for z in np.roots(np.polyder(cf)) if abs(z.imag) < 1e-7*(1+abs(z)) and z.real > 0]
            vals = [np.polyval(cf, z) for z in cand]
            k = int(np.argmax(vals)); return vals[k], cand[k]
        def polish(x0):
            try:
                xs = mp.findroot([lambda p_, q_, r_, i=i: grad[i](p_, q_, r_, S) for i in range(3)], [mp.mpf(z) for z in x0], tol=mp.mpf(10)**-50, maxsteps=200)
                xs = [xs[i] for i in range(3)]
                if min(xs) < 0: raise ValueError
                return gmp(*xs, S), xs
            except Exception:
                return gmp(*[mp.mpf(z) for z in x0], S), [mp.mpf(z) for z in x0]
        # Z side first (needed for the lift start)
        grid = np.linspace(-5, 1.5, grid_n)
        bz = sorted(((gzf(np.exp(p), np.exp(q), sf), (p, q)) for p, q in itertools.product(grid, grid)), key=lambda z: -np.nan_to_num(z[0], nan=-1e300))[:4]
        zbest = (-mp.inf, None)
        for _, st in bz:
            rr = minimize(lambda w: -gzf(np.exp(w[0]), np.exp(w[1]), sf), st, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16, maxiter=20000))
            uv0 = [mp.e**mp.mpf(w) for w in rr.x]
            try:
                uvs = mp.findroot([lambda p_, q_, i=i: gzg[i](p_, q_, S) for i in range(2)], uv0, tol=mp.mpf(10)**-50, maxsteps=200)
                uvs = [uvs[0], uvs[1]]
                if min(uvs) <= 0: raise ValueError
            except Exception:
                uvs = uv0
            val = gzmp(uvs[0], uvs[1], S)
            if val > zbest[0]: zbest = (val, uvs)
        zval, uvs = zbest
        zpt = [mp.mpf(sp.N(e.subs({u: uvs[0], v: uvs[1]}), 70)) for e in zpar]
        # full problem: global float search
        cands = []
        cells = sorted(((inner(np.exp([p, q]))[0], (p, q)) for p, q in itertools.product(grid, grid)), key=lambda z: -z[0])[:n_cells]
        for _, st in cells:
            rr = minimize(lambda w: -inner(np.exp(w))[0], st, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16, maxiter=20000))
            o = np.exp(rr.x); val, tt = inner(o)
            pt = dict(zip(others, o)); pt[elim] = tt
            cands.append(polish([pt[x] for x in X]))
        if prev is not None:  # continuation start (x is scale-free, so reuse it)
            cands.append(polish(prev))
        if lift == "graph":    # c0 c2 - c1^2 = c1^3/2 (scaled): move c0 (if z0 <= z2) or c2
            z0, z1, z2 = zpt
            sa = S**a
            cands.append(polish([z0 + sa*z1**3/(2*z2), z1, z2] if z2 >= z0 else [z0, z1, z2 + sa*z1**3/(2*z0)]))
        if lift == "quad":     # c0^2 + c1^2 - 2c2^2 = s^a c0 c2^2/2 : solve for c2
            z0, z1, z2 = zpt
            sa = S**a
            c2n = mp.findroot(lambda y: z0**2 + z1**2 - 2*y**2 - sa*z0*y**2/2, z2)
            cands.append(polish([z0, z1, c2n]))
        dval, xs = max(cands, key=lambda z: z[0])
        prev = xs
        row = dict(s=mp.nstr(S, 3), ratio=mp.nstr(dval/C, 15), ratio_Z=mp.nstr(zval/C, 15),
                   gap_rel=mp.nstr((dval - zval)/C, 6), x_scaled=[mp.nstr(z, 10) for z in xs],
                   z_scaled=[mp.nstr(z, 10) for z in zpt],
                   n_starts=len(cands), best_from=["grid"]*n_cells + (["continuation"] if len(cands) > 6 else []) + (["ridge lift"] if lift else [])
                   )
        row["best_from"] = row["best_from"][[c[0] for c in cands].index(dval)] if len(row["best_from"]) == len(cands) else "?"
        row["_gap"] = (dval - zval) / C
        out.append(row)
        if verbose:
            print(name, row, flush=True)
    return out

if __name__ == "__main__":
    names = sys.argv[2].split(",")
    svals = ["1e-%d" % k for k in range(2, 21)]
    res = {n: run(n, svals, verbose=True) for n in names}
    for rows in res.values():
        for r in rows:
            r.pop("_gap")
    json.dump(res, open(sys.argv[1], "w"), indent=1)
