"""Theory-free maximization of s R - D over the closed octant [0, HI]^3.

No polar sets, no Newton polygons: on each of the 7 open faces (in log
coordinates of the face's free variables) a log grid is searched and the best
grid points are refined by Nelder-Mead and Powell (scipy), then compared with
c = 0 (value 0). Float64 throughout; values are rescaled before refinement.
Numerical evidence only: a maximum in a ridge narrower than the grid can be
missed if no grid point lies near it, and the refinement can stop early.
"""
import itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize

c = sp.symbols("c0 c1 c2", positive=True)
S = sp.Symbol("S")


def delta(D, R, s, HI=0.3, lo=-16.0, n3=90, n2=400, n1=4000, starts=12):
    f = sp.lambdify((c[0], c[1], c[2], S), S * R - D, "numpy")
    best = 0.0
    hi = np.log10(HI)
    for k in (1, 2, 3):
        for I in itertools.combinations(range(3), k):
            n = {1: n1, 2: n2, 3: n3}[k]
            axes = [np.linspace(lo, hi, n)] * k
            mesh = np.meshgrid(*axes, indexing="ij")
            args = [np.zeros_like(mesh[0])] * 3
            for idx, i in enumerate(I):
                args[i] = 10.0 ** mesh[idx]
            vals = f(args[0], args[1], args[2], s)
            flat = vals.ravel()
            order = np.argsort(flat)[::-1][:starts]
            scale = max(abs(flat[order[0]]), 1e-300)

            def g(u, I=I):
                a = [0.0, 0.0, 0.0]
                for idx, i in enumerate(I):
                    uu = min(u[idx], hi)
                    a[i] = 10.0 ** uu
                return -f(a[0], a[1], a[2], s) / scale

            for o in order:
                u0 = np.array([m.ravel()[o] for m in mesh])
                bestv = -g(u0)
                x = u0
                for meth in ("Nelder-Mead", "Powell", "Nelder-Mead"):
                    opts = ({"xatol": 1e-13, "fatol": 1e-15, "maxiter": 20000, "maxfev": 40000}
                            if meth == "Nelder-Mead" else
                            {"xtol": 1e-13, "ftol": 1e-15, "maxiter": 20000, "maxfev": 40000})
                    res = minimize(g, x, method=meth, options=opts)
                    if -res.fun > bestv:
                        bestv, x = -res.fun, res.x
                best = max(best, bestv * scale)
    return best


def check(D, R, q, B, svals=(1e-4, 1e-5, 1e-6, 1e-7, 1e-8), **kw):
    """Compare Delta(s) with the power law of Theorem 2 for (q, B).
    Returns rows (s, Delta, local slope, Delta / predicted)."""
    rows = []
    prev = None
    if q is None or q >= 1:
        for s in svals:
            d = delta(D, R, s, **kw)
            rows.append((s, d, None, None))
        return rows
    q = float(q)
    B = float(B)
    gam = 1.0 / (1.0 - q)
    const = (1 - q) * q ** (q / (1 - q)) * B ** gam
    for s in svals:
        d = delta(D, R, s, **kw)
        slope = None
        if prev is not None and d > 0 and prev[1] > 0:
            slope = np.log(d / prev[1]) / np.log(s / prev[0])
        rows.append((s, d, slope, d / (const * s ** gam) if d > 0 else 0.0))
        prev = (s, d)
    return rows
