"""Theory-free maximization of s*R - D over [0,1]^n, behind docs/RESEARCH_RECURSIVE_LAW.md (section 3).

Needs numpy, scipy, sympy and mpmath; run by the numeric CI job. Shares no code with the
calculator or with experiments/recursive_law.py.
Method: one coordinate (elim, default c0) is eliminated EXACTLY: for fixed values of the other
coordinates, s*R - D is a polynomial in c_elim, and its max over [0,1] is taken over the real
roots of its derivative (numpy roots, then Newton-polished in mpmath) and the two ends.
The other n-1 coordinates are searched on a log grid over every coordinate support, best points
polished with Nelder-Mead in log coordinates; final values re-evaluated in mpmath at 60 digits.
Uses no Newton data, no weights and no charts.
"""
import itertools, sys
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 60


class Prob:
    def __init__(self, D, R, n, elim=0):
        xs = sp.symbols(f"c0:{n}")
        loc = {f"c{i}": xs[i] for i in range(n)}
        self.n, self.e = n, elim
        self.others = [i for i in range(n) if i != elim]
        self.D = sp.Poly(sp.sympify(D, locals=loc), *xs)
        self.R = sp.Poly(sp.sympify(R, locals=loc), *xs)

    def coeffs(self, s):
        """terms of s*R - D grouped by power k of c_elim: {k: [(coef, exps of others)]}"""
        out = {}
        for P, f in ((self.R, s), (self.D, -1)):
            for m, c in P.terms():
                k = m[self.e]
                rest = tuple(m[i] for i in self.others)
                out.setdefault(k, []).append((sp.Rational(c) * f, rest))
        self.deg = max(out)
        return out


_COMPILED = {}


def _compiled(G):
    """G as arrays, once per G: [(k, coefficients, exponent matrix)]."""
    key = id(G)
    if key not in _COMPILED:
        _COMPILED[key] = (G, [(k, np.array([float(c) for c, _ in lst]), np.array([r for _, r in lst], float))
                              for k, lst in G.items()])
    return _COMPILED[key][1]


def inner_float(G, deg, Y):
    """Y: (n-1,) floats >= 0. Return (best value, best c_elim) of the polynomial in c_elim."""
    a = np.zeros(deg + 1)
    for k, cf, E in _compiled(G):
        a[k] = cf @ np.prod(Y[None, :] ** E, axis=1)
    # p(x) = sum a_k x^k on [0,1]
    sc = max(np.max(Y) if Y.size else 1.0, 1e-300)
    b = a * sc ** np.arange(deg + 1)          # p(sc*z) = sum b_k z^k
    cand = [0.0, 1.0 / sc]
    if deg >= 2:
        d = (np.arange(1, deg + 1) * b[1:])[::-1]
        nz = np.flatnonzero(np.abs(d) > 0)
        if nz.size:
            d = d[nz[0]:]
            if len(d) > 1:
                for z in np.roots(d):
                    if abs(z.imag) < 1e-7 * max(1, abs(z.real)) and z.real > 0:
                        cand.append(z.real)
    best, bz = -np.inf, 0.0
    for z in cand:
        z = min(max(z, 0.0), 1.0 / sc)
        v = np.polyval(b[::-1], z)
        if v > best:
            best, bz = v, z
    return best, bz * sc


def inner_mp(G, deg, Y, x0):
    """mpmath polish of the inner max near the float maximizer x0, plus the ends."""
    a = [mp.mpf(0)] * (deg + 1)
    for k, lst in G.items():
        for c, r in lst:
            t = mp.mpf(c.p) / c.q
            for y, ri in zip(Y, r):
                t *= y ** ri
            a[k] += t
    p = lambda x: mp.polyval(a[::-1], x)
    dp = lambda x: mp.polyval([a[k] * k for k in range(deg, 0, -1)], x)
    ddp = lambda x: mp.polyval([a[k] * k * (k - 1) for k in range(deg, 1, -1)], x) if deg >= 2 else mp.mpf(0)
    cands = [mp.mpf(0), mp.mpf(1)]
    x = mp.mpf(x0)
    if x > 0:
        for _ in range(60):
            h = ddp(x)
            if h == 0:
                break
            nx = x - dp(x) / h
            if nx <= 0:
                break
            if abs(nx - x) < mp.mpf(10) ** -55 * abs(x):
                x = nx
                break
            x = nx
        if 0 < x <= 1:
            cands.append(x)
    vals = [(p(c), c) for c in cands]
    return max(vals, key=lambda t: t[0])


def direct_max(D, R, n, s, elim=0, lo=-40.0, step=0.25, top=10, maxiter=20000):
    P = Prob(D, R, n, elim)
    s_mp = mp.mpf(s)
    G = P.coeffs(sp.Rational(str(mp.nstr(s_mp, 40))) if not isinstance(s, sp.Rational) else s)
    sf = float(s_mp)
    m = n - 1
    best = (mp.mpf(0), None)
    for k in range(0, m + 1):
        for S in itertools.combinations(range(m), k):
            def Yof(u):
                Y = np.zeros(m)
                Y[list(S)] = 10.0 ** np.asarray(u)
                return Y
            if k == 0:
                pts = [np.zeros(0)]
            else:
                g = np.arange(lo, 1e-9, step)
                pts = [np.array(t) for t in itertools.product(g, repeat=k)]
            vals = np.array([inner_float(G, P.deg, Yof(u))[0] for u in pts])
            order = np.argsort(-vals)[:top]
            if vals[order[0]] <= 0:
                continue
            scale = vals[order[0]]
            for i in order:
                u0 = pts[i]
                if k > 0:
                    f = lambda u: -inner_float(G, P.deg, Yof(np.clip(u, -300, 0)))[0] / scale
                    r = minimize(f, u0, method="Nelder-Mead",
                                 options=dict(xatol=1e-12, fatol=1e-14, maxiter=maxiter, adaptive=True))
                    r = minimize(f, r.x, method="Nelder-Mead",
                                 options=dict(xatol=1e-13, fatol=1e-15, maxiter=maxiter, adaptive=True))
                    u0 = np.clip(r.x, -300, 0)
                Yf = Yof(u0)
                _, x0 = inner_float(G, P.deg, Yf)
                Ymp = [mp.mpf(0)] * m
                for j in S:
                    Ymp[j] = mp.mpf(10) ** mp.mpf(u0[list(S).index(j)])
                v, xe = inner_mp(G, P.deg, Ymp, x0)
                if v > best[0]:
                    pt = [None] * n
                    pt[elim] = xe
                    for j, i2 in enumerate(P.others):
                        pt[i2] = Ymp[j]
                    best = (v, pt)
    return best


if __name__ == "__main__":
    D, R, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
    for e in sys.argv[4:]:
        s = mp.mpf(10) ** -int(e)
        v, x = direct_max(D, R, n, s)
        print(e, mp.nstr(v, 15), [mp.nstr(t, 6) for t in x] if x else None)
