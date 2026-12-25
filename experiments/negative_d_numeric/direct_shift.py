"""Theory-free maximum of s*R - D over [0,1]^n in shifted coordinates, for germs whose maximizer
sits near a zero set where float evaluation in the original monomials cancels.

Write c_e = g(c_others) + u with g a given polynomial (e.g. c1, 2*c1, c1^2), expand s*R - D EXACTLY
(sympy, rationals) as a polynomial in u with coefficients polynomial in the other coordinates, and
maximize over u in [-g, 1 - g] (the whole box, both sides of the zero set) exactly: real roots of the
derivative (numpy, then Newton in mpmath at 60 digits) and the two ends. The other coordinates are
searched on a log grid (every coordinate support) and polished with Nelder-Mead in log coordinates.
No Newton data, weights or charts are used; the shift is only a change of how the same function
is written. Final values are mpmath evaluations of the ORIGINAL s*R - D at the returned point.
"""
import itertools, sys
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 60
C = sp.symbols("c0:4")
U = sp.Symbol("u")


class Shifted:
    def __init__(self, D, R, n, e, g, s):
        loc = {f"c{i}": C[i] for i in range(n)}
        self.n, self.e = n, e
        self.others = [i for i in range(n) if i != e]
        self.Dexpr = sp.sympify(D, locals=loc)
        self.Rexpr = sp.sympify(R, locals=loc)
        self.g = sp.sympify(g, locals=loc)
        s = sp.Rational(s)
        self.s = s
        F = sp.expand((s * self.Rexpr - self.Dexpr).subs(C[e], self.g + U))
        P = sp.Poly(F, U)
        self.deg = P.degree()
        ys = [C[i] for i in self.others]
        self.coef = []        # list over k of list of (float coef, exps, Rational coef)
        for k in range(self.deg + 1):
            ck = sp.Poly(P.coeff_monomial(U ** k), *ys) if ys else None
            terms = [] if ck is None else [(float(c), m, sp.Rational(c)) for m, c in ck.terms()]
            self.coef.append(terms)
        self.gpoly = sp.Poly(self.g, *ys)
        self.gterms = [(float(c), m, sp.Rational(c)) for m, c in self.gpoly.terms()]
        self.orig = sp.lambdify(list(C[:n]), s * self.Rexpr - self.Dexpr, "mpmath")

    def gval(self, Y):
        return sum(c * np.prod(Y ** np.array(m, float)) for c, m, _ in self.gterms)

    def inner(self, Y):
        a = np.array([sum(c * np.prod(Y ** np.array(m, float)) for c, m, _ in t) for t in self.coef])
        g = self.gval(Y)
        lo, hi = -g, 1.0 - g
        sc = max(g, np.max(Y) if Y.size else 0.0, 1e-300)
        b = a * sc ** np.arange(len(a))
        cand = [lo / sc, hi / sc]
        if len(b) >= 3:
            d = (np.arange(1, len(b)) * b[1:])[::-1]
            nz = np.flatnonzero(np.abs(d) > 0)
            if nz.size and len(d[nz[0]:]) > 1:
                for z in np.roots(d[nz[0]:]):
                    if abs(z.imag) < 1e-7 * max(1, abs(z.real)) and lo / sc <= z.real <= hi / sc:
                        cand.append(z.real)
        vals = [np.polyval(b[::-1], z) for z in cand]
        i = int(np.argmax(vals))
        return vals[i], cand[i] * sc

    def polish(self, Ymp, u0):
        a = []
        for t in self.coef:
            v = mp.mpf(0)
            for _, m, cr in t:
                term = mp.mpf(cr.p) / cr.q
                for y, mi in zip(Ymp, m):
                    term *= y ** mi
                v += term
            a.append(v)
        g = mp.mpf(0)
        for _, m, cr in self.gterms:
            term = mp.mpf(cr.p) / cr.q
            for y, mi in zip(Ymp, m):
                term *= y ** mi
            g += term
        p = lambda x: mp.polyval(a[::-1], x)
        dp = lambda x: mp.polyval([a[k] * k for k in range(len(a) - 1, 0, -1)], x)
        ddp = lambda x: mp.polyval([a[k] * k * (k - 1) for k in range(len(a) - 1, 1, -1)], x) if len(a) > 2 else mp.mpf(0)
        cands = [-g, 1 - g]
        x = mp.mpf(u0)
        for _ in range(80):
            h = ddp(x)
            if h == 0:
                break
            nx = x - dp(x) / h
            if abs(nx - x) <= mp.mpf(10) ** -58 * max(abs(x), mp.mpf(10) ** -300):
                x = nx
                break
            x = nx
        if -g <= x <= 1 - g:
            cands.append(x)
        best = max(((p(c), c) for c in cands), key=lambda t: t[0])
        return best[0], best[1] + g


def direct_max(D, R, n, s, e=0, g="c1", lo=-40.0, step=0.25, top=10):
    S = Shifted(D, R, n, e, g, s)
    m = n - 1
    best = (mp.mpf(0), None)
    for k in range(0, m + 1):
        for supp in itertools.combinations(range(m), k):
            def Yof(uv):
                Y = np.zeros(m)
                Y[list(supp)] = 10.0 ** np.asarray(uv)
                return Y
            if k == 0:
                pts = [np.zeros(0)]
            else:
                gr = np.arange(lo, 1e-9, step)
                pts = [np.array(t) for t in itertools.product(gr, repeat=k)]
            vals = np.array([S.inner(Yof(p))[0] for p in pts])
            order = np.argsort(-vals)[:top]
            if not np.isfinite(vals[order[0]]) or vals[order[0]] <= 0:
                continue
            scale = vals[order[0]]
            for i in order:
                u0 = pts[i]
                if k > 0:
                    f = lambda uv: -S.inner(Yof(np.clip(uv, -300, 0)))[0] / scale
                    for tol in (1e-12, 1e-14):
                        r = minimize(f, u0, method="Nelder-Mead", options=dict(xatol=tol, fatol=tol, maxiter=20000, adaptive=True))
                        u0 = np.clip(r.x, -300, 0)
                Yf = Yof(u0)
                _, x0 = S.inner(Yf)
                Ymp = [mp.mpf(0)] * m
                for j in supp:
                    Ymp[j] = mp.mpf(10) ** mp.mpf(u0[list(supp).index(j)])
                v, ce = S.polish(Ymp, x0)
                pt = [None] * n
                pt[e] = ce
                for j, i2 in enumerate(S.others):
                    pt[i2] = Ymp[j]
                if not all(0 <= t <= 1 for t in pt):
                    continue
                vo = S.orig(*pt)                     # re-evaluate the ORIGINAL s*R - D
                if vo > best[0]:
                    best = (vo, pt)
    return best


if __name__ == "__main__":
    D, R, n, e, g = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    for ex in sys.argv[6:]:
        s = sp.Rational(1, 10 ** int(ex))
        v, x = direct_max(D, R, n, s, e, g)
        print(ex, mp.nstr(v, 15), [mp.nstr(t, 6) for t in x] if x else None)
