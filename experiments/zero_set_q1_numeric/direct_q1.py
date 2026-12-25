"""Theory-free maximisation of s R - D on [0, Lbox]^n, written for this thread.

No Newton data, no D* = D - s*R, no valley: only the original pair (D, R) and s.
Coordinates: every support with log coordinates, plus 'offset' charts c_j = c_i + sigma*exp(b)
(sigma = +-1) for every ordered pair, because the maximisers of q = 1 onsets sit near interior
rays. Grid starts, Nelder-Mead on floats, objective evaluated in mpmath (dps 60) and scaled.
"""
import itertools, math
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 60
FAST = False  # float objective in Nelder-Mead (final value always re-evaluated in mpmath)


def compile_poly(expr, n):
    c = sp.symbols(f"c0:{n}")
    e = sp.sympify(expr, locals={f"c{i}": c[i] for i in range(n)})
    P = sp.Poly(sp.expand(e), *c)
    terms = [(tuple(m), sp.Rational(k)) for m, k in P.terms()]
    tm = [(m, mp.mpf(int(k.p)) / int(k.q)) for m, k in terms]
    def f(x):
        tot = mp.mpf(0)
        for m, k in tm:
            t = k
            for xi, a in zip(x, m):
                if a:
                    t *= xi ** a
            tot += t
        return tot
    f.terms = [(m, float(k)) for m, k in terms]
    return f


def np_eval(f, X):
    out = np.zeros(X.shape[1])
    for m, k in f.terms:
        t = np.full(X.shape[1], k)
        for i, a in enumerate(m):
            if a:
                t = t * X[i] ** a
        out += t
    return out


def np_points(chart, U, n):
    kind, S, sig = chart
    X = np.zeros((n, U.shape[1]))
    if kind == "log":
        for r, i in enumerate(S):
            X[i] = np.exp(U[r])
    else:
        i, j = S[0], S[1]
        X[i] = np.exp(U[0])
        X[j] = X[i] + sig * np.exp(U[1])
        for r, k in enumerate(S[2:]):
            X[k] = np.exp(U[2 + r])
    return X


def charts(n):
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            yield ("log", S, None)
    for i, j in itertools.permutations(range(n), 2):
        others = [k for k in range(n) if k not in (i, j)]
        for sig in (1, -1):
            for k in range(0, len(others) + 1):
                for S in itertools.combinations(others, k):
                    yield ("off", (i, j) + S, sig)


def make_point(chart, u, n, Lbox):
    kind, S, sig = chart
    x = [mp.mpf(0)] * n
    if kind == "log":
        for a, i in zip(u, S):
            x[i] = mp.e ** mp.mpf(a)
    else:
        i, j = S[0], S[1]
        x[i] = mp.e ** mp.mpf(u[0])
        x[j] = x[i] + sig * mp.e ** mp.mpf(u[1])
        for a, k in zip(u[2:], S[2:]):
            x[k] = mp.e ** mp.mpf(a)
    for xi in x:
        if xi < 0 or xi > Lbox:
            return None
    return x


def delta(Df, Rf, n, s, scale, Lbox=0.5, lo=-40.0, npts=None, top=4):
    s = mp.mpf(s)
    best = (mp.mpf(0), None, None)
    npts = npts or {1: 2000, 2: 240, 3: 48}
    for ch in charts(n):
        k = len(ch[1])
        g = np.linspace(lo, math.log(Lbox), npts[k])
        mesh = np.meshgrid(*([g] * k), indexing="ij")
        U = np.stack([m.ravel() for m in mesh])
        X = np_points(ch, U, n)
        ok = np.all((X >= 0) & (X <= Lbox), axis=0)
        with np.errstate(all="ignore"):
            vals = float(s) * np_eval(Rf, X) - np_eval(Df, X)
        vals[~ok] = -np.inf
        order = np.argsort(-vals)[:top]
        for idx in order:
            if not np.isfinite(vals[idx]):
                continue
            u0 = U[:, idx]
            sf, scf = float(s), float(scale)
            def neg(u):
                if FAST:
                    X = np_points(ch, np.asarray(u, float).reshape(-1, 1), n)
                    if np.any(X < 0) or np.any(X > Lbox):
                        return 1e300
                    return -(sf * np_eval(Rf, X)[0] - np_eval(Df, X)[0]) / scf
                x = make_point(ch, u, n, Lbox)
                if x is None:
                    return 1e300
                return -float((s * Rf(x) - Df(x)) / scale)
            r = minimize(neg, np.array(u0, float), method="Nelder-Mead",
                         options={"xatol": 1e-13, "fatol": 1e-15, "maxiter": 4000 * k, "adaptive": True})
            x = make_point(ch, r.x, n, Lbox)
            if x is None:
                continue
            v = s * Rf(x) - Df(x)
            if v > best[0]:
                best = (v, [float(t) for t in x], ch)
    return best
