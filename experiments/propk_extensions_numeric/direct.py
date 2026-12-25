"""Theory-free maximization, written for this thread. Uses no Newton data, no weights and no code
from gitcalculator/ or the earlier discoveries scripts.

* delta_orthant(D, R, n, s): max of s R - D over [0, L]^n, every coordinate support, log grid in each
  coordinate of the support, best points polished by Nelder-Mead in log coordinates, winner
  re-evaluated in mpmath.
* delta_param(fnp, fmp, spec, s): the same over a parametrised domain (used for pyramids).
* rho_orthant(D, R, n, t): max of R on {D <= t} in [0, L]^n by SLSQP in log coordinates from the
  best grid points; the winner is re-checked in mpmath (feasibility to 1e-12 relative).
"""
import itertools
import math

import mpmath as mp
import numpy as np
from scipy.optimize import minimize



def evalf(P, x):
    """mpmath value of {exponent: Fraction} at x (own copy; no shared code with newtonk)."""
    tot = mp.mpf(0)
    for m, c in P.items():
        t = mp.mpf(c.numerator) / c.denominator
        for xi, a in zip(x, m):
            if a:
                t *= xi ** a
        tot += t
    return tot


def np_eval(P, X):
    out = np.zeros(X.shape[1])
    for m, c in P.items():
        t = np.full(X.shape[1], float(c))
        for i, a in enumerate(m):
            if a:
                t = t * X[i] ** a
        out += t
    return out

mp.mp.dps = 60


def _supports(n):
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            yield S


def delta_orthant(D, R, n, s, L=1.0, lo=-80.0, npts=None, top=8):
    """Returns (Delta as mpf, maximiser as tuple of floats)."""
    s_mp = mp.mpf(s)
    best = (mp.mpf(0), tuple([0.0] * n))
    npts = npts or {1: 2000, 2: 260, 3: 64}
    for S in _supports(n):
        k = len(S)
        g = np.linspace(lo, math.log(L), npts[k])
        mesh = np.meshgrid(*([g] * k), indexing="ij")
        U = np.stack([m.ravel() for m in mesh])
        X = np.zeros((n, U.shape[1]))
        X[list(S)] = np.exp(U)
        sf = float(s)
        with np.errstate(all="ignore"):
            vals = sf * np_eval(R, X) - np_eval(D, X)
        vals = np.nan_to_num(vals, nan=-np.inf)
        order = np.argsort(-vals)[:top]

        def neg(u):
            x = np.zeros(n)
            x[list(S)] = np.exp(np.minimum(u, math.log(L)))
            xx = x.reshape(n, 1)
            return -(sf * np_eval(R, xx)[0] - np_eval(D, xx)[0])
        for idx in order:
            r = minimize(neg, U[:, idx], method="Nelder-Mead",
                         options={"xatol": 1e-12, "fatol": 1e-300, "maxiter": 6000 * k, "adaptive": True})
            u = np.minimum(r.x, math.log(L))
            x = [mp.mpf(0)] * n
            for j, i in enumerate(S):
                x[i] = mp.e ** mp.mpf(float(u[j]))
            v = s_mp * evalf(R, x) - evalf(D, x)
            if v > best[0]:
                best = (v, tuple(float(xi) for xi in x))
    return best


def delta_param(fnp, fmp, spec, s, top=10, npts=None):
    """spec: list of ('log', lo, hi) or ('lin', lo, hi). fnp(P, s) vectorised on params P (k, N);
    fmp(p, s) on a list of mpf params."""
    k = len(spec)
    npts = npts or {1: 3000, 2: 300, 3: 90}[k]
    axes = [np.linspace(a, b, npts) for (_, a, b) in spec]
    mesh = np.meshgrid(*axes, indexing="ij")
    U = np.stack([m.ravel() for m in mesh])

    def tp(u):
        return np.array([np.exp(ui) if t == "log" else ui for ui, (t, _, _) in zip(u, spec)])
    P = np.array([np.exp(U[i]) if spec[i][0] == "log" else U[i] for i in range(k)])
    with np.errstate(all="ignore"):
        vals = np.nan_to_num(fnp(P, float(s)), nan=-np.inf)
    best = (mp.mpf(0), None)
    lows = np.array([a for (_, a, _) in spec]); highs = np.array([b for (_, _, b) in spec])
    for idx in np.argsort(-vals)[:top]:
        def neg(u):
            u = np.clip(u, lows, highs)
            return -fnp(tp(u).reshape(k, 1), float(s))[0]
        r = minimize(neg, U[:, idx], method="Nelder-Mead",
                     options={"xatol": 1e-13, "fatol": 1e-300, "maxiter": 20000, "adaptive": True})
        u = np.clip(r.x, lows, highs)
        p = [mp.e ** mp.mpf(float(ui)) if t == "log" else mp.mpf(float(ui)) for ui, (t, _, _) in zip(u, spec)]
        v = fmp(p, mp.mpf(s))
        if v > best[0]:
            best = (v, tuple(float(x) for x in p))
    return best


def rho_orthant(D, R, n, t, L=1.0, lo=-40.0, npts=None, top=10):
    """max R(x) subject to D(x) <= t, x in [0, L]^n. Returns (rho, x)."""
    t = float(t)
    best = (mp.mpf(0), None)
    npts = npts or {1: 4000, 2: 400, 3: 120}
    lt = math.log(t)
    for S in _supports(n):
        k = len(S)
        g = np.linspace(lo, math.log(L), npts[k])
        mesh = np.meshgrid(*([g] * k), indexing="ij")
        U = np.stack([m.ravel() for m in mesh])
        X = np.zeros((n, U.shape[1]))
        X[list(S)] = np.exp(U)
        with np.errstate(all="ignore"):
            Dv = np_eval(D, X); Rv = np_eval(R, X)
        ok = Dv <= t
        if not ok.any():
            continue
        Rv = np.where(ok, Rv, -np.inf)
        order = np.argsort(-Rv)[:top]

        def xof(u):
            x = np.zeros((n, 1)); x[list(S), 0] = np.exp(np.minimum(u, math.log(L)))
            return x
        for idx in order:
            if not np.isfinite(Rv[idx]) or Rv[idx] <= 0:
                continue
            scale = abs(Rv[idx])
            cons = {"type": "ineq", "fun": lambda u: lt - math.log(max(np_eval(D, xof(u))[0], 1e-300))}
            r = minimize(lambda u: -np_eval(R, xof(u))[0] / scale, U[:, idx], method="SLSQP",
                         constraints=[cons], bounds=[(lo - 20, math.log(L))] * k,
                         options={"ftol": 1e-15, "maxiter": 500})
            for u in (r.x, U[:, idx]):
                x = [mp.mpf(0)] * n
                for j, i in enumerate(S):
                    x[i] = mp.e ** mp.mpf(float(min(u[j], math.log(L))))
                dv = evalf(D, x)
                if dv > t:  # pull back onto the sublevel set along the ray to 0 by bisection
                    lo_l, hi_l = mp.mpf(0), mp.mpf(1)
                    for _ in range(120):
                        mid = (lo_l + hi_l) / 2
                        if evalf(D, [xi * mid for xi in x]) <= t:
                            lo_l = mid
                        else:
                            hi_l = mid
                    x = [xi * lo_l for xi in x]
                v = evalf(R, x)
                if v > best[0]:
                    best = (v, tuple(float(xi) for xi in x))
    return best
