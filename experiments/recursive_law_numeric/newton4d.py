"""Theorem 3 and Proposition K in four variables, numerically, for the 4D charts of docs/RESEARCH_RECURSIVE_LAW.md.

The calculator's exact Theorem 3 stops at three variables, so the four-variable charts of P4a and
P4b are checked here instead. Needs numpy and scipy; run by the numeric CI job.

- Weights: every primitive integer w in [1..M]^4 (brute force, no fan); r(w) and the face parts are
  exact (Fractions, from experiments/recursive_law.py).
- Signs of face parts on the open orthant: a face part is w-quasi-homogeneous, so xi_3 = 1 loses
  nothing. Positive somewhere: seeded log-uniform sampling. A zero: mixed signs in the sample, or
  a near-zero of f^2 / (sum of |monomials|)^2 under seeded Nelder-Mead (for zeros that do not change
  sign, such as -(x - y)^2). Both are numeric tests, not certificates.
- B: sup of R_w / D_w^q over xi = (x0, x1, x2, 1), seeded multistart Nelder-Mead in log coordinates.

Deterministic: fixed seeds and fixed starts.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import minimize

SAMPLES = 40000
SPAN = 8.0


def weights(n: int, M: int):
    for w in itertools.product(range(1, M + 1), repeat=n):
        if math.gcd(*w) == 1:
            yield w


def part(P: dict, w) -> tuple[int, tuple]:
    o = min(sum(a * b for a, b in zip(w, m)) for m in P)
    return o, tuple(sorted((m, c) for m, c in P.items() if sum(a * b for a, b in zip(w, m)) == o))


def _values(fp, X):
    out = np.zeros(X.shape[0])
    for m, c in fp:
        out += float(c) * np.prod(X ** np.array(m[:-1], float), axis=1)
    return out


def positive_somewhere(fp, rng) -> bool:
    cs = [c for _, c in fp]
    if all(c > 0 for c in cs):
        return True
    if all(c < 0 for c in cs):
        return False
    X = np.exp(rng.uniform(-SPAN, SPAN, size=(SAMPLES, len(fp[0][0]) - 1)))
    return bool((_values(fp, X) > 0).any())


def has_zero(fp, rng) -> bool:
    cs = [c for _, c in fp]
    if all(c > 0 for c in cs) or all(c < 0 for c in cs):
        return False
    k = len(fp[0][0]) - 1
    X = np.exp(rng.uniform(-SPAN, SPAN, size=(SAMPLES, k)))
    v = _values(fp, X)
    if (v > 0).any() and (v < 0).any():
        return True
    ms = [(np.array(m[:-1], float), float(c)) for m, c in fp]

    def g(u):
        x = np.exp(np.clip(u, -40, 40))
        t = [c * np.prod(x ** m) for m, c in ms]
        return (sum(t) / sum(abs(a) for a in t)) ** 2
    best = min(minimize(g, p, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-30, maxiter=6000)).fun
               for p in rng.uniform(-6, 6, size=(40, k)))
    return best < 1e-16


def sup_ratio(Rf, Df, q: Q, rng) -> float:
    qf = float(q)
    k = len(Rf[0][0]) - 1

    def f(u):
        x = np.exp(np.clip(u, -60, 60))[None, :]
        R, D = _values(Rf, x)[0], _values(Df, x)[0]
        return 0.0 if (R <= 0 or D <= 0) else -R / D ** qf
    U = rng.uniform(-12, 12, size=(20000, k))
    X = np.exp(U)
    R, D = _values(Rf, X), _values(Df, X)
    val = np.where((R > 0) & (D > 0), R / np.abs(D) ** qf, 0.0)
    best = 0.0
    for i in np.argsort(-val)[:8]:
        r = minimize(f, U[i], method="Nelder-Mead",
                     options=dict(xatol=1e-12, fatol=1e-16, maxiter=60000, maxfev=120000, adaptive=True))
        best = min(best, r.fun)
    return -best


def newton(D: dict, R: dict, M: int = 8, seed: int = 11) -> dict:
    """q_all, (N1), (N2), and Prop K's B and C, numerically, for a pair in n >= 4 variables."""
    rng = np.random.default_rng(seed)
    n = len(next(iter(D)))
    rows = []
    for w in weights(n, M):
        (od, dp), (orr, rp) = part(D, w), part(R, w)
        rows.append((w, Q(orr, od), dp, rp))
    pos = {}
    for _, _, _, rp in rows:
        if rp not in pos:
            pos[rp] = positive_somewhere(rp, rng)
    quals = [r for _, r, _, rp in rows if pos[rp]]
    if not quals:
        return {"q": None}
    q = min(quals)
    n1 = not any(has_zero(dp, rng) for dp in {row[2] for row in rows})
    zero = {}
    n2 = True
    for _, r, _, rp in rows:
        if r < min(q, 1):
            if rp not in zero:
                zero[rp] = has_zero(rp, rng)
            if zero[rp]:
                n2 = False
                break
    out = {"q": q, "N1": n1, "N2": n2, "gamma": 1 / (1 - q) if q < 1 else None}
    if q >= 1 or not (n1 and n2):
        return out
    sups = {}
    for w, r, dp, rp in rows:
        if r == q and pos[rp] and (rp, dp) not in sups:
            sups[(rp, dp)] = (sup_ratio(rp, dp, q, rng), w)
    B, w = max(sups.values())
    qq = float(q)
    out.update(B=B, weight=w, C=(1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq)))
    return out
