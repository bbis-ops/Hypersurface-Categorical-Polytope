"""Theorem 3 and Proposition K in four variables, numerically, for the 4D charts of docs/RESEARCH_RECURSIVE_LAW.md.

The calculator's exact Theorem 3 stops at three variables, so the four-variable charts of P4a and
P4b are checked here instead. Needs numpy and scipy; run by the numeric CI job.

- Weights: the rays of the common refinement of the two normal fans, found exactly as the primitive
  normals to every n-1 exponent differences (and unit vectors) that come out strictly positive,
  plus every pairwise sum of those rays (inside each two-dimensional cone), plus every primitive
  integer w in [1..M]^n for M small. q_all is attained at a ray (Lemma 4), so it no longer depends
  on M. r(w) and the face parts are exact (Fractions).
- (N2) is checked below min(q_all, 1), and below 1 when no weight qualifies: then the answer is
  "zero" only if (N1) and (N2) hold, and "unresolved" otherwise.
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


def _det(rows) -> int:
    """Integer determinant by fraction-free elimination (Bareiss)."""
    a = [list(r) for r in rows]
    n = len(a)
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            for i in range(k + 1, n):
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[-1][-1]


def candidate_rays(D: dict, R: dict) -> set:
    """Primitive strictly positive normals to every n-1 of the exponent differences and unit vectors.

    Every ray of the common refinement of the normal fans of N(D) and N(R) in the open orthant is
    such a normal, so the set contains all of them (and maybe extra weights, which do no harm)."""
    n = len(next(iter(D)))
    vecs = {tuple(a - b for a, b in zip(p, q)) for f in (D, R) for p, q in itertools.combinations(sorted(f), 2)}
    vecs |= {tuple(int(i == j) for j in range(n)) for i in range(n)}
    vecs = sorted(v for v in vecs if any(v))
    rays = set()
    for rows in itertools.combinations(vecs, n - 1):
        w = [(-1) ** i * _det([[r[j] for j in range(n) if j != i] for r in rows]) for i in range(n)]
        if not any(w):
            continue
        if all(x <= 0 for x in w):
            w = [-x for x in w]
        if min(w) <= 0:
            continue
        g = 0
        for x in w:
            g = math.gcd(g, x)
        rays.add(tuple(x // g for x in w))
    return rays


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


def all_weights(D: dict, R: dict, M: int) -> list:
    rays = candidate_rays(D, R)
    sums = {tuple(x + y for x, y in zip(a, b)) for a, b in itertools.combinations(sorted(rays), 2)}
    n = len(next(iter(D)))
    return sorted(rays | sums | set(weights(n, M)))


def newton(D: dict, R: dict, M: int = 4, seed: int = 11) -> dict:
    """q_all, (N1), (N2), and Prop K's B and C, numerically, for a pair in n >= 3 variables.

    status: 'law' (q_all < 1, (N1) and (N2) hold), 'zero' (q_all >= 1 or none, and they hold),
    'unresolved' ((N2) fails) or 'base' ((N1) fails)."""
    rng = np.random.default_rng(seed)
    rows = []
    for w in all_weights(D, R, M):
        (od, dp), (orr, rp) = part(D, w), part(R, w)
        rows.append((w, Q(orr, od), dp, rp))
    pos = {}
    for _, _, _, rp in rows:
        if rp not in pos:
            pos[rp] = positive_somewhere(rp, rng)
    quals = [r for _, r, _, rp in rows if pos[rp]]
    q = min(quals) if quals else None
    cut = 1 if q is None else min(q, 1)
    n1 = not any(has_zero(dp, rng) for dp in {row[2] for row in rows})
    zero = {}
    n2 = True
    for _, r, _, rp in rows:
        if r < cut:
            if rp not in zero:
                zero[rp] = has_zero(rp, rng)
            if zero[rp]:
                n2 = False
                break
    status = "base" if not n1 else "unresolved" if not n2 else "law" if q is not None and q < 1 else "zero"
    out = {"q": q, "N1": n1, "N2": n2, "status": status, "gamma": 1 / (1 - q) if status == "law" else None}
    if status != "law":
        return out
    sups = {}
    for w, r, dp, rp in rows:
        if r == q and pos[rp] and (rp, dp) not in sups:
            sups[(rp, dp)] = (sup_ratio(rp, dp, q, rng), w)
    B, w = max(sups.values())
    qq = float(q)
    out.update(B=B, weight=w, C=(1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq)))
    return out
