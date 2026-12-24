"""Constant families of Proposition K: closed forms and the checks behind them.

Companion to docs/RESEARCH_CONSTANT_FAMILIES.md. Standard library only, so that
tests/test_constant_families.py can run it in CI next to the calculator's own
Proposition K (gitcalculator/propk.py). It provides:

  * exact closed forms: a constant written as a product of primes to rational
    powers (``Radical``), so it can be compared exactly with the calculator's
    ``C_power`` (C^k = a rational);
  * a theory-free direct maximization of s*R - D on the box [0,1]^n (Nelder-Mead
    in log coordinates from seeded starts, on every coordinate support);
  * Psi(kappa) = sup_x [R - D0 - kappa*m], the crossover curve of Proposition X;
  * the closed forms of the three-variable families E1 and E2.

The Groebner eliminations quoted in the note need sympy and live in
experiments/constant_families_numeric/check.py, which the `numeric` CI job runs through
tests_numeric/test_constant_families_numeric.py.
Usage: python experiments/constant_families.py   (prints the note's tables)
"""
from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction as Q

# ------------------------------------------------------------------ exact radicals


def _factor(n: int) -> dict[int, int]:
    out: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


class Radical:
    """sign * prod p^e with rational e: exact products, quotients and rational powers."""

    def __init__(self, exps=None):
        self.e = {p: Q(v) for p, v in (exps or {}).items() if v}

    @classmethod
    def of(cls, x) -> "Radical":
        x = Q(x)
        if x <= 0:
            raise ValueError("Radical holds positive numbers only")
        e: dict[int, Q] = {}
        for p, k in _factor(x.numerator).items():
            e[p] = e.get(p, 0) + k
        for p, k in _factor(x.denominator).items():
            e[p] = e.get(p, 0) - k
        return cls(e)

    def __mul__(self, other):
        e = dict(self.e)
        for p, v in other.e.items():
            e[p] = e.get(p, 0) + v
        return Radical(e)

    def __truediv__(self, other):
        return self * other ** -1

    def __pow__(self, k):
        return Radical({p: v * Q(k) for p, v in self.e.items()})

    def __eq__(self, other):
        return isinstance(other, Radical) and self.e == other.e

    def __float__(self):
        return math.exp(sum(float(v) * math.log(p) for p, v in self.e.items()))

    def __repr__(self):
        return " * ".join(f"{p}^({v})" for p, v in sorted(self.e.items())) or "1"


def rad(x) -> Radical:
    return Radical.of(x)


# ------------------------------------------------------------------ Theorem S


def theorem_s(m: int, p0: int, a, p) -> dict:
    """Closed form of Theorem S for D = c0^p0 + sum c_i^p_i, R = -c0^m + c0 prod c_i^a_i."""
    w = [Q(x, y) for x, y in zip(a, p)]
    W = sum(w)
    q = W * Q(m, m - 1)
    shares = [x / W for x in w]
    eH = Radical()
    for sh in shares:
        eH = eH * rad(sh) ** sh  # e^{-H} = prod pi_i^{pi_i}
    kappa = rad(m - 1) * rad(m) ** Q(-m, m - 1)
    B = kappa * eH ** q
    g = 1 / (1 - q)
    C = rad(1 - q) * rad(q) ** (q * g) * B ** g
    e2 = g * p0 * q / m
    K = rad(m) ** Q(-p0, m - 1) * eH ** (q * p0 / m) * (rad(q) * B) ** e2
    H = -sum(float(sh) * math.log(float(sh)) for sh in shares)
    return dict(q=q, gamma=g, B=B, C=C, K=K, second_exponent=e2, H=H, valid=(q < 1 and p0 * q > m))


def signed_channel(m: int, p0: int, a, p):
    """(D, R) as term lists {exponent tuple: coefficient} in n = len(a) + 1 variables."""
    n = len(a) + 1
    D = {tuple(p0 if j == 0 else 0 for j in range(n)): Q(1)}
    for i in range(1, n):
        D[tuple(p[i - 1] if j == i else 0 for j in range(n))] = Q(1)
    R = {tuple(m if j == 0 else 0 for j in range(n)): Q(-1), tuple([1] + list(a)): Q(1)}
    return D, R


def poly_text(T, var="x") -> str:
    parts = []
    for e, c in sorted(T.items()):
        mono = "*".join(f"{var}{i}**{k}" if k > 1 else f"{var}{i}" for i, k in enumerate(e) if k) or "1"
        parts.append(f"({c})*{mono}")
    return "+".join(parts)


# ------------------------------------------------------------------ numerics


def evaluate(T, c) -> float:
    tot = 0.0
    for e, k in T.items():
        v = float(k)
        for ci, ei in zip(c, e):
            if ei:
                v *= ci ** ei
        tot += v
    return tot


def evaluate_exact(T, c) -> Q:
    tot = Q(0)
    for e, k in T.items():
        v = Q(k)
        for ci, ei in zip(c, e):
            v *= Q(ci) ** ei
        tot += v
    return tot


def nelder_mead(f, x0, step=0.5, iterations=4000, tol=1e-15):
    """Minimize f from x0 (any dimension), adaptive coefficients (Gao-Han)."""
    n = len(x0)
    a, g, r, s = 1.0, 1 + 2 / n, 0.75 - 1 / (2 * n), 1 - 1 / n
    pts = [list(x0)] + [[x0[j] + (step if j == i else 0.0) for j in range(n)] for i in range(n)]
    vals = [f(p) for p in pts]
    for _ in range(iterations):
        order = sorted(range(n + 1), key=lambda i: vals[i])
        pts, vals = [pts[i] for i in order], [vals[i] for i in order]
        if abs(vals[-1] - vals[0]) <= tol * (abs(vals[0]) + 1e-300) and \
                max(abs(pts[-1][j] - pts[0][j]) for j in range(n)) < 1e-12:
            break
        cen = [sum(p[j] for p in pts[:-1]) / n for j in range(n)]
        xr = [cen[j] + a * (cen[j] - pts[-1][j]) for j in range(n)]
        fr = f(xr)
        if fr < vals[0]:
            xe = [cen[j] + g * (xr[j] - cen[j]) for j in range(n)]
            fe = f(xe)
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            outside = fr < vals[-1]
            xc = [cen[j] + (r if outside else -r) * ((xr if outside else pts[-1])[j] - cen[j]) for j in range(n)]
            fc = f(xc)
            if fc < (fr if outside else vals[-1]):
                pts[-1], vals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    pts[i] = [pts[0][j] + s * (pts[i][j] - pts[0][j]) for j in range(n)]
                    vals[i] = f(pts[i])
    i = min(range(n + 1), key=lambda k: vals[k])
    return pts[i], vals[i]


def _restrict(T, S):
    return {tuple(e[i] for i in S): c for e, c in T.items() if all(e[j] == 0 for j in range(len(e)) if j not in S)}


def maximize(F, n, lo, hi, starts=12, seed=1, supports="all", rounds=3, seeds=None):
    """sup of the term list F over the box exp([lo, hi])^n, on every coordinate support (or only the full one)."""
    rng = random.Random(seed)
    sups = [tuple(range(n))] if supports == "full" else \
        [S for k in range(1, n + 1) for S in itertools.combinations(range(n), k)]
    best, arg = 0.0, [0.0] * n
    for S in sups:
        G = _restrict(F, S)
        if not G:
            continue
        k = len(S)

        def f(y):
            return -evaluate(G, [math.exp(min(max(t, lo), hi)) for t in y])
        for _ in range(starts):
            y = [rng.uniform(*(seeds or (lo, hi))) for _ in range(k)]
            v = f(y)
            for _ in range(rounds):
                y, v = nelder_mead(f, y, step=0.3)
            if -v > best:
                best = -v
                arg = [0.0] * n
                for i, t in zip(S, y):
                    arg[i] = math.exp(min(max(t, lo), hi))
    return best, arg


def direct(D, R, s, gamma, starts=8, seed=1, supports="all"):
    """Theory-free Delta(s)/s^gamma: sup over the box [0,1]^n of (s R - D)/s^gamma."""
    n = len(next(iter(D)))
    sc = s ** gamma
    F = {}
    for e, c in R.items():
        F[e] = F.get(e, 0) + c * Q(s) / Q(sc)
    for e, c in D.items():
        F[e] = F.get(e, 0) - c / Q(sc)
    lo = min(math.log(s) * 3, -30.0)
    # seeds spread over c in (s^2, 1): several orders of magnitude, no Newton data
    return maximize(F, n, lo, 0.0, starts=starts, seed=seed, supports=supports, seeds=(2 * math.log(s), 0.0))


# ------------------------------------------------------------------ Proposition X

FAMILIES = {
    # name: (n, D0, m, R, (delta, mu, rho))   in the k = 0 winning weight w0
    "X1": (2, {(6, 0): 1, (0, 6): 1}, (2, 2), {(1, 0): 1, (0, 1): 1}, (6, 4, 1), (1, 1)),
    "X2": (2, {(4, 0): 1, (0, 4): 1}, (1, 1), {(1, 0): 1, (0, 1): 1}, (4, 2, 1), (1, 1)),
    "X3": (2, {(6, 0): 1, (0, 6): 1}, (2, 3), {(1, 0): 1, (0, 1): 1}, (6, 5, 1), (1, 1)),
    "X4": (2, {(6, 0): 1, (0, 12): 1}, (1, 6), {(1, 0): 1, (0, 2): 1}, (12, 8, 2), (2, 1)),
    "X5": (3, {(4, 0, 0): 1, (0, 4, 0): 1, (0, 0, 4): 1}, (1, 1, 1), {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}, (4, 3, 1), (1, 1, 1)),
    "X6": (3, {(6, 0, 0): 1, (0, 6, 0): 1, (0, 0, 6): 1}, (1, 1, 2), {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}, (6, 4, 1), (1, 1, 1)),
}


def family(name, k):
    n, D0, m, R, orders, w0 = FAMILIES[name]
    D = {e: Q(c) for e, c in D0.items()}
    if k:
        D[m] = D.get(m, 0) + Q(k)
    return D, {e: Q(c) for e, c in R.items()}


def exponents(name):
    delta, mu, rho = FAMILIES[name][4]
    return Q(delta, delta - rho), Q(delta - mu, delta - rho)  # gamma, beta


def psi(name, kappa, starts=10, seed=2):
    """Psi(kappa) = sup_{x >= 0} [R - D0 - kappa m], searched in log coordinates on exp([-14, log 1.6])^n."""
    D, R = family(name, kappa)
    n = FAMILIES[name][0]
    F = dict({e: Q(c) for e, c in R.items()})
    for e, c in D.items():
        F[e] = F.get(e, 0) - c
    return maximize(F, n, -14.0, math.log(1.6), starts=starts, seed=seed)


# closed forms quoted in the note
C_SIX = 5 * 6 ** 0.8 / 36           # sup x - x^6, the k > 0 constant of X1, X3, X4
C_FOUR = 3 * 2 ** (1 / 3) / 8        # sup x - x^4
CONSTANTS = {"X1": (2 * C_SIX, C_SIX), "X2": (2 * C_FOUR, C_FOUR), "X3": (2 * C_SIX, C_SIX), "X4": (2 * C_SIX, C_SIX),
             "X5": (9 * 2 ** (1 / 3) / 8, 3 * 2 ** (1 / 3) / 4), "X6": (5 * 6 ** 0.8 / 12, 5 * 6 ** 0.8 / 18)}
TAIL = {"X1": (1.0, 6 ** 0.4 / 4), "X3": (0.5, (2 / 3) * (6 ** 0.4 / 3) ** 0.5),
        "X4": (0.5, (2 / 3) * (6 ** 0.2 / 3) ** 0.5), "X6": (1.0, 6 ** 0.4 / 4)}


def bisect(f, lo, hi, steps=60):
    """Root of a function that is positive at lo and not positive at hi."""
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def kappa_c_predicted(name):
    """Sharp threshold where the symmetric interior branch falls to C1 (X2: x + 2x^4, X5: 2x + x^4)."""
    if name == "X2":
        val, kap, C1 = (lambda x: x + 2 * x ** 4), (lambda x: (1 - 4 * x ** 3) / x), C_FOUR
    else:
        val, kap, C1 = (lambda x: 2 * x + x ** 4), (lambda x: (1 - 4 * x ** 3) / x ** 2), 2 * C_FOUR
    x = bisect(lambda x: C1 - val(x), 0.1, 0.6)
    return kap(x)


KAPPA_C_POLY = {"X2": [27, 4280, 217404, 3954096, -27005076],            # in K^3, highest first
                "X5": [729, -423232, 86101056, -6861791232, 138245833728]}


def poly_at(name, K):
    c = KAPPA_C_POLY[name]
    u = K ** 3
    return sum(ci * u ** (len(c) - 1 - i) for i, ci in enumerate(c))


# ------------------------------------------------------------------ E1, E2 (q = 1/4, gamma = 4/3)


def B_E1(k: float) -> float:
    f = 16 / (2 + k) if k <= 6 else (k + 2) / (k - 2)
    return (1 + f ** (1 / 3)) ** 0.75


def B_E2(k: float) -> float:
    if k <= 14:
        return (27 / (1 + k)) ** 0.25
    u = (k - 2 + math.sqrt(k * k - 12 * k - 12)) / 4
    return ((2 + u) ** 3 / (u * (k + u * u))) ** 0.25


def C_quarter(B: float) -> float:
    return 0.75 * 0.25 ** (1 / 3) * B ** (4 / 3)  # (1-q) q^(q/(1-q)) B^(1/(1-q)) at q = 1/4


def E1(k):
    return ({(4, 0, 0): Q(1), (0, 4, 0): Q(1), (0, 0, 4): Q(1), (2, 2, 0): Q(k)}, {(1, 0, 0): Q(1), (0, 1, 0): Q(1), (0, 0, 1): Q(1)})


def E2(k):
    D = {(4, 0, 0): Q(1), (0, 4, 0): Q(1), (0, 0, 4): Q(1), (2, 2, 0): Q(k), (0, 2, 2): Q(k), (2, 0, 2): Q(k)}
    return D, {(1, 0, 0): Q(1), (0, 1, 0): Q(1), (0, 0, 1): Q(1)}


# ------------------------------------------------------------------ printout

SIGNED = [("S2", 2, 6, [2], [6]), ("S2b", 2, 6, [1], [3]), ("S3", 2, 6, [1, 1], [6, 6]),
          ("S3b", 2, 6, [2, 2], [12, 12]), ("S4", 2, 6, [1] * 3, [9] * 3), ("S5", 2, 6, [1] * 4, [12] * 4),
          ("S6", 2, 6, [1] * 5, [15] * 5), ("U3", 2, 6, [1, 1], [4, 12]), ("U4", 2, 6, [1, 1, 1], [6, 9, 18]),
          ("M3", 3, 8, [1, 1], [6, 6]), ("M2q", 2, 6, [2], [5])]

if __name__ == "__main__":
    for name, m, p0, a, p in SIGNED:
        t = theorem_s(m, p0, a, p)
        print(f"{name}: q={t['q']} gamma={t['gamma']} C={float(t['C']):.15g} = {t['C']}")
    for name in FAMILIES:
        C0, C1 = CONSTANTS[name]
        half = 0.5 * (C0 + C1)
        kh = math.exp(bisect(lambda L: psi(name, math.exp(L))[0] - half, -3.0, 3.0, 30))
        print(f"{name}: C0={C0:.12g} C1={C1:.12g} kappa_half={kh:.6g}")
    for name in ("X2", "X5"):
        print(f"{name}: kappa_c={kappa_c_predicted(name):.13g}")
    for k in (0, 1, 6, 10, 14, 30):
        print(f"E1 k={k}: B={B_E1(k):.15g} C={C_quarter(B_E1(k)):.15g}")
    for k in (1, 10, 14, 20, 100):
        print(f"E2 k={k}: B={B_E2(k):.15g} C={C_quarter(B_E2(k)):.15g}")
    print("Constant families printed.")
