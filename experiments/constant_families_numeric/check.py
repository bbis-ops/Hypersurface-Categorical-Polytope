"""Checks for docs/RESEARCH_CONSTANT_FAMILIES.md (needs sympy, mpmath, numpy, scipy).

Run in CI by tests_numeric/test_constant_families_numeric.py (the `numeric` job). Prints, for each result in the note, the closed form next to an
independent computation:

  Theorem S   closed form vs a direct maximization of s*R - D on [0,1]^n
              (log coordinates, multistart L-BFGS-B, mpmath re-evaluation),
              and the exact sup of the face pair by Groebner elimination.
  Prop. X     Psi(kappa) by multistart maximization; kappa_half, the tail
              exponent and constant, and the sharp threshold kappa_c of X2.
  E1, E2      closed forms vs Groebner elimination on every coordinate stratum,
              and the resultant that puts E2's transition at k = 14.

Usage: python experiments/constant_families_numeric/check.py
"""
from __future__ import annotations

import itertools
import math

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 50
X3 = sp.symbols("c0:3")


# ---------------------------------------------------------------- utilities
def terms(expr, xs):
    p = sp.Poly(sp.expand(expr), *xs)
    return [(float(c), np.array(m, float), sp.Rational(c), m) for m, c in p.terms()]


def val_grad(ts, y):
    mon = np.array([c * math.exp(float(m @ y)) for c, m, _, _ in ts])
    return mon.sum(), sum(mon[i] * ts[i][1] for i in range(len(ts)))


def mp_val(ts, c):
    tot = mp.mpf(0)
    for _, _, k, m in ts:
        v = mp.mpf(k.p) / k.q
        for ci, e in zip(c, m):
            if e:
                v *= mp.mpf(ci) ** e
        tot += v
    return tot


def direct_max(D, R, xs, s, gamma, starts=120, seed=1):
    """sup of s R - D over the open box, coordinates searched as y = log c in [-250, 0]."""
    Dt, Rt = terms(D, xs), terms(R, xs)
    n = len(xs)
    rng = np.random.default_rng(seed)
    sc = s ** gamma

    def f(y):
        r, gr = val_grad(Rt, y)
        d, gd = val_grad(Dt, y)
        return -(s * r - d) / sc, -(s * gr - gd) / sc

    lo = min(2 * math.log(s), -6.0)  # seeds over c in (min(s^2, e^-6), 1), no Newton data
    seeds = [rng.uniform(lo, 0, size=n) for _ in range(starts)]
    order = sorted(range(len(seeds)), key=lambda i: f(seeds[i])[0])
    pick = order[:30] + list(rng.choice(order[30:], size=30, replace=False))
    best = mp.mpf(0)
    for i in pick:
        r = minimize(f, seeds[i], jac=True, method="L-BFGS-B", bounds=[(-250, 0)] * n,
                     options=dict(ftol=1e-16, gtol=1e-13, maxiter=20000))
        c = [math.exp(v) for v in r.x]
        best = max(best, s * mp_val(Rt, c) - mp_val(Dt, c))
    return best


def psi(D, R, xs, starts=250, top=30, box=1.6, seed=3):
    """sup over x in [0, box]^n of R - D, multistart L-BFGS-B on every face."""
    F = sp.sympify(R) - sp.sympify(D)
    rng = np.random.default_rng(seed)
    best = -mp.inf
    n = len(xs)
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            Fs = F.subs({xs[j]: 0 for j in range(n) if j not in S})
            vs = [xs[j] for j in S]
            fn = sp.lambdify([vs], -Fs, "numpy")
            gr = sp.lambdify([vs], [-sp.diff(Fs, v) for v in vs], "numpy")
            P = rng.uniform(0, box, size=(starts, k))
            for i in np.argsort([fn(p) for p in P])[:top]:
                r = minimize(fn, P[i], jac=lambda x: np.array(gr(x), float), method="L-BFGS-B",
                             bounds=[(0, box)] * k, options=dict(ftol=1e-16, gtol=1e-14))
                v = mp.mpf(str(sp.N(Fs.subs(dict(zip(vs, [sp.Float(t, 30) for t in r.x]))), 40)))
                best = max(best, v)
    return best


def psi_factory(D0, m, R, xs, starts=250, top=30, box=1.6, seed=3):
    """kappa -> sup over x in [0, box]^n of R - D0 - kappa*m, every face; compiled once per family."""
    kap = sp.Symbol("kappa")
    F = sp.sympify(R) - sp.sympify(D0) - kap * sp.sympify(m)
    n = len(xs)
    faces = []
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            Fs = F.subs({xs[j]: 0 for j in range(n) if j not in S})
            vs = [xs[j] for j in S]
            faces.append((k, sp.lambdify([vs, kap], -Fs, "numpy"),
                          sp.lambdify([vs, kap], [-sp.diff(Fs, v) for v in vs], "numpy"),
                          sp.lambdify([vs, kap], Fs, "mpmath")))

    def psi_of(kappa):
        rng = np.random.default_rng(seed)
        best = -mp.inf
        for k, fn, gr, exact in faces:
            P = rng.uniform(0, box, size=(starts, k))
            for i in np.argsort([fn(p, kappa) for p in P])[:top]:
                r = minimize(fn, P[i], args=(kappa,), jac=lambda x, kk: np.array(gr(x, kk), float),
                             method="L-BFGS-B", bounds=[(0, box)] * k, options=dict(ftol=1e-16, gtol=1e-14))
                best = max(best, exact([mp.mpf(float(t)) for t in r.x], mp.mpf(kappa)))
        return best
    return psi_of


def crit_values(Dw, Rw, oD, oR):
    """Critical values of Rw on {Dw = 1}, every coordinate stratum, lex Groebner elimination."""
    V, Z = sp.symbols("v z")
    vals = []
    for k in (1, 2, 3):
        for S in itertools.combinations(range(3), k):
            sub = {X3[i]: 0 for i in range(3) if i not in S}
            Rs, Ds = sp.expand(Rw.subs(sub)), sp.expand(Dw.subs(sub))
            if Rs == 0 or Ds == 0:
                continue
            xs = [X3[i] for i in S]
            eqs = [sp.expand(oD * sp.diff(Rs, x) - oR * V * sp.diff(Ds, x)) for x in xs]
            eqs += [Ds - 1, Rs - V, Z * sp.Mul(*xs) - 1]
            G = sp.groebner(eqs, Z, *xs, V, order="lex")
            uni = [g for g in G.exprs if g.free_symbols <= {V}]
            if uni:
                for fac, _ in sp.factor_list(sp.Poly(uni[-1], V))[1]:
                    for r in sp.Poly(fac, V).real_roots():
                        if r > 0:
                            vals.append((r, sp.Poly(fac, V).as_expr()))
    return max(vals, key=lambda t: t[0])


def C_of(q, B):
    return (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))


# ---------------------------------------------------------------- Theorem S
def theorem_S(m, p0, a, p):
    w = [sp.Rational(x, y) for x, y in zip(a, p)]
    W = sum(w)
    q = W * sp.Rational(m, m - 1)
    eH = sp.Mul(*[(x / W) ** (x / W) for x in w])  # e^{-H}
    B = (m - 1) * sp.Integer(m) ** sp.Rational(-m, m - 1) * eH ** q
    g = 1 / (1 - q)
    K = sp.Integer(m) ** sp.Rational(-p0, m - 1) * eH ** (q * p0 / m) * (q * B) ** (g * p0 * q / m)
    return q, g, sp.nsimplify(sp.simplify(C_of(q, B))), sp.simplify(K), g * p0 * q / m


def section_S():
    print("== Theorem S: signed channels")
    cases = [("S2", 2, 6, [2], [6]), ("S3", 2, 6, [1, 1], [6, 6]), ("S4", 2, 6, [1, 1, 1], [9, 9, 9]),
             ("S5", 2, 6, [1] * 4, [12] * 4), ("S6", 2, 6, [1] * 5, [15] * 5), ("U3", 2, 6, [1, 1], [4, 12]),
             ("M3", 3, 8, [1, 1], [6, 6])]
    for name, m, p0, a, p in cases:
        n = len(a) + 1
        xs = sp.symbols(f"c0:{n}")
        D = xs[0] ** p0 + sum(xs[i] ** p[i - 1] for i in range(1, n))
        R = -xs[0] ** m + xs[0] * sp.Mul(*[xs[i] ** a[i - 1] for i in range(1, n)])
        q, g, C, K, e2 = theorem_S(m, p0, a, p)
        Cf, Kf = mp.mpf(str(sp.N(C, 40))), mp.mpf(str(sp.N(K, 40)))
        out = []
        for s in (1.0, 1e-1, 1e-2):
            v = direct_max(D, R, xs, s, float(g), starts=300)
            out.append(f"s={s:g}: lead {float(v / (Cf * s ** float(g))):.15f}, "
                       f"two-term err {float((v - Cf * s ** float(g) + Kf * s ** float(e2)) / (Cf * s ** float(g))):.1e}")
        print(f"{name}: q={q} gamma={g} C={C} K={K} (second exponent {e2})")
        print("   ", "; ".join(out))
    # exact sups of three face pairs at their deciding weights
    for name, Dw, Rw, oD, oR, closed in [
            ("S3 face pair (2,1,1)", "c1**6+c2**6", "-c0**2+c0*c1*c2", 6, 4, sp.Rational(1, 4) * 2 ** sp.Rational(-2, 3)),
            ("U3 face pair (4,3,1)", "c1**4+c2**12", "-c0**2+c0*c1*c2", 12, 8, 2 ** sp.Rational(2, 3) * sp.sqrt(3) / 16),
            ("M3 face pair (1,1,1)", "c1**6+c2**6", "-c0**3+c0*c1*c2", 6, 3, sp.sqrt(6) / 9)]:
        loc = {f"c{i}": X3[i] for i in range(3)}
        r, mpoly = crit_values(sp.sympify(Dw, locals=loc), sp.sympify(Rw, locals=loc), oD, oR)
        print(f"{name}: B = {closed}, elimination root of {mpoly}, |diff| = {float(abs(sp.N(r - closed, 50))):.1e}")


# ---------------------------------------------------------------- Proposition X
def section_X():
    print("== Proposition X: crossover")
    c0, c1 = sp.symbols("c0 c1")
    C1 = 5 * mp.mpf(6) ** (mp.mpf(4) / 5) / 36
    C0 = 2 * C1
    print("X1 findings-table predictions, Psi(k s^-2/5)/C1:")
    for k in (1e-2, 1e-4):
        row = []
        for s in (1e-2, 1e-6, 1e-10, 1e-14):
            kap = k * s ** -0.4
            row.append(f"s={s:g}: {float(psi(c0**6 + c1**6 + sp.Float(kap, 30) * c0**2 * c1**2, c0 + c1, (c0, c1)) / C1):.6f}")
        print(f"  k={k:g}:", ", ".join(row))
    lo, hi = 1.0, 3.0
    half = (C0 + C1) / 2
    for _ in range(30):
        mid = math.sqrt(lo * hi)
        if psi(c0**6 + c1**6 + mid * c0**2 * c1**2, c0 + c1, (c0, c1)) > half:
            lo = mid
        else:
            hi = mid
    print(f"X1 kappa_half = {math.sqrt(lo * hi):.6f}  (note: 1.87908)")
    A = mp.mpf(6) ** (mp.mpf(2) / 5) / 4
    for kap in (1e4, 1e6):
        ex = psi(c0**6 + c1**6 + kap * c0**2 * c1**2, c0 + c1, (c0, c1)) - C1
        print(f"X1 tail at kappa={kap:g}: (Psi - C1)/(A/kappa) = {float(ex / (A / kap)):.7f}")
    C1b = 3 * mp.mpf(2) ** (mp.mpf(1) / 3) / 8
    lo, hi = 1.6, 1.9
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if psi(c0**4 + c1**4 + mid * c0 * c1, c0 + c1, (c0, c1)) - C1b > 1e-12:
            lo = mid
        else:
            hi = mid
    K = sp.Symbol("K")
    root = [r for r in sp.Poly(27 * K**12 + 4280 * K**9 + 217404 * K**6 + 3954096 * K**3 - 27005076, K).real_roots()
            if r > 0][0]
    print(f"X2 kappa_c: bisection {0.5 * (lo + hi):.11f}, exact root {sp.N(root, 14)}")


# ---------------------------------------------------------------- E1, E2
def section_E():
    print("== E1, E2: exact 3D families")
    loc = {f"c{i}": X3[i] for i in range(3)}

    def B1(k):
        f = 16 / (2 + k) if k <= 6 else (k + 2) / (k - 2)
        return (1 + f ** sp.Rational(1, 3)) ** sp.Rational(3, 4)

    def B2(k):
        if k <= 14:
            return (27 / (1 + k)) ** sp.Rational(1, 4)
        u = (k - 2 + sp.sqrt(k**2 - 12 * k - 12)) / 4
        return ((2 + u) ** 3 / (u * (k + u**2))) ** sp.Rational(1, 4)

    R = X3[0] + X3[1] + X3[2]
    base = sum(x**4 for x in X3)
    for k in map(sp.Rational, ["-1", "1", "6", "10", "14", "30"]):
        r, mpoly = crit_values(base + k * X3[0]**2 * X3[1]**2, R, 4, 1)
        print(f"E1 k={k}: elimination {sp.N(r, 20)} ({mpoly}), |closed - elim| = {float(abs(sp.N(B1(k) - r, 50))):.1e}")
    mixed = X3[0]**2 * X3[1]**2 + X3[1]**2 * X3[2]**2 + X3[0]**2 * X3[2]**2
    for k in map(sp.Rational, ["-1/2", "1", "10", "14", "20", "100"]):
        r, mpoly = crit_values(base + k * mixed, R, 4, 1)
        print(f"E2 k={k}: elimination {sp.N(r, 20)} ({mpoly}), |closed - elim| = {float(abs(sp.N(B2(k) - r, 50))):.1e}")
    u, k = sp.symbols("u k")
    res = sp.factor(sp.resultant(2 * u**2 - (k - 2) * u + (k + 2), sp.expand((2 + u)**3 * (1 + k) - 27 * u * (k + u**2)), u))
    print("E2 transition: resultant =", res)


if __name__ == "__main__":
    section_S()
    section_X()
    section_E()
