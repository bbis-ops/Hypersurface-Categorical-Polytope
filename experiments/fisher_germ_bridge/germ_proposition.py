"""Checks for Proposition FG of the bridge note: the factorization gap is a germ.

Run from the repository root:  python experiments/fisher_germ_bridge/germ_proposition.py
  (a) localization for the Fisher quadratic on R^n, exactly: theta*(s) = (D+sE)^{-1} c -> v;
  (b) same germ at v, different objective far away: the gaps agree for small s and differ later;
  (c) one pass on a non-quadratic separable base, coupling zero on the reference slice:
      gap = Delta - Delta_slice, and its law;
  (d) the one-pass routine with coupling inside a block: the exact limit of the gap as s -> 0 is
      positive, so the gap is not the germ of any response at v;
  (e) localization fails without its hypotheses: two global maximizers; an unbounded feasible set.
Exact arithmetic (Fractions) where the statement is exact; elsewhere direct maximization by a
log-spaced grid plus zoom, independent of the closed forms.
"""
from __future__ import annotations

import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd()))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact_quadratic import Q, solve, split  # noqa: E402


def grid_max(h, lo, hi, center, n_log=500, n_zoom=81, rounds=40):
    lo = np.array(lo, float); hi = np.array(hi, float); center = np.array(center, float)
    axes = []
    for i in range(len(lo)):
        g = np.geomspace(1e-9, hi[i] - lo[i], n_log)
        axes.append(np.unique(np.clip(np.concatenate(([0.0], g, -g)) + center[i], lo[i], hi[i])))
    # add a uniform grid so that far regions are seen too
    axes = [np.unique(np.concatenate((a, np.linspace(lo[i], hi[i], 301)))) for i, a in enumerate(axes)]
    G = np.meshgrid(*axes, indexing="ij")
    V = h(*G)
    k = np.unravel_index(np.argmax(V), V.shape)
    best, x = V[k], np.array([G[i][k] for i in range(len(lo))])
    for _ in range(rounds):
        w = np.maximum(np.abs(x - center) / 2, 1e-12)
        w = np.minimum(w, (hi - lo) / 4)
        L = np.maximum(lo, x - w); H = np.minimum(hi, x + w)
        g2 = np.meshgrid(*[np.linspace(L[i], H[i], n_zoom) for i in range(len(lo))], indexing="ij")
        v2 = h(*g2)
        k = np.unravel_index(np.argmax(v2), v2.shape)
        if v2[k] > best:
            best, x = v2[k], np.array([g2[i][k] for i in range(len(lo))])
    return best, x


def part_a():
    print("== (a) localization for the Fisher quadratic on R^2 (counterexample F = [[4,1],[1,4]], c = (4,4))")
    D = [[Fr(4), Fr(0)], [Fr(0), Fr(4)]]
    E0 = [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]
    c = [Fr(4), Fr(4)]
    v = solve(D, c)
    for s in (Fr(1), Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
        M = [[D[i][j] + s * E0[i][j] for j in range(2)] for i in range(2)]
        th = solve(M, c)
        dist = max(abs(th[i] - v[i]) for i in range(2))
        print(f"   s = {str(s):6}: theta*(s) = {[str(t) for t in th]}, |theta* - v|_inf = {dist}"
              f"  (= s/(4+s): {dist == s / (4 + s)})")


def part_b():
    print("\n== (b) same germ at v = (1,1), different objective away from v (box [0,3]^2)")
    v = np.array([1.0, 1.0])
    F = lambda a, b: 4*a + 4*b - 2*a**2 - 2*b**2
    G = lambda a, b: -a*b
    d = lambda a, b: np.maximum(np.maximum(np.abs(a - 1), np.abs(b - 1)) - 1, 0.0)   # 0 on [0,2]^2
    F2 = lambda a, b: F(a, b) - d(a, b)**3            # F2 <= F, equal near v: v stays the unique maximizer
    G2 = lambda a, b: G(a, b) + 40 * d(a, b)**2       # equal to G near v
    for s in (0.01, 0.1, 0.3, 0.5, 0.6, 0.8, 1.0):
        g1, x1 = grid_max(lambda a, b: (F(a, b) + s*G(a, b)) - (F(1, 1) + s*G(1, 1)), (0, 0), (3, 3), v)
        g2, x2 = grid_max(lambda a, b: (F2(a, b) + s*G2(a, b)) - (F2(1, 1) + s*G2(1, 1)), (0, 0), (3, 3), v)
        exact = 0.5 * s * s * 2 / (4 + s)             # 1/2 s^2 g^T (D+sE)^{-1} g with g = (1,1)
        print(f"   s = {s:<4}: gap(F,G) = {g1:.12f} (closed form {exact:.12f}),"
              f" gap(F2,G2) = {g2:.12f} at {np.round(x2, 4)},  equal: {abs(g1 - g2) < 1e-9}")


def part_c():
    print("\n== (c) one pass on a non-quadratic separable base: F = -(a-1)^4 - (b-1)^2 on [0,2]^2,"
          " G = a b (zero on the reference slice b = 0)")
    F = lambda a, b: -(a - 1)**4 - (b - 1)**2
    G = lambda a, b: a * b
    C = 3 / 4 ** (4 / 3)                              # law of D = x^4 + y^2, R = x + y + xy: q = 1/4, B = 1
    for s in (1e-1, 1e-2, 1e-3, 1e-4):
        # the pass: block A with b at the reference 0 (G(a, 0) = 0, so a = argmax -(a-1)^4 = 1 = v_A),
        # then block B with a = 1: maximize -(b-1)^2 + s b, so b = 1 + s/2
        z = (1.0, 1.0 + s / 2)
        full, _ = grid_max(lambda a, b: (F(a, b) + s*G(a, b)) - (F(1, 1) + s*G(1, 1)), (0, 0), (2, 2), (1, 1))
        gap_pass = full - ((F(*z) + s*G(*z)) - (F(1, 1) + s*G(1, 1)))
        delta_slice = s * s / 4                       # max_b (-(b-1)^2 + s(b-1)) exactly
        print(f"   s = {s:<6}: Delta = {full:.12e}, Delta_slice = {delta_slice:.12e} (exact),"
              f" gap(pass) = {gap_pass:.12e} = Delta - Delta_slice;"
              f"  gap/(C s^(4/3)) = {gap_pass / (C * s ** (4/3)):.6f}")


def part_d():
    print("\n== (d) one pass with coupling inside a block: the gap does not tend to 0")
    F = [[Fr(x) for x in r] for r in
         [[3, 1, Fr(1, 2), 0], [1, 2, 0, Fr(-1, 3)], [Fr(1, 2), 0, 4, 1], [0, Fr(-1, 3), 1, 3]]]
    c = [Fr(1), Fr(-2), Fr(3), Fr(1)]
    D, E, _ = split(F, [2, 2])

    def pass_point(M):
        z = [Fr(0)] * 4
        for i in range(4):
            z[i] = (c[i] - sum(M[i][j] * z[j] for j in range(4) if j != i)) / M[i][i]
        return z

    v = solve(D, c)
    z0 = pass_point(D)
    limit = Q(D, c, v) - Q(D, c, z0)
    print(f"   v = D^-1 c = {[str(x) for x in v]};  pass point at s = 0: {[str(x) for x in z0]}")
    print(f"   exact limit of the gap as s -> 0: Q_0(v) - Q_0(z(0)) = {limit} = {float(limit):.10f} > 0")
    for k in (10, 100, 1000, 10**6):
        s = Fr(1, k)
        M = [[D[i][j] + s * E[i][j] for j in range(4)] for i in range(4)]
        th = solve(M, c)
        gap = Q(M, c, th) - Q(M, c, pass_point(M))
        print(f"   s = 1/{k:<8}: gap = {float(gap):.12f}")


def part_e():
    print("\n== (e) localization needs its hypotheses")
    F = lambda x: -(x**2) * (x - 1)**2                # maximizers 0 and 1: v = 0 is not unique
    for s in (1e-1, 1e-2, 1e-3):
        glob, xg = grid_max(lambda x: F(x) + s*x - F(0.0), (-2,), (2,), (0.0,))
        loc, xl = grid_max(lambda x: F(x) + s*x - F(0.0), (-0.5,), (0.5,), (0.0,))
        print(f"   two maximizers, G = x, s = {s:<6}: global gap = {glob:.6e} at {xg[0]:.4f};"
              f" gap seen near v = 0 = {loc:.6e} (~ s^2/4 = {s*s/4:.6e})")
    print("   unbounded P = R, F = -x^2/(1+x^2) (unique maximizer 0), G = x: sup(F + sG) = +inf for every s > 0,"
          " since F + sG >= -1 + s x;  near 0 the response is ~ s^2/4.")


if __name__ == "__main__":
    part_a(); part_b(); part_c(); part_d(); part_e()
