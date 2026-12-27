"""Legacy Fisher factorization as a germ response, in exact rational arithmetic.

Run from the repository root:  python experiments/fisher_germ_bridge/<this file>
Three independent computations per example:
  (1) the legacy code (categorical_polytope.fisher_factorization), floats;
  (2) the closed forms of the bridge note, Fractions:
        independent block solve:  gap = Delta(s) = 1/2 s^2 (Ev)^T (D+sE)^{-1} (Ev),  v = D^{-1} c
        one coordinate pass (two blocks, diagonal inside each block):
                                  gap = Delta(s) - Delta_slice(s),  slice = {x_A = 0}
        leading constants:        C_indep = 1/2 (Ev)^T D^{-1} (Ev),   C_pass = 1/2 (Ev)_A^T D_A^{-1} (Ev)_A
  (3) numpy.linalg.solve on the joint problem, objective evaluated directly.
"""
from __future__ import annotations

import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd()))
from categorical_polytope.fisher_factorization import (  # noqa: E402
    BlockFisher, BlockLayout, QuadraticJointObjective,
)
from categorical_polytope.formal_bounds import theorem_constants_from_fisher  # noqa: E402


def solve(a, b):
    n = len(b)
    m = [list(r) + [b[i]] for i, r in enumerate(a)]
    for col in range(n):
        p = next(r for r in range(col, n) if m[r][col] != 0)
        m[col], m[p] = m[p], m[col]
        piv = m[col][col]
        m[col] = [x / piv for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[i][n] for i in range(n)]


def matvec(a, x):
    return [sum(ai * xi for ai, xi in zip(row, x)) for row in a]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def split(F, sizes):
    """Block-diagonal part D and off-diagonal part E of F."""
    n = len(F)
    blk = []
    for b, sz in enumerate(sizes):
        blk += [b] * sz
    D = [[F[i][j] if blk[i] == blk[j] else Fr(0) for j in range(n)] for i in range(n)]
    E = [[F[i][j] if blk[i] != blk[j] else Fr(0) for j in range(n)] for i in range(n)]
    return D, E, blk


def closed_forms(D, E0, c, s, blk):
    n = len(c)
    v = solve(D, c)                                   # factorized optimum = the germ's base point
    g = matvec(E0, v)                                 # E v; R's linear part is -s (Ev).x
    M = [[D[i][j] + s * E0[i][j] for j in range(n)] for i in range(n)]
    delta = Fr(1, 2) * s * s * dot(g, solve(M, g))
    # slice {x_A = 0}: only block B moves (A = block 0)
    B = [i for i in range(n) if blk[i] != 0]
    MB = [[M[i][j] for j in B] for i in B]
    gB = [g[i] for i in B]
    delta_slice = Fr(1, 2) * s * s * dot(gB, solve(MB, gB))
    C_ind = Fr(1, 2) * dot(g, solve(D, g))
    A = [i for i in range(n) if blk[i] == 0]
    DA = [[D[i][j] for j in A] for i in A]
    gA = [g[i] for i in A]
    C_pass = Fr(1, 2) * dot(gA, solve(DA, gA))
    return v, delta, delta - delta_slice, C_ind, C_pass


def Q(F, c, th):
    return dot(c, th) - Fr(1, 2) * dot(th, matvec(F, th))


def direct_numpy(F, c, z):
    Fn = np.array([[float(x) for x in r] for r in F])
    cn = np.array([float(x) for x in c])
    th = np.linalg.solve(Fn, cn)
    q = lambda t: cn @ t - 0.5 * t @ Fn @ t
    return q(th) - q(np.array([float(x) for x in z]))


def run(name, F, c, sizes, s_unit):
    """F is the joint Fisher matrix at coupling s = s_unit; E0 = E / s_unit."""
    F = [[Fr(x) for x in r] for r in F]
    c = [Fr(x) for x in c]
    D, E, blk = split(F, sizes)
    E0 = [[x / s_unit for x in r] for r in E]
    s = Fr(s_unit)
    v, d_ind, d_pass, C_ind, C_pass = closed_forms(D, E0, c, s, blk)
    # exact gaps directly from the objective
    theta = solve(F, c)
    gap_ind = Q(F, c, theta) - Q(F, c, v)
    # legacy one pass, reproduced exactly (coordinate Gauss-Seidel from 0)
    z = [Fr(0)] * len(c)
    for i in range(len(c)):
        z[i] = (c[i] - sum(F[i][j] * z[j] for j in range(len(c)) if j != i)) / F[i][i]
    gap_pass = Q(F, c, theta) - Q(F, c, z)
    # legacy code
    names = tuple(f"b{i}" for i in range(len(sizes)))
    bf = BlockFisher(BlockLayout(names, tuple(sizes)), tuple(tuple(float(x) for x in r) for r in F))
    an = QuadraticJointObjective(bf, tuple(float(x) for x in c)).factorization_analysis()
    const = theorem_constants_from_fisher(an.leakage, [float(F[i][i]) for i in range(len(c))], an.theta_joint)
    phi = const.Phi(an.leakage.epsilon)
    print(f"== {name}  (s = {s})")
    print(f"   factorized optimum v = D^-1 c = {[str(x) for x in v]}")
    print(f"   independent solve: exact gap {gap_ind}  closed form Delta(s) {d_ind}  equal={gap_ind == d_ind}"
          f"  numpy {direct_numpy(F, c, v):.15g}")
    print(f"   one pass:          exact gap {gap_pass}  closed form Delta-Delta_slice {d_pass}"
          f"  equal={gap_pass == d_pass}  legacy {an.gap:.15g}  numpy {direct_numpy(F, c, z):.15g}")
    print(f"   leading law: q = 1/2, gamma = 2, C_indep = {C_ind}, C_pass = {C_pass}")
    print(f"   ratios at this s: gap_ind/(C s^2) = {float(gap_ind / (C_ind * s * s)):.6f}, "
          f"gap_pass/(C_pass s^2) = {float(gap_pass / (C_pass * s * s)) if C_pass else float('nan'):.6f}")
    print(f"   legacy eps = {an.leakage.epsilon:.6g}, Phi(eps) = {phi:.6g}, Phi >= pass gap: {phi >= float(gap_pass)}")
    # shrink s along the same direction to show the germ limit
    for k in (10, 100, 1000):
        sk = s / k
        _, dk, pk, _, _ = closed_forms(D, E0, c, sk, blk)
        Fk = [[D[i][j] + sk * E0[i][j] for j in range(len(c))] for i in range(len(c))]
        bfk = BlockFisher(BlockLayout(names, tuple(sizes)), tuple(tuple(float(x) for x in r) for r in Fk))
        ank = QuadraticJointObjective(bfk, tuple(float(x) for x in c)).factorization_analysis()
        ck = theorem_constants_from_fisher(ank.leakage, [float(Fk[i][i]) for i in range(len(c))], ank.theta_joint)
        print(f"     s/{k:<5}: Delta/(C s^2) = {float(dk / (C_ind * sk * sk)):.8f}"
              f"  legacy pass gap/(C_pass s^2) = {ank.gap / float(C_pass * sk * sk) if C_pass else float('nan'):.8f}"
              f"  legacy pass gap = closed form: {abs(ank.gap - float(pk)) <= 1e-12 * max(1.0, abs(ank.gap))}"
              f"  Phi/pass gap = {ck.Phi(ank.leakage.epsilon) / ank.gap:.6f}")
    return dict(gap_ind=gap_ind, gap_pass=gap_pass, C_ind=C_ind, C_pass=C_pass, eps=an.leakage.epsilon, phi=phi)


if __name__ == "__main__":
    # 1. the documented counterexample (ORIGINAL_NOTE_REVIEW.md)
    run("counterexample F=[[4,1],[1,4]], c=(4,4)", [[4, 1], [1, 4]], [4, 4], [1, 1], 1)
    # 2. the legacy demo: layout (2,2), diag 1, uniform cross coupling eps, linear (1, .5, 2, 3)
    for eps in (Fr(1, 20), Fr(3, 20), Fr(7, 20)):
        F = [[1 if i == j else (eps if (i < 2) != (j < 2) else 0) for j in range(4)] for i in range(4)]
        run(f"legacy demo eps={eps}", F, [1, Fr(1, 2), 2, 3], [2, 2], eps)
    # 3. a block example with coupling inside the blocks (independent block solve only is
    #    covered by the one-pass formula when in-block F is diagonal; here we report both)
    F = [[3, 1, Fr(1, 2), 0], [1, 2, 0, Fr(-1, 3)], [Fr(1, 2), 0, 4, 1], [0, Fr(-1, 3), 1, 3]]
    run("general blocks (in-block coupling)", F, [1, -2, 3, 1], [2, 2], 1)
    # 4. reparametrization test: theta_A -> 2 theta_A in the counterexample
    print("\n== reparametrization theta_A -> 2 theta_A (same function, new coordinates)")
    r1 = run("original", [[4, 1], [1, 4]], [4, 4], [1, 1], 1)
    r2 = run("rescaled", [[16, 2], [2, 4]], [8, 4], [1, 1], 1)
    print(f"   gap unchanged: {r1['gap_ind'] == r2['gap_ind']} and {r1['gap_pass'] == r2['gap_pass']};"
          f" C unchanged: {r1['C_ind'] == r2['C_ind']};  eps {r1['eps']:.6f} -> {r2['eps']:.6f};"
          f" Phi {r1['phi']:.6f} -> {r2['phi']:.6f}")
    # 5. translation test: same F, same joint maximizer, origin moved to a = (1, 0)
    print("\n== translation: same quadratic, origin moved to a = (1,0); only |theta*| changes in Phi")
    from categorical_polytope.fisher_factorization import BlockFisher as BF
    bf = BF(BlockLayout(("A", "B"), (1, 1)), ((4.0, 1.0), (1.0, 4.0)))
    leak = bf.leakage()
    for label, th in (("origin 0", (0.8, 0.8)), ("origin (1,0)", (-0.2, 0.8))):
        k = theorem_constants_from_fisher(leak, [4.0, 4.0], th)
        print(f"   {label:12}: theta* = {th}, eps = {leak.epsilon}, Phi = {k.Phi(leak.epsilon):.6f}")
    print("   The objective, its maximum and every gap are the same function of the point; Phi is not.")
