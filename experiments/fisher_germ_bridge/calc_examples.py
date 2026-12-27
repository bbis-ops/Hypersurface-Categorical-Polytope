"""Factorization problems as germ problems: calculator per cone, max gluing, direct maximization.

Run from the repository root:  python experiments/fisher_germ_bridge/<this file>
For each example:
  * the factorized optimum v (separable base, maximized block by block) and the coupling G;
  * the tangent cone at v is cut into orthant pieces (coordinate signs); each piece is a simple
    vertex of a box, which the gitcalculator accepts (python -m gitcalculator calc --json);
  * the glued answer is the piece with the smallest exponent (max gluing);
  * the predicted leading constant C (closed form, derived in the note);
  * direct maximization of (F + sG) - (F + sG)(v) on the ORIGINAL box, by a zooming grid,
    independent of the calculator and of the closed forms; ratio Delta(s) / (C s^gamma).
"""
from __future__ import annotations

import itertools
import json
import subprocess
import sys
from fractions import Fraction as Fr

import numpy as np


def calc(n, base, pert):
    A = [[-1 if j == i else 0 for j in range(n)] for i in range(n)] + \
        [[1 if j == i else 0 for j in range(n)] for i in range(n)]
    b = [0] * n + [1] * n
    out = subprocess.run([sys.executable, "-m", "gitcalculator", "calc", "--system", f"({A}, {b})",
                          "--base", base, "--perturbation", pert, "--json", "--budget", "quick"],
                         capture_output=True, text=True, check=True)
    a = json.loads(out.stdout)["answer"]
    return a["verdict"], a["headline"], a["gamma"], a["q_star"]


def signed(expr, signs):
    """Substitute x_i -> sign_i * x_i in a polynomial string (variables x0..x9)."""
    for i, sg in enumerate(signs):
        expr = expr.replace(f"x{i}", f"(X{i})" if sg > 0 else f"(-X{i})")
    return expr.replace("X", "x")


def zoom_max(h, lo, hi, v, n_log=600, n_grid=81, rounds=40):
    """Phase 1: log-spaced grid around v (each coordinate 0 and +-geomspace, clipped to the box).
    Phase 2: local zoom with a window proportional to the displacement from v."""
    lo = np.array(lo, float); hi = np.array(hi, float); v = np.array(v, float)
    axes = []
    for i in range(len(lo)):
        g = np.geomspace(1e-9, max(hi[i] - lo[i], 1e-9), n_log)
        pts = np.concatenate(([0.0], g, -g)) + v[i]
        axes.append(np.unique(np.clip(pts, lo[i], hi[i])))
    grid = np.meshgrid(*axes, indexing="ij")
    vals = h(*grid)
    k = np.unravel_index(np.argmax(vals), vals.shape)
    best = vals[k]; best_x = np.array([grid[i][k] for i in range(len(lo))])
    for _ in range(rounds):
        w = np.maximum(np.abs(best_x - v) / 2, 1e-12)
        L = np.maximum(lo, best_x - w); H = np.minimum(hi, best_x + w)
        ax = [np.linspace(L[i], H[i], n_grid) for i in range(len(lo))]
        g2 = np.meshgrid(*ax, indexing="ij")
        val2 = h(*g2)
        k = np.unravel_index(np.argmax(val2), val2.shape)
        if val2[k] > best:
            best = val2[k]; best_x = np.array([g2[i][k] for i in range(len(lo))])
    return best, best_x


EXAMPLES = []


def example(**kw):
    EXAMPLES.append(kw)


# Local strings: D = F(v) - F(v + x), R = G(v + x) - G(v). Examples 1, 6, 7 use x = theta - v;
# examples 2-5 use the inward chart c = v - theta >= 0 (already a single orthant).
# 1. documented counterexample, interior optimum v = (1, 1); F = 4t0+4t1-2t0^2-2t1^2, G = -t0 t1
example(name="counterexample (interior, s=coupling)", n=2,
        D="2*x0**2+2*x1**2", R="-x0-x1-x0*x1",
        F=lambda t0, t1: 4*t0 + 4*t1 - 2*t0**2 - 2*t1**2, G=lambda t0, t1: -t0*t1,
        v=(1, 1), box=((0, 3), (0, 3)), free=(True, True), gamma=2, C=Fr(1, 4))
# 2. box, strictly active factorized vertex: c=(4,4), D=4I, H=[0,1/2]^2, v=(1/2,1/2)
example(name="box, strictly active vertex", n=2,
        D="2*x0+2*x0**2+2*x1+2*x1**2", R="x0/2+x1/2-x0*x1",
        F=lambda t0, t1: 4*t0 + 4*t1 - 2*t0**2 - 2*t1**2, G=lambda t0, t1: -t0*t1,
        v=(0.5, 0.5), box=((0, 0.5), (0, 0.5)), free=(False, False), gamma=None, C=Fr(0))
# 3. box, degenerate factorized vertex: c=(2,2), D=4I, H=[0,1/2]^2, v=(1/2,1/2)
example(name="box, degenerate vertex (zero slopes)", n=2,
        D="2*x0**2+2*x1**2", R="x0/2+x1/2-x0*x1",
        F=lambda t0, t1: 2*t0 + 2*t1 - 2*t0**2 - 2*t1**2, G=lambda t0, t1: -t0*t1,
        v=(0.5, 0.5), box=((0, 0.5), (0, 0.5)), free=(False, False), gamma=2, C=Fr(1, 16))
# 4. box, one strict and one degenerate coordinate: c=(4,2)
example(name="box, mixed (one strict, one degenerate)", n=2,
        D="2*x0+2*x0**2+2*x1**2", R="x0/2+x1/2-x0*x1",
        F=lambda t0, t1: 4*t0 + 2*t1 - 2*t0**2 - 2*t1**2, G=lambda t0, t1: -t0*t1,
        v=(0.5, 0.5), box=((0, 0.5), (0, 0.5)), free=(False, False), gamma=2, C=Fr(1, 32))
# 5. V.1-V.14 face_bowl, reduced to the (lambda, sigma) face; corner (u,w)=(1/2,1/2)
example(name="V.7 face_bowl (legacy objective)", n=2,
        D="x0**2+x1**2", R="(1-(1/2-x0)**2)*(1-(1/2-x1)**2)-9/16",
        F=lambda u, w: u + w - u**2 - w**2, G=lambda u, w: (1 - u**2)*(1 - w**2),
        v=(0.5, 0.5), box=((-0.5, 0.5), (-0.5, 0.5)), free=(False, False), gamma=2, C=Fr(9, 32))
# 6. flat block plus bilinear coupling: F = -tA^4 - tB^2 on [0,1]x[-1,1], G = tA tB, v=(0,0)
example(name="flat block, bilinear coupling at v_B = 0", n=2,
        D="x0**4+x1**2", R="x0*x1",
        F=lambda a, b: -a**4 - b**2, G=lambda a, b: a*b,
        v=(0, 0), box=((0, 1), (-1, 1)), free=(False, True), gamma=4, C=Fr(1, 64), inward=(1, 0))
# 7. flat block, coupling with v_B = 1: F = -tA^4 - (tB-1)^2 on [0,1]x[0,2], G = tA tB, v=(0,1)
example(name="flat block, bilinear coupling at v_B = 1", n=2,
        D="x0**4+x1**2", R="x0+x0*x1",
        F=lambda a, b: -a**4 - (b - 1)**2, G=lambda a, b: a*b,
        v=(0, 1), box=((0, 1), (0, 2)), free=(False, True), gamma=Fr(4, 3), C=3 / 4**(4/3),
        inward=(1, 0))


def pieces(ex):
    """Sign patterns: free coordinates take both signs, bound ones only the inward sign."""
    inward = ex.get("inward", (1,) * ex["n"])
    choices = [(1, -1) if ex["free"][i] else (inward[i],) for i in range(ex["n"])]
    return list(itertools.product(*choices))


def main():
    for ex in EXAMPLES:
        print(f"== {ex['name']}")
        print(f"   local data: D = {ex['D']},  R = {ex['R']}")
        glued = None
        for sg in pieces(ex):
            base = f"-({signed(ex['D'], sg)})"
            pert = signed(ex["R"], sg)
            verdict, head, gam, q = calc(ex["n"], base, pert)
            print(f"   piece signs {sg}: calculator {verdict:8} {head:22} gamma={gam} q*={q}")
            g = None if gam in (None, "None") else Fr(gam)
            if "no response" in head.lower() or "= 0" in head:
                g = None
            if g is not None and (glued is None or g < glued):
                glued = g
        print(f"   glued (smallest exponent over pieces): gamma = {glued};  predicted gamma = {ex['gamma']}, C = {ex['C']}")
        F, G, v = ex["F"], ex["G"], ex["v"]
        for s in (0.1, 0.03, 0.01, 0.003, 0.001):
            h = lambda *t: (F(*t) + s*G(*t)) - (F(*v) + s*G(*v))
            d, x = zoom_max(h, [b[0] for b in ex["box"]], [b[1] for b in ex["box"]], v)
            if ex["gamma"] is None:
                print(f"     s={s:<6} direct Delta = {d:.3e} at {np.round(x, 6)}")
            else:
                pred = float(ex["C"]) * s**float(ex["gamma"])
                print(f"     s={s:<6} direct Delta = {d:.6e}  Delta/(C s^gamma) = {d/pred:.6f}")


if __name__ == "__main__":
    main()
