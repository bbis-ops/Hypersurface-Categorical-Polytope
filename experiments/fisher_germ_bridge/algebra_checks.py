"""How the germ law behaves under germ operations, checked on exact examples.

Run from the repository root:  python experiments/fisher_germ_bridge/<this file>
Each case: the calculator's exponent (python -m gitcalculator calc on the orthant [0,1]^2),
the predicted law (q, B, C) from the note, and direct maximization of sR - D on the orthant
(log grid plus zoom, independent of both), as Delta(s)/(C s^gamma).
B is computed by Proposition K's formula sup R_w / D_w^q over the principal parts, numerically
on a fine grid of the positive quadrant (an independent route to the constant).
"""
from __future__ import annotations

import json
import subprocess
import sys

import numpy as np

BOX = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"


def calc(D, R):
    out = subprocess.run([sys.executable, "-m", "gitcalculator", "calc", "--system", BOX, "--base", f"-({D})",
                          "--perturbation", R, "--json", "--budget", "quick"], capture_output=True, text=True,
                         check=True)
    a = json.loads(out.stdout)["answer"]
    return a["headline"]


def ev(expr):
    return eval("lambda x0, x1: " + expr.replace("^", "**"), {"np": np})


def direct(D, R, s, lo=(0, 0), hi=(1, 1)):
    d, r = ev(D), ev(R)
    h = lambda a, b: s * r(a, b) - d(a, b)
    axes = []
    for i in range(2):
        if hi[i] == lo[i]:
            axes.append(np.array([float(lo[i])]))
            continue
        g = np.geomspace(1e-9, hi[i] - lo[i], 700)
        axes.append(np.unique(np.clip(np.concatenate(([0.0], g, -g)), lo[i], hi[i])))
    A, Bm = np.meshgrid(*axes, indexing="ij")
    V = h(A, Bm)
    k = np.unravel_index(np.argmax(V), V.shape)
    best, x = V[k], np.array([A[k], Bm[k]])
    for _ in range(40):
        w = np.maximum(np.abs(x) / 2, 1e-13)
        L = np.maximum(lo, x - w); H = np.minimum(hi, x + w)
        a2, b2 = np.meshgrid(np.linspace(L[0], H[0], 81), np.linspace(L[1], H[1], 81), indexing="ij")
        v2 = h(a2, b2)
        k = np.unravel_index(np.argmax(v2), v2.shape)
        if v2[k] > best:
            best, x = v2[k], np.array([a2[k], b2[k]])
    return best


def propK_B(Dw, Rw, q):
    """sup over the open quadrant of Rw / Dw^q, both weighted-homogeneous: search a fine
    log grid of directions (x, y) with x^? normalised by the grid itself."""
    d, r = ev(Dw), ev(Rw)
    g = np.geomspace(1e-4, 1e4, 4001)
    X, Y = np.meshgrid(g, g, indexing="ij")
    val = r(X, Y) / d(X, Y) ** q
    return float(np.max(val))


def law_C(q, B):
    return (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))


def case(title, D, R, q=None, Dw=None, Rw=None, B=None, note=""):
    head = calc(D, R)
    print(f"-- {title}\n   D = {D},  R = {R}\n   calculator: {head}")
    if q is None:
        vals = [direct(D, R, s) for s in (0.1, 0.01, 0.001)]
        print(f"   predicted: no response;  direct Delta at s = 0.1, 0.01, 0.001: {[f'{v:.2e}' for v in vals]}")
        if note:
            print(f"   {note}")
        return None
    if B is None:
        B = propK_B(Dw, Rw, q)
    C = law_C(q, B)
    gam = 1 / (1 - q)
    rat = [direct(D, R, s) / (C * s ** gam) for s in (1e-2, 1e-3, 1e-4)]
    print(f"   predicted: q = {q:.6g}, gamma = {gam:.6g}, B = {B:.10g}, C = {C:.10g}")
    print(f"   direct Delta/(C s^gamma) at s = 1e-2, 1e-3, 1e-4: {[f'{x:.6f}' for x in rat]}")
    if note:
        print(f"   {note}")
    return C


if __name__ == "__main__":
    print("== 0. reference pair: D = c0^4 + c1^2, R = c0  (tilted-simplex germ)")
    C0 = case("reference", "x0**4+x1**2", "x0", 0.25, B=1.0)

    print("\n== 1. multiplying D by a positive unit u, u(0) = 2:  q kept, B -> B * 2^(-q)")
    C1 = case("u = 2 + x1", "(2+x1)*(x0**4+x1**2)", "x0", 0.25, B=2 ** -0.25)
    print(f"   C1/C0 = {C1 / C0:.10f}, predicted 2^(-q/(1-q)) = 2^(-1/3) = {2 ** (-1 / 3):.10f}")

    print("\n== 2. multiplying R by a positive unit u, u(0) = 3:  q kept, B -> 3 B")
    C2 = case("u = 3 + x0", "x0**4+x1**2", "(3+x0)*x0", 0.25, B=3.0)
    print(f"   C2/C0 = {C2 / C0:.10f}, predicted 3^(1/(1-q)) = 3^(4/3) = {3 ** (4 / 3):.10f}")

    print("\n== 3. adding a higher-order germ to D")
    case("h = c0^5 = o(D): law kept exactly", "x0**4+x1**2+x0**5", "x0", 0.25, B=1.0)
    case("h = c0^2 c1 = O(D), not o(D): q kept, B may move (here R = c0 c1)",
         "x0**4+x1**2+x0**2*x1", "x0*x1", 0.75, Dw="x0**4+x1**2+x0**2*x1", Rw="x0*x1")
    case("same R without h, for comparison: B^4 = 4/27, C = 1/64", "x0**4+x1**2", "x0*x1", 0.75,
         Dw="x0**4+x1**2", Rw="x0*x1")

    print("\n== 4. adding a germ to R")
    case("R + c0 c1 with q(|c0 c1|) = 3/4 > 1/4: law of R kept", "x0**4+x1**2", "x0+x0*x1", 0.25, B=1.0)
    case("R + c1^2 (O(D)): law kept (loss absorption)", "x0**4+x1**2", "x0+x1**2", 0.25, B=1.0)
    case("cancellation: (c0 - c1) + (c1 - c0) = 0; each summand alone has q = 1/2", "x0**2+x1**2", "x0-x1",
         0.5, B=1.0)
    case("  ... and the sum", "x0**2+x1**2", "(x0-x1)+(x1-x0)", None,
         note="q(R1 + R2) can exceed min(q1, q2) when the summands cancel")
    case("signed channel: R1 = c0 c1^2 alone (q = 1/2)", "x0**6+x1**6", "x0*x1**2", 0.5,
         Dw="x0**6+x1**6", Rw="x0*x1**2")
    case("  R2 = -c0^2 alone", "x0**6+x1**6", "-x0**2", None)
    case("  R1 + R2: q = 2/3 > min(1/2, none); a negative summand lowers the law", "x0**6+x1**6",
         "x0*x1**2-x0**2", 2 / 3, B=0.25,
         note="B = 1/4 from the repository's V.22 / Prop K table (C = 1/432)")
    case("equal q, no cancellation: R1 = c0, R2 = c1 (B1 = B2 = 1)", "x0**2+x1**2", "x0+x1", 0.5, B=2 ** 0.5,
         note="B(R1+R2) = sqrt 2 < B1 + B2 = 2: only subadditivity holds")

    print("\n== 5. products")
    case("R1 R2 = c0 c1 with D = c0^4 + c1^2 (q1 = 1/4, q2 = 1/2): q = 3/4 = q1 + q2", "x0**4+x1**2", "x0*x1",
         0.75, Dw="x0**4+x1**2", Rw="x0*x1")
    case("R1 R2 = c0 c1 with D = c0^2 + c1^2 (q1 = q2 = 1/2): q1 + q2 = 1, no response", "x0**2+x1**2", "x0*x1",
         None)
    case("strict superadditivity: D = c0^6 + c0^2 c1^2 + c1^6, R1 = c0 alone", "x0**6+x0**2*x1**2+x1**6", "x0",
         1 / 6, B=1.0)
    case("  R2 = c1 alone", "x0**6+x0**2*x1**2+x1**6", "x1", 1 / 6, B=1.0)
    case("  R1 R2 = c0 c1: q = 1/2 > 1/6 + 1/6 (the two gains use different Newton faces of D)",
         "x0**6+x0**2*x1**2+x1**6", "x0*x1", 0.5, B=1.0, note="c0^2 c1^2 <= D gives B <= 1; the diagonal gives B >= 1")
    case("D -> D^2 with R = c0: q -> q/2 (profile rho(t) -> rho(sqrt t)), B kept", "(x0**4+x1**2)**2", "x0",
         0.125, B=1.0)

    print("\n== 6. separable data on a product of cones: Delta adds exactly")
    for s in (1e-2, 1e-3):
        dA = direct("x0**4", "x0", s, lo=(0, 0), hi=(1, 0))
        dB = direct("x1**2", "x1", s, lo=(0, 0), hi=(0, 1))
        dAB = direct("x0**4+x1**2", "x0+x1", s)
        print(f"   s={s}: Delta_A = {dA:.12e}, Delta_B = {dB:.12e} (exact s^2/4 = {s * s / 4:.12e}),"
              f" Delta_AxB = {dAB:.12e}, sum = {dA + dB:.12e}, rel diff {abs(dAB - dA - dB) / dAB:.1e}")
    print("   calculator on the product:", calc("x0**4+x1**2", "x0+x1"), "(min exponent 4/3 < 2)")

    print("\n== 7. union of cones: Delta glues by max, exactly at every s")
    for s in (1e-2, 1e-3):
        full = direct("2*x0**2+2*x1**2", "-x0-x1-x0*x1", s, lo=(-1, -1), hi=(1, 1))
        parts = []
        for sx in (1, -1):
            for sy in (1, -1):
                lo = (min(0, sx), min(0, sy)); hi = (max(0, sx), max(0, sy))
                parts.append(direct("2*x0**2+2*x1**2", "-x0-x1-x0*x1", s, lo=lo, hi=hi))
        print(f"   s={s}: Delta(full square) = {full:.12e}, max over the four quadrants = {max(parts):.12e},"
              f" quadrants = {[f'{p:.3e}' for p in parts]}")

    print("\n== 8. reparametrization of the cone: pull back along phi(c) = (c0 (1 + c1), c1)")
    case("pulled-back pair", "(x0*(1+x1))**4+x1**2", "x0*(1+x1)", 0.25, B=1.0,
         note="same profile rho, hence the same Delta(s) for small s, exactly")
