"""Part 1: Proposition K at a non-simple vertex, through PR 47's subdivision rule (Theorem D).

For each case at the apex of a pyramid over a convex quadrilateral (four facets through a vertex of
R^3, so the vertex is not simple), and for each of three simplicial covers (two diagonals and the
star with a centre ray), every piece's linear chart is expanded exactly and analysed by newtonk
(Theorem 3 conditions and Prop K's B per piece). Prediction (Prop K-D): if every piece with a
qualifying weight satisfies (N1) and (N2) in its chart, q = min_k q_all,k and B = max over pieces
attaining q of B_k (no sum). The prediction is compared with direct maximization of s R - D over the
pyramid itself (direct.delta_param, no Newton data, no pieces).

Usage: python part1_nonsimple.py [case names]  -> outputs/part1.json, outputs/part1.txt
"""
import json
import math
import os
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(__file__))
from newtonk import analyse, from_sympy, propk_constant, to_str  # noqa: E402


OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
x1, x2, x3 = sp.symbols("x1 x2 x3")
c = sp.symbols("c0:3")

SQUARE = [(1, 1), (-1, 1), (-1, -1), (1, -1)]          # PR 47: a, b, c, d
KITE = [(2, 0), (0, 1), (-1, 0), (0, -1)]              # irregular cone, new here


def covers(poly):
    r = [sp.Matrix([p[0], p[1], 1]) for p in poly]
    o = sp.Matrix([sum(p[0] for p in poly) / sp.Integer(4), sum(p[1] for p in poly) / sp.Integer(4), 1])
    o = o * 4 if any(isinstance(v, sp.Rational) and v.q != 1 for v in o) else o
    return {
        "diag02": [(r[0], r[1], r[2]), (r[0], r[2], r[3])],
        "diag13": [(r[0], r[1], r[3]), (r[1], r[2], r[3])],
        "star": [(r[i], r[(i + 1) % 4], o) for i in range(4)],
        "star8": _star8(r, o),
        **({"axis8": _star8(r, sp.Matrix([0, 0, 1]))} if o[0] != 0 or o[1] != 0 else {}),
    }


def _star8(r, o):
    """fan around the centre ray through the four vertices and the four edge midpoints"""
    ring = []
    for i in range(4):
        ring.append(r[i])
        ring.append((r[i] + r[(i + 1) % 4]) / 2)
    return [(ring[j], ring[(j + 1) % 8], o) for j in range(8)]


def chart(expr, rays):
    X = sum((ci * u for ci, u in zip(c, rays)), sp.zeros(3, 1))
    return from_sympy(sp.expand(expr.subs({x1: X[0], x2: X[1], x3: X[2]}, simultaneous=True)), c)


def predict(Dx, Rx, poly, only=None):
    res = {}
    for name, pieces in covers(poly).items():
        if only is not None and name not in only:
            continue
        rows = []
        for rays in pieces:
            D, R = chart(Dx, rays), chart(Rx, rays)
            if not R:
                rows.append(dict(rays=str([list(u) for u in rays]), silent=True, decided=True))
                continue
            a = analyse(D, R, 3, grid=5)
            silent = a["q_all"] is None
            decided = a["N1"] and (a["N2p"] if silent else a["N2"])
            rows.append(dict(rays=str([list(u) for u in rays]), q_all=str(a["q_all"]), N1=a["N1"], N2=a["N2"],
                             N2p=a["N2p"], B=None if a["B"] is None else float(a["B"]),
                             B_weight=str(a.get("B_weight")), silent=silent, decided=decided,
                             sign_method=a["sign_method"]))
        live = [rw for rw in rows if not rw["silent"]]
        if all(rw["decided"] for rw in rows):
            if not live:
                pred = dict(verdict="zero (every piece silent)")
            else:
                q = min(Fr(rw["q_all"]) for rw in live)
                B = max(rw["B"] for rw in live if Fr(rw["q_all"]) == q)
                Bsum = sum(rw["B"] for rw in live if Fr(rw["q_all"]) == q)
                npieces = sum(1 for rw in live if Fr(rw["q_all"]) == q)
                pred = dict(q=str(q), B=B, B_if_summed=Bsum, pieces_at_q=npieces)
                if q < 1:
                    pred.update(gamma=str(1 / (1 - q)), C=float(propk_constant(q, mp.mpf(B))),
                                C_if_summed=float(propk_constant(q, mp.mpf(Bsum))))
                else:
                    pred.update(verdict="zero response (q >= 1)")
        else:
            pred = dict(verdict="abstains: some piece fails (N1) or (N2)")
        res[name] = dict(pieces=rows, prediction=pred)
    return res


def _inside(poly):
    P = [np.array(p, dtype=float) for p in poly]
    edges = [(P[i], P[(i + 1) % 4]) for i in range(4)]
    cx, cy = np.mean([p[0] for p in P]), np.mean([p[1] for p in P])
    sgn = [np.sign((b[0] - a[0]) * (cy - a[1]) - (b[1] - a[1]) * (cx - a[0])) for a, b in edges]

    def ok(px, py, tol=0.0):
        m = np.ones_like(px, dtype=bool)
        for (a, b), sg in zip(edges, sgn):
            m &= sg * ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0])) >= -tol
        return m
    return ok


def _inside_point(poly):
    """The test of _inside for one point, in plain float arithmetic (same IEEE operations, same
    answer; the array version costs a numpy call per Nelder-Mead step)."""
    P = [np.array(p, dtype=float) for p in poly]
    edges = [(P[i], P[(i + 1) % 4]) for i in range(4)]
    cx, cy = np.mean([p[0] for p in P]), np.mean([p[1] for p in P])
    sgn = [np.sign((b[0] - a[0]) * (cy - a[1]) - (b[1] - a[1]) * (cx - a[0])) for a, b in edges]
    rows = [(float(sg), float(a[0]), float(a[1]), float(b[0] - a[0]), float(b[1] - a[1]))
            for (a, b), sg in zip(edges, sgn)]

    def ok1(px, py):
        px, py = float(px), float(py)
        for sg, a0, a1, e0, e1 in rows:
            if not sg * (e0 * (py - a1) - e1 * (px - a0)) >= -0.0:
                return False
        return True
    return ok1


def direct(Dx, Rx, poly, s, hmax=1.0, nh=90):
    """Theory-free max of s R - D over {x3 = h in (0, hmax], (x1, x2) = h p, p in the polygon}.

    Slice search: for each h on a log grid, the objective is evaluated on a uniform grid of the
    polygon together with signed log-spaced offsets (10^-12 .. 1) around the special points of
    the polygon (vertices, edge midpoints, centroid, and the origin p = 0, the x3 axis); the best
    points are then polished by Nelder-Mead in (log h, p) with two simplex sizes, and the winner
    is re-evaluated in mpmath. Thin channels are resolved only near those special points (and
    wherever the uniform grid lands), which covers every case in this file."""
    P = [np.array(p, dtype=float) for p in poly]
    ok = _inside(poly)
    ok1 = _inside_point(poly)
    fD = sp.lambdify((x1, x2, x3), Dx, "numpy")
    fR = sp.lambdify((x1, x2, x3), Rx, "numpy")
    fDm = sp.lambdify((x1, x2, x3), Dx, "mpmath")
    fRm = sp.lambdify((x1, x2, x3), Rx, "mpmath")
    special = P + [(P[i] + P[(i + 1) % 4]) / 2 for i in range(4)] + [np.mean(P, axis=0), np.zeros(2)]
    xs = np.linspace(min(p[0] for p in P), max(p[0] for p in P), 61)
    ys = np.linspace(min(p[1] for p in P), max(p[1] for p in P), 61)
    GX, GY = np.meshgrid(xs, ys)
    offs = np.concatenate([-np.logspace(-12, 0, 37)[::-1], [0.0], np.logspace(-12, 0, 37)])
    OX, OY = np.meshgrid(offs, offs)
    ptsx = [GX.ravel()] + [sp_[0] + OX.ravel() for sp_ in special]
    ptsy = [GY.ravel()] + [sp_[1] + OY.ravel() for sp_ in special]
    PX, PY = np.concatenate(ptsx), np.concatenate(ptsy)
    m = ok(PX, PY)
    PX, PY = PX[m], PY[m]
    sf = float(s)
    cands = []
    for lh in np.linspace(-45, math.log(hmax), nh):
        h = math.exp(lh)
        with np.errstate(all="ignore"):
            v = sf * fR(h * PX, h * PY, h) - fD(h * PX, h * PY, h)
        v = np.nan_to_num(np.broadcast_to(v, PX.shape).astype(float), nan=-np.inf)
        for idx in np.argsort(-v)[:2]:
            cands.append((v[idx], lh, PX[idx], PY[idx]))
    cands.sort(key=lambda t: -t[0])

    def neg(u):
        lh, px, py = u
        lh = min(lh, math.log(hmax))
        if not ok1(px, py):
            return 1e300
        h = math.exp(lh)
        return -(sf * fR(h * px, h * py, h) - fD(h * px, h * py, h))
    best = (mp.mpf(0), None)
    for val, lh, px, py in cands[:12]:
        for step in (1e-2, 1e-7):
            x0 = np.array([lh, px, py])
            simplex = np.array([x0, x0 + [0.05, 0, 0], x0 + [0, step, 0], x0 + [0, 0, step]])
            r = minimize(neg, x0, method="Nelder-Mead",
                         options={"initial_simplex": simplex, "xatol": 1e-15, "fatol": 1e-300,
                                  "maxiter": 20000, "adaptive": True})
            for u in (r.x, x0):
                if neg(u) >= 1e299:
                    continue
                h = mp.e ** mp.mpf(float(min(u[0], math.log(hmax))))
                X = (h * mp.mpf(float(u[1])), h * mp.mpf(float(u[2])), h)
                vv = mp.mpf(s) * fRm(*X) - fDm(*X)
                if vv > best[0]:
                    best = (vv, (float(X[0]), float(X[1]), float(X[2])))
    return best


CASES = {
    # PR 47's four examples (x3 the axis); known q, B from RESEARCH_DEGENERATE_CORNERS.md section 5
    "E1": (x1**2 + x2**2 + x3**4, x3, SQUARE, "q=1/4, B=1"),
    "E2": (x1**2 + x2**2 + x3**4, x2, SQUARE, "q=1/2, B=1"),
    "E3": (x3**4 + (x1 - x2)**2, x1 + x2 - 2 * x3 + x3**2, SQUARE, "q=1/2, B=1"),
    "E4": (x3**6 + (x1 - x2)**2, -((x1 + x2) / 2)**2 + (x1 + x2) / 2 * x3**2, SQUARE, "q=2/3, B=1/4"),
    # new: tie across pieces at two different edges (max, not sum): best arcs on edges a and c
    "N1-tie-edges": (x3**4 + (x1 - x2)**2, x1 * x2, SQUARE, "q=1/2, B=1 on edges a and c"),
    # new: signed channel in the plane x2 = 0, which is a wall of no cover
    "N2-channel-x2": (x3**6 + x2**2, -x1**2 + x1 * x3**2, SQUARE, "q=2/3, B=1/4 (channel x1=x3^2/2)"),
    # new: two different pieces with two different B at the same q
    "N3-unequal": (x3**4 + x1**2 + x2**2, x1 + x2 / 2, SQUARE, "q=1/2, B=1? (best ray a, x1=x2=x3)"),
    # new: irregular (kite) cone
    "K1-kite-axis": (x3**4 + x1**2 + x2**2, x1, KITE, "q=1/2 on the long ray"),
    "K2-kite-signed": (x3**6 + x2**2 + x1**4, -x1**2 + x1 * x3**2 + x2 * x3**3, KITE, "?"),
}


def random_cases(k, seed):
    rnd = random.Random(seed)
    out = {}
    mons = [x1, x2, x3, x1**2, x2**2, x3**2, x1 * x2, x1 * x3, x2 * x3, x3**3, x1 * x3**2, x2 * x3**2,
            x1**2 * x3, x1 * x2 * x3, x3**4, x1**3, x2**2 * x3]
    while len(out) < k:
        N = rnd.choice([4, 6])
        base = x3**N + rnd.choice([1, 2]) * x1**2 + rnd.choice([1, 3]) * x2**2
        if rnd.random() < 0.5:
            base += rnd.choice([sp.Rational(1, 2), -sp.Rational(1, 2)]) * x1 * x2
        terms = rnd.sample(mons, rnd.choice([2, 3]))
        Rx = sum(rnd.choice([1, -1, 2, sp.Rational(1, 2), -2]) * m for m in terms)
        poly = SQUARE if rnd.random() < 0.7 else KITE
        out[f"rnd{seed}-{len(out):02d}"] = (base, sp.expand(Rx), poly, "random")
    return out


def _run(name, Dx, Rx, poly, known):
    lines = []
    pr = predict(Dx, Rx, poly)
    dec = {k: v["prediction"] for k, v in pr.items()}
    # direct maximization on the pyramid
    dvals = {}
    for s in (1e-4, 1e-6, 1e-8, 1e-10):
        v, xb = direct(Dx, Rx, poly, s)
        dvals[s] = (v, xb)
    # compare with every cover that decides
    ratios = {}
    for cov, p in dec.items():
        if "C" in p:
            g = Fr(p["gamma"])
            ratios[cov] = [float(dvals[s][0] / (mp.mpf(p["C"]) * mp.mpf(s) ** (mp.mpf(g.numerator) / g.denominator)))
                           for s in dvals]
    slope = []
    ss = sorted(dvals)
    for a, b in zip(ss[1:], ss[:-1]):
        if dvals[a][0] > 0 and dvals[b][0] > 0:
            slope.append(float(mp.log(dvals[b][0] / dvals[a][0]) / mp.log(mp.mpf(b) / a)))
    res = dict(D=str(Dx), R=str(Rx), cone=str(poly), known=known, covers=pr,
                         direct={str(s): [mp.nstr(v, 15), xb] for s, (v, xb) in dvals.items()},
                         direct_slopes=slope, ratios=ratios)
    lines.append(f"{name}: D = {Dx}, R = {Rx}, cone {'square' if poly == SQUARE else 'kite'} ({known})")
    for cov, p in dec.items():
        r = ratios.get(cov)
        lines.append(f"   {cov:7s} {json.dumps(p)}" + (f"  Delta/(C s^g) = {[round(x, 6) for x in r]}" if r else ""))
    lines.append(f"   direct: {[mp.nstr(dvals[s][0], 8) for s in ss[::-1]]} at s = 1e-4..1e-10; slopes {[round(x, 4) for x in slope[::-1]]}")
    return res, lines


def run_case(item):
    name, (Dx, Rx, poly, known) = item
    return name, _run(name, Dx, Rx, poly, known)


def main(argv):
    cases = dict(CASES)
    cases.update(random_cases(12, 2412))
    if argv:
        cases = {k: v for k, v in cases.items() if k in argv}
    results = {}
    lines = []
    from multiprocessing import Pool
    with Pool(4) as pool:
        for name, (res, ls) in pool.imap(run_case, list(cases.items())):
            results[name] = res
            lines.extend(ls)
            print("\n".join(ls), flush=True)
    json.dump(results, open(os.path.join(OUT, "part1.json" if not argv else "part1_subset.json"), "w"), indent=1, default=str)
    open(os.path.join(OUT, "part1.txt" if not argv else "part1_subset.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
