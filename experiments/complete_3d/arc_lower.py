"""A lower-bound check of a power law along the engine's own maximizing arc, in exact arithmetic.

The direct maximizer (direct3d.py) knows nothing about the answer and can miss thin channels.  This script
uses the answer only to choose where to look: it takes the half-branch that carries the law, truncates
its Puiseux series, rounds the coefficients to rationals, and maximizes s R - D over the arc parameter.
The value it reports is sR - D at an actual rational point, re-evaluated exactly, with the point tested
exactly to lie in the cone.  So it is a certified LOWER bound for Delta(s), independent of the proofs;
ratio -> 1 confirms that the law is attained, and the direct search bounds it from the other side.
usage: python arc_lower.py SEED [SEED ...]       (random cases of families.py)   -> JSON lines
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

import families as fam  # noqa: E402
from direct3d import exact_eval, exact_inside  # noqa: E402
from gitcalculator import polar3d as pd  # noqa: E402

pari = pd.pari
SC = 2 ** 400


def _rat(c):
    return F(int(pari.round(c * SC)), SC)


def arc_polys(arc):
    """The arc's three coordinates as polynomials in T with rational coefficients (rounded)."""
    out = []
    for c in arc.x:
        f = pari.truncate(c) if pd.ty(c) == "t_SER" else c
        f = arc.K.embed_poly(f) * pari("1.")
        if f == 0:
            out.append([F(0)])
            continue
        d = int(pari.poldegree(f, pd.T)) if pd.ty(f) == "t_POL" else 0
        coeffs = [_rat(pari.polcoef(f, e, pd.T)) for e in range(d + 1)] if pd.ty(f) == "t_POL" else [_rat(f)]
        out.append(coeffs)
    return out


def _horner(cs, t):
    v = 0
    for c in reversed(cs):
        v = v * t + c
    return v


def best_arc(r):
    best = None
    for a in r.arcs:
        off = a.offers()
        if off and off[0] == r.q and (best is None or off[1] > best[0]):
            best = (off[1], a)
    return best[1]


def check(D, R, polygon, rays, svals, seed=1):
    import flint
    flint.ctx.prec = 600
    g = pd.Germ(fam.to_pari_str(D), fam.to_pari_str(R), rays, seed=seed)
    r = g.decide()
    if r.q is None or r.q >= 1:
        return {"law": "zero"}
    arc = best_arc(r)
    polys = arc_polys(arc)
    fpolys = [[flint.arb(c.numerator) / c.denominator for c in cs] for cs in polys]
    Dt = {m: flint.arb(c.numerator) / c.denominator for m, c in D.items()}
    Rt = {m: flint.arb(c.numerator) / c.denominator for m, c in R.items()}

    def ev(terms, x):
        tot = flint.arb(0)
        for (i, j, k), c in terms.items():
            tot += c * x[0] ** i * x[1] ** j * x[2] ** k
        return tot

    gam = 1 / (1 - float(r.q))
    C = float(r.C())
    rows = []
    for s in svals:
        sa = flint.arb(s.numerator) / s.denominator

        def f(lt):
            t = flint.arb(lt).exp()
            x = [_horner(cs, t) for cs in fpolys]
            return float((sa * ev(Rt, x) - ev(Dt, x)).mid())

        grid = [-0.05 * k for k in range(1, 2400)]
        vals = [(f(z), z) for z in grid]
        _, z0 = max(vals)
        lo, hi = z0 - 0.05, z0 + 0.05
        phi = (math.sqrt(5) - 1) / 2
        for _ in range(80):
            a, b = hi - phi * (hi - lo), lo + phi * (hi - lo)
            if f(a) > f(b):
                hi = b
            else:
                lo = a
        tq = F(math.exp((lo + hi) / 2)).limit_denominator(10 ** 30)
        x = [sum(c * tq ** e for e, c in enumerate(cs)) for cs in polys]
        ok = x[2] > 0 and exact_inside(polygon, x[0] / x[2], x[1] / x[2])
        v = s * exact_eval(R, x) - exact_eval(D, x) if ok else None
        pred = C * float(s) ** gam
        rows.append({"s": str(s), "inside": ok, "value": float(v) if v is not None else None,
                     "ratio": float(v) / pred if v is not None else None})
    return {"law": "power", "q": str(r.q), "face": arc.face, "deg_K": arc.K.mod and int(pari.poldegree(arc.K.mod)) or 1,
            "rows": rows}


if __name__ == "__main__":
    for a in sys.argv[1:]:
        c = fam.random_case(int(a))
        rays = [(u, v, 1) for (u, v) in fam.CONES[c["cone"]]]
        out = {"seed": int(a)}
        try:
            out.update(check(c["D"], c["R"], fam.CONES[c["cone"]], rays,
                             [F(1, 10 ** 4), F(1, 10 ** 6), F(1, 10 ** 8), F(1, 10 ** 12)], seed=int(a) or 1))
        except Exception as e:  # report, never hide
            out["error"] = "%s: %s" % (type(e).__name__, str(e)[:200])
        print(json.dumps(out), flush=True)
