"""A lower-bound check of a 4-variable power law along the engine's own carrying arc, in exact arithmetic
(the 4D counterpart of complete_3d/arc_lower.py).  The direct maximizer can miss thin channels (a polar set
of codimension 2 or 3 is thin); this script uses the engine's answer only to choose where to look: the
half-branch that carries the law, truncated, its coefficients rounded to rationals, sR - D maximized over the
arc parameter.  The reported value is sR - D at a rational point re-evaluated exactly, with the point tested
exactly to lie in the cone, so it is a certified LOWER bound for Delta(s).
usage: python arc_lower4d.py SEED [SEED ...]      -> JSON lines"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..'))

from families4d import random_case, random_orthant_case, to_pari_str, CUBE, ORTHANT  # noqa: E402
from direct4d import exact_eval  # noqa: E402
from gitcalculator import polar4d as P4  # noqa: E402

pari = P4.pari
P3 = P4.P3
SC = 2 ** 400


def _rat(c):
    return F(int(pari.round(c * SC)), SC)


def arc_polys(arc):
    out = []
    for c in arc.x:
        f = pari.truncate(c) if P3.ty(c) == "t_SER" else c
        f = arc.K.embed_poly(f) * pari("1.")
        if f == 0:
            out.append([F(0)])
            continue
        if P3.ty(f) == "t_POL":
            d = int(pari.poldegree(f, P3.T))
            out.append([_rat(pari.polcoef(f, e, P3.T)) for e in range(d + 1)])
        else:
            out.append([_rat(f)])
    return out


def check(seed, svals):
    import flint
    flint.ctx.prec = 800
    orth = os.environ.get("ARC_FAMILY") == "orthant"       # ARC_FAMILY=orthant: the orthant family
    c = random_orthant_case(seed) if orth else random_case(seed)
    D, R = to_pari_str(c['D']), to_pari_str(c['R'])
    g = P4.Germ4(D, R, ORTHANT if orth else CUBE, seed=1)
    red = P4.reduce_to_3d(g.D, g.R, g.cone)
    r = g.decide()
    if r.q is None or r.q >= 1:
        return {"law": "zero"}
    best = None
    for a in r.arcs:
        off = a.offers()
        if off and off[0] == r.q and (best is None or off[1] > best[0]):
            best = (off[1], a)
    arc = best[1]
    polys = arc_polys(arc)
    if len(polys) == 3:                       # decided on a projection: put x_j = 0 back
        j = red[3]
        polys = polys[:j] + [[F(0)]] + polys[j:]
    normals = g.cone.normals
    fp = [[flint.arb(x.numerator) / x.denominator for x in cs] for cs in polys]

    def hor(cs, t):
        v = 0
        for x in reversed(cs):
            v = v * t + x
        return v

    Dd, Rd = c['D'], c['R']
    Dt = {m: flint.arb(x.numerator) / x.denominator for m, x in Dd.items()}
    Rt = {m: flint.arb(x.numerator) / x.denominator for m, x in Rd.items()}

    def ev(terms, x):
        tot = flint.arb(0)
        for (i, j, k, l), cc in terms.items():
            tot += cc * x[0] ** i * x[1] ** j * x[2] ** k * x[3] ** l
        return tot

    gam = 1 / (1 - float(r.q))
    C = float(r.C())
    rows = []
    for s in svals:
        sa = flint.arb(s.numerator) / s.denominator

        def f(lt):
            t = flint.arb(lt).exp()
            x = [hor(cs, t) for cs in fp]
            return float((sa * ev(Rt, x) - ev(Dt, x)).mid())

        vals = [(f(-0.05 * k), -0.05 * k) for k in range(1, 3000)]
        _, z0 = max(vals)
        lo, hi = z0 - 0.05, z0 + 0.05
        phi = (math.sqrt(5) - 1) / 2
        for _ in range(80):
            a, b = hi - phi * (hi - lo), lo + phi * (hi - lo)
            if f(a) > f(b):
                hi = b
            else:
                lo = a
        tq = F(math.exp((lo + hi) / 2)).limit_denominator(10 ** 40)
        x = [sum(cc * tq ** e for e, cc in enumerate(cs)) for cs in polys]
        ok = all(sum(F(nu[k]) * x[k] for k in range(4)) >= 0 for nu in normals)
        v = s * exact_eval(Rd, x) - exact_eval(Dd, x) if ok else None
        pred = C * float(s) ** gam
        rows.append({"s": str(s), "inside": ok, "value": float(v) if v is not None else None,
                     "ratio": float(v) / pred if v is not None else None})
    return {"law": "power", "q": str(r.q), "B": r.B_exact.decimal(12), "face": arc.face, "note": arc.note,
            "rows": rows}


if __name__ == "__main__":
    for a in sys.argv[1:]:
        out = {"seed": int(a)}
        try:
            out.update(check(int(a), [F(1, 10 ** 2), F(1, 10 ** 4), F(1, 10 ** 6), F(1, 10 ** 8)]))
        except Exception as e:  # report, never hide
            out["error"] = "%s: %s" % (type(e).__name__, str(e)[:200])
        print(json.dumps(out), flush=True)
