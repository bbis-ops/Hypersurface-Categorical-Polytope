"""polar_decide.py on the named cases of the cover-rule notes, with the expected laws from there.

Prints one JSON line per case: the polar law, the expected law and a direct check at three values of s.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import polar_decide as pd  # noqa: E402
from direct import direct_delta_closed  # noqa: E402
from families import KITE, SQUARE  # noqa: E402

# name: (D, R, polygon, expected q (None = zero response), expected C or None, source)
NAMED = {
    "E1": ("x1^2+x2^2+x3^4", "x3", SQUARE, F(1, 4), 3 * 4 ** (-4 / 3), "PR 70 Part 1"),
    "E2": ("x1^2+x2^2+x3^4", "x2", SQUARE, F(1, 2), 0.25, "PR 70 Part 1"),
    "E3": ("x3^4+(x1-x2)^2", "x1+x2-2*x3+x3^2", SQUARE, F(1, 2), 0.25, "PR 70 Part 1"),
    "E4": ("x3^6+(x1-x2)^2", "-(x1+x2)^2/4+(x1+x2)*x3^2/2", SQUARE, F(2, 3), 1 / 432, "PR 70 Part 1"),
    "N1-tie-edges": ("x3^4+(x1-x2)^2", "x1*x2", SQUARE, F(1, 2), 0.25, "PR 70 Part 1"),
    "N2-channel-x2": ("x2^2+x3^6", "-x1^2+x1*x3^2", SQUARE, F(2, 3), 1 / 432, "PR 70 Part 1"),
    "N3-unequal": ("x1^2+x2^2+x3^4", "x1+x2/2", SQUARE, F(1, 2), 5 / 16, "PR 70 Part 1"),
    "K1-kite": ("x1^2+x2^2+x3^4", "x1", KITE, F(1, 2), 0.25, "PR 70 Part 1"),
    "K2-kite": ("x1^4+x2^2+x3^6", "-x1^2+x1*x3^2+x2*x3^3", KITE, F(2, 3), 1 / 432, "PR 75 Prop. K2"),
    "CE1": ("(x1^2+x2^2-x3^2/4)^2+x3^6", "x3", SQUARE, F(1, 6), (5 / 6) * 6 ** (-1 / 5), "PR 75 §2.4"),
    "CE2": ("(x1-x3^2)^2+x2^2+x3^6", "x3", SQUARE, F(1, 6), (5 / 6) * 6 ** (-1 / 5), "PR 75 §2.4"),
    "CE3": ("(x2-x1^2)^2+x1^6+x3^8", "x3", SQUARE, F(1, 8), (7 / 8) * 8 ** (-1 / 7), "PR 76 §7.5"),
    "M1": ("x1^4+x2^4+x3^4", "x1*x3-(x2-x3/2)^2*x3", SQUARE, F(1, 2), None, "PR 76 §7.1"),
    "RH1": ("x1^4+x2^4+x3^4", "-(x1-x3/2)^2-x2^2+x3^3", SQUARE, F(3, 4), None, "PR 76 §7.3"),
    "RV0": ("x1^4+x2^4+x3^6", "-(x1-x3^2)^2-x2^2+x3^5", SQUARE, F(5, 6), 5 ** 5 / 6 ** 6, "PR 76 §7.3"),
    "DG1-R=x3": ("x1^2*x3^2+x2^4+x3^6", "x3", SQUARE, F(1, 6), (5 / 6) * 6 ** (-1 / 5), "D of PR 76 §7.4"),
    "DR1": ("x1^4+x2^4+x3^8", "-x1^2*x3^2-x2^4+x3^7", SQUARE, F(7, 8), 7 ** 7 / 8 ** 8, "PR 77 §8.1"),
    "SW1-R=x3": ("x1^2*x2^2+x1^6+x2^6+x3^8", "x3", SQUARE, F(1, 8), (7 / 8) * 8 ** (-1 / 7), "D of PR 77 §8.2"),
    "PR1": ("x1^4+x2^4+x3^4", "-x2^2+x3^3", SQUARE, F(3, 4), 27 / 256, "PR 77 §8.3"),
    "PR2": ("x1^6+x2^6+x3^6", "-(x2-x1^2)^2+x3^5", SQUARE, F(5, 6), 5 ** 5 / 6 ** 6, "PR 77 §8.3"),
    "boundary-sup-3d": ("x1^2+x2^2+x3^2", "x1*x2+x3^2-x3^3", SQUARE, F(1), None, "PR 70 onset (q_all = 1)"),
    "absorbed-3d": ("x1^4+x2^4+x3^4+x1*x2*x3", "x1*x2*x3", SQUARE, F(1), None, "PR 70 onset (q_all = 1)"),
}


def run(name):
    D, R, poly, q_exp, C_exp, src = NAMED[name]
    rays = [(u, v, 1) for (u, v) in poly]
    g = pd.Germ(D, R, rays, seed=7)
    t0 = time.time()
    r = g.decide()
    rec = {"case": name, "source": src, "time": round(time.time() - t0, 1),
           "q": None if r.q is None else str(r.q), "expected_q": None if q_exp is None else str(q_exp)}
    if r.q is not None:
        rec["B"] = float(r.B)
        rec["B_minpoly"] = str(r.B_minpoly)
        rec["C"] = float(r.C())
    rec["expected_C"] = C_exp
    rec["faces"] = sorted({a.face for a in r.arcs if r.q is not None and a.offers() and a.offers()[0] == r.q})
    # direct check: needs the polynomials as dicts
    Dd, Rd = _dict(g.D), _dict(g.R)
    rows = []
    if r.q is not None and r.q < 1:
        gam = 1 / (1 - r.q)
        for s in (F(1, 10**3), F(1, 10**5), F(1, 10**7)):
            pred = float(r.C()) * float(s) ** float(gam)
            if pred < 1e-290:
                continue
            d, _, where = direct_delta_closed(Dd, Rd, poly, s)
            rows.append({"s": str(s), "ratio": float(d) / pred, "where": where})
    else:
        for s in (F(1, 100), F(1, 10**4)):
            d, _, where = direct_delta_closed(Dd, Rd, poly, s)
            rows.append({"s": str(s), "direct": float(d), "where": where})
    rec["direct"] = rows
    return rec


def _dict(f):
    """PARI polynomial in x1, x2, x3 -> {(i, j, k): Fraction}."""
    out = {}
    X = [pd.X1, pd.X2, pd.X3]

    def walk(p, k, e):
        if k == 3:
            c = F(str(p))
            if c:
                out[tuple(e)] = c
            return
        dg = int(pd.pari.poldegree(p, X[k])) if p != 0 else -1
        for i in range(dg + 1):
            walk(pd.pari.polcoef(p, i, X[k]), k + 1, e + [i])
    walk(f, 0, [])
    return out


if __name__ == "__main__":
    names = sys.argv[1:] or list(NAMED)
    for n in names:
        try:
            print(json.dumps(run(n)), flush=True)
        except Exception as e:
            print(json.dumps({"case": n, "error": "%s: %s" % (type(e).__name__, e)}), flush=True)
