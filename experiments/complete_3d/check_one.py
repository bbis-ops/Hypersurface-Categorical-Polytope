"""Check one germ: polar_decide (exact), the straight-cover calculator, and direct maximization.

usage: python check_one.py SEED   (a random case from families.py)
       python check_one.py --named NAME
Prints one JSON line.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "experiments"))

import families as fam  # noqa: E402
from direct3d import direct_delta_closed  # noqa: E402


def polar(case):
    import polar_decide as pd
    rays = [(u, v, 1) for (u, v) in fam.CONES[case["cone"]]]
    g = pd.Germ(fam.to_pari_str(case["D"]), fam.to_pari_str(case["R"]), rays, seed=case.get("seed", 0) or 1)
    t0 = time.time()
    r = g.decide()
    out = {"polar_time": round(time.time() - t0, 2), "arcs": len(r.arcs)}
    if r.q is None:
        out.update(law="zero", q=None)
    else:
        out.update(law="zero" if r.q >= 1 else "power", q=str(r.q), B=float(r.B),
                   B_minpoly=str(r.B_minpoly), C=float(r.C()) if r.q < 1 else 0.0)
    out["faces_of_best"] = sorted({a.face for a in r.arcs if a.offers() and r.q is not None
                                   and a.offers()[0] == r.q})
    return out


def calculator(case):
    import propk_extensions as pe
    D = {k: v for k, v in case["D"].items()}
    R = {k: v for k, v in case["R"].items()}
    res = pe.piecewise_global(D, R, fam.CONES[case["cone"]])
    out = {}
    for name, e in res.items():
        st = e["status"]
        cell = {"status": st}
        if st == "law":
            cell.update(q=str(e["q"]), B=float(e["B"]))
        if st == "zero":
            cell.update(q_hat=str(e.get("q_hat")))
        out[name] = cell
    return out


def direct(case, pol):
    """Direct lower bounds for Delta(s) at small s; for a power law also the local slope in log-log."""
    rows = []
    cone = fam.CONES[case["cone"]]
    if pol.get("law") == "power":
        q = F(pol["q"])
        gam = 1 / (1 - q)
        C = pol["C"]
        for s in (F(1, 10**4), F(1, 10**6), F(1, 10**8)):
            pred = C * float(s) ** float(gam)
            if pred < 1e-290:
                continue
            d, _, where = direct_delta_closed(case["D"], case["R"], cone, s, eps=0.25)
            rows.append({"s": str(s), "direct": float(d), "pred": pred, "ratio": float(d) / pred, "where": where})
        for r0, r1 in zip(rows, rows[1:]):
            if r0["direct"] > 0 and r1["direct"] > 0:
                r1["slope"] = math.log(r1["direct"] / r0["direct"]) / math.log(float(F(r1["s"]) / F(r0["s"])))
                r1["gamma"] = float(gam)
    else:
        for s in (F(1, 100), F(1, 10**4), F(1, 10**6)):
            d, _, where = direct_delta_closed(case["D"], case["R"], cone, s, eps=0.25)
            rows.append({"s": str(s), "direct": float(d), "pred": 0.0, "where": where})
    return rows


def main():
    if sys.argv[1] == "--named":
        raise SystemExit("named cases are in run_named.py")
    seed = int(sys.argv[1])
    case = fam.random_case(seed)
    rec = {"seed": seed, "cone": case["cone"], "D": fam.to_str(case["D"]), "R": fam.to_str(case["R"]),
           "D_pieces": case["D_pieces"], "R_pieces": case["R_pieces"]}
    try:
        rec["polar"] = polar(case)
    except Exception as e:  # report, do not hide
        rec["polar"] = {"error": "%s: %s" % (type(e).__name__, e)}
    if "--no-calc" not in sys.argv:
        t0 = time.time()
        try:
            rec["calculator"] = calculator(case)
        except Exception as e:
            rec["calculator"] = {"error": "%s: %s" % (type(e).__name__, e)}
        rec["calc_time"] = round(time.time() - t0, 2)
    if "error" not in rec["polar"]:
        rec["direct"] = direct(case, rec["polar"])
    print(json.dumps(rec))


if __name__ == "__main__":
    main()
