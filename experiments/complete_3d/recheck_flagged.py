"""Second-stage direct check for the seeds where the quick search of check_one.py looked off.

For a power law: deep_direct (more samples and starts) at s = 1e-4, 1e-6, 1e-8, best of two random
seeds.  For a zero response with a positive quick value: rerun with the exact inside test.
usage: python recheck_flagged.py FAMILIES.jsonl OUT.jsonl
"""
import json
import sys
from fractions import Fraction as F

import families as fam
from direct3d import deep_direct, direct_delta_closed

src, out = sys.argv[1], sys.argv[2]
done = set()
try:
    done = {json.loads(l)["seed"] for l in open(out)}
except FileNotFoundError:
    pass
with open(out, "a") as fh:
    for line in open(src):
        r = json.loads(line)
        p = r.get("polar", {})
        if r["seed"] in done or "law" not in p:
            continue
        d = r.get("direct", [])
        if p["law"] == "power":
            if d and 0.99 <= d[-1]["ratio"] <= 1.01:
                continue
            case = fam.random_case(r["seed"])
            g = 1 / (1 - float(F(p["q"])))
            rows = []
            for s in (F(1, 10**4), F(1, 10**6), F(1, 10**8)):
                pred = p["C"] * float(s) ** g
                best = 0.0
                for sd in (1, 2):
                    v, _, _ = deep_direct(case["D"], case["R"], fam.CONES[case["cone"]], s, samples=120000, starts=120, seed=sd)
                    best = max(best, float(v))
                rows.append({"s": str(s), "ratio": best / pred})
            fh.write(json.dumps({"seed": r["seed"], "law": "power", "q": p["q"], "deep": rows}) + "\n")
        else:
            if not any(x["direct"] > 0 for x in d):
                continue
            case = fam.random_case(r["seed"])
            rows = []
            for s in (F(1, 100), F(1, 10**4), F(1, 10**6)):
                v, _, _ = direct_delta_closed(case["D"], case["R"], fam.CONES[case["cone"]], s)
                rows.append({"s": str(s), "direct": float(v)})
            fh.write(json.dumps({"seed": r["seed"], "law": "zero", "recheck": rows}) + "\n")
        fh.flush()
