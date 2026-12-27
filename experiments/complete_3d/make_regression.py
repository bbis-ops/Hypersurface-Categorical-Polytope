"""Pick a regression set from a families run: fast germs (polar time <= LIMIT s), every law kind,
whose quick direct check agreed (power laws within 1% at the smallest s; zero responses with direct 0).
usage: python make_regression.py FAMILIES.jsonl OUT.json [LIMIT]"""
import json
import sys
from collections import defaultdict

import families as fam

src, out = sys.argv[1], sys.argv[2]
limit = float(sys.argv[3]) if len(sys.argv) > 3 else 12.0
by_q = defaultdict(list)
for line in open(src):
    r = json.loads(line)
    p = r.get("polar", {})
    if "law" not in p or p.get("polar_time", 1e9) > limit:
        continue
    d = r.get("direct", [])
    if p["law"] == "power":
        if not d or not (0.99 <= d[-1]["ratio"] <= 1.01):
            continue
    elif any(x["direct"] > 0 for x in d):
        continue
    case = fam.random_case(r["seed"])
    by_q[p.get("q")].append({"seed": r["seed"], "cone": case["cone"], "D": fam.to_pari_str(case["D"]),
                             "R": fam.to_pari_str(case["R"]), "q": p.get("q"), "B": p.get("B"),
                             "B_minpoly": p.get("B_minpoly"), "law": p["law"], "polar_time": p["polar_time"],
                             "direct_ratio_smallest_s": d[-1].get("ratio") if d else None})
picked = []
for q, rows in sorted(by_q.items(), key=lambda kv: str(kv[0])):
    picked.extend(sorted(rows, key=lambda x: x["polar_time"])[:4])
json.dump({"source": "experiments/complete_3d/families.py seeds, checked against direct maximization",
           "cases": picked}, open(out, "w"), indent=1)
print(len(picked), "cases,", sum(c["polar_time"] for c in picked), "s of polar time")
