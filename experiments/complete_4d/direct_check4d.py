"""Direct maximization (direct4d.deep_direct4, which knows nothing of polar curves) against the law of a run:
ratio of the direct lower bound of Delta(s) to C s^(1/(1-q)).  usage: python direct_check4d.py RUN.jsonl SEED ..."""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from direct4d import deep_direct4
from families4d import random_case

recs = {}
for l in open(sys.argv[1]):
    r = json.loads(l)
    recs[r["seed"]] = r
for sd in map(int, sys.argv[2:]):
    r = recs[sd]
    c = random_case(sd)
    out = {"seed": sd, "verdict": r["verdict"], "q": r.get("q"), "B": r.get("B")}
    rows = []
    for s in (1e-3, 1e-4, 1e-5):
        v = deep_direct4(c["D"], c["R"], s)
        v = float(v[0] if isinstance(v, tuple) else v)
        row = {"s": s, "direct": v}
        if r["verdict"] == "power":
            from fractions import Fraction
            q = float(Fraction(r["q"]))
            if q < 1:
                B = float(r["B"])
                C = (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))
                row["ratio"] = v / (C * s ** (1 / (1 - q)))
        rows.append(row)
    out["rows"] = rows
    print(json.dumps(out), flush=True)
