"""End-to-end running time of `germ3d` (test of (H) + polar engine + exact constants) on the named cases.
usage: python time_germ3d.py OUT.jsonl"""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

from run_named import NAMED  # noqa: E402
from gitcalculator import germ3d  # noqa: E402

with open(sys.argv[1], "w") as fh:
    for name, (D, R, poly, q, C, src) in NAMED.items():
        rays = [(u, v, 1) for (u, v) in poly]
        t0 = time.time()
        rec = germ3d.decide(D, R, rays)
        dt = time.time() - t0
        law = rec.get("law", {})
        fh.write(json.dumps({"case": name, "verdict": rec["verdict"], "seconds": round(dt, 2),
                             "engine_seconds": sum(p.get("seconds", 0) for p in rec.get("pieces", [])),
                             "q": law.get("q"), "expected_q": str(q) if q is not None else None,
                             "H": [p.get("H") for p in rec.get("pieces", [])],
                             "reason": rec.get("reason")}) + "\n")
        fh.flush()
