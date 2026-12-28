"""The straight-cover calculator (Proposition G on the five standard covers) on one random seed; JSON line."""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import families as fam  # noqa: E402
import propk_extensions as pe  # noqa: E402

seed = int(sys.argv[1])
c = fam.random_case(seed)
out = {"seed": seed, "covers": {}}
t0 = time.time()
for name, pieces in pe.covers(fam.CONES[c["cone"]]).items():
    r = pe.global_cut(c["D"], c["R"], pieces)
    cell = {"status": r["status"]}
    if r["status"] == "law":
        cell.update(q=str(r["q"]), B=float(r["B"]))
    elif r["status"] == "zero":
        cell.update(q_hat=str(r.get("q_hat")))
    out["covers"][name] = cell
out["time"] = round(time.time() - t0, 1)
print(json.dumps(out))
