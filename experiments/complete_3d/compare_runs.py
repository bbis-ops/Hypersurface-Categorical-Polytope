"""Compare the laws of the corrected engine (rerun_polar.py output) with the first families run.
usage: python compare_runs.py FIRST.jsonl [RERUN_OF_FAILURES.jsonl] V2.jsonl"""
import json
import sys


def load(path):
    out = {}
    for l in open(path):
        try:
            r = json.loads(l)
        except ValueError:
            continue
        out[r["seed"]] = r
    return out


paths = sys.argv[1:]
v1 = load(paths[0])
if len(paths) == 3:
    for s, r in load(paths[1]).items():
        if "polar" in r and "law" in r["polar"]:
            v1[s] = r
v2 = load(paths[-1])
same = changed = new = lost = 0
rows = []
for s in sorted(v2):
    b = v2[s]
    a = v1.get(s, {}).get("polar", {})
    if "error" in b or "timeout" in b or "crash" in b:
        lost += "law" in a
        rows.append((s, "v2 failed", b.get("error") or b.get("timeout") or b.get("crash")))
        continue
    if "law" not in a:
        new += 1
        rows.append((s, "v2 decides, v1 did not", b["q"], b["B_minpoly"]))
        continue
    qa = a.get("q")
    qb = b["q"]
    ok = (qa == qb) and (qa is None or a.get("B_minpoly") == b["B_minpoly"] or a["law"] == "zero")
    if ok:
        same += 1
    else:
        changed += 1
        rows.append((s, "CHANGED", (qa, a.get("B_minpoly")), (qb, b["B_minpoly"])))
times = sorted(r["time"] for r in v2.values() if "time" in r and "error" not in r)
print("v2 rows %d: same law %d, changed %d, newly decided %d, v2 failed where v1 decided %d" % (len(v2), same, changed, new, lost))
if times:
    n = len(times)
    print("v2 time (with the (H) test): median %.1f s, 90%% %.1f s, max %.1f s, under 10 s: %d, under 60 s: %d" %
          (times[n // 2], times[int(0.9 * n)], times[-1], sum(t < 10 for t in times), sum(t < 60 for t in times)))
for r in rows:
    print("  ", r)
