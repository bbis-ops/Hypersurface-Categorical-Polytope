"""Compare two runs of rerun_polar.py: the same q, the same minimal polynomial of B and the same root.
usage: python compare_reruns.py OLD.jsonl NEW.jsonl [NEW2.jsonl ...]"""
import json
import sys


def load(paths):
    out = {}
    for p in paths:
        for l in open(p):
            try:
                r = json.loads(l)
            except ValueError:
                continue
            out[r["seed"]] = r
    return out


a, b = load(sys.argv[1:2]), load(sys.argv[2:])
ok = changed = newly = lost = 0
notes = []
for s in sorted(b):
    x, y = a.get(s, {}), b[s]
    xd, yd = "q" in x and "error" not in x, "q" in y and "error" not in y
    if not yd:
        lost += xd
        notes.append((s, "new run failed", y.get("error") or y.get("timeout") or y.get("crash")))
        continue
    if not xd:
        newly += 1
        notes.append((s, "newly decided", y["q"], y["B_minpoly"]))
        continue
    if (x["q"], x["B_minpoly"], x["B"]) == (y["q"], y["B_minpoly"], y["B"]):
        ok += 1
    else:
        changed += 1
        notes.append((s, "CHANGED", (x["q"], x["B_minpoly"], x["B"]), (y["q"], y["B_minpoly"], y["B"])))
times = sorted(r["time"] for r in b.values() if "time" in r and "error" not in r)
n = len(times)
print("rows %d: identical %d, changed %d, newly decided %d, failed where the old run decided %d" % (len(b), ok, changed, newly, lost))
if n:
    print("time: median %.1f s, 90%% %.1f s, max %.1f s, under 10 s %d, under 60 s %d" %
          (times[n // 2], times[int(0.9 * n)], times[-1], sum(t < 10 for t in times), sum(t < 60 for t in times)))
for r in notes:
    print("  ", r)
