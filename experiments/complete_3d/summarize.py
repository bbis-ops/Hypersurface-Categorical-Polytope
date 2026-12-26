"""Summarize families_*.jsonl (and calculator_*.jsonl when given): counts, agreement, failures."""

from __future__ import annotations

import json
import sys
from collections import Counter
from fractions import Fraction as F


def load(path):
    return [json.loads(l) for l in open(path) if l.strip()]


def main():
    fam = load(sys.argv[1])
    calc = {r["seed"]: r for r in load(sys.argv[2])} if len(sys.argv) > 2 else {}
    n = len(fam)
    status = Counter()
    worst = []
    zero_bad = []
    slope_err = []
    times = []
    qs = Counter()
    where = Counter()
    for r in fam:
        if "timeout" in r:
            status["timeout"] += 1
            continue
        if "crash" in r:
            status["crash"] += 1
            continue
        p = r["polar"]
        if "error" in p:
            status["error: " + p["error"][:70]] += 1
            continue
        times.append(p["polar_time"])
        status[p["law"]] += 1
        qs[p.get("q")] += 1
        for f in p.get("faces_of_best", []):
            where[f.rstrip("0123456789")] += 1
        d = r.get("direct", [])
        if p["law"] == "power":
            last = d[-1] if d else None
            if last is None:
                status["power, no direct value"] += 1
                continue
            worst.append((abs(last["ratio"] - 1), r["seed"], last["ratio"], [x["ratio"] for x in d]))
            for x in d:
                if "slope" in x:
                    slope_err.append((abs(x["slope"] - x["gamma"]) / x["gamma"], r["seed"]))
        else:
            mx = max((x["direct"] for x in d), default=0.0)
            if mx > 0:
                zero_bad.append((r["seed"], [x["direct"] for x in d]))
    print("germs:", n)
    for k, v in status.most_common():
        print("  %-60s %d" % (k, v))
    print("q distribution:", dict(qs.most_common()))
    print("best arcs on faces:", dict(where))
    times.sort()
    if times:
        print("polar time: median %.1f s, 90%% %.1f s, max %.1f s" % (times[len(times) // 2], times[int(0.9 * len(times))], times[-1]))
    worst.sort(reverse=True)
    print("power laws: |direct/pred - 1| at the smallest s: max %.3g, median %.3g; ratio > 1.01: %d, < 0.99: %d"
          % (worst[0][0] if worst else 0, worst[len(worst) // 2][0] if worst else 0,
             sum(1 for w in worst if w[2] > 1.01), sum(1 for w in worst if w[2] < 0.99)))
    for w in worst[:8]:
        print("   seed %d: ratios %s" % (w[1], ["%.5f" % x for x in w[3]]))
    slope_err.sort(reverse=True)
    if slope_err:
        print("log-log slope vs gamma: max rel. error %.3g (seed %d), median %.3g" % (slope_err[0][0], slope_err[0][1], slope_err[len(slope_err) // 2][0]))
    print("zero response but direct > 0:", zero_bad[:10])
    if calc:
        agree = disagree = undecided = 0
        rows = []
        for r in fam:
            c = calc.get(r["seed"])
            if c is None or "covers" not in c or "polar" not in r or "error" in r["polar"]:
                continue
            p = r["polar"]
            dec = [(k, v) for k, v in c["covers"].items() if v["status"] in ("law", "zero")]
            if not dec:
                undecided += 1
                rows.append((r["seed"], "no cover decides", p.get("q")))
                continue
            for k, v in dec:
                if v["status"] == "law":
                    ok = p["law"] == "power" and F(v["q"]) == F(p["q"]) and abs(v["B"] / p["B"] - 1) < 1e-9
                else:
                    ok = p["law"] == "zero"
                agree += ok
                disagree += (not ok)
                if not ok:
                    rows.append((r["seed"], k, v, p.get("q"), p.get("B")))
        print("calculator: decided covers agreeing %d, disagreeing %d; germs with no deciding cover %d"
              % (agree, disagree, undecided))
        for row in rows:
            print("   ", row)


if __name__ == "__main__":
    main()
