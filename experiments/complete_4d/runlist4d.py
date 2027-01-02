"""Run run4d.one on a list of seeds, a few at a time, each in its own process with a time limit -> JSON lines.
usage: python runlist4d.py OUT LIMIT JOBS FAMILY SEED [SEED ...]"""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))


def go(sd, limit, family):
    t = time.time()
    try:
        r = subprocess.run([sys.executable, os.path.join(HERE, "run4d.py"), "one", str(sd), family],
                           capture_output=True, text=True, timeout=limit)
        line = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else None
        rec = json.loads(line) if line else {"seed": sd, "verdict": "ERROR", "why": r.stderr[-300:]}
    except subprocess.TimeoutExpired:
        rec = {"seed": sd, "verdict": "TIMEOUT", "secs": limit}
    return rec


if __name__ == "__main__":
    out, limit, jobs, family = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    seeds = [int(s) for s in sys.argv[5:]]
    with ThreadPoolExecutor(jobs) as ex, open(out, "a") as f:
        for rec in ex.map(lambda s: go(s, limit, family), seeds):
            f.write(json.dumps(rec) + "\n")
            f.flush()
