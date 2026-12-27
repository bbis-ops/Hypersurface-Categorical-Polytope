"""Rerun the corrected engine (decide() with its hypothesis checks) on the random families and compare
with an earlier run.  The direct checks do not depend on the engine, so a germ whose law is unchanged keeps
them; a changed law is flagged.  usage: python rerun_polar.py FIRST LAST OUT.jsonl [--jobs N] [--timeout S]"""
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

ONE = r'''
import json, sys, time
sys.path.insert(0, %r); sys.path.insert(0, %r)
import families as fam
from gitcalculator import polar3d as pd
s = int(sys.argv[1]); c = fam.random_case(s)
rays = [(u, v, 1) for (u, v) in fam.CONES[c["cone"]]]
t0 = time.time()
try:
    r = pd.Germ(fam.to_pari_str(c["D"]), fam.to_pari_str(c["R"]), rays, seed=s or 1).decide()
    out = {"seed": s, "time": round(time.time() - t0, 2), "q": None if r.q is None else str(r.q),
           "B_minpoly": None if r.B_minpoly is None else str(r.B_minpoly),
           "B": None if r.B_exact is None else r.B_exact.decimal(20)}
except Exception as e:
    out = {"seed": s, "time": round(time.time() - t0, 2), "error": "%%s: %%s" %% (type(e).__name__, str(e)[:200])}
print(json.dumps(out))
''' % (str(HERE), str(HERE.parents[1]))

if __name__ == "__main__":
    first, last, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 3
    tmo = int(sys.argv[sys.argv.index("--timeout") + 1]) if "--timeout" in sys.argv else 1200
    done = set()
    try:
        for l in open(out):
            try:
                done.add(json.loads(l)["seed"])
            except ValueError:
                pass
    except FileNotFoundError:
        pass
    seeds = [s for s in range(first, last + 1) if s not in done]   # resumable
    running = {}
    with open(out, "a") as fh:
        while seeds or running:
            while seeds and len(running) < jobs:
                s = seeds.pop(0)
                running[s] = (subprocess.Popen([sys.executable, "-c", ONE, str(s)], stdout=subprocess.PIPE,
                                               stderr=subprocess.DEVNULL, text=True), time.time())
            time.sleep(0.5)
            for s, (p, t0) in list(running.items()):
                if p.poll() is not None:
                    line = (p.stdout.read() or "").strip().splitlines()
                    fh.write((line[-1] if line else json.dumps({"seed": s, "crash": p.returncode})) + "\n")
                    fh.flush()
                    del running[s]
                elif time.time() - t0 > tmo:
                    p.kill()
                    fh.write(json.dumps({"seed": s, "timeout": tmo}) + "\n")
                    fh.flush()
                    del running[s]
