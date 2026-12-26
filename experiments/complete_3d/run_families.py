"""Run check_one.py on many seeds in parallel; one JSON line per seed (timeouts recorded).

usage: python run_families.py FIRST LAST OUT.jsonl [--jobs N] [--timeout S] [--calc]
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    first, last, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4
    tmo = int(sys.argv[sys.argv.index("--timeout") + 1]) if "--timeout" in sys.argv else 400
    extra = [] if "--calc" in sys.argv else ["--no-calc"]
    done = set()
    if Path(out).exists():
        for line in open(out):
            try:
                done.add(json.loads(line)["seed"])
            except Exception:
                pass
    todo = [s for s in range(first, last + 1) if s not in done]
    running = {}
    with open(out, "a") as fh:
        while todo or running:
            while todo and len(running) < jobs:
                s = todo.pop(0)
                p = subprocess.Popen([sys.executable, str(HERE / "check_one.py"), str(s)] + extra,
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                running[s] = (p, time.time())
            for s, (p, t0) in list(running.items()):
                if p.poll() is not None:
                    o, e = p.communicate()
                    line = o.strip().splitlines()[-1] if o.strip() else json.dumps(
                        {"seed": s, "crash": e.strip()[-800:]})
                    fh.write(line + "\n")
                    fh.flush()
                    del running[s]
                elif time.time() - t0 > tmo:
                    p.kill()
                    p.communicate()
                    fh.write(json.dumps({"seed": s, "timeout": tmo}) + "\n")
                    fh.flush()
                    del running[s]
            time.sleep(0.5)


if __name__ == "__main__":
    main()
