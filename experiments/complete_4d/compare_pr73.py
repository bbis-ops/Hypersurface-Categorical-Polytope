"""Compare polar4d's laws on orthant germs with PR 73's exact Theorem 3 test ((N1), (N2), q_all).

PR 73's code (experiments/exact_theorem3.py on branch claude/exact-n2-4d, needs sympy) is loaded from a path
given on the command line; it is not copied here.  Theorem 3 decides a germ on the open orthant when (N1)
and (N2) hold: status "law" (q = q_all < 1) or "zero" (zero response).  Where it decides, polar4d must agree
on q (and on zero response); where Theorem 3 says "base" or "unresolved", only polar4d speaks.
usage: python compare_pr73.py PATH_TO_exact_theorem3.py polar4d_results.jsonl [...] > out.jsonl"""
import importlib.util
import json
import signal
import sys
import time
from fractions import Fraction

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from families4d import random_orthant_case  # noqa: E402


class TO(Exception):
    pass


def _alarm(*a):
    raise TO()


def main(path, files, limit=300):
    spec = importlib.util.spec_from_file_location("exact_theorem3", path)
    et = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(et)
    ours = {}
    for f in files:
        for line in open(f):
            r = json.loads(line)
            ours[r["seed"]] = r
    signal.signal(signal.SIGALRM, _alarm)
    for sd in sorted(ours):
        c = random_orthant_case(sd)
        D = {m: Fraction(v) for m, v in c["D"].items()}
        R = {m: Fraction(v) for m, v in c["R"].items()}
        row = {"seed": sd, "polar4d": ours[sd]["verdict"], "q": ours[sd].get("q")}
        t = time.time()
        signal.alarm(limit)
        try:
            out = et.theorem3(D, R)
            row.update(pr73_status=out["status"], q_all=str(out["q_all"]) if out["q_all"] is not None else None,
                       N1=out["N1"], N2=out["N2"])
        except TO:
            row["pr73_status"] = "TIMEOUT"
        except Exception as e:
            row["pr73_status"] = "ERROR"
            row["error"] = "%s: %s" % (type(e).__name__, str(e)[:200])
        finally:
            signal.alarm(0)
        row["pr73_secs"] = round(time.time() - t, 2)
        # agreement
        st, ov = row.get("pr73_status"), row["polar4d"]
        if st in ("law", "zero") and ov in ("power", "zero"):
            our_zero = ov == "zero" or Fraction(row["q"]) >= 1
            if st == "zero":
                row["agree"] = our_zero
            else:
                row["agree"] = (not our_zero) and Fraction(row["q"]) == Fraction(row["q_all"])
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
