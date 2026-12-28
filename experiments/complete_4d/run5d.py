"""Random 5-variable germs on the positive orthant: polar5d against PR 73's exact Theorem 3 test (if its path is
given) -> JSON lines.  usage: python run5d.py A B OUT LIMIT [PATH_TO_exact_theorem3.py]"""
import json, os, random, subprocess, sys, time
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..'))
ORTH5 = [tuple(1 if i == j else 0 for j in range(5)) for i in range(5)]


def case(seed):
    rng = random.Random(50_000 + seed)
    D, R = {}, {}
    for i in range(5):
        e = [0] * 5
        e[i] = rng.choice([2, 2, 4, 4, 6])
        D[tuple(e)] = F(1)
    for _ in range(rng.choice([0, 1, 2])):
        e = tuple(rng.choice([0, 1, 2]) for _ in range(5))
        if sum(e) >= 2:
            D[e] = D.get(e, 0) + F(rng.choice([1, 2, 3]))
    for _ in range(rng.choice([1, 2, 3])):
        e = [rng.choice([0, 0, 0, 1, 2]) for _ in range(5)]
        if sum(e) == 0:
            e[rng.randrange(5)] = 1
        R[tuple(e)] = R.get(tuple(e), 0) + F(rng.choice([1, 1, 2, -1]))
    R = {m: c for m, c in R.items() if c != 0} or {(1, 0, 0, 0, 0): F(1)}
    return D, R


def to_str(p):
    return "+".join("(%s)*%s" % (c, "*".join("x%d^%d" % (k + 1, e) for k, e in enumerate(m))) for m, c in p.items())


def one(seed):
    from gitcalculator import polar5d as P5
    D, R = case(seed)
    rec = {"seed": seed, "D": to_str(D), "R": to_str(R)}
    t = time.time()
    try:
        r = P5.Germ5(rec["D"], rec["R"], ORTH5, seed=1).decide()
        rec["verdict"] = r.law
        if r.law == "power":
            rec["q"] = str(r.q)
            rec["B"] = r.B_exact.decimal(15)
    except P5.Undecided as e:
        rec["verdict"] = "UNDECIDED"; rec["why"] = str(e)[:200]
    except Exception as e:
        rec["verdict"] = "ERROR"; rec["why"] = "%s: %s" % (type(e).__name__, str(e)[:200])
    rec["secs"] = round(time.time() - t, 2)
    return rec


if __name__ == "__main__":
    if sys.argv[1] == "one":
        print(json.dumps(one(int(sys.argv[2]))))
        sys.exit()
    a, b, out, limit = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    et = None
    if len(sys.argv) > 5:
        import importlib.util
        spec = importlib.util.spec_from_file_location("et", sys.argv[5])
        et = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(et)
    for sd in range(a, b):
        try:
            res = subprocess.run([sys.executable, __file__, "one", str(sd)], capture_output=True, text=True, timeout=limit)
            rec = json.loads(res.stdout.strip().splitlines()[-1])
        except subprocess.TimeoutExpired:
            D, R = case(sd)
            rec = {"seed": sd, "D": to_str(D), "R": to_str(R), "verdict": "TIMEOUT", "secs": limit}
        if et is not None:
            D, R = case(sd)
            t = time.time()
            try:
                o = et.theorem3(D, R)
                rec.update(pr73_status=o["status"], q_all=str(o["q_all"]) if o["q_all"] is not None else None)
            except Exception as e:
                rec["pr73_status"] = "ERROR: %s" % str(e)[:80]
            rec["pr73_secs"] = round(time.time() - t, 2)
            st, ov = rec.get("pr73_status"), rec["verdict"]
            if st in ("law", "zero") and ov in ("power", "zero"):
                our_zero = ov == "zero" or F(rec["q"]) >= 1
                rec["agree"] = our_zero if st == "zero" else ((not our_zero) and F(rec["q"]) == F(rec["q_all"]))
        with open(out, "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(sd, rec["verdict"], rec.get("q"), rec.get("B"), rec["secs"], rec.get("pr73_status"), rec.get("q_all"),
              rec.get("agree"), rec.get("why", "")[:100], flush=True)
