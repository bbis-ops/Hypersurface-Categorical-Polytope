"""Direct maximization of s R - D on the open orthant of R^4 (knows nothing of polar curves), against the law of a
run: ratio of the direct lower bound of Delta(s) to C s^(1/(1-q)).  Points x_i = exp(z_i): random samples, then
coordinate search from the best; the value at the best point is recomputed exactly in rationals, so it is a
true lower bound for Delta(s).  usage: python direct_orthant4d.py RUN.jsonl SEED ..."""
import json, math, os, random, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from direct4d import exact_eval
from families4d import random_orthant_case


def deep_direct_orthant(D, R, s, samples=40000, starts=40, seed=1, lo=-40.0, hi=math.log(0.25)):
    rng = random.Random(seed)
    sf = float(s)
    Dl = [(m, float(c)) for m, c in D.items()]
    Rl = [(m, float(c)) for m, c in R.items()]

    def ev(terms, z):
        return sum(c * math.exp(sum(e * zi for e, zi in zip(m, z))) for m, c in terms)

    def val(z):
        if max(z) > hi:
            return -1e300
        return sf * ev(Rl, z) - ev(Dl, z)

    pts = []
    for _ in range(samples):
        base = rng.uniform(lo, hi)
        z = [min(hi, base + rng.uniform(-1, 1) * rng.choice([0.0, 1.0, 5.0, 20.0])) for _ in range(4)]
        pts.append((val(z), z))
    pts.sort(key=lambda a: -a[0])
    best_v, best_z = pts[0]
    for v0, z0 in pts[:starts]:
        z, v = list(z0), v0
        step = [1.0] * 4
        for _ in range(200):
            imp = False
            for k in range(4):
                for sg in (1, -1):
                    q = list(z)
                    q[k] += sg * step[k]
                    vq = val(q)
                    if vq > v:
                        z, v, imp = q, vq, True
            if not imp:
                step = [x / 2 for x in step]
                if step[0] < 1e-10:
                    break
        if v > best_v:
            best_v, best_z = v, z
    xs = [Fraction(math.exp(zi)).limit_denominator(10 ** 40) for zi in best_z]
    return max(Fraction(0), Fraction(s) * exact_eval(R, xs) - exact_eval(D, xs)), best_z


if __name__ == "__main__":
    recs = {}
    for l in open(sys.argv[1]):
        r = json.loads(l)
        recs[int(r["seed"])] = r
    for sd in map(int, sys.argv[2:]):
        r = recs[sd]
        c = random_orthant_case(sd)
        out = {"seed": sd, "verdict": r["verdict"], "q": r.get("q"), "B": r.get("B"), "rows": []}
        for s in (Fraction(1, 10 ** 3), Fraction(1, 10 ** 4), Fraction(1, 10 ** 5)):
            v, _ = deep_direct_orthant(c["D"], c["R"], s)
            row = {"s": str(s), "direct": float(v)}
            if r["verdict"] == "power" and Fraction(r["q"]) < 1:
                q, B = float(Fraction(r["q"])), float(r["B"])
                C = (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))
                row["ratio"] = float(v) / (C * float(s) ** (1 / (1 - q)))
            out["rows"].append(row)
        print(json.dumps(out), flush=True)
