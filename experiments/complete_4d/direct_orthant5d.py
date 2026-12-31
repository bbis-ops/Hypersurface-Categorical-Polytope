"""Direct maximization of s R - D on the open orthant of R^5 for run5d's germs (knows nothing of polar curves
or critical sets), against a law: ratio of the direct lower bound of Delta(s) to C s^(1/(1-q)).  Points
x_i = exp(z_i): random samples, then coordinate search from the best; the value at the best point is recomputed
exactly in rationals, so it is a true lower bound for Delta(s).
usage: python direct_orthant5d.py SEED Q B [SEED Q B ...]"""
import json, math, os, random, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run5d


def exact_eval(terms, x):
    tot = Fraction(0)
    for m, c in terms.items():
        v = Fraction(c)
        for xi, e in zip(x, m):
            if e:
                v *= xi ** e
        tot += v
    return tot


def deep_direct(D, R, s, n=5, samples=40000, starts=40, seed=1, lo=-40.0, hi=math.log(0.25)):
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
        z = [min(hi, base + rng.uniform(-1, 1) * rng.choice([0.0, 1.0, 5.0, 20.0])) for _ in range(n)]
        pts.append((val(z), z))
    pts.sort(key=lambda a: -a[0])
    best_v, best_z = pts[0]
    for v0, z0 in pts[:starts]:
        z, v = list(z0), v0
        step = [1.0] * n
        for _ in range(200):
            imp = False
            for k in range(n):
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
    return max(Fraction(0), Fraction(s) * exact_eval(R, xs) - exact_eval(D, xs))


if __name__ == "__main__":
    a = sys.argv[1:]
    for i in range(0, len(a), 3):
        sd, q, B = int(a[i]), Fraction(a[i + 1]), float(a[i + 2])
        D, R = run5d.case(sd)
        out = {"seed": sd, "q": str(q), "B": B, "rows": []}
        for s in [Fraction(1, 10 ** int(k)) for k in os.environ.get("DIRECT_S", "3,4,5").split(",")]:
            v = deep_direct(D, R, s)
            row = {"s": str(s), "direct": float(v)}
            if q < 1:
                qf = float(q)
                C = (1 - qf) * qf ** (qf / (1 - qf)) * B ** (1 / (1 - qf))
                row["ratio"] = float(v) / (C * float(s) ** (1 / (1 - qf)))
            out["rows"].append(row)
        print(json.dumps(out), flush=True)
