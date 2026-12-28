"""A theory-free maximizer of s R - D on the cube cone |x1|, |x2|, |x3| <= x4 near 0 (python-flint balls).

It knows nothing about polar curves: random points x = x4 (u, v, w, 1) on a log scale of x4, the best few per
level refined by a pattern search, and the best point re-evaluated exactly in rationals after an exact test that
it lies in the cone.  So the value is a certified LOWER bound for Delta(s); how close it is to the maximum is only
as good as the search."""
import math
import random
from fractions import Fraction


def compile_hp(terms, bits=320):
    import flint
    flint.ctx.prec = bits
    items = [((i, j, k, l), flint.arb(c.numerator) / c.denominator) for (i, j, k, l), c in terms.items()]

    def f(x):
        tot = flint.arb(0)
        for (i, j, k, l), c in items:
            tot += c * x[0] ** i * x[1] ** j * x[2] ** k * x[3] ** l
        return tot
    return f


def exact_eval(terms, x):
    return sum((c * x[0] ** i * x[1] ** j * x[2] ** k * x[3] ** l for (i, j, k, l), c in terms.items()), Fraction(0))


def deep_direct4(D, R, s, samples=40000, starts=40, seed=1, lo=-40.0, hi=math.log(0.25)):
    import flint
    rng = random.Random(seed)
    s = Fraction(s)
    fD, fR = compile_hp(D), compile_hp(R)
    sa = flint.arb(s.numerator) / s.denominator

    def val(p):
        z, u, v, w = p
        if max(abs(u), abs(v), abs(w)) > 1:
            return -1e300
        x4 = flint.arb(z).exp()
        x = [flint.arb(u) * x4, flint.arb(v) * x4, flint.arb(w) * x4, x4]
        return float((sa * fR(x) - fD(x)).mid())

    pts = []
    for _ in range(samples):
        z = rng.uniform(lo, hi)
        p = [z] + [rng.choice([rng.uniform(-1, 1), rng.choice([-1.0, 1.0])]) for _ in range(3)]
        pts.append((val(p), p))
    pts.sort(key=lambda a: -a[0])
    best_v, best_p = pts[0]
    for v0, p0 in pts[:starts]:
        p, v = list(p0), v0
        step = [0.5, 0.25, 0.25, 0.25]
        for _ in range(60):
            improved = False
            for k in range(4):
                for sgn in (1, -1):
                    q = list(p)
                    q[k] += sgn * step[k]
                    if k > 0:
                        q[k] = max(-1.0, min(1.0, q[k]))
                    vq = val(q)
                    if vq > v:
                        p, v, improved = q, vq, True
            if not improved:
                step = [x / 2 for x in step]
                if step[0] < 1e-9:
                    break
        if v > best_v:
            best_v, best_p = v, p
    z, u, v, w = best_p
    x4 = Fraction(math.exp(z)).limit_denominator(10 ** 40)
    xs = [Fraction(u).limit_denominator(10 ** 15) * x4, Fraction(v).limit_denominator(10 ** 15) * x4,
          Fraction(w).limit_denominator(10 ** 15) * x4, x4]
    if any(abs(c) > xs[3] for c in xs[:3]):
        return Fraction(0), best_p
    return max(Fraction(0), s * exact_eval(R, xs) - exact_eval(D, xs)), best_p
