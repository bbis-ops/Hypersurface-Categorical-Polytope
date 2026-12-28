"""Random 4-variable cornered germs on the cube cone |x1|, |x2|, |x3| <= x4 (8 rays), for checking polar4d.

D = (sum of squares of pieces) + x4^(2m) (+ optional pure powers): D > 0 on the cone minus 0 because the cone
lies in x4 > 0.  The pieces make what covers find hard: hyperplanes and valleys through the cone, round
zero cones, products.  R is a short signed sum.  Polynomials are dicts {(i, j, k, l): Fraction}."""
import random
from fractions import Fraction as F

CUBE = [(a, b, c, 1) for a in (1, -1) for b in (1, -1) for c in (1, -1)]


def mono(i, j, k, l, c=1):
    return {(i, j, k, l): F(c)}


def padd(*ps):
    out = {}
    for p in ps:
        for m, c in p.items():
            out[m] = out.get(m, 0) + c
    return {m: c for m, c in out.items() if c != 0}


def pmul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, 0) + c1 * c2
    return {m: c for m, c in out.items() if c != 0}


def pscale(p, c):
    return {m: c * v for m, v in p.items()}


E = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
X = [mono(*e) for e in E]


def piece_D(rng):
    kind = rng.choice(["lin", "lin", "valley", "round", "prod"])
    i = rng.randrange(3)
    if kind == "lin":
        c = [F(rng.randint(-2, 2)) for _ in range(3)] + [F(rng.choice([0, 0, 1, -1]), 2)]
        if all(v == 0 for v in c[:3]):
            c[i] = F(1)
        return padd(*[pscale(X[k], c[k]) for k in range(4)]), kind
    if kind == "valley":
        a = F(rng.choice([1, -1, 2]), rng.choice([1, 2]))
        return padd(X[i], pscale(pmul(X[3], X[3]), -a)), kind
    if kind == "round":
        j = (i + 1) % 3
        r = F(1, rng.choice([2, 3, 4]))
        return padd(pmul(X[i], X[i]), pmul(X[j], X[j]), pscale(pmul(X[3], X[3]), -r * r)), kind
    j = (i + 1) % 3
    return pmul(X[i], X[j]), kind


def piece_R(rng):
    kind = rng.choice(["mono", "mono", "lin", "neg"])
    if kind == "mono":
        e = [rng.choice([0, 0, 1]) for _ in range(3)] + [rng.choice([1, 2, 3])]
        if sum(e) > 4:
            e[3] = 1
        return mono(*e, rng.choice([1, 1, 2, F(1, 2), -1])), kind
    if kind == "lin":
        i = rng.randrange(3)
        return pscale(X[i], rng.choice([1, -1])), kind
    i = rng.randrange(3)
    return pscale(pmul(X[i], X[i]), -rng.choice([1, 2])), kind


def random_case(seed):
    rng = random.Random(seed)
    D, kinds = {}, []
    for _ in range(rng.choice([1, 2, 2, 3])):
        p, k = piece_D(rng)
        kinds.append(k)
        D = padd(D, pmul(p, p))
    m = rng.choice([2, 3])
    D = padd(D, mono(0, 0, 0, 2 * m))
    if rng.random() < 0.5:
        D = padd(D, *[mono(*[4 if t == k else 0 for t in range(4)]) for k in range(3)])
    R, rk = {}, []
    for _ in range(rng.choice([1, 2, 2, 3])):
        p, k = piece_R(rng)
        rk.append(k)
        R = padd(R, p)
    if not R:
        R = mono(0, 0, 0, 1)
    return {"seed": seed, "cone": "cube", "D": D, "R": R, "D_pieces": kinds, "R_pieces": rk}


def to_pari_str(p):
    terms = []
    for (i, j, k, l), c in sorted(p.items()):
        terms.append("(%s)*x1^%d*x2^%d*x3^%d*x4^%d" % (c, i, j, k, l))
    return "+".join(terms) if terms else "0"


ORTHANT = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]


def random_orthant_case(seed):
    """A germ on the closed positive orthant of R^4 of the kind PR 73's exact (N1)/(N2) test reads: D has a
    pure even power of every coordinate (so (H) holds), plus positive mixed monomials and sometimes the square
    of a binomial x_i - x_j^k (a zero curve of a face part, which breaks (N1)); R is 1-3 signed monomials."""
    rng = random.Random(10_000 + seed)
    D = {}
    for i in range(4):
        e = [0, 0, 0, 0]
        e[i] = rng.choice([2, 2, 4, 4, 6])
        D = padd(D, mono(*e))
    for _ in range(rng.choice([0, 1, 2])):
        e = [rng.choice([0, 1, 2]) for _ in range(4)]
        if sum(e) >= 2:
            D = padd(D, mono(*e, F(rng.choice([1, 2, 3]))))
    kinds = []
    if rng.random() < 0.5:
        i, j = rng.sample(range(4), 2)
        k = rng.choice([1, 2])
        b = padd(X[i], pscale(mono(*[k if t == j else 0 for t in range(4)]), -rng.choice([1, 2])))
        D = padd(D, pmul(b, b))
        kinds.append("binomial square x%d - c x%d^%d" % (i + 1, j + 1, k))
    R = {}
    for _ in range(rng.choice([1, 2, 3])):
        e = [rng.choice([0, 0, 1, 2]) for _ in range(4)]
        if sum(e) == 0:
            e[rng.randrange(4)] = 1
        R = padd(R, mono(*e, rng.choice([1, 1, 2, -1, F(1, 2)])))
    if not R:
        R = mono(1, 0, 0, 0)
    return {"seed": seed, "cone": "orthant", "D": D, "R": R, "D_pieces": kinds, "R_pieces": []}
