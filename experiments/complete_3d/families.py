"""Random 3D cornered germs for checking polar_decide.py.

D = (sum of squares of pieces from a menu) + x3^(2m) (+ optional pure powers), so D > 0 on the
cone minus 0 because every cone used here lies in x3 > 0.  The menu is built to produce what makes
straight covers fail: planes and lines of zeros of D's lowest form inside the cone, curved valleys,
round zero cones, curved channels of R.  R is a short signed sum from a second menu.

Polynomials are dicts {(i, j, k): Fraction}.  Standard library only.
"""

from __future__ import annotations

import random
from fractions import Fraction as F

SQUARE = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
KITE = [(2, 0), (0, 1), (-1, 0), (0, -1)]
CONES = {"square": SQUARE, "kite": KITE}


def padd(*ps):
    out = {}
    for p in ps:
        for m, c in p.items():
            out[m] = out.get(m, F(0)) + c
    return {m: c for m, c in out.items() if c != 0}


def pmul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, F(0)) + c1 * c2
    return {m: c for m, c in out.items() if c != 0}


def pscale(p, k):
    return {m: c * k for m, c in p.items() if c * k != 0}


def mono(i, j, k, c=1):
    return {(i, j, k): F(c)}


x1, x2, x3 = mono(1, 0, 0), mono(0, 1, 0), mono(0, 0, 1)


def ppow(p, k):
    out = {(0, 0, 0): F(1)}
    for _ in range(k):
        out = pmul(out, p)
    return out


SMALL = [F(1), F(-1), F(1, 2), F(-1, 2), F(2), F(-2), F(1, 3), F(3, 2)]


def piece_D(rng):
    c = rng.choice(SMALL)
    kind = rng.choice(["lin", "lin", "valley", "valley", "round", "prod", "valley2", "lincurve"])
    if kind == "lin":
        a = [rng.choice([-2, -1, 0, 1, 2]) for _ in range(3)]
        if a[0] == a[1] == 0:
            a[0] = 1
        a[2] = rng.choice([0, 0, a[2]])
        return padd(pscale(x1, a[0]), pscale(x2, a[1]), pscale(x3, a[2])), kind
    if kind == "valley":
        v = rng.choice([x1, x2])
        e = rng.choice([2, 2, 3])
        return padd(v, pscale(ppow(x3, e), -c)), kind
    if kind == "valley2":
        return padd(x2, pscale(pmul(x1, x1), -c)), kind
    if kind == "round":
        cc = rng.choice([F(1, 4), F(1, 2), F(1, 9)])
        return padd(pmul(x1, x1), pmul(x2, x2), pscale(pmul(x3, x3), -cc)), kind
    if kind == "prod":
        return rng.choice([pmul(x1, x2), padd(pmul(x1, x3), pscale(pmul(x2, x2), -1)),
                           padd(pmul(x1, x1), pscale(pmul(x2, x3), -c))]), kind
    # lincurve
    return padd(x1, pscale(x2, rng.choice([1, -1])), pscale(pmul(x3, x3), -c)), kind


def piece_R(rng):
    c = rng.choice(SMALL)
    kind = rng.choice(["mono", "mono", "mono", "negsq", "linprod", "channel"])
    if kind == "mono":
        d = rng.randint(1, 5)
        e = [0, 0, 0]
        for _ in range(d):
            e[rng.randrange(3)] += 1
        return mono(*e, c), kind
    if kind == "negsq":
        p, _ = piece_D(rng)
        return pscale(pmul(p, p), -abs(c)), kind
    if kind == "linprod":
        a = [rng.choice([-1, 0, 1]) for _ in range(3)]
        b = [rng.choice([-1, 0, 1]) for _ in range(3)]
        la = padd(pscale(x1, a[0]), pscale(x2, a[1]), pscale(x3, a[2]))
        lb = padd(pscale(x1, b[0]), pscale(x2, b[1]), pscale(x3, b[2]))
        return pscale(pmul(la, lb), c), kind
    # channel: -(x1 - c x3^2)^2 + x3^k
    v = rng.choice([x1, x2])
    sq = padd(v, pscale(ppow(x3, 2), -c))
    return padd(pscale(pmul(sq, sq), -1), ppow(x3, rng.choice([3, 4, 5]))), kind


def random_case(seed):
    rng = random.Random(seed)
    cone = rng.choice(["square", "kite"])
    kinds = []
    D = {}
    for _ in range(rng.choice([1, 2, 2, 3])):
        p, k = piece_D(rng)
        kinds.append(k)
        D = padd(D, pmul(p, p))
    m = rng.choice([2, 3, 3, 4])
    D = padd(D, ppow(x3, 2 * m))
    if rng.random() < 0.4:
        D = padd(D, ppow(x1, rng.choice([4, 6])), ppow(x2, rng.choice([4, 6])))
    R = {}
    rk = []
    for _ in range(rng.choice([1, 2, 2, 3])):
        p, k = piece_R(rng)
        rk.append(k)
        R = padd(R, p)
    if not R:
        R = mono(0, 0, 1)
    return {"seed": seed, "cone": cone, "D": D, "R": R, "D_pieces": kinds, "R_pieces": rk}


def to_pari_str(p):
    terms = []
    for (i, j, k), c in sorted(p.items()):
        terms.append("(%s)*x1^%d*x2^%d*x3^%d" % (c, i, j, k))
    return "+".join(terms) if terms else "0"


def to_str(p):
    return to_pari_str(p).replace("*x1^0", "").replace("*x2^0", "").replace("*x3^0", "")
