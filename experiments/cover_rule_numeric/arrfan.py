"""Arrangement fans: cut the cone's slice x3 = 1 by the lines l(x1, x2, 1) = 0 of given linear forms,
triangulate each convex cell, return simplicial cones (rays with x3 = 1)."""
from fractions import Fraction as Q


def clip(poly, l):
    """split convex polygon (list of (x,y)) by line a x + b y + c = 0 -> (neg part, pos part)"""
    a, b, c = l
    val = [a * x + b * y + c for x, y in poly]
    pos, neg = [], []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        vp, vq = val[i], val[(i + 1) % n]
        if vp >= 0: pos.append(p)
        if vp <= 0: neg.append(p)
        if (vp > 0 and vq < 0) or (vp < 0 and vq > 0):
            t = vp / (vp - vq)
            x = (p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]))
            pos.append(x); neg.append(x)
    def clean(P):
        out = []
        for p in P:
            if not out or out[-1] != p:
                out.append(p)
        if len(out) > 1 and out[0] == out[-1]:
            out.pop()
        return out if len(out) >= 3 else None
    return clean(neg), clean(pos)


def area2(P):
    return sum(P[i][0] * P[(i + 1) % len(P)][1] - P[(i + 1) % len(P)][0] * P[i][1] for i in range(len(P)))


def cells(polygon, forms):
    cs = [[(Q(x), Q(y)) for x, y in polygon]]
    for f in forms:
        a, b, c = (Q(v) for v in f)
        if a == 0 and b == 0:
            continue
        new = []
        for P in cs:
            n, p = clip(P, (a, b, c))
            for R in (n, p):
                if R and area2(R) != 0:
                    new.append(R)
        cs = new
    return cs


def triangulate(P, start=0):
    P = P[start:] + P[:start]
    return [(P[0], P[i], P[i + 1]) for i in range(1, len(P) - 1)]


def fan(polygon, forms, start=0):
    out = []
    for P in cells(polygon, forms):
        for T in triangulate(P, start % len(P)):
            out.append(tuple((p[0], p[1], Q(1)) for p in T))
    return out
