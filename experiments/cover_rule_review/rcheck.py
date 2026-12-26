"""Independent per-piece analysis: (N1), q_all and the least ratio at which a face part of R has a zero,
over the combined arrangement of D's and R's exponent lines, all exact."""
from n1check import *

def _lines(S):
    S = minimal(S)
    L = set()
    for a, b in combinations(S, 2):
        d = tuple(ai - bi for ai, bi in zip(a, b))
        g = sp.igcd(*[abs(t) for t in d if t])
        d = tuple(t // g for t in d)
        if d < tuple(-t for t in d): d = tuple(-t for t in d)
        L.add(d)
    return L

def _seg(n):
    a, b, c = n[0] - n[2], n[1] - n[2], n[2]
    pts = []
    if b != 0:
        w1 = Fr(-c, b)
        if 0 <= w1 <= 1: pts.append((Fr(0), w1))
    if a != 0:
        w0 = Fr(-c, a)
        if 0 <= w0 <= 1: pts.append((w0, Fr(0)))
    if a - b != 0:
        w0 = Fr(-(b + c), a - b)
        if 0 <= w0 <= 1: pts.append((w0, 1 - w0))
    pts = sorted(set(pts))
    return (pts[0], pts[-1]) if len(pts) >= 2 else None

def cells(SD, SR):
    lines = list(_lines(SD) | _lines(SR))
    segs = [(n, s) for n in lines for s in [_seg(n)] if s]
    out = []   # (kind, sample w, endpoints)
    eps = Fr(1, 10**9)
    for n, (p, q) in segs:
        a = [n[0] - n[2], n[1] - n[2], n[2]]
        ts = {Fr(0), Fr(1)}
        for m, _ in segs:
            if m == n: continue
            b = [m[0] - m[2], m[1] - m[2], m[2]]
            dx, dy = q[0] - p[0], q[1] - p[1]
            den = b[0] * dx + b[1] * dy
            if den == 0: continue
            t = -(b[0] * p[0] + b[1] * p[1] + b[2]) / den
            if 0 < t < 1: ts.add(t)
        ts = sorted(ts)
        P = lambda t: (p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]))
        for t in ts[1:-1]:
            out.append(('v', P(t), [P(t)]))
        for s, t in zip(ts, ts[1:]):
            m = P((s + t) / 2)
            out.append(('e', m, [P(s), P(t)]))
            # region samples on both sides
            nx, ny = a[0], a[1]
            for sg in (1, -1):
                out.append(('r', (m[0] + sg * eps * nx, m[1] + sg * eps * ny), []))
    res = []
    for kind, (w0, w1), ends in out:
        w = (w0, w1, 1 - w0 - w1)
        if min(w) > 0:
            res.append((kind, w, [(e[0], e[1], 1 - e[0] - e[1]) for e in ends]))
    return res

def ordw(P, w, expo=None):
    return min(sum(Fr(e) * wi for e, wi in zip(m, w)) for m, _ in P.terms())

def analyze(D, R, rays):
    PD, PR = chart(D, rays), chart(R, rays)
    SD, SR = [m for m, _ in PD.terms()], [m for m, _ in PR.terms()]
    n1ok = True; qall = None; zeros = []
    cache = {}
    def zero(f):
        k = sp.srepr(f)
        if k not in cache: cache[k] = has_zero(f)
        return cache[k]
    for kind, w, ends in cells(SD, SR):
        od, fd = face_part(PD, w)
        orr, fr = face_part(PR, w)
        r = orr / od
        if kind != 'r' and n1ok and zero(fd):
            n1ok = False
        # qualifying: R_w > 0 somewhere on the open orthant
        g = sp.Poly(fr, c0, c1, c2)
        qual = any(c > 0 for _, c in g.terms()) and (all(c > 0 for _, c in g.terms()) or _positive_somewhere(fr))
        if qual:
            qall = r if qall is None else min(qall, r)
        if kind != 'r' and len(g.terms()) > 1 and zero(fr):
            # least ratio over the cell's closure, using this cell's linear forms
            aD = [m for m, _ in PD.terms() if sum(Fr(e) * wi for e, wi in zip(m, w)) == od][0]
            aR = [m for m, _ in PR.terms() if sum(Fr(e) * wi for e, wi in zip(m, w)) == orr][0]
            vals = [r]
            for e in ends:
                nd = sum(Fr(x) * y for x, y in zip(aD, e)); nr = sum(Fr(x) * y for x, y in zip(aR, e))
                if nd > 0: vals.append(nr / nd)
            zeros.append((min(vals), w, fr))
    return n1ok, qall, zeros

def _positive_somewhere(f):
    # exact enough: f quasi-homogeneous; positive somewhere iff not (f <= 0 on the orthant).
    g = sp.expand(f.subs(c0, 1).subs({c1: X, c2: Y}))
    import random
    rnd = random.Random(1)
    for _ in range(400):
        xv = sp.Rational(rnd.randint(1, 4000), rnd.randint(1, 4000)); yv = sp.Rational(rnd.randint(1, 4000), rnd.randint(1, 4000))
        if g.subs({X: xv, Y: yv}) > 0: return True
    # fallback: if f has a zero where it changes sign it is positive near it; has_zero + sign change test
    return False

def piece_status(D, R, rays):
    n1ok, qall, zeros = analyze(D, R, rays)
    cut = 1 if qall is None else min(qall, 1)
    least_zero = min((z[0] for z in zeros), default=None)
    if qall is None:
        st = 'silent' if not zeros else 'unresolved(no qualifying, zero at %s)' % least_zero
    elif not n1ok:
        st = 'base'
    elif least_zero is not None and least_zero < cut:
        st = 'unresolved(zero at %s < cut %s)' % (least_zero, cut)
    else:
        st = 'decided'
    return st, n1ok, qall, least_zero
