"""Newton data, Theorem 3 conditions and Proposition K (any q_all), written for this thread.

Shares no code with gitcalculator/, experiments/ or the earlier discoveries scripts.

Polynomials are dicts {exponent tuple: Fraction}. Weights are primitive positive integer tuples.

* q_all over candidate weights: every ray of the common refinement of the normal fans of N(D), N(R)
  is orthogonal to n-1 independent vectors among {alpha-beta (both in D or both in R)} and the
  coordinate vectors, so for n = 2, 3 the set of positive normalised cross products is a superset of
  the rays (Lemma 4). Pairwise and triple sums are added to reach every face part (needed for (N1),
  (N2)), and a small brute-force grid is added as a safety net.
* Signs of face parts on the open orthant: exact in two variables (real roots of f(z, 1)); in three
  variables certified when all coefficients share a sign, otherwise numeric (log-grid + Nelder-Mead),
  reported as 'numeric'.
* sup R_u / D_u^q: exact critical points in 2D (positive real roots of R'D - q R D'), plus the two
  end limits; numeric in 3D on (x, y, 1) in log coordinates out to e^{+-40}.
"""
import itertools
import math
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 50


# ------------------------------------------------------------------ polynomials
def parse(expr, n, names=None):
    names = names or [f"c{i}" for i in range(n)]
    xs = sp.symbols(names)
    e = sp.expand(sp.sympify(expr, locals={nm: x for nm, x in zip(names, xs)}))
    P = sp.Poly(e, *xs)
    return {tuple(int(a) for a in m): Fr(str(sp.Rational(c))) for m, c in P.terms() if c != 0}


def from_sympy(e, xs):
    P = sp.Poly(sp.expand(e), *xs)
    return {tuple(int(a) for a in m): Fr(str(sp.Rational(c))) for m, c in P.terms() if c != 0}


def to_str(P):
    terms = []
    for m, c in sorted(P.items()):
        mon = "*".join(f"c{i}^{a}" if a > 1 else f"c{i}" for i, a in enumerate(m) if a)
        terms.append(f"{c}" + (f"*{mon}" if mon else ""))
    return " + ".join(terms) if terms else "0"


def sub(P, Q, lam=Fr(1)):
    out = dict(P)
    for m, c in Q.items():
        out[m] = out.get(m, Fr(0)) - lam * c
        if out[m] == 0:
            del out[m]
    return out


def ordw(P, w):
    return min(sum(a * b for a, b in zip(w, m)) for m in P)


def face(P, w):
    dots = [sum(a * b for a, b in zip(w, m)) for m in P]
    o = min(dots)
    return {m: c for (m, c), d in zip(P.items(), dots) if d == o}


def _faces_all(P, ws):
    """[(ordw(P, w), face(P, w)) for w in ws] for integer weights, with one integer matrix product
    (exact: int64, exponents and weights are small)."""
    items = list(P.items())
    M = np.array([m for m, _ in items], dtype=np.int64)
    W = np.array(ws, dtype=np.int64)
    dots = W @ M.T
    mins = dots.min(axis=1)
    out = []
    for k in range(len(ws)):
        sel = np.flatnonzero(dots[k] == mins[k])
        out.append((int(mins[k]), {items[j][0]: items[j][1] for j in sel}))
    return out


def evalf(P, x):
    """mpmath evaluation at a point x (sequence of mpf)."""
    s = mp.mpf(0)
    for m, c in P.items():
        t = mp.mpf(c.numerator) / c.denominator
        for xi, a in zip(x, m):
            if a:
                t *= xi ** a
        s += t
    return s


def np_eval(P, X):
    """numpy evaluation, X shape (n, N)."""
    out = np.zeros(X.shape[1])
    for m, c in P.items():
        t = np.full(X.shape[1], float(c))
        for i, a in enumerate(m):
            if a:
                t = t * X[i] ** a
        out += t
    return out


# ------------------------------------------------------------------ weights
def _prim(v):
    g = 0
    for a in v:
        g = math.gcd(g, abs(a))
    return tuple(a // g for a in v) if g else None


def candidate_weights(D, R, n, grid=6):
    vecs = []
    for P in (D, R):
        ms = list(P)
        for a, b in itertools.combinations(ms, 2):
            vecs.append(tuple(x - y for x, y in zip(a, b)))
    for i in range(n):
        vecs.append(tuple(1 if j == i else 0 for j in range(n)))
    rays = set()
    if n == 2:
        for v in vecs:
            for w in ((v[1], -v[0]), (-v[1], v[0])):
                if all(x > 0 for x in w):
                    rays.add(_prim(w))
    elif n == 3:
        # every pair of difference vectors: its cross product, either sign, when strictly positive
        # (vectorized; the same set of primitive rays as the pairwise loop)
        V = np.array(sorted(set(vecs)), dtype=np.int64)
        for i in range(len(V) - 1):
            A, Bm = V[i], V[i + 1:]
            Wc = np.stack([A[1] * Bm[:, 2] - A[2] * Bm[:, 1],
                           A[2] * Bm[:, 0] - A[0] * Bm[:, 2],
                           A[0] * Bm[:, 1] - A[1] * Bm[:, 0]], axis=1)
            for sgn in (1, -1):
                Ws = sgn * Wc
                Ws = Ws[(Ws > 0).all(axis=1)]
                if len(Ws):
                    g = np.gcd.reduce(Ws, axis=1)
                    rays.update(map(tuple, (Ws // g[:, None]).tolist()))
    else:
        raise ValueError("n = 2 or 3 only")
    rays = sorted(rays)
    allw = set(rays)
    # sums of two rays, made primitive (vectorized; same set as the pairwise loop)
    Rm = np.array(rays, dtype=np.int64).reshape(len(rays), n)
    for i in range(len(rays) - 1):
        S = Rm[i] + Rm[i + 1:]
        g = np.gcd.reduce(S, axis=1)
        allw.update(map(tuple, (S // g[:, None]).tolist()))
    if n == 3 and len(rays) <= 40:
        for a, b, c in itertools.combinations(rays, 3):
            allw.add(_prim(tuple(x + y + z for x, y, z in zip(a, b, c))))
    for w in itertools.product(range(1, grid + 1), repeat=n):
        p = _prim(w)
        allw.add(p)
    return rays, sorted(allw)


# ------------------------------------------------------------------ signs of face parts
def _uni2(fp):
    z = sp.Symbol("z")
    e = sum(sp.Rational(c.numerator, c.denominator) * z ** m[0] for m, c in fp.items())
    return sp.Poly(e, z), z


_SIGN_CACHE = {}
_SUP_CACHE = {}


def _key(fp):
    return tuple(sorted(fp.items()))


def sign_info(fp, n):
    k = (_key(fp), n)
    if k not in _SIGN_CACHE:
        _SIGN_CACHE[k] = _sign_info(fp, n)
    return _SIGN_CACHE[k]


def _sign_info(fp, n):
    """Return (positive_somewhere, zero_inside, method) for a weighted-homogeneous face part on the
    open orthant."""
    cs = list(fp.values())
    if all(c > 0 for c in cs):
        return True, False, "exact"
    if all(c < 0 for c in cs):
        return False, False, "exact"
    if n == 2:
        p, z = _uni2(fp)
        roots = [r for r in sp.real_roots(p) if r > 0]
        rs = sorted(set(roots), key=lambda r: float(r))
        pts = []
        if not rs:
            pts = [sp.Rational(1)]
        else:
            lo = sp.Rational(0)
            for r in rs:
                rv = sp.nsimplify(sp.N(r, 40))
                pts.append((lo + rv) / 2 if lo != 0 else rv / 2)
                lo = rv
            pts.append(lo * 2 + 1)
        pos = any(p.eval(x) > 0 for x in pts)
        return pos, len(rs) > 0, "exact"
    # three variables: numeric on (x, y, 1) in log coordinates
    f = {m: float(c) for m, c in fp.items()}
    norm = {m: abs(c) for m, c in f.items()}

    def val(u):
        x, y = np.exp(u[0]), np.exp(u[1])
        s = sum(c * x ** m[0] * y ** m[1] for m, c in f.items())
        t = sum(c * x ** m[0] * y ** m[1] for m, c in norm.items())
        return s / t
    g = np.linspace(-12, 12, 97)
    U, V = np.meshgrid(g, g)
    X, Y = np.exp(U.ravel()), np.exp(V.ravel())
    S = np.zeros_like(X)
    T = np.zeros_like(X)
    for m, c in f.items():
        mon = X ** m[0] * Y ** m[1]
        S += c * mon
        T += abs(c) * mon
    vals = S / T
    best_max = vals.max()
    inner = (np.abs(U.ravel()) <= 9) & (np.abs(V.ravel()) <= 9)
    best_abs = np.abs(vals[inner]).min()
    for idx in np.argsort(-vals)[:6]:
        r = minimize(lambda u: -val(u), [U.ravel()[idx], V.ravel()[idx]], method="Nelder-Mead",
                     options={"xatol": 1e-12, "fatol": 1e-15, "maxiter": 4000})
        if np.isfinite(r.fun):
            best_max = max(best_max, -r.fun)
    # a zero inside: polish |f|/norm from the grid points where it is smallest, and from every
    # grid sign change (neighbouring points of opposite sign)
    starts = list(np.argsort(np.abs(vals))[:10])
    Vg = vals.reshape(U.shape)
    sc = np.argwhere((np.sign(Vg[:, 1:]) * np.sign(Vg[:, :-1]) < 0))
    starts += [i * U.shape[1] + j for i, j in sc[:: max(1, len(sc) // 10)][:10]]
    for idx in starts:
        r = minimize(lambda u: abs(val(u)), [U.ravel()[idx], V.ravel()[idx]], method="Nelder-Mead",
                     options={"xatol": 1e-14, "fatol": 1e-18, "maxiter": 4000})
        if np.isfinite(r.fun) and np.all(np.abs(r.x) <= 9):   # a zero at a finite interior point
            best_abs = min(best_abs, r.fun)
    pos = best_max > 1e-9
    zero = best_abs < 1e-9 or (pos and vals.min() < -1e-9)
    return pos, bool(zero), "numeric"


# ------------------------------------------------------------------ sup of R_u / D_u^q
def sup_ratio(Ru, Du, q, n):
    k = (_key(Ru), _key(Du), q, n)
    if k not in _SUP_CACHE:
        _SUP_CACHE[k] = _sup_ratio(Ru, Du, q, n)
    return _SUP_CACHE[k]


def _sup_ratio(Ru, Du, q, n):
    """sup over the open orthant of Ru/Du^q, with the point (or 'boundary limit')."""
    qq = sp.Rational(q.numerator, q.denominator)
    if n == 2:
        z = sp.Symbol("z")
        r = sum(sp.Rational(c.numerator, c.denominator) * z ** m[0] for m, c in Ru.items())
        d = sum(sp.Rational(c.numerator, c.denominator) * z ** m[0] for m, c in Du.items())
        num = sp.Poly(sp.expand(sp.diff(r, z) * d - qq * r * sp.diff(d, z)), z)
        cands = []
        if not num.is_zero:
            for root in sp.real_roots(num):
                if root > 0:
                    zv = mp.mpf(str(sp.N(root, 60)))
                    rv = mp.mpf(str(sp.N(r.subs(z, root), 60)))
                    dv = mp.mpf(str(sp.N(d.subs(z, root), 60)))
                    if dv > 0:
                        cands.append((rv / dv ** mp.mpf(qq.p) * 1, ("z", zv)))
                        cands[-1] = (rv / mp.power(dv, mp.mpf(qq.p) / qq.q), ("z", zv))
        else:
            zv = mp.mpf(1)
            dv1 = evalf(Du, [zv, 1])
            if dv1 > 0:
                cands.append((evalf(Ru, [zv, 1]) / mp.power(dv1, mp.mpf(qq.p) / qq.q), ("const", zv)))
        # end limits z -> 0 and z -> oo
        for end in (0, 1):
            pr = sp.Poly(r, z)
            pd = sp.Poly(d, z)
            if end == 0:
                mr = min(m[0] for m in pr.monoms()); cr = pr.coeff_monomial(z ** mr)
                md = min(m[0] for m in pd.monoms()); cd = pd.coeff_monomial(z ** md)
            else:
                mr = pr.degree(); cr = pr.LC(); md = pd.degree(); cd = pd.LC()
            e = mr - qq * md
            if e == 0 and cd > 0:
                cands.append((mp.mpf(str(sp.N(cr, 60))) / mp.power(mp.mpf(str(sp.N(cd, 60))), mp.mpf(qq.p) / qq.q),
                              ("limit", "z->0" if end == 0 else "z->oo")))
            elif (e < 0 and end == 0 and cr > 0) or (e > 0 and end == 1 and cr > 0):
                cands.append((mp.inf, ("limit", "infinite")))
        if not cands:
            return mp.mpf(0), None
        return max(cands, key=lambda t: t[0])
    # n == 3 numeric
    fr = {m: float(c) for m, c in Ru.items()}
    fd = {m: float(c) for m, c in Du.items()}
    qf = float(q)

    def neg(u):
        try:
            x, y = math.exp(min(max(u[0], -60), 60)), math.exp(min(max(u[1], -60), 60))
            dv = sum(c * x ** m[0] * y ** m[1] for m, c in fd.items())
            rv = sum(c * x ** m[0] * y ** m[1] for m, c in fr.items())
            if not dv > 0 or not math.isfinite(dv) or not math.isfinite(rv):
                return 1e300
            v = -rv / dv ** qf
            return v if math.isfinite(v) else 1e300
        except (OverflowError, ZeroDivisionError):
            return 1e300
    g = np.linspace(-40, 40, 161)
    U, V = np.meshgrid(g, g)
    X, Y = np.exp(U.ravel()), np.exp(V.ravel())
    with np.errstate(all="ignore"):
        Dv = np.zeros_like(X); Rv = np.zeros_like(X)
        for m, c in fd.items():
            Dv += c * X ** m[0] * Y ** m[1]
        for m, c in fr.items():
            Rv += c * X ** m[0] * Y ** m[1]
        vals = np.where(Dv > 0, Rv / np.abs(Dv) ** qf, -np.inf)
    vals = np.nan_to_num(vals, nan=-np.inf, posinf=-np.inf)
    best = (-np.inf, None)
    for idx in np.argsort(-vals)[:12]:
        u0 = [U.ravel()[idx], V.ravel()[idx]]
        r = minimize(neg, u0, method="Nelder-Mead", options={"xatol": 1e-13, "fatol": 1e-18, "maxiter": 20000})
        u = np.clip(r.x, -60, 60)
        x, y = mp.e ** mp.mpf(u[0]), mp.e ** mp.mpf(u[1])
        v = evalf(Ru, [x, y, 1]) / mp.power(evalf(Du, [x, y, 1]), mp.mpf(q.numerator) / q.denominator)
        if v > best[0]:
            best = (v, ("xy", float(u[0]), float(u[1])))
    return best


# ------------------------------------------------------------------ Proposition K (any q_all)
def analyse(D, R, n, grid=6):
    """Theorem 3 data and Proposition K for the pair (D, R) in the orthant chart.

    Returns q_all, (N1), (N2) [r < min(q_all,1)], (N2') [r < q_all], B (rho ~ B t^q_all when the
    conditions hold), and for q_all < 1 gamma and C.
    """
    rays, allw = candidate_weights(D, R, n, grid)
    info = []
    methods = set()
    for w, (oD, Dw), (oR, Rw) in zip(allw, _faces_all(D, allw), _faces_all(R, allw)):
        r = Fr(oR, oD)
        pos, zero, meth = sign_info(Rw, n)
        dpos, dzero, dmeth = sign_info(Dw, n)
        methods.update([meth, dmeth])
        dneg = sign_info({m: -c for m, c in Dw.items()}, n)[0]
        info.append(dict(w=w, r=r, Dw=Dw, Rw=Rw, pos=pos, zero=zero, dzero=dzero, dneg=dneg))
    qual = [i for i in info if i["pos"]]
    q = min(i["r"] for i in qual) if qual else None
    N1 = not any(i["dzero"] for i in info)
    lim = min(q, 1) if q is not None else 1
    N2 = not any(i["zero"] for i in info if i["r"] < lim)
    N2p = not any(i["zero"] for i in info if (q is None or i["r"] < q))
    D_conv = all(any(m[i] > 0 and all(m[j] == 0 for j in range(n) if j != i) and c > 0 for m, c in D.items())
                 for i in range(n))
    D_nonneg = not any(i["dneg"] for i in info)
    out = dict(q_all=q, N1=N1, N2=N2, N2p=N2p, D_convenient=D_conv, D_faces_nonneg=D_nonneg, sign_method="exact" if methods == {"exact"} else "numeric",
               rays=len(rays), weights=len(allw))
    if q is None:
        out.update(B=None, verdict="no qualifying weight: Delta = 0, rho = 0 near 0 under (N2')")
        return out
    best = (mp.mpf(0), None, None)
    for i in info:
        if i["r"] == q and i["pos"]:
            v, where = sup_ratio(i["Rw"], i["Dw"], q, n)
            if v > best[0]:
                best = (v, i["w"], where)
    B = best[0]
    out.update(B=B, B_weight=best[1], B_where=best[2])
    # Under (N1) and (N2) B is finite (proof in the write-up); a numeric sup above 1e8 means that a
    # zero was missed by the 3D sign test, so the conditions are reported as failed.
    if B > mp.mpf(10) ** 8:
        out.update(N1=False, N2=False, N2p=False, B_unbounded=True)
    if q < 1:
        qq = mp.mpf(q.numerator) / q.denominator
        out["gamma"] = Fr(1) / (1 - q)
        out["C"] = (1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq))
    return out


def propk_constant(q, B):
    qq = mp.mpf(q.numerator) / q.denominator
    return (1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq))


if __name__ == "__main__":
    # smoke tests against known constants
    tests = [("c0^4 + c1^2", "c0", 2, "C^3 = 27/256"),
             ("c0^4+c1^4", "c0+c1", 2, "C^3 = 27/32"),
             ("c0^6+c1^6", "-c0^2 + c0*c1^2", 2, "1/432"),
             ("c0^6+c1^6+c2^6", "-c0^2 + c0*c1*c2", 3, "1/1728"),
             ("c0^2+c1^2", "c0^3", 2, "q=3/2, B=1"),
             ("c0^4+c1^4+c0*c1", "c0*c1", 2, "q=1, B=1")]
    for d, r, n, known in tests:
        a = analyse(parse(d, n), parse(r, n), n)
        print(d, "|", r, "|", a["q_all"], a["N1"], a["N2"], a["N2p"], mp.nstr(a["B"], 15),
              mp.nstr(a.get("C", mp.mpf(0)), 15), "known:", known)
