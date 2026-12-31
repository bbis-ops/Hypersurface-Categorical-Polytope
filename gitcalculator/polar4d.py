"""Exact law of a cornered germ in 4 variables by the recursion of docs/RESEARCH_COMPLETE_ND.md.

Faces of the cone of dimension <= 3 go to the 3-variable engine (gitcalculator.polar3d) in coordinates of
their span.  The open cone is handled by the recursion of Theorem PC_n where every set it meets is a curve, a
hypersurface or empty:

* the polar set of (F, G) (F = D, G = R for the law; F = l, G = D for the test of (H)) is the zero set of the
  six 2 x 2 minors of [grad F; grad G].  All minors zero: Lemma N, nothing.  Their gcd g gives hypersurface
  components V(g_i); the rest V(minors / g) must be a curve.
* on V(g_i) (dimension 3): Lemma S_n with a linear form l: the relative polar set
  V(g_i, 3 x 3 minors of [grad g_i; grad F; grad l]) must be a curve once the factors on which F vanishes are
  removed (Lemma G and (F2)); Sing V(g_i) = V(g_i, grad g_i) must be a curve or the origin.

Whenever a set that must be a curve cannot be certified as one, the engine raises Undecided (germ4d: no
verdict).  Every curve is computed exactly: a random linear change of coordinates x = A y,
y = (P1, P2, Z1, Z2), two eliminations by resultants down to a plane curve h(P1, P2), and lifts of Z1 and Z2 by
subresultants, accepted only when they are unique over each component of h (checked exactly in
Q(P1)[P2]/(h_i)).  Requires cypari2.
"""

from __future__ import annotations

import itertools

import flint
from cypari2.handle_error import PariError
import math
import os
import random
import time
from fractions import Fraction
from typing import List, Optional, Sequence, Tuple

from . import polar3d as P3
from .realalg import RealAlg
from . import gb4 as GB
from . import gbmod as GM

pari = P3.pari
ty = P3.ty
T, P1, P2, Zv = P3.T, P3.P1, P3.P2, P3.Zv
X1, X2, X3 = P3.X1, P3.X2, P3.X3
X4 = pari('x4 = varhigher("x4"); x4')
Z2 = pari('zz2 = varhigher("zz2"); zz2')
XS = [X1, X2, X3, X4]
WW = pari('ww4 = varhigher("ww4"); ww4')     # above every other variable: polynomials over Q(...)[...]/(h)
lead = P3.lead
ArcData = P3.ArcData
Result = P3.Result
_Retry = P3._Retry


GB_KERNEL = True               # try the Groebner kernel (gb4) before resultants for every curve
GB_MODULAR = True              # when its exact normal forms grow too large, the same projection modulo primes (gbmod)
PS_ROUTE_SECONDS = float(os.environ.get("PS_ROUTE_SECONDS", "90"))   # its time limit per curve (then the other routes)
PS_LOCAL_POLAR_SECONDS = float(os.environ.get("PS_LOCAL_POLAR_SECONDS", "120"))  # the local polar germ (5D, grad G(0) != 0)
PS_ROUTE = True                # curves above SPLIT_DEGREE: the certified power-series route first (ps_route.py; needs Singular; PS_ROUTE_SECONDS per curve, then the other routes)
SPLIT_DEGREE = 40              # curves of higher degree are first split by the components through 0 of a
                               # coordinate projection
SPLIT_DEPTH = 3
ELIMINATION_BUDGET = 3000      # Z1-degree x Z1-degree x total degree of the plane elimination; above it the
                               # projection is tried again, and then the step is UNDECIDED (a cost cap only)


_COST_LOG = None


class Undecided(Exception):
    """A set that the recursion needs as a curve could not be certified as one (no verdict)."""


class HypothesisFails(ValueError):
    """(H) is shown to fail (as polar3d.HypothesisFails)."""


class _Surface(Exception):
    """The polar set is V(e1, e2) with gcd(e1, e2) = 1: pure of dimension 2."""

    def __init__(self, eqs):
        super().__init__("surface")
        self.eqs = eqs


# ---------------------------------------------------------------------------------- cones

def _det(M):
    M = [list(r) for r in M]
    n = len(M)
    det = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            for k in range(c, n):
                M[r][k] -= f * M[c][k]
    return det


def _cross4(a, b, c):
    """The vector n with n . x = det(a, b, c, x)."""
    out = []
    for i in range(4):
        minor = [[v[j] for j in range(4) if j != i] for v in (a, b, c)]
        out.append((-1) ** (i + 3) * _det(minor))
    return out


def _dot(u, v):
    return sum(Fraction(a) * Fraction(b) for a, b in zip(u, v))


def _solve_coords(basis, r):
    """r = sum c_k basis_k exactly (basis: 3 independent vectors in Q^4, r in their span)."""
    # normal equations are not needed: pick 3 coordinates where the basis is independent
    for rows in itertools.combinations(range(4), 3):
        M = [[basis[k][i] for k in range(3)] for i in rows]
        d = _det(M)
        if d != 0:
            sol = []
            for k in range(3):
                Mk = [row[:] for row in M]
                for idx, i in enumerate(rows):
                    Mk[idx][k] = Fraction(r[i])
                sol.append(_det(Mk) / d)
            back = [sum(sol[k] * basis[k][i] for k in range(3)) for i in range(4)]
            if back != [Fraction(x) for x in r]:
                raise ValueError("ray not in the span of the facet")
            return sol
    raise ValueError("degenerate facet basis")


class Cone4:
    """A pointed full-dimensional polyhedral cone in R^4 given by its rays (any order)."""

    def __init__(self, rays):
        self.rays = [tuple(Fraction(c) for c in r) for r in rays]
        if any(len(r) != 4 for r in self.rays):
            raise ValueError("rays need 4 coordinates")
        for i, r in enumerate(self.rays):
            if all(c == 0 for c in r):
                raise ValueError("ray %d is zero" % i)
            for j in range(i):
                u = self.rays[j]
                if all(r[a] * u[b] == r[b] * u[a] for a in range(4) for b in range(4)) and _dot(r, u) > 0:
                    raise ValueError("rays %d and %d are the same ray (positive multiples): list each ray once" % (j, i))
        m = len(self.rays)
        facets = {}
        for i, j, k in itertools.combinations(range(m), 3):
            nu = _cross4(self.rays[i], self.rays[j], self.rays[k])
            if all(c == 0 for c in nu):
                continue
            s = [_dot(nu, r) for r in self.rays]
            if all(v >= 0 for v in s) or all(v <= 0 for v in s):
                if all(v <= 0 for v in s):
                    nu = [-c for c in nu]
                on = frozenset(l for l in range(m) if _dot(nu, self.rays[l]) == 0)
                if on not in facets:
                    facets[on] = nu
        if len(facets) < 4:
            raise ValueError("the rays do not span a pointed 4-dimensional cone")
        self.facets = [(sorted(on), nu) for on, nu in facets.items()]
        self.normals = [nu for _, nu in self.facets]
        c = [sum(nu[i] for nu in self.normals) for i in range(4)]
        if any(_dot(c, r) <= 0 for r in self.rays):
            raise ValueError("the cone is not pointed (no linear form is positive on every ray)")
        for r in self.rays:
            if sum(1 for _, nu in self.facets if _dot(nu, r) == 0) < 3:
                raise ValueError("a listed ray is not an extreme ray of the cone")
        self.positive_form = c

    def facet_frame(self, idx):
        """(basis of the facet's span: 3 rays, the facet's rays in that basis in cyclic order)."""
        on, nu = self.facets[idx]
        rs = [self.rays[l] for l in on]
        basis = None
        for trip in itertools.combinations(rs, 3):
            if any(c != 0 for c in _cross4(*trip)):
                basis = [list(v) for v in trip]
                break
        coords = [_solve_coords(basis, r) for r in rs]
        # cyclic order: section by the cone's positive form, angles around the centroid in the section
        # (in skew coordinates of the section plane, which preserve the cyclic order)
        c4 = self.positive_form
        phi = [sum(c4[i] * basis[k][i] for i in range(4)) for k in range(3)]
        pts = []
        for co in coords:
            val = sum(phi[k] * co[k] for k in range(3))
            pts.append([float(co[k] / val) for k in range(3)])
        m = [sum(p[k] for p in pts) / len(pts) for k in range(3)]
        dif = [[p[k] - m[k] for k in range(3)] for p in pts]
        u = max(dif, key=lambda d: sum(x * x for x in d))
        def crossf(a, b):
            return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        w = max(dif, key=lambda d: sum(x * x for x in crossf(u, d)))
        nrm = crossf(u, w)
        vv = crossf(nrm, u)
        ang = [math.atan2(sum(a * b for a, b in zip(d, vv)), sum(a * b for a, b in zip(d, u))) for d in dif]
        order = sorted(range(len(coords)), key=lambda i: ang[i])
        return basis, [tuple(coords[i]) for i in order]


def facet_polys(F, basis):
    """F restricted to the facet's span, as a polynomial in x1, x2, x3 (the facet coordinates)."""
    sub = [sum((pari(str(basis[k][i])) * (X1, X2, X3)[k] for k in range(3)), pari(0)) for i in range(4)]
    return pari.substvec(F, XS, sub)


def _to_4d(xs3, basis):
    """A facet arc (three series in facet coordinates) as four series in x."""
    return [sum((pari(str(basis[k][i])) * xs3[k] for k in range(3)), pari(0)) for i in range(4)]


# ---------------------------------------------------------------------------------- algebra helpers

def _vars_at_zero(f, vs):
    return pari.substvec(f, vs, [pari(0)] * len(vs))


def _local_part(h, vs):
    """Product of the distinct irreducible factors of h through 0 (a nonzero constant if none)."""
    if h == 0:
        return h
    h = pari.simplify(h)      # a constant left as a polynomial in some variable can crash factor()
    if ty(h) != "t_POL":
        return pari(1)
    fac = pari.factor(h)
    out = pari(1)
    for r in range(int(pari.matsize(fac)[0])):
        g = fac[r, 0]
        if ty(g) == "t_POL" and _vars_at_zero(g, vs) == 0:
            out *= g
    return out


class _ZeroBranch:
    """The half-branch x_b = 0 (the factor x_b of an eliminant), kept exact."""
    K = P3.NF()
    n = 1


_ZERO_BRANCH = _ZeroBranch()


def _common_field(Ks):
    """A real field K containing the given real fields (each NF: Q, or Q(theta) with a chosen real
    embedding), and for each a map (None = no change) sending its series into K, compatibly with the
    embeddings (pari polcompositum: theta_K = beta + k alpha, with alpha, beta the given real roots)."""
    K = P3.NF()
    maps = []
    for Ki in Ks:
        if Ki.is_q():
            maps.append(None)                # rational coefficients lie in every field
            continue
        if K.is_q():
            K = Ki
            maps.append(None)
            continue
        if Ki.mod == K.mod and pari.abs(Ki.theta0 - K.theta0) < pari("1e-30"):
            maps.append(None)
            continue
        best = None
        for R, a, b, k in pari.polcompositum(K.mod, Ki.mod, 1):
            g0 = Ki.theta0 + int(k) * K.theta0
            # |R(g0)| relative to the size of R's terms there (pari reals: no overflow to double)
            val = pari.abs(pari.subst(R, P3.W, g0)) / (1 + pari.subst(pari.Pol([pari.abs(c) for c in pari.Vec(R)], P3.W), P3.W, pari.abs(g0)))
            if best is None or val < best[0]:
                best = (val, R, a, b, g0)
        _, R, a, b, g0 = best
        to_new = (lambda S, a=a: pari.subst(pari.lift(S), P3.W, a))
        maps = [None if (m is None and Kj.is_q()) else _compose(m, to_new) for m, Kj in zip(maps, Ks)]
        maps.append(lambda S, b=b: pari.subst(pari.lift(S), P3.W, b))
        K = P3.NF(R, g0)
    return K, maps


def _compose(m, f):
    """Apply m (None = identity into the previous field), then f (into the new field)."""
    if m is None:
        return f
    return lambda S, m=m, f=f: f(m(S))


# ---------------------------------------------------------------- ball arithmetic: certified nonzero terms

_BALL_PREC = 1200


def _ball_of(c, K, cache):
    """An arb ball containing the real value of the field element c under K's embedding."""
    if c == 0:
        return flint.arb(0)
    if P3.ty(c) == "t_POLMOD":
        c = pari.lift(c)
    if P3.ty(c) != "t_POL":
        q = Fraction(str(c)) if P3.ty(c) != "t_INT" else Fraction(int(c))
        return flint.arb(flint.fmpq(q.numerator, q.denominator))
    key = ("theta", id(K))
    if key not in cache:
        cache.setdefault("keep", []).append(K)
        ra = K.ra()
        m, r = (ra.lo + ra.hi) / 2, (ra.hi - ra.lo) / 2
        cache[key] = flint.arb(flint.fmpq(m.numerator, m.denominator), flint.arb(flint.fmpq(r.numerator, r.denominator)))
    th = cache[key]
    acc = flint.arb(0)
    for cc in reversed(P3._pcoeffs(c, P3.W)):
        acc = acc * th + flint.arb(flint.fmpq(cc.numerator, cc.denominator))
    return acc


def _series_balls(S, K, N, cache):
    """The coefficients of t^0 .. t^(N-1) of a series (exact below its precision) as arb balls."""
    out = []
    for k in range(N):
        out.append(_ball_of(pari.polcoef(S, k, T), K, cache))
    return out


def _certainly_off(tests, xs_balls, N):
    """True when some polynomial (dict exponent -> integer) has a coefficient, below t^N, whose ball
    excludes 0 along the series xs_balls (lists of arb coefficients): it is then exactly nonzero."""
    old = flint.ctx.prec
    flint.ctx.prec = _BALL_PREC
    try:
        xs = [flint.arb_series(b, prec=N) for b in xs_balls]
        pw = [{0: flint.arb_series([1], prec=N)} for _ in xs]
        for g in tests:
            tot = flint.arb_series([0], prec=N)
            for mon, c in g.items():
                term = flint.arb_series([int(c)], prec=N)
                for k, e in enumerate(mon[:len(xs)]):
                    if e:
                        if e not in pw[k]:
                            m = max(d for d in pw[k] if d < e)
                            acc = pw[k][m]
                            for _ in range(e - m):
                                acc = acc * xs[k]
                            pw[k][e] = acc
                        term = term * pw[k][e]
                tot = tot + term
            for c in tot.coeffs()[:N]:
                if not c.contains(0):
                    return True
        return False
    finally:
        flint.ctx.prec = old


_CTX_UV = flint.fmpz_mpoly_ctx.get(("u", "v"), "lex")


def _factors_through_0_uv(hd, U, V):
    """The distinct irreducible factors with no constant term of h(u, v) = sum c u^i v^j (a dict), by flint's
    multivariate factorization (exact, over Z), as pari polynomials in U, V."""
    den = _lcm_den(hd)
    h = _CTX_UV.from_dict({(i, j): int(Fraction(c) * den) for (i, j), c in hd.items()})
    _, fac = h.factor()
    out = []
    for f, _e in fac:
        d = f.to_dict()
        if f.total_degree() >= 1 and d.get((0, 0), 0) == 0:
            out.append(sum((pari(int(c)) * U ** i * V ** j for (i, j), c in d.items()), pari(0)))
    return out


def _factors(h):
    h = pari.simplify(h)
    if ty(h) != "t_POL":
        return []
    fac = pari.factor(h)
    return [fac[r, 0] for r in range(int(pari.matsize(fac)[0])) if ty(fac[r, 0]) == "t_POL"]


def _is_const(f):
    """A nonzero constant (0 is not: its zero set is everything)."""
    if f == 0:
        return False
    return ty(f) != "t_POL" or P3._total_degree(f) == 0


def _deg(f, v):
    return int(pari.poldegree(f, v)) if f != 0 else -1


def _lc(f, v):
    return pari.polcoef(f, _deg(f, v), v)


def _modh(F, h):
    return pari.Mod(F, h)


def _is_zero_mod(F, h):
    return pari.Mod(F, h) == 0


def _subres_coeffs(a, b, k, v):
    return P3._subres(a, b, k, v)


def _unique_root(a, b, v, h, subst=None):
    """The common root in v of a, b over the component V(h) of the plane (P1, P2), as (num, den) with
    v = -num/den, accepted only when the first subresultant S_k not vanishing on V(h) is s_kk (v - z)^k there.
    subst: list of (variable, rational function) substituted into the coefficients first (for Z1)."""
    m = min(_deg(a, v), _deg(b, v))

    def red(c):
        if subst:
            for (var, val) in subst:
                c = pari.subst(c, var, val)
        return c

    for k in range(1, m + 1):
        s = _subres_coeffs(a, b, k, v)
        s = [red(c) for c in s]
        if not _is_zero_mod(s[k], h):
            skk, skm = s[k], s[k - 1]
            for j in range(k - 1):
                lhs = s[j] * (k * skk) ** (k - j)
                rhs = skk * pari.binomial(k, j) * skm ** (k - j)
                if not _is_zero_mod(lhs - rhs, h):
                    raise _Retry("two lifts over one plane component")
            return skm, k * skk
    raise _Retry("no subresultant is nonzero on a component")


def _nonzero_on(F, h):
    """Is F not identically 0 on V(h) (h irreducible)?  Exact: first a cheap certificate (h | F implies
    h(p, .) | F(p, .) at every rational p), then the full reduction."""
    if F == 0:
        return False
    if ty(F) != "t_POL" or _is_const(F):
        return True
    if _deg(h, P2) > 0:
        for p0 in (pari("3/7"), pari("-5/11"), pari("2/13")):
            h0 = pari.subst(h, P1, p0)
            if _deg(h0, P2) > 0 and pari.Mod(pari.subst(F, P1, p0), h0) != 0:
                return True
    return not _is_zero_mod(F, h)


def _common_root(a, b, v, h, subst=None):
    """The common root in v of a and b over the generic point of the component V(h) (h irreducible), exactly,
    by subresultants: no common root when Res_v(a, b) is not 0 on V(h); a unique one, -s10/s11, when the first
    subresultant S_1 = s11 v + s10 is not 0 on V(h) (then the gcd over the function field has degree <= 1);
    _Retry otherwise.  The higher-degree polynomial must keep its degree on V(h), so that subresultants
    specialize."""
    def prep(f):
        if subst:
            for (var, val) in subst:
                f = pari.subst(f, var, val)
        f = pari.simplify(f)
        if ty(f) == "t_RFRAC":
            f = pari.numerator(f)
        return f
    a, b = prep(a), prep(b)
    if a == 0 or b == 0 or _is_zero_mod(a, h) or _is_zero_mod(b, h):
        raise _Retry("an equation vanishes on a component")
    if _deg(a, v) < _deg(b, v):
        a, b = b, a
    if _deg(b, v) <= 0:
        return None
    if _is_zero_mod(_lc(a, v), h):
        raise _Retry("a leading coefficient vanishes on a component")
    if not _is_zero_mod(pari.polresultant(a, b, v), h):
        return None
    sres = P3._subres(a, b, 1, v)
    s10, s11 = sres[0], sres[1]
    if _is_zero_mod(s11, h):
        raise _Retry("two or more common roots over one component")
    return -s10 / s11


# ---------------------------------------------------------------------------------- the engine


def _saturate_positive(gens, Gb, n, pos, seconds=300):
    """Generators of (gens) : (prod_{k in pos} x_k)^infinity, from Singular, each certified to lie in the
    saturation: x^N s reduces to 0 modulo the Groebner basis Gb of (gens) for some N <= 40.  Every arc of the
    open cone has x_k > 0 for k in pos, so it lies on V(saturation) whenever it lies on V(gens); the branches
    dropped are inside coordinate hyperplanes that do not meet the open cone.  None when Singular does not
    finish or a generator is not certified."""
    from . import ps_candidates as PC
    from . import ps_route as PR
    xs = ["x%d" % (k + 1) for k in range(n)]
    prod = "*".join(xs[k] for k in sorted(pos))
    sc = ('LIB "elim.lib"; ring r0=0,(%s),dp; ideal I=%s; def SS=sat(I, %s); ideal S; '
          'if(typeof(SS)=="list"){ S=SS[1]; } else { S=SS; } S=simplify(S,2); int i; poly q; '
          'for(i=1;i<=size(S);i++){ q=S[i]; while(q!=0){ print("T "+string(leadexp(q))+" "+string(leadcoef(q))); '
          'q=q-lead(q); } print("@"); }') % (",".join(xs), PR._gens_singular(gens), prod)
    try:
        out = PC.run_singular(sc, seconds)
    except Exception:
        return None
    S, cur = [], {}
    for line in out.splitlines():
        line = line.strip()
        if line.startswith("T "):
            _, e, c = line.split(" ", 2)
            cur[tuple(int(v) for v in e.split(","))[:n]] = Fraction(c)
        elif line == "@":
            if cur:
                S.append(cur)
            cur = {}
    if not S:
        return None
    ctx = Gb[0].context()
    nv = ctx.nvars()
    mono = ctx.from_dict({tuple(1 if k in pos else 0 for k in range(n)) + (0,) * (nv - n): 1})
    for sd in S:
        den = 1
        for c in sd.values():
            den = den * c.denominator // math.gcd(den, c.denominator)
        f = ctx.from_dict({tuple(e) + (0,) * (nv - n): int(c * den) for e, c in sd.items()})
        for _ in range(41):
            if f.is_zero() or f.reduction_primitive_part(Gb).is_zero():
                break
            f = f * mono
        else:
            return None
    return S


def saturate_staged(gens, Gb, n, pos, seconds=300, stage=60):
    """(gens) saturated by the coordinates in pos: first by all of them at once (within ``stage`` seconds),
    else one coordinate at a time (each within ``stage`` seconds, a stage that does not finish is skipped),
    each generator certified as in _saturate_positive against the product of the coordinates used so far.
    Any partial saturation is sound in the same way (every arc of the open cone has those coordinates > 0),
    so the result is the most that finished; None when nothing did.  5D seed 7: by all five at once 403 s,
    by x5 alone 1.4 s."""
    t0 = time.time()
    S = _saturate_positive(gens, Gb, n, pos, seconds=min(stage, seconds))
    if S is not None:
        return S
    cur, used = None, set()
    for k in sorted(pos):
        left = seconds - (time.time() - t0)
        if left < 5:
            break
        S = _saturate_positive(cur if cur is not None else gens, Gb, n, used | {k}, seconds=min(stage, left))
        if S is not None:
            cur, used = S, used | {k}
    return cur


def divide_monomial_factors(Gb, n, pos, ring, rounds: int = 3):
    """A partial saturation of (Gb) by the coordinates x_k, k in pos: every basis element x^c h with x^c a
    monomial in those coordinates is replaced by h (h is in (Gb) : (prod x_k)^infinity), the basis is
    recomputed, and so on while some element has such a factor (at most `rounds` times), stopping once the
    dimension is <= 1.  Returns Gb itself when no element has such a factor or a basis fails.  The result
    lies between (Gb) and its saturation, so its zero set contains every point of V(Gb) with those
    coordinates nonzero (5D seed 6: 4 of the 117 elements have a factor x4 or x5, and dividing it out drops
    the dimension from 2 to 1 in one round, 426 s, where Singular's sat did not finish in 20 minutes)."""
    cur = Gb
    for _ in range(rounds):
        ctx = cur[0].context()
        nv = ctx.nvars()
        ps, changed = [], False
        for i in range(len(cur)):
            g = cur[i]
            d = g.to_dict()
            c = [min(m[k] for m in d) if k in pos else 0 for k in range(nv)]
            if any(c):
                changed = True
                ps.append(ctx.from_dict({tuple(a - b for a, b in zip(m, c)): v for m, v in d.items()}))
            else:
                ps.append(g)
        if not changed:
            break
        try:
            cur = ring.basis(ps)
        except GB.GBFail:
            return Gb
        if ring.dimension(cur) <= 1:
            break
    return cur


def saturated_basis(gens, Gb, n, rays, ring, seconds=300):
    """A Groebner basis (ring.basis) of (gens) : (prod x_k)^infinity over the coordinates x_k that are >= 0 on
    every ray and > 0 on some ray, each generator certified by _saturate_positive; None when there is no such
    coordinate or the saturation is not certified within the time given."""
    import math as _m
    pos = {k for k in range(n) if all(r[k] >= 0 for r in rays) and any(r[k] > 0 for r in rays)}
    if not pos:
        return None
    Gc = divide_monomial_factors(Gb, n, pos, ring)
    if Gc is not Gb:
        if ring.dimension(Gc) <= 1:
            return Gc
        Gb = Gc
        gens = [{tuple(m[:n]): Fraction(int(c)) for m, c in g.to_dict().items()} for g in Gb]
    S = saturate_staged(gens, Gb, n, pos, seconds=seconds)
    if S is None:
        return None
    ctx = Gb[0].context()
    nv = ctx.nvars()
    ps = []
    for sd in S:
        den = 1
        for c in sd.values():
            den = den * c.denominator // _m.gcd(den, c.denominator)
        ps.append(ctx.from_dict({tuple(e) + (0,) * (nv - n): int(c * den) for e, c in sd.items()}))
    try:
        return ring.basis(ps)
    except GB.GBFail:
        return None


def ps_route_arcs(label, Gb, n, xs, normals, F, G, N0, rays=None):
    """The arcs of the certified power-series route (ps_route.certified_branches) for the curve V(Gb) in n
    variables xs (flint polynomials whose extra variables, if any, do not occur), as ArcData; None when
    the route is not available or certifies nothing.  With the cone's rays, the coordinates positive on
    the open cone are first saturated away (_saturate_positive), which drops only branches that no arc of
    the open cone follows."""
    from . import ps_route as PR
    if not PR.available():
        return None
    gens = []
    for g in Gb:
        d = {}
        for m, c in g.to_dict().items():
            if any(m[n:]):
                return None
            d[tuple(m[:n])] = Fraction(int(c))
        gens.append(d)
    if rays is not None:
        pos = {k for k in range(n) if all(r[k] >= 0 for r in rays) and any(r[k] > 0 for r in rays)}
        if pos:
            S = saturate_staged(gens, Gb, n, pos, seconds=min(300, PS_ROUTE_SECONDS))
            if S is not None:
                gens = S
    res = PR.certified_branches_within(gens, n, PS_ROUTE_SECONDS)
    if res is None:
        return None
    out = []
    for h in res.halves:
        arc = _ps_arc(label + " (power series)", h, n, xs, normals, F, G, N0, gens=gens)
        if arc is not None:
            out.append(arc)
    return out


def pari_to_dict(f, xs) -> dict:
    """A polynomial in xs (PARI) as {exponent tuple: Fraction}."""
    out = {}

    def rec(q, k, exps):
        if k == len(xs):
            q = pari.simplify(q)
            if q != 0:
                out[tuple(exps)] = P3._frac(q)
            return
        q = pari.simplify(q)
        if P3.ty(q) != "t_POL" or pari.poldegree(q, xs[k]) <= 0:
            rec(q if P3.ty(q) != "t_POL" else pari.polcoef(q, 0, xs[k]), k + 1, exps + [0])
            return
        for e in range(int(pari.poldegree(q, xs[k])) + 1):
            c = pari.polcoef(q, e, xs[k])
            if c != 0:
                rec(c, k + 1, exps + [e])

    rec(f, 0, [])
    return out


def _strip_monomial(f: dict, ks) -> dict:
    """f divided by the largest monomial in the variables ks that divides it."""
    if not f:
        return f
    low = [min(e[k] for e in f) if k in ks else 0 for k in range(len(next(iter(f))))]
    return {tuple(e[k] - low[k] for k in range(len(e))): c for e, c in f.items()}


def ps_route_local_polar(label, F, G, n, xs, normals, N0, rays=None):
    """The polar arcs near 0 through the power-series route, for a column j of grad G that is a unit at 0, or a
    monomial c x^m in coordinates that are positive on the open cone.

    Every arc of Gamma in the open cone lies in the polar set, so the minors F_i G_j - F_j G_i vanish along it;
    near 0 a unit G_j is nonzero, and along an arc of the open cone x^m is nonzero, so the minors (divided by
    their largest monomial factor in those coordinates) vanish along it too; with a unit G_j these n - 1
    minors generate the ideal of all minors at 0 (Pluecker).  These n - 1 equations g are taken as they are: step 1 certifies
    that their germ at 0 is a curve (a finite local multiplicity), steps 2 to 4 give all its branches, and the
    arcs of V(g) that are not polar only give valid lower bounds in the open cone (superset principle).  The
    global polar set may have larger components (where grad G = 0, or away from 0): they do not matter
    here.  None when no column qualifies or the route certifies nothing."""
    from . import ps_route as PR
    if not PR.available():
        return None
    gF = [pari.deriv(F, v) for v in xs]
    gG = [pari.deriv(G, v) for v in xs]
    dF = [pari_to_dict(g, xs) for g in gF]
    dG = [pari_to_dict(g, xs) for g in gG]
    pos = set()
    if rays is not None:
        pos = {k for k in range(n) if all(r[k] >= 0 for r in rays) and any(r[k] > 0 for r in rays)}
    cols = []
    for j in range(n):
        if dG[j].get((0,) * n):
            cols.append((0, j, set()))          # a unit at 0: nonzero near 0
            continue
        if len(dG[j]) != 1:
            continue
        (m, c), = dG[j].items()
        ks = {k for k in range(n) if m[k]}
        if not ks <= pos:
            continue
        cols.append((sum(m), j, ks))
    t_start = time.time()           # one budget for all columns: the critical set still has to run after
    for _, j, ks in sorted(cols):
        eqs = []
        for i in range(n):
            if i == j:
                continue
            f = pari_to_dict(gF[i] * gG[j] - gF[j] * gG[i], xs)
            eqs.append(_strip_monomial(f, ks))
        if any(not f for f in eqs):
            continue
        left = PS_LOCAL_POLAR_SECONDS - (time.time() - t_start)
        if left < 5:
            break
        res = PR.certified_branches_within(eqs, n, left)
        if res is None:
            continue
        out = []
        for h in res.halves:
            arc = _ps_arc(label + " (power series, polar germ, column %d)" % (j + 1), h, n, xs, normals, F, G, N0)
            if arc is not None:
                out.append(arc)
        return out
    return None


def _ps_arc(label, h, n, xs, normals, F, G, N0, gens=None):
    """One certified real half-branch (ps_route.RealHalfBranch) as an arc of the open cone; None when it
    leaves the open cone, or F <= 0 along it (then, by (H), it is not an arc of the cone's Gamma), or, with
    ``gens`` (generators of the ideal whose curve the route was asked for), when some generator has an exactly
    nonzero coefficient along it: the route certifies branches of V(g) for n - 1 equations g in that ideal,
    and such a branch is not on V(gens), so no arc of Gamma follows it.  Without that test a branch of V(g)
    inside a coordinate hyperplane (5D seed 7) never shows a facet normal's leading term."""
    Kf = h.field
    if Kf.d == 1:
        K = P3.NF()

        def el(x):
            return pari(str(x[0]))
    else:
        mod = list(Kf.mod)
        M = sum((pari(str(c)) * P3.W ** i for i, c in enumerate(mod)), pari(0))
        ra = RealAlg(mod, h.root.lo, h.root.hi)
        while ra.hi - ra.lo > Fraction(1, 2 ** 1000):     # theta0 (300 digits) is read off the interval
            ra.refine(64)
        K = P3.NF(M, P3._to_real((ra.lo + ra.hi) / 2), ra)

        def el(x):
            return pari.Mod(sum((pari(str(c)) * P3.W ** i for i, c in enumerate(x)), pari(0)), M)
    N = max(N0, 2 * h.L + 8)
    pg = None
    if gens is not None:
        def mono(m):
            r = pari(1)
            for k, e in enumerate(m):
                if e:
                    r = r * xs[k] ** e
            return r
        pg = [sum((pari(str(c)) * mono(m) for m, c in g.items()), pari(0)) for g in gens]
    for _ in range(9):
        S = h.series(N)
        x = [sum((el(c) * T ** k for k, c in enumerate(S[b]) if any(c)), pari(0)) + pari("O(t^%d)" % N)
             for b in range(n)]
        if pg is not None and any(lead(pari.substvec(q, xs, x), K) is not None for q in pg):
            return None                  # not on V(gens): not a polar arc
        inside, redo = True, False
        why = None
        for nu in normals:
            Lf = sum((pari(str(nu[k])) * xs[k] for k in range(n)), pari(0))
            ll = lead(pari.substvec(Lf, xs, x), K)
            if ll is None:
                redo, why = True, "facet normal %s" % (list(nu),)
                break
            if K.sign(ll[1]) <= 0:
                inside = False
                break
        if redo:
            N *= 2
            continue
        if not inside:
            return None
        ld = lead(pari.substvec(F, xs, x), K)
        if ld is None:
            N, why = N * 2, "D"
            continue
        if K.sign(ld[1]) <= 0:
            return None
        lr = lead(pari.substvec(G, xs, x), K)
        if lr is None:
            N, why = N * 2, "R"
            continue
        return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, h.L, h.label + "; " + label, x=x)
    raise Undecided("%s: series precision cap (%s vanishes to order %d along %s)" % (label, why, N, h.label[:60]))

class Germ4:
    def __init__(self, D, R, rays, seed=12345):
        self.D = pari(D) if isinstance(D, str) else D
        self.R = pari(R) if isinstance(R, str) else R
        self.cone = Cone4(rays)
        self.rays = self.cone.rays
        self.seed = seed
        self.rng = random.Random(seed)
        self.notes = []
        self._budget = 400          # how many branches the splitting of reducible equations may open

    # -- faces ------------------------------------------------------------------------
    def facet_results(self, F=None, G=None):
        """The 3-variable engine's arcs on every closed facet (rays and 2-faces included)."""
        F = self.D if F is None else F
        G = self.R if G is None else G
        out = []
        for idx in range(len(self.cone.facets)):
            basis, rays3 = self.cone.facet_frame(idx)
            g3 = P3.Germ(facet_polys(F, basis), facet_polys(G, basis), list(rays3), seed=self.seed)
            arcs = g3.ray_arcs() + g3.facet_arcs() + g3.interior_arcs()
            for a in arcs:
                a.face = "facet%d/%s" % (idx, a.face)
                if a.x is not None:
                    a.x = _to_4d(a.x, basis)
            out.extend(arcs)
        return out

    # -- the open cone ----------------------------------------------------------------
    def interior_arcs(self, F=None, G=None, N0=16):
        F = self.D if F is None else F
        G = self.R if G is None else G
        gF = [pari.deriv(F, v) for v in XS]
        gG = [pari.deriv(G, v) for v in XS]
        minors = [gF[i] * gG[j] - gF[j] * gG[i] for i, j in itertools.combinations(range(4), 2)]
        if all(m == 0 for m in minors):
            self.notes.append("interior: all minors vanish (Lemma N)")
            return []
        g = pari(0)
        for m in minors:
            g = pari.gcd(g, m)
        out = []
        if _is_const(g):
            out += self._polar_part("polar curve", minors, gF, F, G, N0)
            return out
        rest = [pari.simplify(m / g) for m in minors]
        out += self._polar_part("polar curve (hypersurfaces removed)", rest, gF, F, G, N0)
        for gi in _factors(g):
            if _vars_at_zero(gi, XS) != 0:
                continue
            if P3._divides(gi, F):
                continue          # F = 0 on V(g_i): (F2)
            gg = [pari.deriv(gi, v) for v in XS]
            if P3._total_degree(gi) > 1:
                out += self.curve_arcs("polar hypersurface: singular locus", [gi] + gg, F, G, N0, allow_point=True)
            out += self.level_arcs(gi, gg, gF, F, G, N0)
        return out

    def _polar_part(self, label, eqs, gF, F, G, N0):
        return self.curve_arcs(label, eqs, F, G, N0, polar=gF)

    def surface_arcs(self, e1, e2, gF, F, G, N0):
        """Lemma S_n on a polar set of dimension 2 contained in W = V(e1, e2) (gcd 1, so pure of dimension 2),
        one piece V(f1, f2) at a time for f1 | e1, f2 | e2 irreducible through 0 (each piece is a union of
        components of W, and Lemma S_n holds on each polar component by itself)."""
        out = []
        for f1 in _factors(_local_part(e1, XS)):
            if _vars_at_zero(f1, XS) != 0:
                continue
            for f2 in _factors(_local_part(e2, XS)):
                if _vars_at_zero(f2, XS) != 0:
                    continue
                out += self._surface_piece(f1, f2, gF, F, G, N0)
        return out

    def _polar_points_off_l0(self, eqs, F, G, N0):
        from . import gbn as GBN
        R5 = GBN.Ring(5)
        Tt = pari('tt4 = varhigher("tt4"); tt4')
        ell = [sum(nu[i] for nu in self.cone.normals) for i in range(4)]
        lx = sum((pari(str(ell[i])) * XS[i] for i in range(4)), pari(0))
        X5 = XS + [Tt]
        Gb = R5.basis([R5.from_pari(e, pari, X5) for e in eqs] + [R5.from_pari(Tt * lx - 1, pari, X5)])
        dim = R5.dimension(Gb)
        if dim <= 0:
            return []
        if dim >= 2:
            raise Undecided("polar surface piece: its polar points off l = 0 have dimension %d" % dim)
        tl = R5.from_pari(Tt * lx - 1, pari, X5)
        ball = [{m[:4]: int(c) for m, c in R5.from_pari(e, pari, X5).to_dict().items()} for e in eqs]
        return local_arcs_ring(self, Gb, R5, 4, XS, F, G, N0, "polar surface piece: polar points",
                               lambda extra: R5.dimension(R5.basis(list(Gb) + list(extra) + [tl])) <= 0, ball)

    def _surface_piece(self, e1, e2, gF, F, G, N0):
        """Lemma S_n on a polar set of dimension 2, W = V(e1, e2) (complete intersection, so pure of dimension
        2 and every component polar): level curves V(e1, e2, det[grad e1; grad e2; grad F; l]) for the first l
        that gives a curve, and Sing W within V(e1, e2, 2 x 2 minors of [grad e1; grad e2])."""
        red = _reduce_linear([_local_part(e1, XS), _local_part(e2, XS)])
        if any(_is_const(e) for e in red):
            return []
        red = [e for e in red if e != 0]
        if len(red) != 2:
            raise Undecided("polar surface: equations dependent after reduction")
        e1, e2 = red
        if not _is_const(pari.gcd(e1, e2)):
            raise Undecided("polar surface: equations share a factor")
        if not _meets_cone_interior_possible(e1, e2, self.cone):
            return []
        g1 = [pari.deriv(e1, v) for v in XS]
        g2 = [pari.deriv(e2, v) for v in XS]
        sing = [g1[i] * g2[j] - g1[j] * g2[i] for i, j in itertools.combinations(range(4), 2)]
        out = self.curve_arcs("polar surface: singular locus", [e1, e2] + sing, F, G, N0, allow_point=True)
        # a piece on which some 2 x 2 minor of [grad F; grad G] does not vanish identically is not polar: its
        # polar points lie in V(e1, e2, minors), of dimension <= 1 when no component of the piece is polar
        gG = [pari.deriv(G, v) for v in XS]
        mins = [gF[i] * gG[j] - gF[j] * gG[i] for i, j in itertools.combinations(range(4), 2)]
        mins = [m for m in mins if m != 0]
        try:
            Gp = GB.basis([GB.from_pari(e, pari, XS) for e in (e1, e2)])
            off = [m for m in mins if not any(GB.in_ideal(GB.from_pari(m, pari, XS) ** k, Gp) for k in (1, 2))]
            if off:
                G3 = GB.basis(list(Gp) + [GB.from_pari(m, pari, XS) for m in mins])
                if GB.dimension(G3) <= 1:
                    return out + self.curve_arcs("polar surface piece: polar points", [e1, e2] + mins, F, G, N0,
                                                 allow_point=True)
                # complex components inside {l = 0} (l > 0 on the cone minus 0) can keep the dimension at 2;
                # with t l(x) = 1 they are removed, and what is left near the cone is a curve or nothing
                return out + self._polar_points_off_l0([e1, e2] + mins, F, G, N0)
        except GB.GBFail:
            pass
        last = None
        for ell in self._ells():
            det = _det4([g1, g2, gF, [pari(c) for c in ell]])
            if det == 0:
                continue
            det = self._drop_factors_of(det, F)
            try:
                return out + self.curve_arcs("polar surface: level curves (l = %s)" % ell, [e1, e2, det], F, G, N0)
            except Undecided as e:
                last = e
        raise Undecided("the level sets on a polar surface were not cut to a curve: %s" % last)

    def _ells(self):
        ells = [[1 if k == j else 0 for k in range(4)] for j in range(4)]
        rng = random.Random(self.seed + 17)
        ells += [[rng.randint(-3, 3) for _ in range(4)] for _ in range(6)]
        return [e for e in ells if any(c != 0 for c in e)]

    @staticmethod
    def _drop_factors_of(e, F):
        """Remove from e the irreducible factors dividing F: there F = 0, and F > 0 on the cone minus 0, so
        such a factor's zero set meets the cone only at 0 and carries nothing."""
        out = pari(1)
        for f in _factors(e):
            if not P3._divides(f, F):
                out *= f
        return out

    def level_arcs(self, gi, gg, gF, F, G, N0):
        """Lemma S_n on V(g_i): the relative polar curve of (F, l) for the first l that gives a curve."""
        last = None
        for ell in self._ells():
            rows = [gg, gF, [pari(c) for c in ell]]
            mins = []
            for cols in itertools.combinations(range(4), 3):
                M = [[rows[r][c] for c in cols] for r in range(3)]
                mins.append(P3._det3(M))
            eqs = [gi] + [self._prune(m, gi, F) for m in mins]
            try:
                return self.curve_arcs("polar hypersurface: level curves (l = %s)" % ell, eqs, F, G, N0)
            except Undecided as e:
                last = e
        raise Undecided("the level sets on a polar hypersurface were not cut to a curve: %s" % last)

    def _prune(self, e, gi, F):
        """Drop the factors f of e with F = 0 on V(g_i, f) (they carry nothing near 0, by (F2)).
        Sufficient test: f divides a pseudo-remainder of F by g_i in a variable where g_i's leading
        coefficient is a nonzero constant."""
        if e == 0:
            return e
        rems = []
        for v in XS:
            if _deg(gi, v) > 0 and _is_const(_lc(gi, v)):
                rems.append(_pseudo_rem(F, gi, v))
        out = pari(1)
        for f in _factors(e):
            if any(r == 0 or P3._divides(f, r) for r in rems) or P3._divides(f, F):
                continue
            out *= f
        return out

    # -- curves in C^4 ----------------------------------------------------------------
    def curve_arcs(self, label, eqs, F, G, N0, allow_point=False, surface_ok=False, polar=None, depth=0):
        """The arcs into the open cone of the curve V(eqs) (near 0).  polar = grad F when V(eqs) is the polar
        set of (F, G): then surface components found on the way go to the surface step (Lemma S_n)."""
        eqs = [e for e in eqs if e != 0]
        if not eqs:
            raise Undecided("%s: no equations" % label)
        eqs = [_local_part(e, XS) for e in eqs]
        if any(_is_const(e) for e in eqs):
            return []
        eqs = _reduce_linear(eqs)
        if any(_is_const(e) for e in eqs):
            return []
        eqs = [e for e in eqs if e != 0]
        if any(not _meets_cone_interior_possible(e, e, self.cone) for e in eqs):
            return []          # inside a hyperplane that meets the cone only at 0
        uniq = {}
        for e in eqs:
            uniq[str(e)] = e
        eqs = sorted(uniq.values(), key=P3._total_degree)
        kept = []
        for e in eqs:
            if not any(P3._divides(k, e) for k in kept):
                kept.append(e)
        eqs = kept
        # split on a reducible equation: V(f g, rest) = V(f, rest) u V(g, rest), exactly
        if self._budget > 0:
            red = [(len(_factors(e)), idx) for idx, e in enumerate(eqs)]
            nf, idx = max(red)
            if nf >= 2:
                self._budget -= nf
                out = []
                rest = eqs[:idx] + eqs[idx + 1:]
                for f in _factors(eqs[idx]):
                    out += self.curve_arcs(label, [f] + rest, F, G, N0, allow_point=allow_point,
                                           surface_ok=surface_ok, polar=polar, depth=depth)
                return out
        if len(eqs) == 2 and polar is not None:
            return self.surface_arcs(eqs[0], eqs[1], polar, F, G, N0)
        if len(eqs) < 3:
            raise Undecided("%s: fewer than three independent equations (not a curve)" % label)
        if GB_KERNEL:
            try:
                res = self._curve_gb(label, eqs, F, G, N0)
                if res is not None:
                    return res
            except (GB.GBFail, _Retry) as e:
                self.notes.append("%s: Groebner kernel gave up (%s); resultants instead" % (label, e))
        triples = list(itertools.combinations(range(len(eqs)), 3))
        triples.sort(key=lambda t: sum(P3._total_degree(eqs[i]) for i in t))
        last = None
        attempts = [("triple", t) for t in triples[:6] for _ in range(3)] + [("random", None)] * 8
        too_large = 0
        for kind, t in attempts:
            try:
                return self._curve_once(label, eqs, t, F, G, N0, polar=polar, depth=depth)
            except _Retry as e:
                last = e
                if "too large" in str(e):
                    too_large += 1
                    if too_large >= 4:
                        break          # a cost cap, four times: other projections will not be smaller
        raise Undecided("%s: not certified as a curve (%s)" % (label, last))

    def _curve_gb(self, label, eqs, F, G, N0, tries=3):
        """The curve V(eqs) by the Groebner kernel (gitcalculator/gb4.py), or None when V(eqs) is not of
        dimension <= 1 (the caller then goes on with resultants and the surface steps)."""
        Gb = GB.basis([GB.from_pari(e, pari, XS) for e in eqs])
        return self._curve_gb_basis(label, Gb, F, G, N0, tries=tries, depth=0)

    def _curve_gb_basis(self, label, Gb, F, G, N0, tries=3, depth=0):
        dim = GB.dimension(Gb)
        if dim <= 0:
            return []            # finitely many points: near 0 at most the origin, which is no arc
        if dim >= 2:
            return None
        delta = GB.curve_degree(Gb)
        last = None
        if delta > SPLIT_DEGREE and PS_ROUTE:
            arcs = self._ps_route(label, Gb, F, G, N0)
            if arcs is not None:
                return arcs
        if delta > SPLIT_DEGREE:
            try:
                return self._curve_local(label, Gb, F, G, N0, delta)
            except (GB.GBFail, _Retry) as e:
                last = e
        rng = random.Random(self.seed + 991 + depth)
        for _ in range(tries):
            while True:
                M = [[rng.randint(-3, 3) for _ in range(4)] for _ in range(4)]
                if _det([[Fraction(c) for c in row] for row in M]) != 0:
                    break
            try:
                return self._curve_gb_once(label, Gb, M, F, G, N0)
            except (GB.GBFail, _Retry) as e:
                last = e
                if not GB_MODULAR or not isinstance(e, GB.GBFail) or not any(
                        w in str(e) for w in ("over its limits", "too large", "did not converge")):
                    continue
            # the exact normal forms grew too large: the same projection with modular normal forms
            try:
                return self._curve_gb_once(label, Gb, M, F, G, N0, modular=True)
            except (GB.GBFail, _Retry) as e:
                last = e
        if delta <= SPLIT_DEGREE:
            try:
                return self._curve_local(label, Gb, F, G, N0, delta)
            except (GB.GBFail, _Retry) as e:
                last = e
        raise _Retry("Groebner kernel: %s" % last)

    def _ps_route(self, label, Gb, F, G, N0):
        """Every real half-branch at 0 of a curve germ V(g) containing V(Gb), with step 4's proof that none is
        missing (gitcalculator/ps_route.py); None when that route is not available or certifies nothing.
        Arcs of V(g) off V(Gb) are arcs of R^4 all the same: in the open cone they only give valid lower
        bounds (superset principle), so the best offer over the list is the law's."""
        return ps_route_arcs(label, Gb, 4, XS, self.cone.normals, F, G, N0, rays=self.cone.rays)

    def _curve_local(self, label, Gb, F, G, N0, delta):
        """The arcs at 0 of the curve V(Gb) from coordinate eliminants only, with no lift relations.

        Take a coordinate x_a that vanishes identically on no arc of V(I) through 0 (V(I + (x_a)) is finite),
        and for each other coordinate x_b an eliminant h_b(x_a, x_b) in I (certified: normal form 0).  Along
        an arc of V(I) through 0, x_a = sigma tau^L and x_b is a real Puiseux root of h_b(x_a, X) = 0 going
        to 0, i.e. one of the half-branches at 0 of the plane curve h_b with first coordinate of sign sigma.
        So every arc of V(I) through 0 is among the combinations (one half-branch per b, one sigma), each
        made into four series in a common parameter tau over a common real field.  Combinations that are
        not arcs of V(I) are arcs of R^4 all the same: inside the open cone they only give valid lower
        bounds (superset principle), outside it they are dropped.  Nothing here needs the global lift of the
        curve, whose degree is what makes the other routes slow."""
        last = None
        for a in range(4):
            try:
                if GB.dimension(GB.basis(list(Gb) + [GB.X[a]])) > 0:
                    continue
            except GB.GBFail as e:
                last = e
                continue
            others = [b for b in range(4) if b != a]
            hs = []
            try:
                for b in others:
                    rest = [k for k in range(4) if k not in (a, b)]
                    M = [[1 if j == k else 0 for j in range(4)] for k in [a, b] + rest]
                    P = GB.Projection(Gb, M)
                    try:
                        hd = GB.eliminant(P, dmax=min(delta, 80))
                    except GB.GBFail:
                        if not GB_MODULAR:
                            raise
                        hd = GM.eliminant(GM.ModProjection([g.to_dict() for g in Gb], M, 4),
                                          dmax=min(delta, 80))
                    den = _lcm_den(hd)
                    hx = sum((int(Fraction(c) * den) * P.u ** i * P.v ** j for (i, j), c in hd.items()),
                             GB.CTX.from_dict({}))
                    if not GB.in_ideal(hx, Gb):
                        raise GB.GBFail("eliminant not certified")
                    hs.append(hd)
            except GB.GBFail as e:
                last = e
                continue
            tests = [GB.to_pari(g, pari, XS) for g in Gb]
            self._ball_tests = [{m[:4]: int(c) for m, c in g.to_dict().items()} for g in Gb]
            self._ball_cache = {"keep": []}
            out = []
            for sg in (1, -1):
                lists = []
                for hd in hs:
                    comps = [f for f in _factors_through_0_uv(hd, P1, P2) if f != P1 and f != -P1]
                    brs = []
                    for f in comps:
                        if f == P2 or f == -P2:
                            brs.append(_ZERO_BRANCH)      # x_b = 0 exactly
                            continue
                        brs += [br for (_, br) in P3.plane_half_branches(f, sigmas=(sg,))]
                    lists.append(brs)
                if any(not l for l in lists):
                    continue
                for combo in itertools.product(*lists):
                    arc = self._eval_combo(label + " (coordinate branches)", a, others, sg, combo, F, G, N0,
                                           tests=tests)
                    if arc is not None:
                        out.append(arc)
            return out
        raise _Retry("no coordinate gives eliminants for every other coordinate (%s)" % last)

    def _combo_off(self, a, others, sg, combo, tests, N, nx):
        """Certified (by ball arithmetic) that the combination is not an arc of V(I): some equation of I
        has a nonzero term along it.  Cheap: no common field, no exact series arithmetic."""
        if not tests:
            return False
        # one cache per curve (set by the caller), keyed by objects that it keeps alive: ids of freed
        # objects can be reused, so a cache that outlives the curve could return another branch's series
        cache = self._ball_cache
        L = 1
        for br in combo:
            L = L * br.n // math.gcd(L, br.n)
        xs = [[flint.arb(0)] * N for _ in range(nx)]
        xa = [flint.arb(0)] * N
        if L < N:
            xa[L] = flint.arb(sg)
        xs[a] = xa
        for b, br in zip(others, combo):
            if br is _ZERO_BRANCH:
                continue
            k = L // br.n
            key = ("ser", id(br), N // k + 2)
            if key not in cache:
                cache[key] = (br.series(N // k + 2), br.K)
                cache["keep"].append(br)
            S, K = cache[key]
            co = _series_balls(S, K, N // k + 2, cache)
            row = [flint.arb(0)] * N
            for j, c in enumerate(co):
                if j * k < N:
                    row[j * k] = c
            xs[b] = row
        return _certainly_off(tests, xs, N)

    def _eval_combo(self, label, a, others, sg, combo, F, G, N0, tests=()):
        """One combination of half-branches as an arc; None when it is not an arc of V(I) (an equation of
        I has a nonzero term along it, computed exactly below the series precision), leaves the open cone,
        or does not go to 0."""
        if self._combo_off(a, others, sg, combo, getattr(self, "_ball_tests", None), N0, 4):
            return None
        K, maps = _common_field([br.K for br in combo])
        L = 1
        for br in combo:
            L = L * br.n // math.gcd(L, br.n)
        N = N0
        for _ in range(9):
            x = [None] * 4
            x[a] = sg * T ** L + pari("O(t^%d)" % (N + L))
            for b, br, m in zip(others, combo, maps):
                k = L // br.n
                S = pari(0) if br is _ZERO_BRANCH else pari.subst(br.series(N // k + 2), T, T ** k)
                if m is not None and S != 0:
                    S = m(S)
                x[b] = S
            for b in others:
                lz = lead(x[b], K)
                if lz is not None and lz[0] <= 0:
                    return None
            for g in tests:
                if lead(pari.substvec(g, XS, x), K) is not None:
                    return None            # not an arc of V(I)
            inside, redo = True, False
            for nu in self.cone.normals:
                Lf = sum((pari(str(nu[k])) * XS[k] for k in range(4)), pari(0))
                lv = pari.substvec(Lf, XS, x)
                if lv == 0 and P3.ty(lv) != "t_SER":
                    inside = False          # exactly 0: the combination lies in this facet's hyperplane
                    break
                ll = lead(lv, K)
                if ll is None:
                    redo = True
                    break
                if K.sign(ll[1]) <= 0:
                    inside = False
                    break
            if redo:
                N *= 2
                continue
            if not inside:
                return None
            ld = lead(pari.substvec(F, XS, x), K)
            if ld is None:
                N *= 2
                continue
            if K.sign(ld[1]) <= 0:
                return None        # F <= 0 here: by (H) this combination is not an arc of the cone's Gamma
            lr = lead(pari.substvec(G, XS, x), K)
            if lr is None:
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, L, label, x=x)
        raise Undecided("%s: series precision cap" % label)

    def _curve_split(self, label, Gb, F, G, N0, delta, depth):
        """Split the curve V(Gb) by the components through 0 of a coordinate projection.

        For a pair of coordinates (x_a, x_b) with the projection finite near 0, an eliminant h(x_a, x_b) in I
        (certified: its normal form is 0) has V(I) inside V(h); an arc of V(I) through 0 projects to an
        irreducible germ through 0 of V(h), so it lies over V(h_i) for a factor h_i of h with h_i(0) = 0.
        The arcs of V(I) through 0 are therefore those of the curves V(I + (h_i)), each of smaller degree,
        which are computed the same way.  Coordinate projections keep h sparse; generic ones need not be
        birational onto a component, which the pieces then are found by."""
        last = None
        for a, b in itertools.permutations(range(4), 2):
            rest = [k for k in range(4) if k not in (a, b)]
            M = [[1 if j == k else 0 for j in range(4)] for k in [a, b] + rest]
            P = GB.Projection(Gb, M)
            try:
                if GB.dimension(GB.basis(list(Gb) + [P.u, P.v])) > 0:
                    continue
                try:
                    hd = GB.eliminant(P, dmax=min(delta, 80))
                except GB.GBFail as e:
                    if not GB_MODULAR:
                        raise
                    hd = GM.eliminant(GM.ModProjection([g.to_dict() for g in Gb], M, 4), dmax=min(delta, 80))
                den = _lcm_den(hd)
                hx = sum((int(Fraction(c) * den) * P.u ** i * P.v ** j for (i, j), c in hd.items()),
                         GB.CTX.from_dict({}))
                if not GB.in_ideal(hx, Gb):
                    raise GB.GBFail("eliminant not certified")
            except GB.GBFail as e:
                last = e
                continue
            comps = _factors_through_0_uv(hd, XS[a], XS[b])
            if not comps:
                return []
            pieces = []
            for hi in comps:
                Gi = GB.basis(list(Gb) + [GB.from_pari(hi, pari, XS)])
                di = GB.dimension(Gi)
                if di <= 0:
                    pieces.append((hi, Gi, 0))
                    continue
                dg = GB.curve_degree(Gi)
                if dg >= delta:
                    break           # this projection does not split the curve
                pieces.append((hi, Gi, dg))
            else:
                out = []
                for hi, Gi, dg in pieces:
                    if dg == 0:
                        continue
                    res = self._curve_gb_basis(label + " (split)", Gi, F, G, N0, depth=depth + 1)
                    if res is None:
                        raise _Retry("a piece of the split curve is not a curve")
                    out += res
                return out
            last = _Retry("the projection to (x%d, x%d) does not split the curve" % (a + 1, b + 1))
        raise _Retry("no coordinate projection splits the curve (%s)" % last)

    def _curve_gb_once(self, label, Gb, M, F, G, N0, modular=False):
        P = GB.Projection(Gb, M)
        if modular:
            MP = GM.ModProjection([g.to_dict() for g in Gb], M, 4)
            find_h = lambda: GM.eliminant(MP)
            find_rels = lambda which, emax: GM.lift_relations(MP, 2 if which == "w" else 3, emax=emax)
            label = label + " (modular)"
        else:
            find_h = lambda: GB.eliminant(P)
            find_rels = lambda which, emax: GB.lift_relations(P, which, emax=emax)
        # the projection (u, v) is finite near 0: the fibre over (0, 0) is finite
        if GB.dimension(GB.basis(list(Gb) + [P.u, P.v])) > 0:
            raise _Retry("the projection has a positive-dimensional fibre over 0")
        hd = find_h()
        hpoly = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in hd.items()), pari(0))
        hx = sum((int(Fraction(c) * _lcm_den(hd)) * P.u ** i * P.v ** j for (i, j), c in hd.items()),
                 GB.CTX.from_dict({}))
        if not GB.in_ideal(hx, Gb):
            raise GB.GBFail("eliminant not certified")
        comps = [hi for hi in _factors(_local_part(hpoly, [P1, P2])) if _vars_at_zero(hi, [P1, P2]) == 0]
        if not comps:
            return []
        lifts = {}
        for which in ("w", "z"):
            need = {str(hi): hi for hi in comps}
            got = {}
            hdeg = max(i + j for (i, j) in hd)
            for e, rels in find_rels(which, hdeg + 2):
                for (A, B) in rels:
                    Ap = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in A.items()), pari(0))
                    Bp = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in B.items()), pari(0))
                    pending = [k for k in need if k not in got and _nonzero_on(Ap, need[k])]
                    if not pending:
                        continue
                    den = _lcm_den(A) * _lcm_den(B) // 1
                    rel = (sum((int(Fraction(c) * den) * P.u ** i * P.v ** j for (i, j), c in A.items()),
                               GB.CTX.from_dict({})) * (P.w if which == "w" else P.z)
                           - sum((int(Fraction(c) * den) * P.u ** i * P.v ** j for (i, j), c in B.items()),
                                 GB.CTX.from_dict({})))
                    if not GB.in_ideal(rel, Gb):
                        raise GB.GBFail("lift relation not certified")
                    for k in pending:
                        got[k] = (Ap, Bp)
                if len(got) == len(need):
                    break
            if len(got) != len(need):
                raise _Retry("no single-valued lift of %s over a component" % which)
            lifts[which] = got
        Minv = _inverse(M)
        Ainv = [[Minv[i][j] for j in range(4)] for i in range(4)]
        out = []
        for hi in comps:
            Aw, Bw = lifts["w"][str(hi)]
            Az, Bz = lifts["z"][str(hi)]
            point = [P1, P2, Bw / Aw, (-Bz, Az)]
            if pari.poldegree(hi, P2) == 0:
                halves = [(0, P3.Branch(P3.NF(), 1, [(1, 1, pari(sg))], None)) for sg in (1, -1)]
            else:
                halves = P3.plane_half_branches(hi)
            for (sg, br) in halves:
                arc = self._eval_arc(label + " (Groebner kernel)", sg, br, Ainv, point, hi, F, G, N0)
                if arc is not None:
                    out.append(arc)
        return out

    def _curve_once(self, label, eqs, triple, F, G, N0, polar=None, depth=0):
        rng = self.rng
        while True:
            A = [[rng.randint(-3, 3) for _ in range(4)] for _ in range(4)]
            for col in (2, 3):
                vals = [rng.choice([1, -1]) * v for v in rng.sample(range(1, 14), 4)]
                for k in range(4):
                    A[k][col] = vals[k]
            if _det([[Fraction(c) for c in row] for row in A]) != 0:
                break
        sub = [A[k][0] * P1 + A[k][1] * P2 + A[k][2] * Zv + A[k][3] * Z2 for k in range(4)]
        E = [pari.substvec(e, XS, sub) for e in eqs]
        if triple is not None:
            a, b, c = (E[i] for i in triple)
        else:
            co = [[rng.randint(-4, 4) for _ in E] for _ in range(3)]
            a, b, c = (sum((pari(cc) * e for cc, e in zip(row, E)), pari(0)) for row in co)
        for f in (a, b, c):
            if f == 0 or _deg(f, Z2) <= 0 or not _is_const(_lc(f, Z2)):
                raise _Retry("an equation without a constant leading coefficient in Z2")
        if not _is_const(pari.gcd(a, b)) or not _is_const(pari.gcd(a, c)):
            raise _Retry("equations share a factor")
        da, db, dc = (P3._total_degree(f) for f in (a, b, c))
        if da * db * da * dc > 4096:
            raise _Retry("elimination too large (degrees %d, %d, %d)" % (da, db, dc))
        r1 = pari.polresultant(a, b, Z2)
        r2 = pari.polresultant(a, c, Z2)
        if r1 == 0 or r2 == 0:
            raise _Retry("zero resultant")
        out = []
        sg = pari.gcd(r1, r2)
        if not _is_const(sg):
            # pi(V(eqs)) has surface part inside V(sg).  For each factor s_j through 0: if every equation lies
            # in the ideal (a, s_j), then S_j = V(a, s_j) is inside V(eqs) (so it is polar) and goes to the
            # surface step; a curve of V(eqs) projecting into V(s_j) lies in V(a, s_j) = S_j and is covered.
            # Otherwise the part of V(eqs) over V(s_j) is computed again with s_j as an extra equation.
            if polar is None:
                raise _Retry("the first eliminations share a surface")
            if P3._total_degree(sg) > 24:
                raise _Retry("surface part of the elimination too large (degree %d)" % P3._total_degree(sg))
            Ainv = _inverse(A)
            back = [sum((Ainv[k][i] * XS[i] for i in range(4)), pari(0)) for k in range(4)]   # y = A^-1 x
            for sj in _factors(sg):
                r1 = _strip(r1, sj)
                r2 = _strip(r2, sj)
                if _vars_at_zero(sj, [P1, P2, Zv]) != 0:
                    continue
                if _deg(sj, Zv) <= 0:
                    raise _Retry("a surface factor without Z1")
                sx = pari.substvec(sj, [P1, P2, Zv], back[:3])
                lifted = None
                try:
                    z2 = _common_root(a, b, Z2, sj)
                    if z2 is not None and all(_is_zero_mod(pari.subst(e, Z2, z2), sj) for e in E):
                        z2 = pari.simplify(z2)
                        lifted = (-pari.numerator(z2), pari.denominator(z2))
                except _Retry:
                    pass
                if lifted is not None:
                    # W_j = closure of {s_j = 0, d Z2 + n = 0} lies in V(eqs): polar.  V(s_j, d Z2 + n) adds only
                    # V(s_j, d, n) x (Z2-line); every curve of V(eqs) over V(s_j) lies in W_j or over V(s_j, d).
                    n2, d2 = lifted
                    lx = pari.substvec(d2 * Z2 + n2, [P1, P2, Zv, Z2], back)
                    out += self.surface_arcs(sx, lx, polar, F, G, N0)
                    if not _is_const(d2):
                        dx = pari.substvec(d2, [P1, P2, Zv], back[:3])
                        out += self.curve_arcs(label + " (over a surface's exceptional curve)", eqs + [sx, dx],
                                               F, G, N0, depth=depth + 1)
                else:
                    if depth >= 1:
                        raise _Retry("a surface factor not identified, twice")
                    out += self.curve_arcs(label + " (over a surface factor)", eqs + [sx], F, G, N0,
                                           polar=polar, depth=depth + 1)
        r1 = _local_part(r1, [P1, P2, Zv]) if P3._total_degree(r1) <= 12 else r1
        r2 = _local_part(r2, [P1, P2, Zv]) if P3._total_degree(r2) <= 12 else r2
        if _is_const(r1) or _is_const(r2) or _vars_at_zero(r1, [P1, P2, Zv]) != 0 \
                or _vars_at_zero(r2, [P1, P2, Zv]) != 0:
            return out          # no curve through 0 left
        if _deg(r1, Zv) <= 0 or _deg(r2, Zv) <= 0 or not (_is_const(_lc(r1, Zv)) or _is_const(_lc(r2, Zv))):
            raise _Retry("no constant leading coefficient in Z1")
        if not _is_const(_lc(r1, Zv)):
            r1, r2 = r2, r1
        cost = _deg(r1, Zv) * _deg(r2, Zv) * max(P3._total_degree(r1), P3._total_degree(r2))
        if _COST_LOG is not None:
            _COST_LOG.append(cost)
        if cost > ELIMINATION_BUDGET:
            raise _Retry("elimination too large (Z1-degrees %d and %d)" % (_deg(r1, Zv), _deg(r2, Zv)))
        h = pari.polresultant(r1, r2, Zv)
        if h == 0:
            raise _Retry("zero resultant in the plane")
        # a second elimination through (b, c): pi(V(a, b, c)) lies in both plane curves, so in their gcd, which
        # drops most of the spurious part of the first one (pairs of different roots of a)
        r3 = pari.polresultant(b, c, Z2)
        if r3 != 0:
            for sj in _factors(sg) if not _is_const(sg) else []:
                r3 = _strip(r3, sj)
            if _deg(r3, Zv) > 0:
                h3 = pari.polresultant(r1, r3, Zv)
                if h3 != 0:
                    h = pari.gcd(h, h3)
        h = _local_part(h, [P1, P2])
        if _is_const(h):
            return out
        # the lifts, once for the whole curve: Z1 = -s10/s11 from the first subresultant of (r1, r2) in Z1, and
        # Z2 = -t10/t11 from that of (a, b) in Z2 (t in Q[P1, P2, Z1]).  Over a component V(h_i) on which the
        # leading coefficient and s11 do not vanish, (r1, r2) have at most one common root there, and it is
        # -s10/s11; likewise for Z2 along the arc.  A component that is not part of V(eqs) only adds an arc of
        # the cone, which never raises the law (superset principle), so no membership test is needed.
        hi_r = r1 if _deg(r1, Zv) >= _deg(r2, Zv) else r2
        s1 = P3._subres(r1, r2, 1, Zv)
        n1, d1 = s1[0], s1[1]
        t1 = P3._subres(a, b, 1, Z2)
        n2, d2 = t1[0], t1[1]
        for hi in _factors(h):
            if _vars_at_zero(hi, [P1, P2]) != 0:
                continue
            if not _nonzero_on(_lc(hi_r, Zv), hi) or not _nonzero_on(d1, hi):
                raise _Retry("a lift is not unique over a plane component")
            z1 = -n1 / d1
            point = [P1, P2, z1, (n2, d2)]
            if pari.poldegree(hi, P2) == 0:
                halves = [(0, P3.Branch(P3.NF(), 1, [(1, 1, pari(sg))], None)) for sg in (1, -1)]
            else:
                halves = P3.plane_half_branches(hi)
            for (sg, br) in halves:
                arc = self._eval_arc(label, sg, br, A, point, hi, F, G, N0)
                if arc is not None:
                    out.append(arc)
        return out

    def _eval_arc(self, label, sg, br, A, point, hi, F, G, N0):
        """The arc of the component V(h_i) along one half-branch: series of x, its side of every facet, and
        the leading terms of F and G.  Identically zero series are confirmed exactly on V(h_i) (lazily)."""
        K, n = br.K, br.n
        N = N0

        n2, d2 = point[3]

        def exact(expr_of_x):
            z2 = pari.subst(-n2 / d2, Zv, point[2])
            pt = [P1, P2, point[2], z2]
            xs = [sum((A[k][j] * pt[j] for j in range(4)), pari(0)) for k in range(4)]
            return _is_zero_mod(pari.numerator(pari.simplify(pari.substvec(expr_of_x, XS, xs))), hi)

        for _ in range(9):
            y2 = br.series(N)
            y1 = sg * T ** n + pari("O(t^%d)" % (N + n)) if sg else pari("O(t^%d)" % (N + n))

            def at(expr):
                return pari.substvec(expr, [P1, P2], [y1, y2])

            try:
                z1s = at(point[2])
            except PariError:
                # the lift's denominator has no nonzero term below the precision along this half-branch
                if _is_zero_mod(pari.numerator(pari.simplify(pari.denominator(point[2]))), hi):
                    raise _Retry("the Z1 lift has a pole along a component")
                N *= 2
                continue
            d2s = pari.substvec(d2, [P1, P2, Zv], [y1, y2, z1s])
            if lead(d2s, K) is None:
                if _is_zero_mod(pari.numerator(pari.simplify(pari.subst(d2, Zv, point[2]))), hi):
                    raise _Retry("the Z2 lift is not unique along a component")
                N *= 2
                continue
            z = [z1s, -pari.substvec(n2, [P1, P2, Zv], [y1, y2, z1s]) / d2s]
            for zz in z:
                lz = lead(zz, K)
                if lz is not None and lz[0] <= 0:
                    return None            # the lift does not go to 0
                # lz None: every term below the precision is 0, so the lift has positive order: it goes to 0
            ys = [y1, y2, z[0], z[1]]
            x = [sum((A[k][j] * ys[j] for j in range(4)), pari(0)) for k in range(4)]
            inside, redo = True, False
            for nu in self.cone.normals:
                Lf = sum((pari(str(nu[k])) * XS[k] for k in range(4)), pari(0))
                ll = lead(pari.substvec(Lf, XS, x), K)
                if ll is None:
                    if exact(Lf):
                        inside = False
                        break
                    redo = True
                    break
                if K.sign(ll[1]) <= 0:
                    inside = False
                    break
            if redo:
                N *= 2
                continue
            if not inside:
                return None
            ld = lead(pari.substvec(F, XS, x), K)
            if ld is None:
                if exact(F):
                    return None            # F = 0 on this component: (F2)
                N *= 2
                continue
            if K.sign(ld[1]) <= 0:
                raise ValueError("first function < 0 along an interior arc: hypothesis fails")
            lr = lead(pari.substvec(G, XS, x), K)
            if lr is None:
                if exact(G):
                    return ArcData("interior", ld[0], ld[1], None, None, K, n, label, x=x)
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, n, label, x=x)
        raise Undecided("%s: series precision cap" % label)

    # -- the law ----------------------------------------------------------------------
    def decide(self, check=True) -> Result:
        z = [pari(0)] * 4
        if pari.substvec(self.D, XS, z) != 0 or pari.substvec(self.R, XS, z) != 0:
            raise ValueError("D(0) = R(0) = 0 is required")
        red = reduce_to_3d(self.D, self.R, self.cone)
        if red is not None:
            # D and R do not involve x_j: the law on C is the law on the projection of C along e_j
            D3, R3, rays3, j = red
            if check:
                ok, _, why = P3.check_H(str(D3), rays3, seed=self.seed)
                if not ok:
                    raise HypothesisFails("hypothesis (H) fails (on the projection along x%d): %s" % (j + 1, why))
            res = P3.Germ(D3, R3, rays3, seed=self.seed).decide(check=False)
            res.notes = list(res.notes) + ["D and R do not involve x%d: decided on the projected 3D cone %s"
                                           % (j + 1, rays3)]
            return res
        if check:
            ok, _, why = check_H4(self.D, self.rays, seed=self.seed)
            if not ok:
                raise HypothesisFails("hypothesis (H) fails: %s" % why)
        if self.R == 0:
            return Result("zero", None, None, None, [], ["R = 0"])
        arcs = self.facet_results() + self.interior_arcs()
        return _best(arcs)


def project_cone(cone, j):
    """The projection of the 4D cone along e_j: its extreme rays in R^3 (coordinates other than j), in cyclic
    order.  Requires C cap span(e_j) = {0} (else ValueError: then D(t e_j) = D(0) and (H) fails)."""
    for sgn in (1, -1):
        e = [Fraction(sgn if k == j else 0) for k in range(4)]
        if all(_dot(nu, e) >= 0 for nu in cone.normals):
            raise HypothesisFails("the cone contains the axis direction %s e%d, along which D and R are constant"
                                  % ("+" if sgn > 0 else "-", j + 1))
    pts = []
    for r in cone.rays:
        q = tuple(r[k] for k in range(4) if k != j)
        if not any(P3._proportional(q, p) for p in pts):
            pts.append(q)

    def cross(u, v):
        return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    normals = []
    for a, b in itertools.combinations(pts, 2):
        n = cross(a, b)
        if all(c == 0 for c in n):
            continue
        vals = [dot(n, p) for p in pts]
        if all(v >= 0 for v in vals) or all(v <= 0 for v in vals):
            normals.append(n if all(v >= 0 for v in vals) else tuple(-c for c in n))
    phi = tuple(sum(n[k] for n in normals) for k in range(3))
    if any(dot(phi, p) <= 0 for p in pts):
        raise ValueError("the projected cone is not pointed")
    sec = [tuple(c / dot(phi, p) for c in p) for p in pts]          # points of the plane phi = 1

    def orient(a, b, c):
        u = tuple(b[k] - a[k] for k in range(3))
        v = tuple(c[k] - a[k] for k in range(3))
        return dot(cross(u, v), phi)

    # exact convex hull in the plane (gift wrapping), counterclockwise around phi
    start = min(range(len(sec)), key=lambda i: sec[i])
    hull = [start]
    while True:
        cur = hull[-1]
        nxt = None
        for i in range(len(sec)):
            if i == cur:
                continue
            if nxt is None:
                nxt = i
                continue
            o = orient(sec[cur], sec[nxt], sec[i])
            if o < 0 or (o == 0 and dot(tuple(sec[i][k] - sec[cur][k] for k in range(3)),
                                        tuple(sec[i][k] - sec[cur][k] for k in range(3))) >
                         dot(tuple(sec[nxt][k] - sec[cur][k] for k in range(3)),
                             tuple(sec[nxt][k] - sec[cur][k] for k in range(3)))):
                nxt = i
        if nxt == start:
            break
        hull.append(nxt)
        if len(hull) > len(sec):
            raise ValueError("convex hull did not close")
    return [pts[i] for i in hull]


def reduce_to_3d(D, R, cone):
    """(D3, R3, rays3, j) when D and R do not involve the variable x_j, else None.  The law of (D, R) on C is
    the law of (D, R) on the projection of C along e_j (D and R factor through it), and (H) on C is (H) on
    the projection, with the same exponent (C cap span(e_j) = {0}, so |x| <= K |pi(x)| on C)."""
    for j in range(4):
        if _deg(D, XS[j]) <= 0 and _deg(R, XS[j]) <= 0:
            rays3 = project_cone(cone, j)
            others = [XS[k] for k in range(4) if k != j]
            D3 = pari.substvec(D, others, [X1, X2, X3]) if others != [X1, X2, X3] else D
            R3 = pari.substvec(R, others, [X1, X2, X3]) if others != [X1, X2, X3] else R
            # substvec is simultaneous, so (x2, x3, x4) -> (x1, x2, x3) is safe
            return D3, R3, rays3, j
    return None


def _pseudo_rem(F, g, v):
    """Remainder of F on division by g in the variable v, for g with constant leading coefficient in v:
    F = q g + r, so F = r on V(g)."""
    r = F
    dg = _deg(g, v)
    lg = _lc(g, v)
    while r != 0 and _deg(r, v) >= dg:
        dr = _deg(r, v)
        r = r - _lc(r, v) / lg * v ** (dr - dg) * g
        r = pari.simplify(r)
    return r


def _reduce_linear(eqs):
    """Equations with the same zero set near 0, simpler: while some equation is c v + r with c a nonzero
    constant and r free of v, substitute v = -r/c into the others and replace each by the product of its
    distinct irreducible factors through 0 (exact: V(c v + r, e) = V(c v + r, e(v = -r/c)))."""
    eqs = list(eqs)
    used = set()
    while True:
        pick = None
        for idx, e in enumerate(eqs):
            if idx in used or e == 0 or _is_const(e):
                continue
            for v in XS:
                if _deg(e, v) == 1 and _is_const(pari.polcoef(e, 1, v)) and \
                        all(_deg(pari.polcoef(e, 0, v), w) <= 0 for w in [v]):
                    if pick is None or P3._total_degree(e) < P3._total_degree(eqs[pick[0]]):
                        pick = (idx, v)
                    break
        if pick is None:
            return eqs
        idx, v = pick
        used.add(idx)
        e = eqs[idx]
        val = -pari.polcoef(e, 0, v) / pari.polcoef(e, 1, v)
        for k in range(len(eqs)):
            if k != idx and eqs[k] != 0:
                eqs[k] = _local_part(pari.subst(eqs[k], v, val), XS)


def _meets_cone_interior_possible(e1, e2, cone):
    """False only when V(e1, e2) provably meets the cone in 0 alone: one equation is a positive multiple of a
    power of... here simply a linear form that is > 0 or < 0 on every ray (then its zero set meets the cone at 0
    only)."""
    for e in (e1, e2):
        if P3._total_degree(e) == 1 and _vars_at_zero(e, XS) == 0:
            co = [pari.polcoef(e, 1, v) if _deg(e, v) == 1 else pari(0) for v in XS]
            co = [Fraction(str(c)) for c in co]
            vals = [_dot(co, r) for r in cone.rays]
            if all(x > 0 for x in vals) or all(x < 0 for x in vals):
                return False
    return True


def _lcm_den(d):
    import math
    out = 1
    for c in d.values():
        q = Fraction(c).denominator
        out = out * q // math.gcd(out, q)
    return out


def _inverse(A):
    """Exact inverse of an integer 4 x 4 matrix, as PARI rationals."""
    M = pari.matrix(4, 4, [pari(A[i][j]) for i in range(4) for j in range(4)])
    Mi = M ** -1
    return [[Mi[i, j] for j in range(4)] for i in range(4)]


def _strip(r, f):
    """r with every power of the factor f removed (exact division)."""
    while r != 0 and P3._divides(f, r):
        r = pari.simplify(r / f)
    return r


def _in_ideal(e, a, sj):
    """Sufficient exact test for e in the ideal (a, s_j): the remainder of e by a in Z2 (constant leading
    coefficient) has every coefficient divisible by s_j."""
    r = _pseudo_rem(e, a, Z2)
    if r == 0:
        return True
    for k in range(_deg(r, Z2) + 1):
        c = pari.polcoef(r, k, Z2)
        if c != 0 and not (ty(c) == "t_POL" and P3._divides(sj, c)):
            return False
    return True


def _det4(rows):
    out = pari(0)
    for j in range(4):
        minor = [[rows[r][c] for c in range(4) if c != j] for r in range(1, 4)]
        out += (-1) ** j * rows[0][j] * P3._det3(minor)
    return out


def _best(arcs) -> Result:
    best_q, best = None, []
    for arc in arcs:
        off = arc.offers()
        if off is None:
            continue
        q, _ = off
        if best_q is None or q < best_q:
            best_q, best = q, [arc]
        elif q == best_q:
            best.append(arc)
    if best_q is None:
        return Result("zero", None, None, None, arcs, ["no arc with R > 0: rho = 0"])
    Bs = [(a.B_exact(), a) for a in best]
    for (b, a) in Bs:
        a.B_exact_value = b
    Bx, arc = Bs[0]
    for (b, a) in Bs[1:]:
        if b > Bx:
            Bx, arc = b, a
    res = Result("power", best_q, arc.offers()[1], P3._minpoly_of(Bx), arcs)
    res.B_exact = Bx
    return res


def _monomials(f, vs, exps=()):
    """{exponent tuple: coefficient} of a polynomial in the variables vs."""
    if not vs:
        return {tuple(exps): f} if f != 0 else {}
    out = {}
    v = vs[0]
    f = pari.simplify(f)
    d = int(pari.poldegree(f, v)) if f != 0 and ty(f) == "t_POL" else 0
    for k in range(d + 1):
        c = pari.polcoef(f, k, v) if ty(f) == "t_POL" else (f if k == 0 else 0)
        if c != 0:
            out.update(_monomials(c, vs[1:], tuple(exps) + (k,)))
    return out


def _orthant_certificate(D, cone):
    """L when the cone is the positive orthant (rays positive multiples of e1..e4), every coefficient of D is
    >= 0 and D has a pure power of every coordinate: then every monomial is >= 0 on the cone, D >= sum_i
    c_i x_i^{k_i} >= c |x|^L with L = max_i k_i (k_i the least pure power of x_i), and along the axis of the
    largest k_i, D = c x_i^{k_i} exactly, so no smaller exponent works.  Otherwise None."""
    if len(cone.rays) != 4:
        return None
    axes = set()
    for r in cone.rays:
        nz = [k for k in range(4) if r[k] != 0]
        if len(nz) != 1 or r[nz[0]] <= 0:
            return None
        axes.add(nz[0])
    if len(axes) != 4:
        return None
    mons = _monomials(D, XS)
    if not mons or any(Fraction(str(c)) < 0 for c in mons.values()):
        return None
    ks = []
    for i in range(4):
        pure = [e[i] for e in mons if e[i] > 0 and sum(e) == e[i]]
        if not pure:
            return None
        ks.append(min(pure))
    # along the axis e_i the only monomials left are pure powers of x_i, so D ~ c x_i^{k_i} there
    return Fraction(max(ks))


def check_H4(D, rays, seed=5):
    """(H) on a 4-dimensional cone: on every closed facet by the 3-variable test, and in the open cone by
    Proposition H' (the recursion with a linear form l > 0 on the cone and D).  Returns (holds, L, reason)."""
    D = pari(D) if isinstance(D, str) else D
    g = Germ4("x1+x2+x3+x4", D, rays, seed=seed)       # only for the cone
    cert = _orthant_certificate(D, g.cone)
    if cert is not None:
        return True, cert, ("the cone is the positive orthant, every coefficient of D is >= 0 and D has a pure power "
                            "of every coordinate: D >= c |x|^%s, and the pure power along an axis shows that no "
                            "smaller exponent works" % cert)
    L = Fraction(0)
    for idx in range(len(g.cone.facets)):
        basis, rays3 = g.cone.facet_frame(idx)
        ok, Lf, why = P3.check_H(str(facet_polys(D, basis)), list(rays3), seed=seed)
        if not ok:
            return False, None, "on facet %d: %s" % (idx, why)
        L = max(L, Lf)
    c = g.cone.positive_form
    rng = random.Random(seed + 101)
    forms = [c]
    while len(forms) < 6:
        cand = [c[k] + Fraction(rng.randint(-4, 4), 8) * max(abs(x) for x in c) for k in range(4)]
        if all(_dot(cand, r) > 0 for r in g.rays):
            forms.append(cand)
    last = None
    for cf in forms:
        ell = sum((pari(str(cf[k])) * XS[k] for k in range(4)), pari(0))
        try:
            arcs = g.interior_arcs(F=ell, G=D)
        except Undecided as e:
            last = e
            continue
        Li = L
        for a in arcs:
            if a.beta is None:
                return False, None, "D vanishes identically on an interior polar arc of (l, D)"
            if a.K.sign(a.b) <= 0:
                return False, None, "D < 0 along an interior polar arc of (l, D)"
            Li = max(Li, Fraction(a.beta, a.alpha))
        return True, Li, "facets by the 3-variable test; open cone by Proposition H' with l = %s" % ell
    raise Undecided("(H) in the open cone: %s" % last)


# ------------------------------------------------- the coordinate-branch route in any ring (n coordinates of x)

def local_arcs_ring(eng, Gb, ring, nx, XSn, F, G, N0, label, finite_with, ball_tests, zeros=(), depth=0):
    """The coordinate-branch route (Germ4._curve_local) for a curve V(Gb) in a gbn.Ring whose first nx
    variables are x (the others, like a multiplier s or a t with t l(x) = 1, are never parameters).
    finite_with(extra) checks that V(Gb + extra) has no arc with x not identically 0; the arcs on which a
    coordinate vanishes identically are found the same way on V(Gb + (x_a)).  eng supplies the cone (normals)."""
    from . import gbn as GBN
    n = ring.n
    free = [k for k in range(nx) if k not in zeros]
    if not free:
        return []
    if depth > nx:
        raise _Retry("too many vanishing coordinates")
    try:
        if finite_with([ring.X[k] for k in zeros]):
            return []
    except GB.GBFail:
        pass
    last = None
    for a in free:
        others = [b for b in free if b != a]
        hs = []
        try:
            for b in others:
                rest = [k for k in range(n) if k not in (a, b)]
                M = [[1 if j == k else 0 for j in range(n)] for k in [a, b] + rest]
                P = GBN.Projection(ring, Gb, M)
                try:
                    hd = GBN.eliminant(P, dmax=80)
                except GB.GBFail:
                    hd = GM.eliminant(GM.ModProjection([g.to_dict() for g in Gb], M, n), dmax=80)
                hx, _ = P.poly_uv(hd)
                if not ring.in_ideal(hx, Gb):
                    raise GB.GBFail("eliminant not certified")
                hs.append(hd)
        except GB.GBFail as e:
            last = e
            continue
        eng._ball_tests = ball_tests
        eng._ball_cache = {"keep": []}
        out = []
        for sg in (1, -1):
            lists = []
            for hd in hs:
                comps = [f for f in _factors_through_0_uv(hd, P1, P2) if f != P1 and f != -P1]
                brs = []
                for f in comps:
                    if f == P2 or f == -P2:
                        brs.append(_ZERO_BRANCH)
                        continue
                    brs += [br for (_, br) in P3.plane_half_branches(f, sigmas=(sg,))]
                lists.append(brs)
            if any(not l for l in lists):
                continue
            for combo in itertools.product(*lists):
                arc = eval_combo_n(eng, label + " (coordinate branches)", a, others, sg, combo, F, G, N0, nx, XSn)
                if arc is not None:
                    out.append(arc)
        Ga = ring.basis(list(Gb) + [ring.X[a]])
        out += local_arcs_ring(eng, Ga, ring, nx, XSn, F, G, N0, label, finite_with, ball_tests,
                               tuple(zeros) + (a,), depth + 1)
        return out
    raise _Retry("no coordinate gives eliminants for every other coordinate (%s)" % last)


def eval_combo_n(eng, label, a, others, sg, combo, F, G, N0, nx, XSn):
    """Germ4._eval_combo for nx coordinates (polynomials F, G in XSn)."""
    if Germ4._combo_off(eng, a, others, sg, combo, getattr(eng, "_ball_tests", None), N0, nx):
        return None
    K, maps = _common_field([br.K for br in combo])
    L = 1
    for br in combo:
        L = L * br.n // math.gcd(L, br.n)
    N = N0
    for _ in range(9):
        x = [pari(0)] * nx
        x[a] = sg * T ** L + pari("O(t^%d)" % (N + L))
        for b, br, m in zip(others, combo, maps):
            k = L // br.n
            S = pari(0) if br is _ZERO_BRANCH else pari.subst(br.series(N // k + 2), T, T ** k)
            x[b] = m(S) if (m is not None and S != 0) else S
        for b in others:
            lz = lead(x[b], K)
            if lz is not None and lz[0] <= 0:
                return None
        inside, redo = True, False
        for nu in eng.cone.normals:
            Lf = sum((pari(str(nu[k])) * XSn[k] for k in range(nx)), pari(0))
            lv = pari.substvec(Lf, XSn, x)
            if lv == 0 and P3.ty(lv) != "t_SER":
                inside = False
                break
            ll = lead(lv, K)
            if ll is None:
                redo = True
                break
            if K.sign(ll[1]) <= 0:
                inside = False
                break
        if redo:
            N *= 2
            continue
        if not inside:
            return None
        ld = lead(pari.substvec(F, XSn, x), K)
        if ld is None:
            N *= 2
            continue
        if K.sign(ld[1]) <= 0:
            return None
        lr = lead(pari.substvec(G, XSn, x), K)
        if lr is None:
            N *= 2
            continue
        return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, L, label, x=x)
    raise Undecided("%s: series precision cap" % label)
