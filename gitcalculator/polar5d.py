"""The law of a cornered germ in 5 variables, by the recursion of docs/RESEARCH_COMPLETE_ND.md, as far as the
Groebner kernel reaches.

* Every closed facet (a 4-dimensional cone) goes to the 4-variable engine (gitcalculator/polar4d.py) in the
  coordinates of a frame of four of its rays; that covers every lower face.
* The open cone: the polar set of (F, G) is V(the ten 2 x 2 minors of [grad F; grad G]).  All minors zero:
  Lemma N, nothing.  Otherwise its basis (gitcalculator/gbn.py) gives its dimension: at most 0 -- nothing near
  0 but the origin; 1 -- a curve, computed exactly by the kernel (eliminant in two generic linear forms,
  lifts of the other three coordinates, each certified to lie in the ideal); 2 or more -- Undecided (the level
  and singular steps of the recursion are not coded in five variables).
* (H): on every facet by the 4-variable test, in the open cone by Proposition H' with the same steps.

Everything is exact; where a step cannot be certified the engine raises Undecided and gives no law.
"""

from __future__ import annotations

import itertools
import random
from fractions import Fraction
from typing import List

from . import polar3d as P3
from . import polar4d as P4
from . import gbn as GBN
from .gb4 import GBFail

pari = P3.pari
ty = P3.ty
T, P1, P2 = P3.T, P3.P1, P3.P2
X5 = pari('x5')
XS5 = [P4.X1, P4.X2, P4.X3, P4.X4, X5]
lead = P3.lead
ArcData = P3.ArcData
Result = P3.Result
Undecided = P4.Undecided
HypothesisFails = P4.HypothesisFails
RING = GBN.Ring(5)


def _det(M):
    return P4._det(M)


def _cross5(vs):
    """n with n . x = det(v1, v2, v3, v4, x)."""
    out = []
    for i in range(5):
        minor = [[v[j] for j in range(5) if j != i] for v in vs]
        out.append((-1) ** (i + 4) * _det(minor))
    return out


def _dot(u, v):
    return sum(Fraction(a) * Fraction(b) for a, b in zip(u, v))


def _coords(basis, r):
    """r = sum c_k basis_k (basis: 4 independent vectors of Q^5, r in their span)."""
    for rows in itertools.combinations(range(5), 4):
        M = [[basis[k][i] for k in range(4)] for i in rows]
        d = _det(M)
        if d != 0:
            sol = []
            for k in range(4):
                Mk = [row[:] for row in M]
                for idx, i in enumerate(rows):
                    Mk[idx][k] = Fraction(r[i])
                sol.append(_det(Mk) / d)
            back = [sum(sol[k] * basis[k][i] for k in range(4)) for i in range(5)]
            if back != [Fraction(x) for x in r]:
                raise ValueError("ray not in the span of the facet")
            return sol
    raise ValueError("degenerate facet basis")


class Cone5:
    def __init__(self, rays):
        self.rays = [tuple(Fraction(c) for c in r) for r in rays]
        if any(len(r) != 5 for r in self.rays):
            raise ValueError("rays need 5 coordinates")
        for i, r in enumerate(self.rays):
            if all(c == 0 for c in r):
                raise ValueError("ray %d is zero" % i)
            for j in range(i):
                u = self.rays[j]
                if all(r[a] * u[b] == r[b] * u[a] for a in range(5) for b in range(5)) and _dot(r, u) > 0:
                    raise ValueError("rays %d and %d are the same ray: list each ray once" % (j, i))
        m = len(self.rays)
        facets = {}
        for quad in itertools.combinations(range(m), 4):
            nu = _cross5([self.rays[k] for k in quad])
            if all(c == 0 for c in nu):
                continue
            s = [_dot(nu, r) for r in self.rays]
            if all(v >= 0 for v in s) or all(v <= 0 for v in s):
                if all(v <= 0 for v in s):
                    nu = [-c for c in nu]
                on = frozenset(l for l in range(m) if _dot(nu, self.rays[l]) == 0)
                facets.setdefault(on, nu)
        if len(facets) < 5:
            raise ValueError("the rays do not span a pointed 5-dimensional cone")
        self.facets = [(sorted(on), nu) for on, nu in facets.items()]
        self.normals = [nu for _, nu in self.facets]
        c = [sum(nu[i] for nu in self.normals) for i in range(5)]
        if any(_dot(c, r) <= 0 for r in self.rays):
            raise ValueError("the cone is not pointed")
        for r in self.rays:
            if sum(1 for _, nu in self.facets if _dot(nu, r) == 0) < 4:
                raise ValueError("a listed ray is not an extreme ray of the cone")
        self.positive_form = c

    def facet_frame(self, idx):
        on, _ = self.facets[idx]
        rs = [self.rays[l] for l in on]
        for quad in itertools.combinations(rs, 4):
            if any(c != 0 for c in _cross5(list(quad))):
                basis = [list(v) for v in quad]
                break
        return basis, [tuple(_coords(basis, r)) for r in rs]


def facet_poly(F, basis):
    sub = [sum((pari(str(basis[k][i])) * P4.XS[k] for k in range(4)), pari(0)) for i in range(5)]
    return pari.substvec(F, XS5, sub)


def _to_5d(xs4, basis):
    return [sum((pari(str(basis[k][i])) * xs4[k] for k in range(4)), pari(0)) for i in range(5)]


class Germ5:
    def __init__(self, D, R, rays, seed=12345):
        self.D = pari(D) if isinstance(D, str) else D
        self.R = pari(R) if isinstance(R, str) else R
        self.cone = Cone5(rays)
        self.rays = self.cone.rays
        self.seed = seed
        self.notes = []

    def facet_results(self, F=None, G=None):
        F = self.D if F is None else F
        G = self.R if G is None else G
        out = []
        for idx in range(len(self.cone.facets)):
            basis, rays4 = self.cone.facet_frame(idx)
            g4 = P4.Germ4(facet_poly(F, basis), facet_poly(G, basis), list(rays4), seed=self.seed)
            arcs = g4.facet_results() + g4.interior_arcs()
            for a in arcs:
                a.face = "facet%d/%s" % (idx, a.face)
                if a.x is not None:
                    a.x = _to_5d(a.x, basis)
            out.extend(arcs)
        return out

    def interior_arcs(self, F=None, G=None, N0=16):
        F = self.D if F is None else F
        G = self.R if G is None else G
        gF = [pari.deriv(F, v) for v in XS5]
        gG = [pari.deriv(G, v) for v in XS5]
        minors = [gF[i] * gG[j] - gF[j] * gG[i] for i, j in itertools.combinations(range(5), 2)]
        minors = [m for m in minors if m != 0]
        if not minors:
            self.notes.append("interior: all minors vanish (Lemma N)")
            return []
        eqs = [P4._local_part(m, XS5) for m in minors]
        if any(P4._is_const(e) for e in eqs):
            return []
        try:
            Gb = RING.basis([RING.from_pari(e, pari, XS5) for e in eqs])
            dim = RING.dimension(Gb)
        except GBFail as e:
            raise Undecided("5D polar set: %s" % e)
        if dim <= 0:
            return []
        if dim >= 2:
            raise Undecided("5D polar set of dimension %d (only curves are coded in five variables)" % dim)
        rng = random.Random(self.seed + 5)
        last = None
        for _ in range(4):
            while True:
                M = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
                if _det([[Fraction(c) for c in row] for row in M]) != 0:
                    break
            try:
                return self._curve(Gb, M, F, G, N0)
            except (GBFail, P3._Retry) as e:
                last = e
        raise Undecided("5D polar curve: %s" % last)

    def _curve(self, Gb, M, F, G, N0):
        P = GBN.Projection(RING, Gb, M)
        if RING.dimension(RING.basis(list(Gb) + [P.u, P.v])) > 0:
            raise P3._Retry("the projection has a positive-dimensional fibre over 0")
        hd = GBN.eliminant(P)
        hx, _ = P.poly_uv(hd)
        if not RING.in_ideal(hx, Gb):
            raise GBFail("eliminant not certified")
        hpoly = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in hd.items()), pari(0))
        comps = [hi for hi in P4._factors(P4._local_part(hpoly, [P1, P2])) if P4._vars_at_zero(hi, [P1, P2]) == 0]
        if not comps:
            return []
        hdeg = max(i + j for (i, j) in hd)
        lifts = {}
        for k in (2, 3, 4):
            got = {}
            for e, rels in GBN.lift_relations(P, k, emax=hdeg + 2):
                for (A, B) in rels:
                    Ap = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in A.items()), pari(0))
                    Bp = sum((pari(str(c)) * P1 ** i * P2 ** j for (i, j), c in B.items()), pari(0))
                    pend = [str(hi) for hi in comps if str(hi) not in got and P4._nonzero_on(Ap, hi)]
                    if not pend:
                        continue
                    Ax, dA = P.poly_uv(A)
                    Bx, dB = P.poly_uv(B)
                    rel = Ax * dB * P.ys[k] - Bx * dA
                    if not RING.in_ideal(rel, Gb):
                        raise GBFail("lift relation not certified")
                    for key in pend:
                        got[key] = Bp / Ap
                if len(got) == len(comps):
                    break
            if len(got) != len(comps):
                raise P3._Retry("no single-valued lift of y%d over a component" % (k + 1))
            lifts[k] = got
        Mi = pari.matrix(5, 5, [pari(M[i][j]) for i in range(5) for j in range(5)]) ** -1
        Minv = [[Mi[i, j] for j in range(5)] for i in range(5)]
        out = []
        for hi in comps:
            point = [P1, P2] + [lifts[k][str(hi)] for k in (2, 3, 4)]
            if pari.poldegree(hi, P2) == 0:
                halves = [(0, P3.Branch(P3.NF(), 1, [(1, 1, pari(sg))], None)) for sg in (1, -1)]
            else:
                halves = P3.plane_half_branches(hi)
            for (sg, br) in halves:
                a = self._eval_arc(sg, br, Minv, point, hi, F, G, N0)
                if a is not None:
                    out.append(a)
        return out

    def _eval_arc(self, sg, br, Minv, point, hi, F, G, N0):
        K, n = br.K, br.n
        N = N0

        def exact(expr):
            xs = [sum((Minv[k][j] * point[j] for j in range(5)), pari(0)) for k in range(5)]
            return P4._is_zero_mod(pari.numerator(pari.simplify(pari.substvec(expr, XS5, xs))), hi)

        for _ in range(9):
            y2 = br.series(N)
            y1 = sg * T ** n + pari("O(t^%d)" % (N + n)) if sg else pari("O(t^%d)" % (N + n))
            ys = [y1, y2] + [pari.substvec(point[k], [P1, P2], [y1, y2]) for k in (2, 3, 4)]
            for zz in ys[2:]:
                lz = lead(zz, K)
                if lz is not None and lz[0] <= 0:
                    return None
            x = [sum((Minv[k][j] * ys[j] for j in range(5)), pari(0)) for k in range(5)]
            inside, redo = True, False
            for nu in self.cone.normals:
                Lf = sum((pari(str(nu[k])) * XS5[k] for k in range(5)), pari(0))
                ll = lead(pari.substvec(Lf, XS5, x), K)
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
            ld = lead(pari.substvec(F, XS5, x), K)
            if ld is None:
                if exact(F):
                    return None
                N *= 2
                continue
            if K.sign(ld[1]) <= 0:
                raise HypothesisFails("first function < 0 along an interior arc")
            lr = lead(pari.substvec(G, XS5, x), K)
            if lr is None:
                if exact(G):
                    return ArcData("interior", ld[0], ld[1], None, None, K, n, "5D polar curve", x=x)
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, n, "5D polar curve", x=x)
        raise Undecided("5D polar curve: series precision cap")

    def decide(self, check=True) -> Result:
        z = [pari(0)] * 5
        if pari.substvec(self.D, XS5, z) != 0 or pari.substvec(self.R, XS5, z) != 0:
            raise ValueError("D(0) = R(0) = 0 is required")
        if check:
            ok, _, why = check_H5(self.D, self.rays, seed=self.seed)
            if not ok:
                raise HypothesisFails("hypothesis (H) fails: %s" % why)
        if self.R == 0:
            return Result("zero", None, None, None, [], ["R = 0"])
        return P4._best(self.facet_results() + self.interior_arcs())


def _orthant_certificate(D, cone):
    """As polar4d._orthant_certificate, in five variables."""
    axes = set()
    for r in cone.rays:
        nz = [k for k in range(5) if r[k] != 0]
        if len(nz) != 1 or r[nz[0]] <= 0:
            return None
        axes.add(nz[0])
    if len(axes) != 5 or len(cone.rays) != 5:
        return None
    mons = P4._monomials(D, XS5)
    if not mons or any(Fraction(str(c)) < 0 for c in mons.values()):
        return None
    ks = []
    for i in range(5):
        pure = [e[i] for e in mons if e[i] > 0 and sum(e) == e[i]]
        if not pure:
            return None
        ks.append(min(pure))
    return Fraction(max(ks))


def check_H5(D, rays, seed=5):
    D = pari(D) if isinstance(D, str) else D
    g = Germ5("x1+x2+x3+x4+x5", D, rays, seed=seed)
    cert = _orthant_certificate(D, g.cone)
    if cert is not None:
        return True, cert, "positive orthant, coefficients of D >= 0, a pure power of every coordinate (L = %s)" % cert
    L = Fraction(0)
    for idx in range(len(g.cone.facets)):
        basis, rays4 = g.cone.facet_frame(idx)
        ok, Lf, why = P4.check_H4(facet_poly(D, basis), list(rays4), seed=seed)
        if not ok:
            return False, None, "on facet %d: %s" % (idx, why)
        L = max(L, Lf)
    c = g.cone.positive_form
    ell = sum((pari(str(c[k])) * XS5[k] for k in range(5)), pari(0))
    for a in g.interior_arcs(F=ell, G=D):
        if a.beta is None:
            return False, None, "D vanishes identically on an interior polar arc of (l, D)"
        if a.K.sign(a.b) <= 0:
            return False, None, "D < 0 along an interior polar arc of (l, D)"
        L = max(L, Fraction(a.beta, a.alpha))
    return True, L, "facets by the 4-variable test; open cone by Proposition H' with l = %s" % ell
