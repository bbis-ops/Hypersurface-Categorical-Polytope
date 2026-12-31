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
import math
import random
from fractions import Fraction
from typing import List

from . import polar3d as P3
from . import polar4d as P4
from . import gbn as GBN
from .gb4 import GBFail
from . import gbmod as GM

_ZERO_BRANCH = P4._ZERO_BRANCH
_MODULAR_WORDS = ("over its limits", "too large", "did not converge")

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
RING6 = GBN.Ring(6)
RING7 = GBN.Ring(7)
SV = pari('ss5 = varhigher("ss5"); ss5')     # the multiplier s of the critical equations grad D = s grad R
TV = pari('tt5 = varhigher("tt5"); tt5')     # t with t * l(x) = 1: removes x = 0 (l > 0 on the cone minus 0)
XS6 = XS5 + [SV]
XS7 = XS5 + [SV, TV]


def _to_ring7(g6):
    """An element of RING6 (x1..x5, s, marker) as an element of RING7 (x1..x5, s, t, marker)."""
    return RING7.ctx.from_dict({k[:6] + (0,) + k[6:]: int(c) for k, c in g6.to_dict().items()})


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
        if G == 0 or all(pari.deriv(G, v) == 0 for v in XS5):
            return []
        # the polar curve first (fast when the polar set is a curve); the critical set of s G - F when the
        # polar set is larger or its curve is out of reach
        try:
            return self._polar_arcs(F, G, N0)
        except Undecided as e:
            self.notes.append("polar set: %s; the critical set instead" % e)
            first = e
        try:
            return self._critical_arcs(F, G, N0)
        except Undecided as e:
            raise Undecided("%s; %s" % (first, e))

    def _polar_arcs(self, F, G, N0):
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
            if P4.PS_ROUTE:
                # no global basis, but near 0 and off a unit or monomial column of grad G a curve germ
                arcs = P4.ps_route_local_polar("5D polar curve", F, G, 5, XS5, self.cone.normals, N0,
                                               rays=self.cone.rays)
                if arcs is not None:
                    return arcs
            raise Undecided("5D polar set: %s" % e)
        if dim <= 0:
            return []
        if dim >= 2:
            # components inside coordinate hyperplanes that do not meet the open cone can make the polar set
            # larger than a curve: saturate by the coordinates positive on the open cone (each generator
            # certified).  Every arc of Gamma in the open cone has those coordinates > 0, so it lies on the
            # saturation; when that is finite there is no such arc, when it is a curve the curve routes go on
            # with it (5D seed 5: dimension 3, and 1 after saturation by x1..x5)
            Gb2 = P4.saturated_basis([P4.pari_to_dict(e, XS5) for e in eqs], Gb, 5, self.cone.rays, RING)
            if Gb2 is not None:
                dim2 = RING.dimension(Gb2)
                self.notes.append("5D polar set: dimension %d, %d after saturation by the positive coordinates"
                                  % (dim, dim2))
                if dim2 <= 0:
                    return []
                if dim2 == 1:
                    Gb, dim = Gb2, 1
        if dim >= 2:
            if P4.PS_ROUTE:
                # the global polar set is larger, but near 0 and off a monomial column of grad G it can be a curve
                arcs = P4.ps_route_local_polar("5D polar curve", F, G, 5, XS5, self.cone.normals, N0,
                                                   rays=self.cone.rays)
                if arcs is not None:
                    return arcs
            raise Undecided("5D polar set of dimension %d" % dim)
        rng = random.Random(self.seed + 5)
        last = None
        for _ in range(4):
            while True:
                M = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
                if _det([[Fraction(c) for c in row] for row in M]) != 0:
                    break
            for modular in (False, True):
                try:
                    return self._curve(Gb, M, F, G, N0, modular=modular)
                except (GBFail, P3._Retry) as e:
                    last = e
                    if not (isinstance(e, GBFail) and any(w in str(e) for w in _MODULAR_WORDS)):
                        break
        if P4.PS_ROUTE:
            # the certified power-series route (gitcalculator/ps_route.py) when the kernel did not finish
            arcs = P4.ps_route_arcs("5D polar curve", Gb, 5, XS5, self.cone.normals, F, G, N0,
                                     rays=self.cone.rays)
            if arcs is not None:
                return arcs
        raise Undecided("5D polar curve: %s" % last)

    def _critical_arcs(self, F, G, N0, pdim=None):
        """The arcs of Gamma in the open cone from the critical set of s G - F.

        Every arc of Gamma in the open cone either lies where grad G = 0, where G is constant, so G = G(0) = 0
        along it and s G - F = -F < 0 (no contribution), or is the x-projection of an arc of

            C = {(x, s) : grad F(x) = s grad G(x)}.

        C always contains the line {0} x (s-axis).  When C is a curve (checked from its Groebner basis in six
        variables), its x-projection is computed by the curve kernel with u, v and the lifts linear forms in x
        only: an eliminant h(u, v) in the ideal of C (certified), and relations A(u, v) y - B(u, v) for the
        other coordinates of x (certified).  The projection (u, v) must contract no arc of C with x not
        identically 0: the set C + (u = v = 0) + (t l(x) = 1), with l the sum of the facet normals (l > 0 on
        the cone minus 0, so this removes exactly x = 0), is checked to be finite.  Any extra arc only gives a
        valid lower bound (superset principle)."""
        gF = [pari.deriv(F, v) for v in XS5]
        gG = [pari.deriv(G, v) for v in XS5]
        ell = [sum(nu[i] for nu in self.cone.normals) for i in range(5)]
        lx = RING7.linear_form(ell)
        tl = RING7.X[6] * lx - RING7.ctx.from_dict({RING7.one_key: 1})
        eqs = [gF[i] - SV * gG[i] for i in range(5)]
        try:
            Gb = RING6.basis([RING6.from_pari(e, pari, XS6) for e in eqs])
            dim = RING6.dimension(Gb)
        except GBFail as e:
            raise Undecided("5D critical set: %s" % e)
        if dim <= 0:
            self.notes.append("5D critical set finite: no interior arc")
            return []
        if dim >= 2:
            raise Undecided("5D critical set of s G - F has dimension %d" % dim)
        rng = random.Random(self.seed + 7)
        last = None
        for _ in range(4):
            while True:
                M5 = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(5)]
                if _det([[Fraction(c) for c in row] for row in M5]) != 0:
                    break
            M = [row + [0] for row in M5] + [[0] * 5 + [1]]

            def fibre_finite(P):
                G7 = [_to_ring7(g) for g in Gb] + [_to_ring7(P.u), _to_ring7(P.v), tl]
                return RING7.dimension(RING7.basis(G7)) <= 0

            for modular in (False, True):
                try:
                    return self._curve(Gb, M, F, G, N0, ring=RING6, M5=M5, label="5D critical curve",
                                       fibre_finite=fibre_finite, modular=modular)
                except (GBFail, P3._Retry) as e:
                    last = e
                    if not (isinstance(e, GBFail) and any(w in str(e) for w in _MODULAR_WORDS)):
                        break
        try:
            minors = [gF[i] * gG[j] - gF[j] * gG[i] for i, j in itertools.combinations(range(5), 2)]
            self._ball_tests = [{m[:5]: int(c) for m, c in RING.from_pari(mm, pari, XS5).to_dict().items()}
                                for mm in minors if mm != 0]
            self._ball_cache = {"keep": []}
            return self._curve_local(Gb, RING6, F, G, N0, "5D critical curve",
                                     lambda extra: RING7.dimension(RING7.basis(
                                         [_to_ring7(g) for g in Gb] + [_to_ring7(e) for e in extra] + [tl])) <= 0,
                                     tests=[m for m in minors if m != 0])
        except (GBFail, P3._Retry) as e:
            last = e
        raise Undecided("5D critical curve: %s" % last)

    def _curve_local(self, Gb, ring, F, G, N0, label, finite_with, zeros=(), depth=0, tests=()):
        """As polar4d.Germ4._curve_local: the arcs at 0 of the curve V(Gb) (in x, or in (x, s)) from
        coordinate eliminants h_b(x_a, x_b) in the ideal, b over the other coordinates of x, with no lift.
        finite_with(extra) checks that V(Gb + extra) has no arc with x not identically 0.  The arcs on which
        x_a vanishes identically are those of V(Gb + (x_a)), found the same way with x_a = 0 (zeros)."""
        n = ring.n
        free = [k for k in range(5) if k not in zeros]
        if not free or depth > 5:
            if not free:
                return []
            raise P3._Retry("too many vanishing coordinates")
        try:
            if finite_with([ring.X[k] for k in zeros]):
                return []
        except GBFail:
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
                    except GBFail:
                        hd = GM.eliminant(GM.ModProjection([g.to_dict() for g in Gb], M, n), dmax=80)
                    hx, _ = P.poly_uv(hd)
                    if not ring.in_ideal(hx, Gb):
                        raise GBFail("eliminant not certified")
                    hs.append(hd)
            except GBFail as e:
                last = e
                continue
            out = []
            for sg in (1, -1):
                lists = []
                for hd in hs:
                    comps = [f for f in P4._factors_through_0_uv(hd, P1, P2) if f != P1 and f != -P1]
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
            # the arcs with x_a = 0 identically
            Ga = ring.basis(list(Gb) + [ring.X[a]])
            out += self._curve_local(Ga, ring, F, G, N0, label, finite_with, tuple(zeros) + (a,), depth + 1,
                                     tests=tests)
            return out
        raise P3._Retry("no coordinate gives eliminants for every other coordinate (%s)" % last)

    def _eval_combo(self, label, a, others, sg, combo, F, G, N0, tests=()):
        if P4.Germ4._combo_off(self, a, others, sg, combo, getattr(self, "_ball_tests", None), N0, 5):
            return None
        K, maps = P4._common_field([br.K for br in combo])
        L = 1
        for br in combo:
            L = L * br.n // math.gcd(L, br.n)
        N = N0
        for _ in range(9):
            x = [pari(0)] * 5
            x[a] = sg * T ** L + pari("O(t^%d)" % (N + L))
            for b, br, m in zip(others, combo, maps):
                k = L // br.n
                S = pari(0) if br is _ZERO_BRANCH else pari.subst(br.series(N // k + 2), T, T ** k)
                x[b] = m(S) if (m is not None and S != 0) else S
            for b in others:
                lz = lead(x[b], K)
                if lz is not None and lz[0] <= 0:
                    return None
            for g in tests:
                if lead(pari.substvec(g, XS5, x), K) is not None:
                    return None            # not an arc of the curve
            inside, redo = True, False
            for nu in self.cone.normals:
                Lf = sum((pari(str(nu[k])) * XS5[k] for k in range(5)), pari(0))
                lv = pari.substvec(Lf, XS5, x)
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
            ld = lead(pari.substvec(F, XS5, x), K)
            if ld is None:
                N *= 2
                continue
            if K.sign(ld[1]) <= 0:
                return None
            lr = lead(pari.substvec(G, XS5, x), K)
            if lr is None:
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, L, label, x=x)
        raise Undecided("%s: series precision cap" % label)

    def _curve(self, Gb, M, F, G, N0, ring=RING, M5=None, label="5D polar curve", fibre_finite=None,
               modular=False):
        RING = ring
        P = GBN.Projection(RING, Gb, M)
        if modular:
            MP = GM.ModProjection([g.to_dict() for g in Gb], M, RING.n)
            find_h = lambda: GM.eliminant(MP)
            find_rels = lambda k, emax: GM.lift_relations(MP, k, emax=emax)
            label = label + " (modular)"
        else:
            find_h = lambda: GBN.eliminant(P)
            find_rels = lambda k, emax: GBN.lift_relations(P, k, emax=emax)
        if fibre_finite is None:
            fibre_finite = lambda P: RING.dimension(RING.basis(list(Gb) + [P.u, P.v])) <= 0
        if not fibre_finite(P):
            raise P3._Retry("the projection has a positive-dimensional fibre over 0")
        hd = find_h()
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
            for e, rels in find_rels(k, hdeg + 2):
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
        M5 = M if M5 is None else M5
        Mi = pari.matrix(5, 5, [pari(M5[i][j]) for i in range(5) for j in range(5)]) ** -1
        Minv = [[Mi[i, j] for j in range(5)] for i in range(5)]
        out = []
        for hi in comps:
            point = [P1, P2] + [lifts[k][str(hi)] for k in (2, 3, 4)]
            if pari.poldegree(hi, P2) == 0:
                halves = [(0, P3.Branch(P3.NF(), 1, [(1, 1, pari(sg))], None)) for sg in (1, -1)]
            else:
                halves = P3.plane_half_branches(hi)
            for (sg, br) in halves:
                a = self._eval_arc(sg, br, Minv, point, hi, F, G, N0, label=label)
                if a is not None:
                    out.append(a)
        return out

    def _eval_arc(self, sg, br, Minv, point, hi, F, G, N0, label="5D polar curve"):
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
                    return ArcData("interior", ld[0], ld[1], None, None, K, n, label, x=x)
                N *= 2
                continue
            return ArcData("interior", ld[0], ld[1], lr[0], lr[1], K, n, label, x=x)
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
