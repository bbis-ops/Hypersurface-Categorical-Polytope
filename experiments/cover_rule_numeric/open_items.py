"""Checks for the two cover results in docs/RESEARCH_COVER_RULE.md, "Three open items".

Theorem S_R (R-side). D is a power sum sum a_j l_j^{k_j} and R is a sum of products
beta_i prod_k m_ik^{e_ik} of linear forms. On the arrangement fan of all the forms, each product has a
strict sign on each piece, and (N2) can fail only at a "mixed tie": a weight w with
o(w)/ord_w D < cut where the lowest-order products of R have both signs. `arrangement_check` builds
that fan, decides every piece exactly and runs the tie test on it.

Theorem E (finite test). Z(D_d) meets the cone in finitely many rays theta. F(a, y) = D(a theta + y),
y in a plane transverse to theta. If for some q/p > 1 the initial form F_{p,q}(1, y) has a zero y != 0
pointing into the cone (`propv.valley_obstruction`), no simplicial cover has (N1); otherwise every
cover that has each theta as a ray of the pieces containing it has (N1). `cover_check` runs the test
and exact (N1) on random fans that have theta as a ray, and on a fan that does not.
"""
from __future__ import annotations

import math
import random
from fractions import Fraction as Q

import sympy as sp

import arrfan
from exactdecide import decide, n1_holds
from propv import ALL, valley_obstruction

X = x1, x2, x3 = sp.symbols("x1 x2 x3")
SQUARE = [(1, 1), (-1, 1), (-1, -1), (1, -1)]   # the square pyramid (PR 47)
KITE = [(2, 0), (0, 1), (-1, 0), (0, -1)]       # the kite cone (PR 70)
HALF = [(-1, 1), (-1, 0), (-1, -1), (0, -1), (0, 1)]   # x1 <= 0 half of the square; e3 on its edge


def chart(e, rays):
    """e(sum c_j u_j) as an exact polynomial dict in c0, c1, c2."""
    cs = sp.symbols("c0:3")
    sub = {X[i]: sum(cs[j] * sp.Rational(str(rays[j][i])) for j in range(3)) for i in range(3)}
    P = sp.Poly(sp.expand(e.subs(sub, simultaneous=True)), *cs)
    return {tuple(int(a) for a in m): Q(str(sp.Rational(c))) for m, c in P.terms() if c != 0}


def _lin(form):
    return sum(sp.Rational(str(Q(v))) * xi for v, xi in zip(form, X))


def _dot(form, u):
    return sum(Q(a) * Q(b) for a, b in zip(form, u))


def tie_test(Rprod, Dps, rays, cut, grid=7):
    """(True, None) if no weight on the grid with o(w)/ord_w D < cut has lowest-order products of R of
    both signs; else (False, w). Conservative: a mixed tie need not make a zero."""
    def order(form, w):
        return min(w[i] for i in range(3) if _dot(form, rays[i]) != 0)

    def sign(form):
        return 1 if all(_dot(form, u) >= 0 for u in rays) else -1

    ws = {tuple(v // math.gcd(*w) for v in w) for w in
          ((i, j, k) for i in range(1, grid + 1) for j in range(1, grid + 1) for k in range(1, grid + 1))}
    for w in sorted(ws):
        ord_d = min(k * order(form, w) for _, form, k in Dps)
        orders = [(sum(e * order(form, w) for form, e in factors), c, factors) for c, factors in Rprod]
        low = min(o for o, _, _ in orders)
        signs = set()
        for o, c, factors in orders:
            if o == low:
                s = 1 if c > 0 else -1
                for form, e in factors:
                    s *= sign(form) ** e
                signs.add(s)
        if len(signs) > 1 and Q(low, ord_d) < cut:
            return False, w
    return True, None


def arrangement_check(Dps, Rprod, polygon, start=0):
    """Every piece of the arrangement fan of all the linear forms: rays, exact status, q, the tie test,
    and whether the piece refines every form (no form changes sign on it)."""
    Dx = sum(sp.Rational(str(a)) * _lin(form) ** k for a, form, k in Dps)
    Rx = sum(sp.Rational(str(c)) * sp.Mul(*[_lin(form) ** e for form, e in factors]) for c, factors in Rprod)
    forms = sorted({tuple(Q(v) for v in form) for _, form, _ in Dps}
                   | {tuple(Q(v) for v in form) for _, factors in Rprod for form, _ in factors})
    rows = []
    for rays in arrfan.fan(polygon, forms, start):
        status, q, _ = decide(chart(Dx, rays), chart(Rx, rays))
        cut = Q(10**6) if q is None else min(q, Q(1))
        no_low_tie, _ = tie_test(Rprod, Dps, rays, cut)
        refines = all(not (any(_dot(f, u) > 0 for u in rays) and any(_dot(f, u) < 0 for u in rays)) for f in forms)
        rows.append(dict(rays=rays, status=status, q=q, no_low_tie=no_low_tie, refines=refines))
    return rows


def decides(rows):
    return all(r["status"] in ("law", "zero", "silent") for r in rows)


def q_of(rows):
    return min((r["q"] for r in rows if r["status"] in ("law", "zero")), default=None)


_e1, _e2, _e3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
ARRANGEMENT_CASES = {
    "E1": ([(1, _e1, 2), (1, _e2, 2), (1, _e3, 4)], [(1, [(_e3, 1)])], SQUARE),
    "E2": ([(1, _e1, 2), (1, _e2, 2), (1, _e3, 4)], [(1, [(_e2, 1)])], SQUARE),
    "E3": ([(1, (1, -1, 0), 2), (1, _e3, 4)], [(1, [((1, 1, -2), 1)]), (1, [(_e3, 2)])], SQUARE),
    "E4": ([(1, (1, -1, 0), 2), (1, _e3, 6)],
           [(-1, [((Q(1, 2), Q(1, 2), 0), 2)]), (1, [((Q(1, 2), Q(1, 2), 0), 1), (_e3, 2)])], SQUARE),
    "N1-tie-edges": ([(1, (1, -1, 0), 2), (1, _e3, 4)], [(1, [(_e1, 1), (_e2, 1)])], SQUARE),
    "N2-channel-x2": ([(1, _e2, 2), (1, _e3, 6)], [(-1, [(_e1, 2)]), (1, [(_e1, 1), (_e3, 2)])], SQUARE),
    "N3-unequal": ([(1, _e1, 2), (1, _e2, 2), (1, _e3, 4)], [(1, [(_e1, 1)]), (Q(1, 2), [(_e2, 1)])], SQUARE),
    "K1-kite": ([(1, _e1, 2), (1, _e2, 2), (1, _e3, 4)], [(1, [(_e1, 1)])], KITE),
    "K2-kite": ([(1, _e1, 4), (1, _e2, 2), (1, _e3, 6)],
                [(-1, [(_e1, 2)]), (1, [(_e1, 1), (_e3, 2)]), (1, [(_e2, 1), (_e3, 3)])], KITE),
    # The same R = -(x1 - x2)^2 + x3^3 written in coordinate monomials, and factored.
    "T-monomials": ([(1, _e1, 6), (1, _e2, 6), (1, _e3, 6)],
                    [(-1, [(_e1, 2)]), (2, [(_e1, 1), (_e2, 1)]), (-1, [(_e2, 2)]), (1, [(_e3, 3)])], SQUARE),
    "T-factored": ([(1, _e1, 6), (1, _e2, 6), (1, _e3, 6)], [(-1, [((1, -1, 0), 2)]), (1, [(_e3, 3)])], SQUARE),
}


def random_fans(polygon, centre, n, seed):
    """n arrangement fans of the slice with two lines through `centre` (so it is a ray of the pieces
    around it) and up to three other lines."""
    rnd = random.Random(seed)
    cx, cy = Q(centre[0]), Q(centre[1])
    fans = []
    for _ in range(n):
        dirs = []
        while len(dirs) < 2:
            a, b = rnd.randint(-5, 5), rnd.randint(-5, 5)
            if (a, b) != (0, 0) and all(a * d[1] - b * d[0] != 0 for d in dirs):
                dirs.append((a, b))
        forms = [(a, b, -(a * cx + b * cy)) for a, b in dirs]
        for _ in range(rnd.randint(0, 3)):
            a, b = rnd.randint(-5, 5), rnd.randint(-5, 5)
            if a == 0 and b == 0:
                continue
            c = Q(rnd.randint(-8, 8), 8)
            if a * cx + b * cy + c == 0:
                c += Q(1, 16)
            forms.append((a, b, c))
        fans.append(arrfan.fan(polygon, forms, start=rnd.randint(0, 3)))
    return fans


def diagonal_fan(polygon):
    """The fan of diagonals from the first vertex: the centre lies on a wall, not on a ray."""
    P = [(Q(x), Q(y), Q(1)) for x, y in polygon]
    return [(P[0], P[i], P[i + 1]) for i in range(1, len(P) - 1)]


def cover_check(Dx, polygon, theta, sectors, fans=4, seed=0, around_theta=False):
    """(obstruction, [(N1) on every piece, for each random fan with theta as a ray], (N1) on the
    diagonal fan). A fan stops at its first failing piece. With around_theta, only the pieces that
    have theta as a ray are checked: the others have D_d > 0 off the origin, hence (N1) (step 1 of
    Theorem E's proof)."""
    obstruction = valley_obstruction(Dx, X, theta, (1, 0, 0), (0, 1, 0), sectors)
    ray = tuple(Q(v) for v in theta)
    verdicts = []
    for pieces in random_fans(polygon, theta[:2], fans, seed):
        if around_theta:
            pieces = [p for p in pieces if any(tuple(u) == ray for u in p)]
            assert pieces
        ok = True
        for rays in pieces:
            if not n1_holds(chart(Dx, rays)):
                ok = False
                break
        verdicts.append(ok)
    diagonal = all(n1_holds(chart(Dx, rays)) for rays in diagonal_fan(polygon))
    return obstruction, verdicts, diagonal


COVER_CASES = {
    "E1": (x1**2 + x2**2 + x3**4, SQUARE, (0, 0, 1), ALL),
    "K1": (x1**2 + x2**2 + x3**4, KITE, (0, 0, 1), ALL),
    "rnd-05": (2 * x1**2 + x1 * x2 / 2 + x2**2 + x3**6, KITE, (0, 0, 1), ALL),
    "V5-shallow": ((x1 - x3**2)**2 + x2**2 + x3**4, SQUARE, (0, 0, 1), ALL),
    "V7-deep-cubic": ((x1 - x3**3)**2 + x2**2 + x3**6, SQUARE, (0, 0, 1), ALL),
    "V3-outside": ((x1 - x3**2)**2 + x2**2 + x3**6, HALF, (0, 0, 1), [((0, 1), (-1, 0)), ((-1, 0), (0, -1))]),
    "CE2": ((x1 - x3**2)**2 + x2**2 + x3**6, SQUARE, (0, 0, 1), ALL),
    "V2-minus": ((x1 + x3**2)**2 + x2**2 + x3**6, SQUARE, (0, 0, 1), ALL),
    "V4-diag": ((x1 - x3**2)**2 + (x2 - x3**2)**2 + x3**8, SQUARE, (0, 0, 1), ALL),
    "V6-cubic": ((x1 - x3**3)**2 + x2**2 + x3**8, SQUARE, (0, 0, 1), ALL),
}


if __name__ == "__main__":
    import sys
    for name in sys.argv[1:] or ARRANGEMENT_CASES:
        if name in ARRANGEMENT_CASES:
            rows = arrangement_check(*ARRANGEMENT_CASES[name])
            print(f"S_R {name:14s} pieces {len(rows):2d} decides {decides(rows)} q={q_of(rows)} "
                  f"low-tie pieces {sum(not r['no_low_tie'] for r in rows)} "
                  f"no-tie-but-undecided {sum(r['no_low_tie'] and r['status'] not in ('law', 'zero', 'silent') for r in rows)} "
                  f"refine {all(r['refines'] for r in rows)}", flush=True)
        if name in COVER_CASES:
            obs, verdicts, diag = cover_check(*COVER_CASES[name], seed=sum(map(ord, name)))
            print(f"E   {name:14s} obstruction {obs} fans-with-ray (N1) {verdicts} diagonal (N1) {diag}", flush=True)
