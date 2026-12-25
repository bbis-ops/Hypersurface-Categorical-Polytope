"""Per piece of a simplicial cover: Theorem S (power sums), the arrangement rule and Lemma F
(lowest forms on the piece and its walls), for docs/RESEARCH_COVER_RULE.md."""
import math
from fractions import Fraction as Q

import sympy as sp

from exactsign import exact_signs


def s_criterion(ps, rays, grid=8):
    """Theorem S (1): (N1) fails in the piece iff for some positive weight w the forms (L_j)_w,
    j in J(w), have a common zero in the open orthant. ps = [(a, l, k)]: D = sum a l(x)^k."""
    A = [([sum(Q(lv) * Q(uv) for lv, uv in zip(l, u)) for u in rays], k) for a, l, k in ps]
    ws = {tuple(v // math.gcd(*w) for v in w) for w in
          ((i, j, kk) for i in range(1, grid + 1) for j in range(1, grid + 1) for kk in range(1, grid + 1))}
    for w in sorted(ws):
        lev = [(k * min(w[i] for i in range(3) if coef[i]), coef, k) for coef, k in A]
        mn = min(L for L, _, _ in lev)
        rowsM = []
        for L, coef, k in lev:
            if L == mn:
                m = min(w[i] for i in range(3) if coef[i])
                rowsM.append([coef[i] if w[i] == m else Q(0) for i in range(3)])
        M = sp.Matrix(rowsM)
        ker = M.nullspace()
        if len(ker) == 1:
            v = list(ker[0])
            if all(x > 0 for x in v) or all(x < 0 for x in v):
                return False, w
        elif len(ker) == 2:
            r = list(M.rref()[0].row(0))
            if any(x > 0 for x in r) and any(x < 0 for x in r):
                return False, w
        elif len(ker) == 3:
            return False, w
    return True, None


def arrangement(ps, rays):
    """Theorem S (2): every l_j with an even power keeps one sign on the piece."""
    for a, l, k in ps:
        vals = [sum(Q(lv) * Q(uv) for lv, uv in zip(l, u)) for u in rays]
        if k % 2 == 0 and any(v > 0 for v in vals) and any(v < 0 for v in vals):
            return False
    return True


def _lowest(P):
    d = min(sum(m) for m in P)
    return d, {m: c for m, c in P.items() if sum(m) == d}


def _restrict(P, keep):
    return {m: c for m, c in P.items() if all(m[i] == 0 for i in range(3) if i not in keep)}


def face_violations(Dk, Rk, cut):
    """Lemma F (1'), (2'): lowest forms on the piece and on each wall."""
    viol = []
    for keep in [(0, 1, 2), (0, 1), (0, 2), (1, 2)]:
        Df, Rf = _restrict(Dk, keep), _restrict(Rk, keep)
        d, Dl = _lowest(Df)
        if exact_signs(Dl)[1]:
            viol.append(("D", keep))
        if Rf:
            e, Rl = _lowest(Rf)
            if Q(e, d) < cut and exact_signs(Rl)[1]:
                viol.append(("R", keep, Q(e, d)))
    return viol
