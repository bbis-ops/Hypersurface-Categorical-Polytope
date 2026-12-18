"""How many Taylor terms of (D, R) decide q_Gamma and B (Proposition A, n = 2).

The rule implemented here (see docs/RESEARCH_FEASIBLE_GERM_TRUNCATION.md):

  1. Lojasiewicz exponent of D on the closed quadrant Q, from jets.
     For k = 1, 2, ...: compute L_k = L(j^k D) exactly, where for a polynomial P
     with an isolated zero at 0 on Q,  L(P) = max over the two half-axes and the
     real half-branches of {P_c0 - P_c1 = 0} in the open quadrant of
     ord P / ord (c0 + c1)  (the minimum of P on the segment c0 + c1 = r is
     attained at an end or at such a point).  L(P) = inf if 0 is not an isolated
     zero of P >= 0 on Q.  Stop at the first k with L_k < k + 1.
     Then L(D) = L_k and k = floor(L(D)).
  2. R degree. For m = 0, 1, 2, ...: compute (q_1, B_1) for the polynomial pair
     (j^k D, j^m R) with the note's Newton-Puiseux procedure; e = (m + 1) / L.
       q_1 < 1 and q_1 < e   ->  q_Gamma = q_1, B = B_1          (stop)
       q_1 >= 1 or empty, e >= 1  ->  Delta(s) = 0 for small s   (stop)
     The second verdict means q_Gamma >= 1; it does not give the exact
     q_Gamma (D = c0^2 + c1^2 with R = c0^3 or c0^5: same jets read, q_Gamma
     3/2 or 5/2).  So the rule decides min(q_Gamma, 1) and the response class,
     and q_Gamma and B only when q_Gamma < 1.
     If J(j^k D, j^m R) == 0, raise k (then m) until it is not.
  It stops at m = floor(q L) when q < 1 and at m = ceil(L) - 1 otherwise.

The Newton-Puiseux procedure is imported from the repository's
experiments/feasible_side_polar_numeric.py (floating point after the first
slide), so the q and B values below are as good as that script's.

Usage (from the repository root):
    python experiments/feasible_side_polar_truncation.py

See docs/RESEARCH_FEASIBLE_GERM_TRUNCATION.md.
"""
import sys

import mpmath as mp
import sympy as sp

num = None          # the repository module, set by load()
c0, c1 = sp.symbols("c0 c1", real=True)
Rat = sp.Rational
INF = sp.oo


def load(experiments_dir=None):
    import os
    experiments_dir = experiments_dir or os.path.dirname(os.path.abspath(__file__))
    global num
    sys.path.insert(0, experiments_dir)
    import feasible_side_polar_numeric as module
    num = module
    assert num.c0 == c0 and num.c1 == c1
    return num


# ------------------------------------------------------------------- jets
class Taylor:
    """Taylor polynomial of an analytic expression in c0, c1 up to total degree K,
    built by truncated power-series arithmetic on the expression tree (sums,
    products, integer powers, and exp, sin, cos, log, ... of an argument), so the
    coefficients stay exact (rational when the expression's are)."""

    def __init__(self, expr, K):
        self.K = K
        self.terms = {m: a for m, a in self._ps(sp.sympify(expr)).items() if a != 0}

    # --- truncated series arithmetic on dicts {(i, j): coefficient}
    def _mul(self, A, B):
        out = {}
        for (i, j), a in A.items():
            for (k, l), b in B.items():
                if i + j + k + l <= self.K:
                    key = (i + k, j + l)
                    out[key] = out.get(key, 0) + a * b
        return out

    def _add(self, A, B, s=1):
        out = dict(A)
        for m, b in B.items():
            out[m] = out.get(m, 0) + s * b
        return out

    def _compose(self, coeffs, H):
        """sum_n coeffs[n] H^n with H(0) = 0."""
        out, P = {}, {(0, 0): sp.Integer(1)}
        for n, a in enumerate(coeffs):
            if a != 0:
                out = self._add(out, {m: a * v for m, v in P.items()})
            P = self._mul(P, H)
            if not P:
                break
        return out

    def _ps(self, e):
        K = self.K
        if e == c0:
            return {(1, 0): sp.Integer(1)}
        if e == c1:
            return {(0, 1): sp.Integer(1)}
        if e.is_Number or not e.free_symbols & {c0, c1}:
            return {(0, 0): sp.nsimplify(e)} if e != 0 else {}
        if e.is_Add:
            out = {}
            for a in e.args:
                out = self._add(out, self._ps(a))
            return out
        if e.is_Mul:
            out = {(0, 0): sp.Integer(1)}
            for a in e.args:
                out = self._mul(out, self._ps(a))
            return out
        if e.is_Pow and e.exp.is_Integer:
            base = self._ps(e.base)
            n = int(e.exp)
            if n >= 0:
                out = {(0, 0): sp.Integer(1)}
                for _ in range(n):
                    out = self._mul(out, base)
                return out
            a0 = base.get((0, 0), 0)
            assert a0 != 0, "negative power of a series vanishing at 0"
            H = {m: v / a0 for m, v in base.items() if m != (0, 0)}
            inv = self._compose([(-1) ** k for k in range(K + 1)], H)     # 1/(1+H)
            out = {(0, 0): sp.Integer(1)}
            for _ in range(-n):
                out = self._mul(out, inv)
            return {m: v / a0 ** (-n) for m, v in out.items()}
        if isinstance(e, sp.Function) and len(e.args) == 1:
            arg = self._ps(e.args[0])
            u0 = arg.get((0, 0), 0)
            H = {m: v for m, v in arg.items() if m != (0, 0)}
            x = sp.Symbol("x")
            ser = sp.series(e.func(u0 + x), x, 0, K + 1).removeO()
            coeffs = [sp.nsimplify(ser.coeff(x, n)) for n in range(K + 1)]
            return self._compose(coeffs, H)
        raise NotImplementedError(f"cannot expand {e}")

    def jet(self, k):
        assert k <= self.K, "raise K"
        return sp.Add(*[a * c0**i * c1**j for (i, j), a in self.terms.items() if i + j <= k])


# ------------------------------------------------- Lojasiewicz exponent on Q
def axis_order(P, var, sub):
    p = sp.Poly(P.subs(sub), var)
    if p.is_zero:
        return None
    (d,), a = min(p.terms())
    return d, a


def loj_exponent(P):
    """L(P) on the closed quadrant for a polynomial P with P(0) = 0, or INF if 0 is
    not an isolated zero of P >= 0 on Q near 0.  Returns (L, detail)."""
    P = sp.expand(P)
    if P == 0:
        return INF, "P = 0"
    ratios = []
    for var, sub in ((c0, {c1: 0}), (c1, {c0: 0})):
        ax = axis_order(P, var, sub)
        if ax is None or ax[1] <= 0:
            return INF, "zero or negative on an axis"
        ratios.append(Rat(ax[0]))
    Dp = c0 + c1
    J = sp.expand(sp.diff(P, c0) - sp.diff(P, c1))
    if J == 0:                                   # P is a function of c0 + c1
        return max(ratios), "radial in c0 + c1"
    # factors of J on which P vanishes: a real half-branch in Q° means a zero curve
    for f, _ in sp.factor_list(J)[1]:
        if f in (c0, c1) or sp.Poly(f, c0, c1).total_degree() == 0:
            continue
        if sp.rem(sp.Poly(P, c0, c1), sp.Poly(f, c0, c1)).is_zero:
            br = num.branches_of_factor(num.to_dict(f), num.to_dict(Dp), num.to_dict(Dp))
            if br:
                return INF, "P vanishes on a curve in the open quadrant"
    q, B, data = num.predict(Dp, P)
    if q == "abstain":
        raise RuntimeError("unexpected abstention")
    for label, r, a, b in data:
        if label.startswith("J-branch"):
            if a <= 0:
                return INF, "P <= 0 on a branch in the open quadrant"
            ratios.append(r)
    return max(ratios), f"{len(ratios)} arcs"


# ----------------------------------------------------------------- the rule
def decide(D_expr, R_expr, K=24, verbose=False):
    """Run the rule on analytic D, R.  Returns a dict with L, the degrees used,
    and the verdict ('power', q, B) or ('none',).  ('none',) means
    Delta = 0 for small s, i.e. q_Gamma >= 1, with q_Gamma itself undecided."""
    TD, TR = Taylor(D_expr, K), Taylor(R_expr, K)
    log = []
    L = None
    for k in range(1, K + 1):
        Lk, why = loj_exponent(TD.jet(k))
        log.append(("L", k, Lk, why))
        if Lk < k + 1:
            L = Lk
            break
    if L is None:
        return {"verdict": ("undecided", f"no certificate up to degree {K}"), "log": log}
    kD = k
    assert kD == sp.floor(L), (kD, L)
    m = 0
    while True:
        e = Rat(m + 1) / L
        Rm = TR.jet(m)
        q1 = B1 = None
        kk = kD
        if Rm != 0:
            while True:
                res = num.predict(TD.jet(kk), Rm)
                if res[0] != "abstain":
                    break
                log.append(("J=0", kk, m))
                kk += 1
                if kk > min(K, kD + 4):
                    break
            if res[0] == "abstain":
                m += 1
                continue
            q1, B1 = res[0], res[1]
        log.append(("R", m, kk, q1, e))
        if q1 is not None and q1 < 1 and q1 < e:
            return {"L": L, "kD": kD, "kD_used": kk, "mR": m,
                    "verdict": ("power", q1, B1), "log": log}
        if (q1 is None or q1 >= 1) and e >= 1:
            return {"L": L, "kD": kD, "kD_used": kk, "mR": m,
                    "verdict": ("none",), "log": log}
        m += 1
        if m > K:
            return {"L": L, "verdict": ("undecided", "R degree"), "log": log}


def predicted_degrees(L, q):
    mR = sp.floor(q * L) if (q is not None and q < 1) else sp.ceiling(L) - 1
    return sp.floor(L), mR


if __name__ == "__main__":
    load()
    for name, (D, R) in num.EXAMPLES.items():
        out = decide(D, R)
        print(name, out.get("L"), out.get("kD"), out.get("mR"), out["verdict"])
    # (S5): the no-response verdict does not fix q_Gamma >= 1.  Both pairs read
    # the same jets and give ('none',); exact q_Gamma is 3/2 and 5/2.
    s5 = [decide(c0**2 + c1**2, c0**j) for j in (3, 5)]
    for j, out in zip((3, 5), s5):
        print(f"(S5) R = c0^{j}", out.get("L"), out.get("kD"), out.get("mR"), out["verdict"])
    assert all(o["verdict"] == ("none",) and o["mR"] == 1 for o in s5)
    print("(S5) both no response from the same jets; exact q_Gamma 3/2 vs 5/2 not decided")
