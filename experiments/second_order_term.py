"""Second-order term of Delta(s) in two variables (companion to docs/RESEARCH_SECOND_ORDER_TERM.md).

Setting: as in Proposition A (feasible_side_polar_numeric.py), a simple vertex in the edge chart
c = (c0, c1) >= 0, D >= 0 vanishing only at 0, R(0) = 0, polynomial data.

Claim being checked (the two-term formula of section 1 of the note). Along the winning half-branch of
Gamma n {R > 0} put Phi = R / D^q.  Expanded in powers of t = D along the branch,
    Phi = B (1 + c t^eps + ...),          so  rho(t) = B t^q (1 + c t^eps + ...)
exactly, and
    Delta(s) = Delta0(s) [1 + c/(1-q) (q B s)^(eps/(1-q)) + o(s^(eps/(1-q)))],
    Delta0(s) = (1-q) q^(q/(1-q)) (B s)^(1/(1-q)).
When several branches tie at (q, B), the winner is the branch whose series
rho_beta(t)/(B t^q) is lexicographically largest.

What this script does, for each example:
 1. enumerates the half-branches of Gamma (both axes and the real branches of
    J = 0 in the open quadrant) by Newton-Puiseux, as feasible_side_polar_numeric.py does, but
    keeps the whole substitution and solves the last step by power series, so
    each branch comes with R(T), D(T) as power series in its parameter T;
 2. for each branch with R > 0 forms rho_beta(t) = t^q * Phi(T(t)) as a series
    in z = t^(1/L) (L = lcm of the T-orders of D), and takes the winner;
 3. predicts Delta(s) two ways: the two-term formula above, and the Legendre
    transform max_t (s rho_series(t) - t) of the truncated series ("series");
 4. compares with feasible_side_polar_numeric.direct_delta, the theory-free maximization.

Exact (sympy) arithmetic: J and its factorization.  Numerical (mpmath): edge
roots, the power series, the maximizations.  Numerical evidence only.

Run from the repository root (needs sympy and mpmath, which are not
dependencies of this project; tests/test_second_order_term.py skips without them):
      python experiments/second_order_term.py           (all examples, ~16 min)
      python experiments/second_order_term.py --quick   (fewer s values)
      python experiments/second_order_term.py --random  (the 30 seeded pairs)
      python experiments/second_order_term.py "box"     (one example by name)

The exit status is 1, after the full report, if any example disagrees (see
`judge`): when a second term is predicted, (Delta/Delta0 - 1)/s^theta at the
smallest s where the predicted term K s^theta is at least 1e-30 (well above
the working precision of the direct maximization) must be within 2% of K;
when none is predicted, |Delta/Delta0 - 1| must be below 1e-30 at every s;
the Legendre transform of the series must match Delta to 1e-6 at every
s <= 1e-6; and when no response is predicted (random pairs), the direct
Delta must be below 1e-150 at the smallest s.
Outputs of the full runs: experiments/second_order_term_output.txt and
experiments/second_order_term_random_output.txt.
"""
import math
import os
import sys
from fractions import Fraction

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import feasible_side_polar_numeric as NR  # noqa: E402  (read-only reuse; sets mp.dps = 120)

c0, c1 = NR.c0, NR.c1
Rat = sp.Rational
M = 48            # series length kept beyond the leading term
TOL = mp.mpf(10) ** -40


# ------------------------------------------------------------ power series
def s_mul(a, b, n):
    out = [mp.mpf(0)] * n
    for i, x in enumerate(a[:n]):
        if x == 0:
            continue
        for j, y in enumerate(b[: n - i]):
            out[i + j] += x * y
    return out


def s_pow1(f, r, n):
    """(f)^r for a series with f[0] = 1 (J.C.P. Miller recurrence)."""
    f = (f + [mp.mpf(0)] * n)[:n]
    g = [mp.mpf(1)] + [mp.mpf(0)] * (n - 1)
    for k in range(1, n):
        acc = mp.mpf(0)
        for j in range(1, k + 1):
            acc += (j * (r + 1) - k) * f[j] * g[k - j]
        g[k] = acc / k
    return g


def s_eval_poly(P, U, n):
    """sum a_ij T^i U(T)^j as a series in T up to T^(n-1). U has U[0] = 0."""
    out = [mp.mpf(0)] * n
    pw = {0: [mp.mpf(1)] + [mp.mpf(0)] * (n - 1)}
    for (i, j), a in P.items():
        if i >= n:
            continue
        if j not in pw:
            k = max(pw)
            cur = pw[k]
            while k < j:
                cur = s_mul(cur, U, n)
                k += 1
                pw[k] = cur
        term = pw[j]
        for m in range(n - i):
            out[i + m] += a * term[m]
    return out


def solve_U(P, n):
    """Power series U(T), U(0) = 0, with P(T, U(T)) = 0, when P/T^imin has a simple
    root at u = 0 for T = 0."""
    imin = min(i for i, _ in P)
    A = {(i - imin, j): a for (i, j), a in P.items()}
    lam = A.get((0, 1), mp.mpf(0))
    if abs(lam) < TOL:
        raise RuntimeError("not a simple root")
    U = [mp.mpf(0)] * n
    for _ in range(n + 2):
        r = s_eval_poly(A, U, n)
        U = [U[k] - r[k] / lam for k in range(n)]
        U[0] = mp.mpf(0)
    return U


def order_and_series(S):
    """(order, coefficient, normalized series with leading 1) of a series list."""
    # scale from the first few coefficients only: late coefficients of a branch
    # series can grow geometrically and must not swamp the zero test
    top = max([abs(x) for x in S[:8]] + [mp.mpf(1)])
    for k, x in enumerate(S):
        if abs(x) > TOL * top:
            return k, x, [y / x for y in S[k:]]
    return None


# ------------------------------------------------------------ branches
def branches(D, R):
    """List of (label, Rser, Dser): series in a branch parameter T (lists from T^0)."""
    out = []
    n_total = 3 * M
    # the two axes
    for label, sub, var in (("axis c1=0", {c1: 0}, c0), ("axis c0=0", {c0: 0}, c1)):
        r = sp.Poly(sp.expand(R.subs(sub)), var)
        d = sp.Poly(sp.expand(D.subs(sub)), var)
        if r.is_zero:
            continue
        rs = [mp.mpf(0)] * n_total
        ds = [mp.mpf(0)] * n_total
        for (k,), a in r.terms():
            if k < n_total:
                rs[k] = mp.mpf(sp.Rational(a).p) / sp.Rational(a).q
        for (k,), a in d.terms():
            if k < n_total:
                ds[k] = mp.mpf(sp.Rational(a).p) / sp.Rational(a).q
        out.append((label, rs, ds))
    J = sp.expand(sp.diff(R, c0) * sp.diff(D, c1) - sp.diff(R, c1) * sp.diff(D, c0))
    if J == 0:
        raise RuntimeError("J vanishes identically")
    Dd, Rd = NR.to_dict(D), NR.to_dict(R)
    for f, _ in sp.factor_list(J)[1]:
        if f in (c0, c1) or sp.Poly(f, c0, c1).total_degree() == 0:
            continue
        if sp.rem(sp.Poly(R, c0, c1), sp.Poly(f, c0, c1)).is_zero:
            continue
        fs = sp.sstr(f)

        def walk(P, Dp, Rp, stage, depth, path):
            if depth > 40:
                raise RuntimeError("branch did not resolve")
            k, jmin, edges = NR.lower_edges(P)
            if stage > 0 and jmin >= 1:          # exact component u = 0
                U = [mp.mpf(0)] * n_total
                out.append((f"J: {fs} {path} exact", s_eval_poly(Rp, U, n_total),
                            s_eval_poly(Dp, U, n_total)))
            for q, p, on_edge in edges:
                jlow = min(j for _, j, _ in on_edge)
                phi = {j - jlow: a for _, j, a in on_edge}
                for xi, mult in NR.real_roots(phi):
                    if stage == 0 and xi <= 0:
                        continue
                    P1 = NR.slide(P, q, p, xi)
                    D1 = NR.slide(Dp, q, p, xi)
                    R1 = NR.slide(Rp, q, p, xi)
                    pth = path + [f"({p}/{q},{mp.nstr(xi, 6)})"]
                    if mult == 1:
                        U = solve_U(P1, n_total)
                        out.append((f"J: {fs} {''.join(pth)}", s_eval_poly(R1, U, n_total),
                                    s_eval_poly(D1, U, n_total)))
                        continue
                    walk(P1, D1, R1, stage + 1, depth + 1, pth)

        walk(NR.to_dict(f), Dd, Rd, 0, 0, [])
    return out


def rho_series(Rser, Dser):
    """For one branch: (q, B, L, coeffs) with rho(t)/(B t^q) = sum coeffs[k] z^k,
    z = t^(1/L), where L = ord_T D.  Returns None if R <= 0 on the branch."""
    oR = order_and_series(Rser)
    oD = order_and_series(Dser)
    if oR is None or oD is None:
        return None
    al, a, r = oR
    de, b, d = oD
    if a <= 0:
        return None
    q = Fraction(al, de)
    n = M
    # Phi/(a b^-q) = r(T) * d(T)^(-q);   w = (D/b)^(1/de) = T * d(T)^(1/de)
    phi = s_mul(r, s_pow1(d, -mp.mpf(q.numerator) / q.denominator, n), n)
    h = s_pow1(d, mp.mpf(1) / de, n)          # w = T h(T)
    # invert: T = w k(w);  fixed point T = w / h(T)
    hinv = s_pow1(h, -1, n)
    Tw = [mp.mpf(0), mp.mpf(1)] + [mp.mpf(0)] * (n - 2)
    for _ in range(n + 2):
        # compose hinv(T(w)) and multiply by w
        comp = compose(hinv, Tw, n)
        Tw = [mp.mpf(0)] + comp[: n - 1]
    phiw = compose(phi, Tw, n)               # in powers of w = (t/b)^(1/de)
    # rewrite in z = t^(1/de): w^k = b^(-k/de) z^k
    coeffs = [phiw[k] * mp.mpf(b) ** (-mp.mpf(k) / de) for k in range(n)]
    B = mp.mpf(a) * mp.mpf(b) ** (-mp.mpf(q.numerator) / q.denominator)
    return q, B, de, coeffs


def compose(f, g, n):
    """f(g(w)) with g[0] = 0."""
    out = [mp.mpf(0)] * n
    pw = [mp.mpf(1)] + [mp.mpf(0)] * (n - 1)
    for k in range(n):
        if k > 0:
            pw = s_mul(pw, g, n)
        if f[k] != 0:
            for m in range(n):
                out[m] += f[k] * pw[m]
    return out


def spread(coeffs, L_from, L_to, n):
    """Series in t^(1/L_from) -> series in t^(1/L_to), L_from | L_to."""
    k = L_to // L_from
    out = [mp.mpf(0)] * n
    for i, x in enumerate(coeffs):
        if i * k < n:
            out[i * k] = x
    return out


def winner(D, R):
    data = []
    for label, Rs, Ds in branches(D, R):
        rs = rho_series(Rs, Ds)
        if rs is not None:
            data.append((label, *rs))
    if not data:
        return None
    q = min(d[1] for d in data)
    if q >= 1:
        return {"q": q, "none": True, "branches": data}
    top = [d for d in data if d[1] == q]
    Bmax = max(d[2] for d in top)
    tied = [d for d in top if abs(d[2] - Bmax) < mp.mpf(10) ** -30 * Bmax]
    L = 1
    for d in tied:
        L = L * d[3] // math.gcd(L, d[3])
    n = M
    series = [(d[0], spread(d[4], d[3], L, n)) for d in tied]

    def key(s):
        return [mp.nint(x * 10**30) for x in s[1]]
    best = max(series, key=key)
    return {"q": q, "B": Bmax, "L": L, "series": best[1], "label": best[0],
            "tied": [s[0] for s in series], "branches": data}


# ------------------------------------------------------------ direct maximization
def direct_delta(D, R, s, ngrid=720):
    """Theory-free max_{c >= 0} (s R - D), as feasible_side_polar_numeric.direct_delta (exact inner
    maximum over c0 through the real roots of d/dc0), but the outer search over c1
    refines EVERY local maximum of the grid, not only the best grid point.
    feasible_side_polar_numeric.direct_delta refines only the best grid point, and with two nearly
    tied narrow valleys it can settle on the wrong one (see the note, section 5)."""
    with mp.workdps(90):
        sv = mp.mpf(s.p) / s.q
        g = sp.expand(sp.Symbol("S") * R - D)
        P = sp.Poly(g, c0)
        cf = [sp.lambdify((c1, "S"), x, "mpmath") for x in P.all_coeffs()]
        dP = sp.Poly(sp.diff(g, c0), c0)
        dcf = [sp.lambdify((c1, "S"), x, "mpmath") for x in dP.all_coeffs()]

        def inner(y):
            cs = [f(y, sv) for f in cf]
            best = NR.polyval_desc(cs, mp.mpf(0))
            dcs = [f(y, sv) for f in dcf]
            while dcs and dcs[0] == 0:
                dcs = dcs[1:]
            while dcs and dcs[-1] == 0:
                dcs = dcs[:-1]
            if len(dcs) > 1:
                for r in NR.polyroots_desc(dcs, maxsteps=2000, extraprec=400):
                    if abs(mp.im(r)) < mp.mpf(10) ** -40 * (1 + abs(r)) and mp.re(r) > 0:
                        best = max(best, NR.polyval_desc(cs, mp.re(r)))
            return best

        best = inner(mp.mpf(0))
        grid = [mp.mpf(10) ** (-45 + 45 * mp.mpf(k) / ngrid) for k in range(ngrid + 1)]
        vals = [inner(y) for y in grid]
        best = max(best, max(vals))
        top = max(vals)
        phi = (mp.sqrt(5) - 1) / 2
        for k in range(len(grid)):
            left = vals[k - 1] if k > 0 else -mp.inf
            right = vals[k + 1] if k + 1 < len(grid) else -mp.inf
            if not (vals[k] >= left and vals[k] >= right) or vals[k] <= 0:
                continue
            if vals[k] < top * (1 - mp.mpf("0.5")):     # far below the best: skip
                continue
            a = mp.log(grid[max(k - 1, 0)])
            b = mp.log(grid[min(k + 1, len(grid) - 1)])
            for _ in range(90):
                m1, m2 = b - phi * (b - a), a + phi * (b - a)
                if inner(mp.e ** m1) > inner(mp.e ** m2):
                    b = m2
                else:
                    a = m1
            best = max(best, inner(mp.e ** ((a + b) / 2)))
        return best


# ------------------------------------------------------------ predictions
def first_correction(w):
    for k in range(1, len(w["series"])):
        if abs(w["series"][k]) > mp.mpf(10) ** -30:
            return Fraction(k, w["L"]), w["series"][k]
    return None, mp.mpf(0)


def delta0(q, B, s):
    qq = mp.mpf(q.numerator) / q.denominator
    return (1 - qq) * qq ** (qq / (1 - qq)) * (B * s) ** (1 / (1 - qq))


def legendre(w, s, nterms=30):
    """max_t (s rho(t) - t) with rho the truncated series; Newton on log t."""
    qq = mp.mpf(w["q"].numerator) / w["q"].denominator
    B, L, cs = w["B"], w["L"], w["series"][:nterms]

    def rho(t):
        z = t ** (mp.mpf(1) / L)
        return B * t ** qq * sum(c * z**k for k, c in enumerate(cs))
    t0 = (qq * B * s) ** (1 / (1 - qq))
    f = lambda x: s * rho(mp.e**x) - mp.e**x
    try:
        x = mp.findroot(lambda x: mp.diff(f, x), mp.log(t0))
    except ValueError:       # truncated series not usable at this s (s too large)
        return mp.nan
    return f(x)


EXAMPLES = {
    # rows of the note's table (feasible_side_polar_numeric.EXAMPLES) plus constructed cases
    "simplex": (c0**4 + c1**2, c0),
    "unit square": ((c0 - c1)**2 + c0**4, c0),
    "box": ((c0 + c1)**2 + c0**4, c0),
    "kappa=1/4": (c0**6 + c1**6, -c0**2 + c0*c1**2 - Rat(1, 4)*c1**4 + c1**5),
    "audit": (c0**6 + c1**6, -c0**2 + c0*c1**2),
    "fastest t=1": (c0**6 + c1**6, -c0**3 + c0*c1**3 + c1**5),
    "x^2+y^6": (c0**2 + c1**6, -c0**2 + c0*c1**2),
    "simplex, R=c0+c0^2": (c0**4 + c1**2, c0 + c0**2),
    "simplex, D+c0^5": (c0**4 + c0**5 + c1**2, c0),
    "random 11": (c0**4 + c0**2*c1**2 + c1**2, -c0**4 + 2*c0**2 + c0),
    "random 00": (c0**4 + c0**2 - 4*c0*c1 + c1**3 + 4*c1**2, c0*c1 + c1),
    "random 07": (c0**5 + c0**4 - c0**2*c1 + c1**2, c0**2 + c1**3),
    # two valleys c1 = c0 and c1 = 2 c0 tie at (q, B) = (1/4, 1); mu breaks the tie
    "tie, mu=0": ((c1 - c0)**2*(c1 - 2*c0)**2 + c0**4, c0),
    "tie, mu=+1/2": ((c1 - c0)**2*(c1 - 2*c0)**2 + c0**4, c0 + Rat(1, 2)*c1**2),
    "tie, mu=-1/2": ((c1 - c0)**2*(c1 - 2*c0)**2 + c0**4, c0 - Rat(1, 2)*c1**2),
    # both corrections negative: the branch whose correction starts later wins
    "tie, later eps": ((c1 - c0)**2*(c1 - 2*c0)**2 + c0**4, c0 - (c1 - c0)**2),
}


REL_TOL = mp.mpf("0.02")      # (Delta/Delta0 - 1)/s^theta against K
VISIBLE = mp.mpf(10) ** -30     # smallest |K s^theta| that the direct maximization resolves
EXACT = mp.mpf(10) ** -30       # |Delta/Delta0 - 1| when Delta = Delta0 exactly
SERIES_TOL = mp.mpf(10) ** -6   # Legendre of the series against Delta, for s <= 1e-6


def judge(theta, K, svals, rels, sers=None):
    """Problems (empty if none) for one example: rels[i] = Delta/Delta0 - 1 at
    svals[i], sers[i] = Legendre of the series / Delta - 1 (or None)."""
    out = []
    if theta is None:
        bad = [mp.nstr(r, 3) for r in rels if not abs(r) < EXACT]
        if bad:
            out.append("no second term predicted, but Delta/Delta0 - 1 = " + ", ".join(bad))
    else:
        th = mp.mpf(theta.numerator) / theta.denominator
        usable = [(s, r) for s, r in zip(svals, rels)
                  if abs(K) * (mp.mpf(s.p) / s.q) ** th >= VISIBLE]
        if not usable:
            out.append("no s large enough to see the second term K s^theta")
        else:
            s, r = min(usable, key=lambda sr: sr[0])
            meas = r / (mp.mpf(s.p) / s.q) ** th
            if not abs(meas / K - 1) <= REL_TOL:
                out.append(f"at s={mp.nstr(mp.mpf(s.p) / s.q, 3)} measured {mp.nstr(meas, 8)}, "
                           f"predicted K={mp.nstr(K, 8)}")
    if sers is not None:
        for s, e in zip(svals, sers):
            if mp.mpf(s.p) / s.q <= mp.mpf(10) ** -6 and not abs(e) < SERIES_TOL:
                out.append(f"series Legendre off by {mp.nstr(e, 3)} at s={mp.nstr(mp.mpf(s.p) / s.q, 3)}")
    return out


def report(name, problems):
    for p in problems:
        print(f"   DISAGREEMENT ({name}): {p}")
    return not problems


def run(name, D, R, svals):
    w = winner(D, R)
    print(f"\n== {name}:  D = {sp.sstr(D)},  R = {sp.sstr(R)}")
    for lab, q, B, L, cs in w["branches"]:
        eps, cc = None, 0
        for k in range(1, len(cs)):
            if abs(cs[k]) > mp.mpf(10) ** -30:
                eps, cc = Fraction(k, L), cs[k]
                break
        print(f"   branch {lab:40s} q={str(q):5s} B={mp.nstr(B, 10):14s} "
              f"first correction c*t^eps: eps={eps}, c={mp.nstr(cc, 10)}")
    if w.get("none"):
        print("   q >= 1: no response")
        return True
    q, B = w["q"], w["B"]
    qq = mp.mpf(q.numerator) / q.denominator
    eps, c = first_correction(w)
    print(f"   winner: {w['label']}  (tied at q,B: {len(w['tied'])})")
    if eps is None:
        print(f"   q={q}, B={mp.nstr(B, 12)}; rho = B t^q exactly on the winner -> Delta = Delta0")
        K, theta = mp.mpf(0), None
    else:
        theta = eps / (1 - Fraction(q))
        K = c / (1 - qq) * (qq * B) ** (mp.mpf(theta.numerator) / theta.denominator)
        print(f"   q={q}, B={mp.nstr(B, 12)}, eps={eps}, c={mp.nstr(c, 12)}  ->  "
              f"Delta/Delta0 = 1 + K s^theta,  theta={theta}, K={mp.nstr(K, 12)}")
    print(f"   {'s':>8s} {'Delta direct':>22s} {'Delta/Delta0-1':>16s} {'pred K s^th':>14s} "
          f"{'(D/D0-1)/s^th':>15s} {'series rel.err':>15s}")
    rels, sers = [], []
    for s in svals:
        sv = mp.mpf(s.p) / s.q
        d = direct_delta(D, R, s)
        d0 = delta0(q, B, sv)
        rel = d / d0 - 1
        pred = K * sv ** (mp.mpf(theta.numerator) / theta.denominator) if theta else mp.mpf(0)
        meas = rel / sv ** (mp.mpf(theta.numerator) / theta.denominator) if theta else mp.mpf(0)
        ser = legendre(w, sv)
        rels.append(rel)
        sers.append(ser / d - 1)
        print(f"   {mp.nstr(sv, 3):>8s} {mp.nstr(d, 16):>22s} {mp.nstr(rel, 8):>16s} "
              f"{mp.nstr(pred, 8):>14s} {mp.nstr(meas, 10):>15s} {mp.nstr(ser / d - 1, 4):>15s}")
    return report(name, judge(theta, K, svals, rels, sers))


def run_compact(name, D, R, svals):
    """One line per pair: predicted K, theta; measured (Delta/Delta0-1)/s^theta."""
    w = winner(D, R)
    if w is None or w.get("none"):
        print(f"{name:10s} no response predicted"
              f"   D = {sp.sstr(D)}   R = {sp.sstr(R)}")
        d = direct_delta(D, R, min(svals))
        if not d <= mp.mpf(10) ** -150:
            return report(name, [f"no response predicted, but direct Delta = {mp.nstr(d, 5)}"])
        return True
    q, B = w["q"], w["B"]
    qq = mp.mpf(q.numerator) / q.denominator
    eps, c = first_correction(w)
    if eps is None:
        theta, K = None, mp.mpf(0)
    else:
        theta = eps / (1 - Fraction(q))
        K = c / (1 - qq) * (qq * B) ** (mp.mpf(theta.numerator) / theta.denominator)
    meas, sererr, rels, sers = [], mp.mpf(0), [], []
    for s in svals:
        sv = mp.mpf(s.p) / s.q
        d = direct_delta(D, R, s)
        rel = d / delta0(q, B, sv) - 1
        meas.append(rel / sv ** (mp.mpf(theta.numerator) / theta.denominator) if theta else rel)
        rels.append(rel)
        sers.append(legendre(w, sv) / d - 1)
        sererr = max(sererr, abs(sers[-1]))
    print(f"{name:10s} q={str(q):5s} B={mp.nstr(B, 8):11s} eps={str(eps):5s} theta={str(theta):5s} "
          f"K={mp.nstr(K, 8):12s} measured: " + "  ".join(mp.nstr(m, 8) for m in meas)
          + f"   series max rel.err {mp.nstr(sererr, 3)}  tied={len(w['tied'])}")
    print(f"           D = {sp.sstr(D)}   R = {sp.sstr(R)}")
    return report(name, judge(theta, K, svals, rels, sers))


if __name__ == "__main__":
    if "--random" in sys.argv:
        # the same 30 seeded pairs as feasible_side_polar_numeric.py (same generator and seed)
        import random
        rng = random.Random(20261213)
        sv = [Rat(1, 10**6), Rat(1, 10**8), Rat(1, 10**10)]
        print("random pairs of feasible_side_polar_numeric.py; measured = (Delta/Delta0-1)/s^theta at s=1e-6,1e-8,1e-10"
              " (= Delta/Delta0-1 when theta is None)")
        bad = 0
        for k in range(30):
            D, R = NR.random_pair(rng, k % 5 != 4)
            bad += not run_compact(f"random {k:02d}", D, R, sv)
        print(f"\n30 random pairs, {bad} disagreements")
        sys.exit(1 if bad else 0)
    quick = "--quick" in sys.argv
    exps = [4, 6, 8] if quick else [3, 4, 5, 6, 8, 10, 12]
    svals = [Rat(1, 10**e) for e in exps]
    only = [a for a in sys.argv[1:] if not a.startswith("--")]
    bad = n = 0
    for name, (D, R) in EXAMPLES.items():
        if only and name not in only:
            continue
        n += 1
        bad += not run(name, sp.expand(D), sp.expand(R), svals)
    if only and not n:
        print(f"no example named {only}")
        sys.exit(2)
    print(f"\n{n} examples, {bad} disagreements")
    sys.exit(1 if bad else 0)
