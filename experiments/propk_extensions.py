"""Proposition K past its edges: exact companions to docs/RESEARCH_PROPK_EXTENSIONS.md.

Standard library only. Every Newton computation goes through the repository's own code:
Theorem 3 is ``experiments/feasible_germ_check.decide`` (exact signs), Proposition K's constant is
``gitcalculator.propk.constant``, and the sup that defines B at q >= 1 (where ``constant`` does not
apply) is the same module's ``_sup_2d`` / ``_sup_3d``. What this file adds is

* exact polynomial charts of the pieces of a simplicial cover at a non-simple vertex (Prop K-D);
* B for a qualifying weight with r(w) = q_all at any q_all (Prop K1), and s* = 1/B at q_all = 1;
* the renormalised pair D* = D - s* R of Theorem T;
* Lemma A's best s0 over all assignments;
* exact closed forms (with their sum-of-squares certificates) for the responses the note derives;
* a small theory-free maximizer of s R - D and of rho on [0, L]^2 (log grid, then golden-section
  refinement), used only as an independent check in the tests.

Run ``python experiments/propk_extensions.py`` for a summary table. Nothing here is independently
reviewed.
"""

from __future__ import annotations

import importlib.util
import itertools
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from gitcalculator import propk  # noqa: E402

_spec = importlib.util.spec_from_file_location("feasible_germ_check", ROOT / "experiments" / "feasible_germ_check.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)


# ------------------------------------------------------------------ polynomials as {exponent: Fraction}

def poly(terms):
    """{(i, j, ...): coefficient} with Fraction coefficients and no zero terms."""
    out = {}
    for m, c in terms.items():
        c = Q(c)
        if c:
            out[tuple(m)] = out.get(tuple(m), Q(0)) + c
    return {m: c for m, c in out.items() if c}


def add(*ps):
    out = {}
    for p in ps:
        for m, c in p.items():
            out[m] = out.get(m, Q(0)) + c
    return {m: c for m, c in out.items() if c}


def scale(p, k):
    return {m: c * k for m, c in p.items() if c * k}


def mul(p, q):
    out = {}
    for (a, x), (b, y) in itertools.product(p.items(), q.items()):
        m = tuple(i + j for i, j in zip(a, b))
        out[m] = out.get(m, Q(0)) + x * y
    return {m: c for m, c in out.items() if c}


def power(p, k):
    n = len(next(iter(p)))
    out = {(0,) * n: Q(1)}
    for _ in range(k):
        out = mul(out, p)
    return out


def evaluate(p, x):
    total = Q(0) if all(isinstance(v, (int, Q)) for v in x) else 0.0
    for m, c in p.items():
        t = c if isinstance(total, Q) else float(c)
        for v, e in zip(x, m):
            if e:
                t *= v ** e
        total += t
    return total


def compose(p, linear):
    """p(x) with x_i = sum_j linear[i][j] c_j: the chart of a cone with rays as the columns."""
    n = len(linear[0])
    xs = [poly({tuple(1 if k == j else 0 for k in range(n)): linear[i][j] for j in range(n)}) for i in range(len(linear))]
    out = {}
    for m, c in p.items():
        term = {(0,) * n: c}
        for xi, e in zip(xs, m):
            if e:
                term = mul(term, power(xi, e))
        out = add(out, term)
    return out


# ------------------------------------------------------------------ Theorem 3 and B, through the calculator

def theorem3(D, R):
    """(status, q_all) from the calculator's own exact Theorem 3; ('silent', None) when R has no positive part at all."""
    return fgc.decide(D, R)


def b_constant(D, R, q):
    """B = max over rays with r(w) = q of sup R_w / D_w^q, by propk's own sup routines, for any q > 0.

    Returns (B as float, B^b as Fraction or None, weights)."""
    n = len(next(iter(D)))
    a, b = q.numerator, q.denominator
    best, exact, weights = 0.0, None, []
    for w in sorted(w for w in fgc.candidate_rays(D, R) if min(w) > 0):
        (od, dp), (orr, rp) = fgc.part(D, w), fgc.part(R, w)
        if Q(orr, od) != q:
            continue
        if n == 2:
            found = propk._sup_2d(dp, rp, a, b, fgc)
            if found is None:
                continue
            value_b, form = found
            value = value_b ** (1 / b)
            # form (kappa, rho, E, p) means B^b = kappa * rho^(E/p); keep it when that is rational
            ex = form[0] * form[1] ** (form[2] // form[3]) if form is not None and form[2] % form[3] == 0 else None
        else:
            v = propk._sup_3d(dp, rp, q)
            if v is None:
                continue
            value, ex = v, None
        if value > best * (1 + 1e-12):
            best, exact, weights = value, ex, [w]
        elif value >= best * (1 - 1e-12):
            weights.append(w)
    return best, exact, weights


def propk_c(q, B):
    """C = (1-q) q^(q/(1-q)) B^(1/(1-q)) as a float."""
    q = float(q)
    return (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))


# ------------------------------------------------------------------ Part 1: covers at a non-simple vertex

SQUARE = [(1, 1), (-1, 1), (-1, -1), (1, -1)]           # PR 47's pyramid: apex 0, |x1| <= x3, |x2| <= x3
KITE = [(2, 0), (0, 1), (-1, 0), (0, -1)]               # an irregular four-facet cone, new here


def covers(polygon):
    r = [(Q(p[0]), Q(p[1]), Q(1)) for p in polygon]
    o = (sum(p[0] for p in r) / 4, sum(p[1] for p in r) / 4, Q(1))
    mid = [tuple((a + b) / 2 for a, b in zip(r[i], r[(i + 1) % 4])) for i in range(4)]
    ring = [v for i in range(4) for v in (r[i], mid[i])]
    out = {
        "diag02": [(r[0], r[1], r[2]), (r[0], r[2], r[3])],
        "diag13": [(r[0], r[1], r[3]), (r[1], r[2], r[3])],
        "star": [(r[i], r[(i + 1) % 4], o) for i in range(4)],
        "star8": [(ring[j], ring[(j + 1) % 8], o) for j in range(8)],
    }
    axis = (Q(0), Q(0), Q(1))
    if o != axis:
        out["axis8"] = [(ring[j], ring[(j + 1) % 8], axis) for j in range(8)]
    return out


def chart(p, rays):
    """p(x1, x2, x3) in the chart x = c0 u0 + c1 u1 + c2 u2."""
    linear = [[u[i] for u in rays] for i in range(3)]
    return compose(p, linear)


def silent_n2_prime(D, R):
    """(N2') for a piece with no qualifying weight: no part of R has a zero on the open orthant."""
    rays = fgc.candidate_rays(D, R)
    weights = {w for w in rays if min(w) > 0}
    weights |= {w for w in (tuple(x + y for x, y in zip(a, b)) for a, b in itertools.combinations(sorted(rays), 2))
                if min(w) > 0}
    signs = fgc.face_signs_2d if len(next(iter(D))) == 2 else fgc.face_signs_3d
    for w in weights:
        sign = signs(fgc.part(R, w)[1])
        if sign is None or sign[1] is not False:
            return False
    return True


def piecewise(D, R, polygon):
    """Prop K-D per cover: every piece through the calculator's Theorem 3 and Proposition K.

    For each cover: 'decides' (every piece 'law', 'zero' or silent), q = min over law pieces, and
    B = max of the pieces' B at that q (B_sum is the sum, which the proposition says is wrong)."""
    out = {}
    for name, pieces in covers(polygon).items():
        rows = []
        for rays in pieces:
            Dk, Rk = chart(D, rays), chart(R, rays)
            if not Rk or all(c < 0 for c in Rk.values()):
                rows.append(("silent", None, None))
                continue
            status, q = theorem3(Dk, Rk)
            if status == "zero" and q is None:
                # Silent needs (N2'): no part of R with a zero at any weight. Theorem 3's (N2) only
                # looks below r = 1, and R can be positive in a cancellation channel (random square
                # case rnd2412-01 under the star cover: R = -2x1^2 + 2x1x2x3).
                rows.append(("silent", None, None) if silent_n2_prime(Dk, Rk) else ("unresolved", None, None))
            elif status in ("law", "zero"):
                B = b_constant(Dk, Rk, q)[0]
                rows.append((status, q, B))
            else:
                rows.append((status, q, None))
        decides = all(s in ("law", "zero", "silent") for s, _, _ in rows)
        live = [(q, B) for s, q, B in rows if s in ("law", "zero")]
        entry = {"decides": decides, "pieces": rows}
        if decides and live:
            q = min(q for q, _ in live)
            Bs = [B for qq, B in live if qq == q]
            entry.update(q=q, B=max(Bs), B_sum=sum(Bs), at_q=len(Bs))
        out[name] = entry
    return out


def global_cut(D, R, pieces):
    """Proposition G: one cut for the whole cover (docs/RESEARCH_COVER_RULE.md, section 7).

    Every piece needs (N1), except a piece where R has no qualifying weight and no part with a
    zero (R <= 0 near v there). q_hat is the least qualifying ratio over all pieces and
    cut = min(q_hat, 1) (1 when no piece qualifies). The cover is decided when no piece has a part of R with a zero at a
    ratio below that one cut. Then q = q_hat and B is the largest B among the pieces with q_all = q_hat.
    Every cover that decides piece by piece decides here, and this test, unlike the piece-by-piece one,
    passes to every refinement."""
    rows = []
    for rays in pieces:
        Dk, Rk = chart(D, rays), chart(R, rays)
        r = fgc.theorem3_rows(Dk, Rk) if Rk else []
        if r is None:
            return {"status": "undecided"}
        rows.append((Dk, Rk, r))
    # A piece where R has no qualifying weight and no part with a zero at any weight ((N2'))
    # has R <= 0 near v (Prop K1 with q_all = infinity; that argument does not use (N1)), so it
    # contributes nothing and needs no (N1). piecewise() calls such a piece silent; without this
    # exemption a cover that decides piece by piece could come out 'base' here.
    def exempt(r):
        return fgc.rows_q_all(r) is None and not any(r_sign[1] for _, _, r_sign, _ in r)
    if any(d_sign[1] for *_, r in rows if not exempt(r) for *_, d_sign in r):
        return {"status": "base"}
    qs = [fgc.rows_q_all(r) for *_, r in rows]
    live = [q for q in qs if q is not None]
    q_hat = min(live, default=None)
    cut = 1 if q_hat is None else min(q_hat, 1)
    blocking = [k for k, (*_, r) in enumerate(rows) if fgc.zero_below(r, cut)]
    if blocking:
        return {"status": "unresolved", "q_hat": q_hat, "blocking": blocking}
    if q_hat is None or q_hat >= 1:
        return {"status": "zero", "q_hat": q_hat}
    at_q = [k for k, q in enumerate(qs) if q == q_hat]
    B = max(b_constant(rows[k][0], rows[k][1], q_hat)[0] for k in at_q)
    return {"status": "law", "q": q_hat, "B": B, "at_q": at_q}


def piecewise_global(D, R, polygon):
    """global_cut on each of the standard covers of `polygon`."""
    return {name: global_cut(D, R, pieces) for name, pieces in covers(polygon).items()}


# ------------------------------------------------------------------ Lemma A

def lemma_a_s0(D, R):
    """Lemma A's best s0 over every assignment, or None when its conditions fail."""
    if any(c < 0 for c in D.values()):
        return None
    pos = [(m, c) for m, c in R.items() if c > 0]
    choices = []
    for m, _ in pos:
        divisors = [b for b, d in D.items() if d > 0 and all(x <= y for x, y in zip(b, m))]
        if not divisors:
            return None
        choices.append(divisors)
    if not pos:
        return None
    best = Q(0)
    for assign in itertools.product(*choices):
        T = {}
        for (m, c), b in zip(pos, assign):
            T[b] = T.get(b, Q(0)) + c
        best = max(best, min(D[b] / t for b, t in T.items()))
    return best


# ------------------------------------------------------------------ a small theory-free maximizer (2D)

def _golden(f, lo, hi, iters=80):
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(iters):
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
        else:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
    return (c, fc) if fc > fd else (d, fd)


def direct_delta_2d(D, R, s, L=0.5, lo=-40.0, n=241, rounds=6):
    """max of s R - D on [0, L]^2, no Newton data: log grid on both axes and both edges, then
    alternating golden-section refinement in log coordinates."""
    s = float(s)
    Dl, Rl = {m: float(c) for m, c in D.items()}, {m: float(c) for m, c in R.items()}

    def f(x, y):
        return s * sum(c * x ** m[0] * y ** m[1] for m, c in Rl.items()) - sum(c * x ** m[0] * y ** m[1] for m, c in Dl.items())
    top = math.log(L)
    grid = [lo + (top - lo) * k / (n - 1) for k in range(n)]
    best = (0.0, None)
    starts = []
    for u in grid:
        x = math.exp(u)
        starts.append((f(x, 0.0), u, None))
        starts.append((f(0.0, x), None, u))
        for v in grid:
            starts.append((f(x, math.exp(v)), u, v))
    starts.sort(key=lambda t: -t[0])
    for val, u, v in starts[:8]:
        if val > best[0]:
            best = (val, (u, v))
        if u is None or v is None:
            if u is None:
                vv, fv = _golden(lambda t: f(0.0, math.exp(t)), max(lo, v - 1), min(top, v + 1))
            else:
                vv, fv = _golden(lambda t: f(math.exp(t), 0.0), max(lo, u - 1), min(top, u + 1))
            best = max(best, (fv, None), key=lambda t: t[0])
            continue
        w = 1.0
        for _ in range(rounds):
            u, fu = _golden(lambda t: f(math.exp(t), math.exp(v)), max(lo, u - w), min(top, u + w))
            v, fv = _golden(lambda t: f(math.exp(u), math.exp(t)), max(lo, v - w), min(top, v + w))
            w /= 2
        best = max(best, (fv, (u, v)), key=lambda t: t[0])
    return best[0]


def direct_rho_2d(D, R, t, L=1.0, lo=-40.0, n=161, rounds=5):
    """rho(t) = max{R : D <= t} on [0, L]^2 for a base D with nonnegative coefficients (so D grows
    in c0 and the feasible c0 at fixed c1 is an interval [0, c0max]); no Newton data."""
    t = float(t)
    Dl, Rl = {m: float(c) for m, c in D.items()}, {m: float(c) for m, c in R.items()}

    def Dv(x, y):
        return sum(c * x ** m[0] * y ** m[1] for m, c in Dl.items())

    def Rv(x, y):
        return sum(c * x ** m[0] * y ** m[1] for m, c in Rl.items())

    def c0max(y):
        if Dv(0.0, y) > t:
            return None
        a, b = 0.0, L
        if Dv(b, y) <= t:
            return b
        for _ in range(200):
            m = (a + b) / 2
            a, b = (m, b) if Dv(m, y) <= t else (a, m)
        return a

    def best_at(v):
        y = 0.0 if v is None else math.exp(v)
        top = c0max(y)
        if top is None:
            return -math.inf
        cands = [Rv(top, y), Rv(0.0, y)]
        if top > 0:
            hi = math.log(top)
            u, fu = _golden(lambda z: Rv(math.exp(z), y), max(lo, hi - 30), hi)
            cands.append(fu)
        return max(cands)
    vals = [(best_at(lo + (math.log(L) - lo) * k / (n - 1)), lo + (math.log(L) - lo) * k / (n - 1)) for k in range(n)]
    best = max(best_at(None), max(v for v, _ in vals))
    for val, v in sorted(vals, key=lambda p: -p[0])[:4]:
        vv, fv = _golden(best_at, max(lo, v - 1), min(math.log(L), v + 1))
        best = max(best, fv)
    return best


# ------------------------------------------------------------------ exact closed forms and their certificates

def pyramid_apex_vertices():
    """Vertices of the preset's pyramid {0 <= x0, x1 <= 1, 0 <= x2 <= min(x0, x1, 1-x0, 1-x1)}, exactly."""
    A = [(-1, 0, 0), (0, -1, 0), (1, 0, 0), (0, 1, 0), (0, 0, -1), (1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1)]
    b = [0, 0, 1, 1, 0, 1, 0, 1, 0]
    verts = set()
    for i, j, k in itertools.combinations(range(len(A)), 3):
        M = [list(map(Q, A[i])), list(map(Q, A[j])), list(map(Q, A[k]))]
        rhs = [Q(b[i]), Q(b[j]), Q(b[k])]
        x = _solve3(M, rhs)
        if x is not None and all(sum(Q(a) * v for a, v in zip(A[r], x)) <= b[r] for r in range(len(A))):
            verts.add(tuple(x))
    return sorted(verts)


def _solve3(M, rhs):
    M = [row[:] + [r] for row, r in zip(M, rhs)]
    for col in range(3):
        piv = next((r for r in range(col, 3) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        for r in range(3):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [a - f * c for a, c in zip(M[r], M[col])]
    return [M[i][3] / M[i][i] for i in range(3)]


def pyramid_apex_delta(s):
    """Exact Delta(s) for the pyramid-apex preset (F = x2, G = x0): a linear objective, maximised at a vertex."""
    s = Q(s)
    apex = (Q(1, 2), Q(1, 2), Q(1, 2))
    return max((x[2] + s * x[0]) - (apex[2] + s * apex[0]) for x in pyramid_apex_vertices())


# Sum-of-squares certificates: value - (s R - D) = (sum of nonnegative terms) on the orthant.

def loss_absorption_gap(s, x0, x1):
    """(s-1)^2/8 - (s R - D) for D = x0^4 + x1^4 + x0 x1, R = x0 x1, and its certificate."""
    gap = (s - 1) ** 2 / 8 - (s * x0 * x1 - (x0 ** 4 + x1 ** 4 + x0 * x1))
    cert = (x0 ** 2 - x1 ** 2) ** 2 + 2 * (x0 * x1 - (s - 1) / 4) ** 2
    return gap, cert


def subcritical_gap(eps, c0, c1):
    """4 eps^3/(27 s^2) - (s R - D) for D = c0^2 + c1^2, R = c0^2 - c0^3, s = 1 + eps."""
    s = 1 + eps
    gap = 4 * eps ** 3 / (27 * s ** 2) - (s * (c0 ** 2 - c0 ** 3) - (c0 ** 2 + c1 ** 2))
    a = 2 * eps / (3 * s)
    cert = s * (c0 - a) ** 2 * (c0 + a / 2) + c1 ** 2
    return gap, cert


def interior_sup_gap(eps, c0, c1):
    """(2 eps + eps^2)^2/4 - (s R - D) for D = c0^2 + c1^2 + c0^4, R = 2 c0 c1, s = 1 + eps."""
    s = 1 + eps
    gap = (2 * eps + eps ** 2) ** 2 / 4 - (s * 2 * c0 * c1 - (c0 ** 2 + c1 ** 2 + c0 ** 4))
    cert = (c1 - s * c0) ** 2 + (c0 ** 2 - (2 * eps + eps ** 2) / 2) ** 2
    return gap, cert


# ------------------------------------------------------------------ the cases of the note

def p2(**kw):
    return poly({tuple(int(ch) for ch in k[1:]): v for k, v in kw.items()})


def X(i, j, k):
    return (i, j, k)


# Part 1 (x1, x2, x3 with x3 the axis); expected q and exact C from the note
PART1 = {
    "E1": (poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 4): 1}), poly({X(0, 0, 1): 1}), SQUARE, Q(1, 4), 3 * 4 ** (-4 / 3)),
    "E2": (poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 4): 1}), poly({X(0, 1, 0): 1}), SQUARE, Q(1, 2), 0.25),
    "E3": (poly({X(0, 0, 4): 1, X(2, 0, 0): 1, X(1, 1, 0): -2, X(0, 2, 0): 1}),
           poly({X(1, 0, 0): 1, X(0, 1, 0): 1, X(0, 0, 1): -2, X(0, 0, 2): 1}), SQUARE, Q(1, 2), 0.25),
    "E4": (poly({X(0, 0, 6): 1, X(2, 0, 0): 1, X(1, 1, 0): -2, X(0, 2, 0): 1}),
           poly({X(2, 0, 0): Q(-1, 4), X(1, 1, 0): Q(-1, 2), X(0, 2, 0): Q(-1, 4), X(1, 0, 2): Q(1, 2), X(0, 1, 2): Q(1, 2)}),
           SQUARE, Q(2, 3), 1 / 432),
    "N1-tie-edges": (poly({X(0, 0, 4): 1, X(2, 0, 0): 1, X(1, 1, 0): -2, X(0, 2, 0): 1}), poly({X(1, 1, 0): 1}), SQUARE, Q(1, 2), 0.25),
    "N2-channel-x2": (poly({X(0, 2, 0): 1, X(0, 0, 6): 1}), poly({X(2, 0, 0): -1, X(1, 0, 2): 1}), SQUARE, Q(2, 3), 1 / 432),
    "N3-unequal": (poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 4): 1}), poly({X(1, 0, 0): 1, X(0, 1, 0): Q(1, 2)}), SQUARE, Q(1, 2), 5 / 16),
    "K1-kite": (poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 4): 1}), poly({X(1, 0, 0): 1}), KITE, Q(1, 2), 0.25),
    "K2-kite-signed": (poly({X(4, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 6): 1}),
                       poly({X(2, 0, 0): -1, X(1, 0, 2): 1, X(0, 1, 3): 1}), KITE, Q(2, 3), 1 / 432),
}

# Part 2 (a): rho ~ B t^q at q_all >= 1, with B where it is known in closed form
RHO = {
    "S5a": (p2(c20=1, c02=1), p2(c30=1), Q(3, 2), 1.0),
    "S5b": (p2(c20=1, c02=1), p2(c50=1), Q(5, 2), 1.0),
    "critical-layer": (p2(c20=1, c02=1), p2(c20=1), Q(1), 1.0),
    "loss-absorption": (p2(c40=1, c04=1, c11=1), p2(c11=1), Q(1), 1.0),
    "strict-absorption": (p2(c40=1, c04=1, c11=1), p2(c21=1), Q(5, 4), 4 * 5 ** -1.25),
    "signed-3/2": (p2(c40=1, c04=1), p2(c30=-1, c22=1), Q(3, 2), 4 / 27),
    "signed-4/3": (p2(c60=1, c06=1), p2(c40=-1, c32=1), Q(4, 3), 27 / 256),
}

# Part 2 (b) and Part 3: q_all = 1 cases with the onset law of the renormalised pair
ONSET = {
    # name: D, R, s*, expected status of (D*, R) under the calculator's Theorem 3, gamma', C' (exact or float)
    "loss-absorption": (p2(c40=1, c04=1, c11=1), p2(c11=1), Q(1), "law", Q(2), Q(1, 8)),
    "subcritical": (p2(c20=1, c02=1), p2(c20=1, c30=-1), Q(1), "law", Q(3), Q(4, 27)),
    "A3": (p2(c40=1, c04=1, c11=1), p2(c11=1, c21=-1), Q(1), "law", Q(8, 3), 3 * 2 ** (2 / 3) / 64),
    "A7": (p2(c40=1, c04=1, c11=2), p2(c11=1, c03=-1), Q(2), "law", Q(12, 5), 0.0432545465144),
    "A8": (p2(c60=1, c06=1, c21=1, c13=1), p2(c21=1, c13=2, c32=-1), Q(1, 2), "law", Q(12), 4.28669410151),
    "interior-sup": (p2(c20=1, c02=1, c40=1), p2(c11=2), Q(1), "base", Q(2), Q(1)),
}
ONSET_3D = {
    "absorbed-3d": (poly({X(4, 0, 0): 1, X(0, 4, 0): 1, X(0, 0, 4): 1, X(1, 1, 1): 1}), poly({X(1, 1, 1): 1}), Q(1), Q(4), 1 / 256),
    "boundary-sup-3d": (poly({X(2, 0, 0): 1, X(0, 2, 0): 1, X(0, 0, 2): 1}),
                        poly({X(1, 1, 0): 1, X(0, 0, 2): 1, X(0, 0, 3): -1}), Q(1), Q(3), 4 / 27),
}

# Part 3: Lemma A cases on the square: name -> (D, R, s0, q_all, s*)  (s* None when q_all > 1)
LEMMA_A = {
    "A1": (p2(c40=1, c04=1, c11=1), p2(c11=1), Q(1), Q(1), Q(1)),
    "A2": (p2(c40=1, c04=1, c11=1), p2(c11=1, c21=1), Q(1, 2), Q(1), Q(1)),
    "A3": (p2(c40=1, c04=1, c11=1), p2(c11=1, c21=-1), Q(1), Q(1), Q(1)),
    "A5": (p2(c40=1, c04=1, c11=1), p2(c21=1), Q(1), Q(5, 4), None),
    "A6": (p2(c40=1, c04=1, c11=1), p2(c12=1, c23=1, c30=-1), Q(1, 2), Q(5, 4), None),
    "A7": (p2(c40=1, c04=1, c11=2), p2(c11=1, c03=-1), Q(2), Q(1), Q(2)),
    "A8": (p2(c60=1, c06=1, c21=1, c13=1), p2(c21=1, c13=2, c32=-1), Q(1, 2), Q(1), Q(1, 2)),
    "rndA-31-04": (poly({(0, 6): 1, (1, 3): Q(1, 2), (4, 0): 1}), poly({(1, 3): 2, (1, 5): 1, (2, 7): 1}), Q(1, 6), Q(1), Q(1, 4)),
}


def main():
    print("Part 1: covers at a non-simple vertex (calculator's Theorem 3 and Proposition K per piece)")
    for name, (D, R, polygon, q, C) in PART1.items():
        res = piecewise(D, R, polygon)
        cells = []
        for cov, e in res.items():
            if e["decides"] and "q" in e:
                cells.append(f"{cov}: q={e['q']} C={propk_c(e['q'], e['B']):.10g} (sum would give {propk_c(e['q'], e['B_sum']):.4g})")
            else:
                cells.append(f"{cov}: {'decides' if e['decides'] else 'abstains'}")
        print(f"  {name}: expected q={q}, C={C:.10g}; " + "; ".join(cells))
    print("Part 2 (a): B at q_all >= 1")
    for name, (D, R, q, B) in RHO.items():
        st, qa = theorem3(D, R)
        print(f"  {name}: Theorem 3 {st} q_all={qa}; B={b_constant(D, R, qa)[0]:.12g} (expected {B:.12g})")
    print("Part 2 (b) / 3: threshold and onset")
    for name, (D, R, s_star, st, g, C) in ONSET.items():
        Bf, Bx, _ = b_constant(D, R, Q(1))
        Dst = add(D, scale(R, -s_star))
        st2, q2 = theorem3(Dst, R)
        k = propk.constant(Dst, R, q2, fgc) if st2 == "law" else None
        print(f"  {name}: B={Bf:.12g} (s*={s_star}); D* status {st2}, q'={q2}; C'={k['value'] if k else None} (expected {float(C):.12g})")


if __name__ == "__main__":
    main()
