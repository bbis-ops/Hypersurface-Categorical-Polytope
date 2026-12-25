"""Numeric checks for docs/RESEARCH_COVER_RULE.md (needs sympy and mpmath).

1. The exact three-variable sign test (experiments/cover_rule_numeric/exactsign.py) on known parts,
   and agreement with the calculator's own test wherever the calculator decides.
2. Exact Theorem 3 on every piece of every cover for six of PR 70's cases: Theorem S's linear test
   equals the exact (N1) verdict, the arrangement rule implies (N1), Lemma F is never violated by a
   decided piece and explains every failing one, and the deciding covers are the ones the note lists.
3. E4 under diag02 fails exactly at R's channel tangent (ratio 1/3 on the wall a-c).
4. Proposition K2: the certificate R <= (1/4 + x3^2) D^(2/3), its identities, and the direct maximum
   over the kite pyramid between the two bounds.
5. CE1 and CE2: no cover decides, and the direct maximum equals the exact Delta.
"""
from __future__ import annotations

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import importlib.util  # noqa: E402
import random  # noqa: E402
from fractions import Fraction as Q  # noqa: E402

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

from conftest import ROOT, numeric_dir  # noqa: E402

numeric_dir("propk_extensions_numeric")
numeric_dir("cover_rule_numeric")
import part1_nonsimple as p1  # noqa: E402
from criteria import arrangement, face_violations, s_criterion  # noqa: E402
from exactdecide import decide, fgc  # noqa: E402
from exactsign import exact_signs  # noqa: E402

_spec = importlib.util.spec_from_file_location("propk_extensions", ROOT / "experiments" / "propk_extensions.py")
E = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(E)

x1, x2, x3 = p1.x1, p1.x2, p1.x3
DECIDED = ("law", "zero", "silent")


def todict(e):
    P = sp.Poly(sp.expand(e), x1, x2, x3)
    return {tuple(int(a) for a in m): Q(str(sp.Rational(c))) for m, c in P.terms() if c != 0}


def F(d):
    return {k: Q(v) for k, v in d.items()}


# ------------------------------------------------------------------ 1. exact signs

KNOWN = [
    ({(2, 0, 0): -4, (1, 0, 1): 4, (0, 0, 2): -1}, (False, True)),              # -(2a - c)^2
    ({(4, 0, 0): 16, (3, 0, 1): -32, (2, 0, 2): 24, (1, 0, 3): -8, (0, 0, 4): 1, (0, 2, 0): 1}, (True, False)),
    ({(2, 0, 0): 1, (1, 1, 0): -1, (0, 2, 0): 1}, (True, False)),                # a^2 - ab + b^2
    ({(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): -1}, (True, True)),                 # a^2 + b^2 - c^2
    ({(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 2, (1, 0, 1): -2, (0, 1, 1): -2}, (True, True)),  # isolated zero
    ({(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 3, (1, 0, 1): -2, (0, 1, 1): -2}, (True, False)),
    ({(0, 2, 0): -1, (2, 1, 0): 1, (4, 0, 0): -1}, (False, False)),              # K2, axis8
]


@pytest.mark.parametrize("part, want", KNOWN)
def test_exact_signs_on_known_parts(part, want):
    assert exact_signs(F(part)) == want


def test_exact_signs_agree_with_the_calculator_where_it_decides():
    seen, decided = set(), 0
    for name in ("K2-kite-signed", "E4"):
        D, R, poly, _ = p1.CASES[name]
        D, R = todict(D), todict(R)
        for pieces in E.covers(poly).values():
            for rays in pieces:
                Dk, Rk = E.chart(D, rays), E.chart(R, rays)
                for w in E.fgc.candidate_rays(Dk, Rk):
                    if min(w) <= 0:
                        continue
                    for P in (Dk, Rk):
                        part = fgc.part(P, w)[1]
                        key = tuple(sorted(part.items()))
                        if key in seen:
                            continue
                        seen.add(key)
                        calc = fgc.face_signs_3d(part)
                        ex = exact_signs(part)
                        if calc is not None:
                            assert calc[0] == ex[0], part
                            if calc[1] is not None:
                                assert calc[1] == ex[1], part
                                decided += 1
    assert decided >= 20


# ------------------------------------------------------------------ 2. covers, piece by piece

def powersum(Dx):
    """D = sum a l(x)^k for the D's of PR 70's cases (completing the square where needed)."""
    terms = dict(sp.Poly(sp.expand(Dx), x1, x2, x3).terms())
    N = [m[2] for m in terms if m[0] == m[1] == 0][0]
    out = [(Q(1), (0, 0, 1), N)]
    a, b, c = (Q(str(terms.get(m, 0))) for m in ((2, 0, 0), (0, 2, 0), (1, 1, 0)))
    if (4, 0, 0) in terms:
        out += [(Q(1), (1, 0, 0), 4), (Q(1), (0, 1, 0), 2)]
    elif a:
        out.append((a, (1, c / (2 * a), 0), 2))
        if b - c * c / (4 * a):
            out.append((b - c * c / (4 * a), (0, 1, 0), 2))
    elif b:
        out.append((b, (0, 1, 0), 2))
    rebuilt = sum(sp.Rational(str(aa)) * sum(sp.Rational(str(Q(v))) * xi for v, xi in zip(l, (x1, x2, x3))) ** k
                  for aa, l, k in out)
    assert sp.expand(rebuilt - Dx) == 0
    return out


CASES = dict(p1.CASES)
CASES.update(p1.random_cases(12, 2412))
COVER_CASES = {   # case: the covers that decide (PR 70's table, exact signs)
    "E4": {"star", "star8"},
    "N2-channel-x2": {"star8"},
    "K1-kite-axis": {"axis8"},
    "K2-kite-signed": {"axis8"},
    "rnd2412-01": {"star8"},
    "rnd2412-05": {"axis8"},
}


@pytest.mark.parametrize("name", list(COVER_CASES))
def test_theorem_s_lemma_f_and_deciding_covers(name):
    Dx, Rx, poly, _ = CASES[name]
    D, R = todict(Dx), todict(Rx)
    ps = powersum(Dx)
    deciding = set()
    for cov, pieces in E.covers(poly).items():
        ok = True
        for rays in pieces:
            Dk, Rk = E.chart(D, rays), E.chart(R, rays)
            st, q, _ = decide(Dk, Rk)
            S, _ = s_criterion(ps, rays)
            if st != "silent":
                assert (st != "base") == S, (cov, rays, st)          # Theorem S (1) is exact
            if arrangement(ps, rays):
                assert st != "base", (cov, rays)                       # Theorem S (2)
            cut = float("inf") if q is None else min(q, Q(1))
            viol = face_violations(Dk, Rk, cut) if st != "silent" else []
            if st in DECIDED:
                assert not viol, (cov, rays, viol)                     # Lemma F is necessary
            else:
                assert viol, (cov, rays, st)                           # and explains the failure here
            ok &= st in DECIDED
        if ok:
            deciding.add(cov)
    assert deciding == COVER_CASES[name]


# ------------------------------------------------------------------ 3. E4 under diag02

def test_e4_diag02_fails_at_the_channel_tangent():
    Dx, Rx, poly, _ = CASES["E4"]
    D, R = todict(Dx), todict(Rx)
    rays = E.covers(poly)["diag02"][0]
    st, q, bad = decide(E.chart(D, rays), E.chart(R, rays))
    assert st == "unresolved" and q == 2          # this piece alone has q_all = 2, so cut = 1
    assert Q(1, 3) in {low["r"] for _, low in bad}
    # the axis o = (0, 0, 1) is the midpoint of the wall a-c, not a ray
    assert [Q(v) for v in rays[0]] == [1, 1, 1] and [Q(v) for v in rays[2]] == [-1, -1, 1]


# ------------------------------------------------------------------ 4. Proposition K2

def test_k2_certificate_identities_and_random_points():
    lam, y = sp.symbols("lam y", real=True)
    assert sp.expand(x3**4 / 4 - (x1 * x3**2 - x1**2) - (x1 - x3**2 / 2)**2) == 0
    a, b = sp.symbols("a b", positive=True)
    t = (2 * a / (3 * b))**3
    assert sp.simplify(a * t**sp.Rational(2, 3) - b * t - 4 * a**3 / (27 * b**2)) == 0
    h, s = sp.symbols("h s", positive=True)
    D = x1**4 + x2**2 + x3**6
    R = -x1**2 + x1 * x3**2 + x2 * x3**3
    arc = (s * R - D).subs({x1: h**2 / 2, x2: 0, x3: h}).subs(h, sp.sqrt(s / 6))
    assert sp.expand(arc - (s**3 / 432 - s**4 / 20736)) == 0
    rng = random.Random(25)
    worst = 0.0
    for _ in range(50000):
        X = [rng.uniform(-1, 1) * 10 ** rng.uniform(-5, 0) for _ in range(3)]
        if rng.random() < 0.5:
            hh = 10 ** rng.uniform(-4, 0)
            X = [hh * hh / 2 * (1 + rng.uniform(-1e-3, 1e-3)), rng.uniform(-1, 1) * hh**3, hh]
        Dv = X[0]**4 + X[1]**2 + X[2]**6
        Rv = -X[0]**2 + X[0] * X[2]**2 + X[1] * X[2]**3
        worst = max(worst, Rv / ((0.25 + X[2]**2) * Dv ** (2 / 3)))
    assert worst <= 1 + 1e-12


@pytest.mark.parametrize("s", [1e-3, 1e-6])
def test_k2_direct_maximum_between_the_bounds(s):
    Dx, Rx, poly, _ = CASES["K2-kite-signed"]
    v, _ = p1.direct(Dx, Rx, poly, s)
    lo, hi = s**3 / 432 - s**4 / 20736, s**3 / (432 * (1 - s)**2)
    assert lo * (1 - 1e-9) <= float(v) <= hi * (1 + 1e-9)


# ------------------------------------------------------------------ 5. CE1 and CE2

CE = {
    "CE1": ((x1**2 + x2**2 - x3**2 / 4)**2 + x3**6, x3),
    "CE2": ((x1 - x3**2)**2 + x2**2 + x3**6, x3),
}


def test_ce1_no_cover_decides():
    Dx, Rx = CE["CE1"]
    D, R = todict(Dx), todict(Rx)
    for cov, pieces in E.covers(p1.SQUARE).items():
        sts = [decide(E.chart(D, rays), E.chart(R, rays))[0] for rays in pieces]
        assert "base" in sts, (cov, sts)


def test_ce2_valley_breaks_n1_in_every_cover():
    Dx, _ = CE["CE2"]
    D = todict(Dx)
    hval = sp.Rational(1, 10**6)
    for cov, pieces in E.covers(p1.SQUARE).items():
        for rays in pieces:
            M = sp.Matrix([[sp.Rational(str(u[i])) for u in rays] for i in range(3)])
            if not all(v >= 0 for v in M.solve(sp.Matrix([hval**2, 0, hval]))):
                continue
            e3, e1 = M.solve(sp.Matrix([0, 0, 1])), M.solve(sp.Matrix([1, 0, 0]))
            axis = [i for i in range(3) if e3[i] != 0]
            if len(axis) > 1:
                break            # the axis lies inside a face: Lemma F (1') fails
            i0 = axis[0]
            w = tuple(1 if i == i0 else 2 for i in range(3))
            part = fgc.part(E.chart(D, rays), w)[1]
            xi = [1 / e3[i0] if i == i0 else e1[i] for i in range(3)]
            val = sum(sp.Rational(c.numerator, c.denominator) * sp.Mul(*[xi[i] ** m[i] for i in range(3)])
                      for m, c in part.items())
            assert val == 0, (cov, rays)
            break
        else:
            pytest.fail(f"no piece of {cov} holds the valley")


@pytest.mark.parametrize("name", list(CE))
def test_ce_direct_maximum_is_the_exact_delta(name):
    Dx, Rx = CE[name]
    s = 1e-6
    v, _ = p1.direct(Dx, Rx, p1.SQUARE, s)
    exact = mp.mpf(5) / 6 * (mp.mpf(s) / 6) ** (mp.mpf(1) / 5) * s
    assert abs(v / exact - 1) < 1e-9
