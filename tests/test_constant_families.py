"""docs/RESEARCH_CONSTANT_FAMILIES.md, checked by the calculator and by experiments/constant_families.py.

Each result of the note is checked two ways where the calculator can reach it:
the calculator's own Proposition K (gitcalculator/propk.py, through the germ
layer) and the closed form, compared exactly where Proposition K is exact
(two variables, rational root) and to 1e-9 where it is numeric (three
variables). Where the calculator cannot reach a case (four or more variables,
q >= 1, Hypothesis 0 not shown, the crossover curve, the tail law), the test
says so by asserting the calculator's own answer, and checks the result with
exact rational identities or a theory-free direct maximization instead.
"""
from __future__ import annotations

import importlib.util
import math
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_spec = importlib.util.spec_from_file_location("constant_families", ROOT / "experiments" / "constant_families.py")
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)

from gitcalculator.germ import germ  # noqa: E402

SQUARE = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"
CUBE = "([[-1,0,0],[0,-1,0],[0,0,-1],[1,0,0],[0,1,0],[0,0,1]], [0,0,0,1,1,1])"


def hypercube(n):
    rows = [[-1 if j == i else 0 for j in range(n)] for i in range(n)] + [[1 if j == i else 0 for j in range(n)] for i in range(n)]
    return f"({rows}, {[0] * n + [1] * n})".replace(" ", "")


def calculator(D, R):
    """Theorem 3 and Proposition K from the calculator's germ layer, for F = -D, G = R on the unit box."""
    n = len(next(iter(D)))
    system = {2: SQUARE, 3: CUBE}.get(n) or hypercube(n)
    return germ({"system": system, "base": f"-({F.poly_text(D)})", "perturbation": F.poly_text(R)})["theorem3"]


def exact_C(t3) -> "F.Radical":
    power = t3["constant"]["C_power"]
    return F.rad(Q(power["value"])) ** Q(1, power["k"])


# ------------------------------------------------------------------ Theorem S

SIGNED = {name: case for name, *case in F.SIGNED}
TWO_D = ("S2", "S2b", "M2q")
THREE_D = ("S3", "S3b", "U3", "M3")
BEYOND = ("S4", "S5", "S6", "U4")


def test_theorem_s_closed_forms_of_the_note():
    C = {name: F.theorem_s(*SIGNED[name])["C"] for name in SIGNED}
    for name, value in (("S2", Q(1, 432)), ("S3", Q(1, 1728)), ("S4", Q(1, 3888)), ("S5", Q(1, 6912)),
                        ("S6", Q(1, 10800)), ("M3", Q(1, 54)), ("M2q", Q(1, 12500))):
        assert C[name] == F.rad(value), name
    assert C["U3"] == F.rad(3) ** Q(1, 2) / F.rad(2304)
    assert C["U4"] == F.rad(2) ** Q(2, 3) / F.rad(5184)
    # equal shares: C = 1/(432 N^2), the 2D -> 3D factor 4 is e^{2 log 2}
    for N, name in enumerate(("S2", "S3", "S4", "S5", "S6"), start=1):
        assert C[name] == F.rad(Q(1, 432 * N * N))
    assert all(F.theorem_s(*SIGNED[n])["valid"] for n in SIGNED)


@pytest.mark.parametrize("name", TWO_D)
def test_theorem_s_is_the_calculators_exact_constant_in_two_variables(name):
    D, R = F.signed_channel(*SIGNED[name])
    t3 = calculator(D, R)
    t = F.theorem_s(*SIGNED[name])
    assert t3["status"] == "law" and Q(t3["q_all"]) == t["q"] and t3["constant"]["status"] == "exact"
    assert exact_C(t3) == t["C"]


@pytest.mark.parametrize("name", THREE_D)
def test_theorem_s_matches_the_calculators_numeric_constant_in_three_variables(name):
    D, R = F.signed_channel(*SIGNED[name])
    t3 = calculator(D, R)
    t = F.theorem_s(*SIGNED[name])
    assert t3["status"] == "law" and Q(t3["q_all"]) == t["q"] and t3["constant"]["status"] == "numeric"
    assert abs(float(t3["constant"]["value"]) / float(t["C"]) - 1) < 1e-9


@pytest.mark.parametrize("name", BEYOND)
def test_theorem_s_beyond_the_calculator_by_direct_maximization(name):
    D, R = F.signed_channel(*SIGNED[name])
    t3 = calculator(D, R)  # Theorem 3's exact sign tests, and so Prop K, stop at three variables
    assert t3["status"] == "outside" and "two and three variables" in t3["reason"]
    t = F.theorem_s(*SIGNED[name])
    C, K, g, e2 = float(t["C"]), float(t["K"]), float(t["gamma"]), float(t["second_exponent"])
    for s in (0.3, 1e-3):
        v, _ = F.direct(D, R, s, g, starts=16, supports="full")
        assert abs(v - (C - K * s ** (e2 - g))) < 1e-11 * C, s


@pytest.mark.parametrize("name", TWO_D + THREE_D)
def test_theorem_s_two_term_expansion_by_direct_maximization(name):
    D, R = F.signed_channel(*SIGNED[name])
    t = F.theorem_s(*SIGNED[name])
    C, K, g, e2 = float(t["C"]), float(t["K"]), float(t["gamma"]), float(t["second_exponent"])
    tol = 1e-8 if name == "M3" else 1e-9  # M3's third term is relatively larger (s^{2/3} steps)
    for s in (0.3, 1e-3):
        v, _ = F.direct(D, R, s, g, starts=8)
        assert abs(v - (C - K * s ** (e2 - g))) < (3e-6 if name == "M3" and s > 0.1 else tol) * C, s
        assert v <= C * (1 + 1e-12)  # the global bound Delta <= C s^gamma


def test_the_brief_formula_in_two_variables_needs_the_hypothesis():
    # D = c0^6 + c1^6, R = -c0^2 + c0 c1: p0 q = 2 = m, so Theorem S does not apply.
    D, R = F.signed_channel(2, 6, [1], [6])
    assert not F.theorem_s(2, 6, [1], [6])["valid"]
    t3 = calculator(D, R)
    z = F.bisect(lambda z: -(z ** 6 + 2 * z - 1), 0.0, 1.0)  # critical equation z^6 + 2z - 1 = 0
    C = 2 / (3 * math.sqrt(3)) * 2 ** -0.5 * z ** 1.5 * (1 - z)
    assert t3["q_all"] == "1/3" and abs(float(t3["constant"]["value"]) / C - 1) < 1e-10
    assert abs(C - 0.0477567722) < 1e-10 and abs(float(F.theorem_s(2, 6, [1], [6])["C"]) - 0.0481125224) < 1e-9


def test_the_brief_formula_at_q_one_and_above():
    # n = 4: q = 1. 12 R <= c1^6 + c2^6 + c3^6 on the orthant (AM-GM), so Delta(s) = 0 for s <= 12;
    # any s > 12 has an exact positive witness. The calculator does not decide four variables.
    rng = random.Random(4)
    D, R = F.signed_channel(2, 6, [1, 1, 1], [6, 6, 6])
    assert calculator(D, R)["status"] == "outside"
    for _ in range(300):
        c = [Q(rng.randint(0, 40), rng.randint(1, 40)) for _ in range(4)]
        assert 12 * F.evaluate_exact(R, c) <= sum(x ** 6 for x in c[1:])
    c = Q(1, 2)
    assert (Q(1201, 100) * F.evaluate_exact(R, [c ** 3 / 2, c, c, c]) - F.evaluate_exact(D, [c ** 3 / 2, c, c, c])) > 0
    # n = 5, 6: q > 1. On [0,1]^n, Delta(s) = 0 for s <= 4(n-1); the corner gives Delta > 0 beyond 4(n-1) + 1/16.
    for n in (5, 6):
        D, R = F.signed_channel(2, 6, [1] * (n - 1), [6] * (n - 1))
        for _ in range(300):
            c = [Q(rng.randint(0, 20), 20) for _ in range(n)]
            assert 4 * (n - 1) * F.evaluate_exact(R, c) <= F.evaluate_exact(D, c)
        corner = [Q(1, 2)] + [Q(1)] * (n - 1)
        assert (4 * (n - 1) + Q(1, 16) + Q(1, 100)) * F.evaluate_exact(R, corner) > F.evaluate_exact(D, corner)


# ------------------------------------------------------------------ Proposition X


def test_the_crossover_scaling_is_an_exact_identity():
    # c_i = sigma^{w0_i} x_i, s = sigma^{delta - rho}: s R(c) - D_k(c) = sigma^delta [R(x) - D0(x) - kappa m(x)],
    # kappa = k sigma^{-(delta - mu)}. Checked in exact rationals.
    rng = random.Random(7)
    for name, (n, D0, m, R0, (delta, mu, rho), w0) in F.FAMILIES.items():
        for _ in range(20):
            sigma, k = Q(rng.randint(1, 9), rng.randint(2, 11)), Q(rng.randint(1, 50), rng.randint(1, 50))
            x = [Q(rng.randint(0, 30), rng.randint(1, 30)) for _ in range(n)]
            c = [sigma ** w * xi for w, xi in zip(w0, x)]
            D, R = F.family(name, k)
            s = sigma ** (delta - rho)
            kappa = k * sigma ** -(delta - mu)
            Dk, _ = F.family(name, kappa)
            assert s * F.evaluate_exact(R, c) - F.evaluate_exact(D, c) == \
                sigma ** delta * (F.evaluate_exact(R, x) - F.evaluate_exact(Dk, x)), name
        g, b = F.exponents(name)
        assert g == Q(delta, delta - rho) and b == g * (1 - Q(mu, delta))


@pytest.mark.parametrize("name", list(F.FAMILIES))
def test_the_calculator_gives_both_ends_of_the_crossover(name):
    C0, C1 = F.CONSTANTS[name]
    for k, C in ((0, C0), (1, C1)):
        t3 = calculator(*F.family(name, k))
        assert t3["status"] == "law" and Q(t3["gamma"]) == F.exponents(name)[0]
        assert abs(float(t3["constant"]["value"]) / C - 1) < 1e-9, (name, k)
        if FAMILY_IS_2D(name):
            assert t3["constant"]["status"] == "exact"


def FAMILY_IS_2D(name):
    return F.FAMILIES[name][0] == 2


KAPPA_HALF = {"X1": 1.87908, "X2": 0.690106, "X3": 3.75208, "X4": 2.43466, "X5": 1.16854, "X6": 1.69466}


@pytest.mark.parametrize("name", list(F.FAMILIES))
def test_psi_runs_from_C0_to_C1_with_the_stated_half_point(name):
    C0, C1 = F.CONSTANTS[name]
    assert abs(F.psi(name, 0)[0] / C0 - 1) < 1e-10
    half = 0.5 * (C0 + C1)
    kh = math.exp(F.bisect(lambda L: F.psi(name, math.exp(L), starts=6)[0] - half, -3.0, 3.0, 24))
    assert abs(kh / KAPPA_HALF[name] - 1) < 2e-5, kh


def test_psi_predicts_the_findings_crossover_table():
    # findings.md section 2 (direct maximization there): Delta/(C1 s^{6/5}) at (k, s) = Psi(k s^{-2/5})/C1.
    for k, s, measured in ((1e-2, 1e-6, 1.404), (1e-2, 1e-10, 1.009), (1e-4, 1e-10, 1.68066), (1e-4, 1e-12, 1.14767)):
        predicted = F.psi("X1", k * s ** -0.4)[0] / F.C_SIX
        assert abs(predicted - measured) < 6e-4 * measured, (k, s, predicted)
    # and the box problem itself at k = 1/100, s = 1e-6 equals s^{6/5} Psi
    D, R = F.family("X1", Q(1, 100))
    v, _ = F.direct(D, R, 1e-6, 1.2, starts=8)
    assert abs(v / F.psi("X1", 1e-2 * 1e-6 ** -0.4)[0] - 1) < 1e-10


@pytest.mark.parametrize("name", list(F.TAIL))
def test_tail_law(name):
    lam, A = F.TAIL[name]
    C1 = F.CONSTANTS[name][1]
    ratios = [(F.psi(name, kap)[0] - C1) / (A * kap ** -lam) for kap in (1e4, 1e5)]
    assert all(abs(r - 1) < 2e-3 for r in ratios), ratios
    assert abs(ratios[1] - 1) < abs(ratios[0] - 1)  # and it closes in


@pytest.mark.parametrize("name", ("X2", "X5"))
def test_sharp_threshold(name):
    C1 = F.CONSTANTS[name][1]
    kc = F.kappa_c_predicted(name)
    assert abs(kc - {"X2": 1.7315255428569, "X5": 3.0953324201356}[name]) < 1e-11
    assert abs(F.poly_at(name, kc)) < 1e-12 * max(abs(c) for c in F.KAPPA_C_POLY[name])
    # just below kappa_c the symmetric interior point still beats C1 (a lower bound for Psi, no search needed)
    n, D0, m, R0, _, _ = F.FAMILIES[name]
    kap = kc * (1 - 1e-4)
    sym = (lambda x: (1 - 4 * x ** 3) / x) if name == "X2" else (lambda x: (1 - 4 * x ** 3) / x ** 2)
    x = F.bisect(lambda x: sym(x) - kap, 0.2, 0.6)
    D, R = F.family(name, kap)
    assert F.evaluate(R, [x] * n) - F.evaluate(D, [x] * n) > C1 + 1e-6
    for kap in (kc * (1 + 1e-4), 10.0, 1e4):
        assert abs(F.psi(name, kap)[0] - C1) < 1e-13         # Psi = C1 exactly beyond kappa_c


# ------------------------------------------------------------------ E1, E2

E1_K = (Q(0), Q(1), Q(6), Q(10), Q(14), Q(30))
E2_K = (Q(1), Q(10), Q(14), Q(20), Q(100))


@pytest.mark.parametrize("k", E1_K)
def test_e1_closed_form_matches_the_calculator(k):
    t3 = calculator(*F.E1(k))
    assert t3["status"] == "law" and t3["q_all"] == "1/4"
    assert abs(float(t3["constant"]["value"]) / F.C_quarter(F.B_E1(float(k))) - 1) < 1e-9


@pytest.mark.parametrize("k", E2_K)
def test_e2_closed_form_matches_the_calculator(k):
    t3 = calculator(*F.E2(k))
    assert t3["status"] == "law" and t3["q_all"] == "1/4"
    assert abs(float(t3["constant"]["value"]) / F.C_quarter(F.B_E2(float(k))) - 1) < 1e-9


def test_negative_mixed_terms_are_outside_the_calculator_but_match_direct_maximization():
    # The certificate does not show Hypothesis 0 with a negative mixed coefficient, so no Theorem 3 there.
    for D, R, B in ((*F.E1(-1), F.B_E1(-1.0)), (*F.E2(Q(-1, 2)), F.B_E2(-0.5))):
        assert calculator(D, R)["status"] == "outside"
        v, _ = F.direct(D, R, 1e-4, 4 / 3, starts=6)
        assert abs(v / F.C_quarter(B) - 1) < 1e-9


def test_e1_and_e2_proofs_in_exact_rationals():
    rng = random.Random(11)
    for _ in range(50):
        u, k = Q(rng.randint(1, 40), rng.randint(1, 40)), Q(rng.randint(-19, 60), rng.randint(1, 10))
        sigma = u + 1 / u
        if 1 + u ** 4 + k * u ** 2 != 0 and sigma ** 2 - 2 + k != 0:   # E1: the ratio in sigma = u + 1/u
            assert (1 + u) ** 4 / (1 + u ** 4 + k * u ** 2) == (sigma + 2) ** 2 / (sigma ** 2 - 2 + k)
        # E2 slice: g'(u) = 0 factors as (u - 1)(2u^2 - (k-2)u + (k+2))
        assert 2 * u ** 3 - k * u ** 2 + 2 * k * u - (k + 2) == (u - 1) * (2 * u ** 2 - (k - 2) * u + (k + 2))
        assert 4 * (2 + u) ** 3 * (2 + k + 2 * k * u ** 2 + u ** 4) - (2 + u) ** 4 * (4 * k * u + 4 * u ** 3) == \
            4 * (2 + u) ** 3 * -(2 * u ** 3 - k * u ** 2 + 2 * k * u - (k + 2))
        # E2: two coordinates different and all three distinct forces k = 2
        x, y, z = (Q(rng.randint(1, 30), rng.randint(1, 30)) for _ in range(3))
        L = lambda a, b, c: 4 * (a * a + a * b + b * b) + 2 * k * (c * c - a * b)  # noqa: E731
        assert L(x, y, z) - L(x, z, y) == (y - z) * (4 - 2 * k) * (x + y + z)
    # E1 at k = 6: both branches give the ratio 2, first derivatives -1/4, second 1/16 vs 1/8
    f1 = lambda k: 16 / (2 + k)          # noqa: E731
    f2 = lambda k: (k + 2) / (k - 2)     # noqa: E731
    k = Q(6)
    assert f1(k) == f2(k) == 2
    assert -16 / (2 + k) ** 2 == -4 / (k - 2) ** 2 == Q(-1, 4)
    assert (32 / (2 + k) ** 3, 8 / (k - 2) ** 3) == (Q(1, 16), Q(1, 8))
    # E1's asymmetric branch: sigma = (k - 2)/2 gives (k + 2)/(k - 2)
    for k in (Q(6), Q(10), Q(30)):
        s = (k - 2) / 2
        assert (s + 2) ** 2 / (s ** 2 - 2 + k) == (k + 2) / (k - 2)
    # E2 at k = 14: u = 4 solves 2u^2 - 12u + 16 = 0 and both branches give B^4 = 9/5
    g = lambda u, k: (2 + u) ** 4 / (2 + k + 2 * k * u ** 2 + u ** 4)  # noqa: E731
    assert 2 * 16 - 12 * 4 + 16 == 0 and g(Q(4), Q(14)) == g(Q(1), Q(14)) == 27 / Q(15) == Q(9, 5)
    # left and right slopes of B^4 at k = 14
    assert -Q(27) / (1 + 14) ** 2 == Q(-3, 25)
    assert -(Q(9, 5) ** 2) * (1 + 2 * 16) / (2 + 4) ** 4 == Q(-33, 400)
