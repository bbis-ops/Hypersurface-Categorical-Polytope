"""Run procedure P3 (polar3.py) and the theory-free maximization (direct3.py)
on the three-variable examples of three_variables.md, section 5.

python3 run_examples.py [--quick] > results.txt
"""
import os, sys, time, random, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sp
import mpmath as mp
import polar3, direct3

c0, c1, c2 = polar3.c
lam = sp.Symbol("lam", positive=True)

# B for E6 by hand: max over lam > 0 of (lam - lam^2) / (1 + lam^6)^(1/3)
_f = lambda x: (x - x * x) / (1 + x ** 6) ** (mp.mpf(1) / 3)
_lmax = mp.findroot(lambda x: mp.diff(_f, x), 0.5)
B_E6 = _f(_lmax)

EXAMPLES = [
    # name, D, R, expected q (None = no response), expected B, what it tests
    ("E1 nondegenerate", c0**4 + c1**2 + c2**2, c0, sp.Rational(1, 4), 1, "axis wins; Theorem 3 decides"),
    ("E2 diagonal valley", (c0 - c1)**2 + (c1 - c2)**2 + c0**4, c0, sp.Rational(1, 4), 1, "interior line, (N1) fails"),
    ("E3 surface of polar points", (c0 - c1 - c2)**2 + c0**4, c0, sp.Rational(1, 4), 1, "polar set 2-dimensional"),
    ("E4 audit x line", c0**6 + c1**6 + c2**2, -c0**2 + c0*c1**2, sp.Rational(2, 3), sp.Rational(1, 4), "branch on a coordinate quadrant"),
    ("E5 twisted valley", (c0 - c1*c2)**2 + c1**6 + c2**6, c0, sp.Rational(1, 3), 2**sp.Rational(-1, 3), "genuinely 3D branch"),
    ("E6 twisted valley, signed R", (c0 - c1*c2)**2 + c1**6 + c2**6, c0 - c2**2, sp.Rational(1, 3), sp.Float(B_E6, 15), "algebraic B, R changes sign"),
    ("E7 no response", c0**2 + c1**2 + c2**2, c1*c2, None, None, "q_Gamma = 1"),
    ("E8 polar set = whole face", (c0 + c1)**2 + c2**4, c0 + c1 - c2, sp.Rational(1, 2), 1, "J = 0 on the face c2 = 0"),
    # rows of the two-variable table, with c2 added to D only
    ("E9 base condition + c2^2", (c0 - c1)**2 + c0**4 + c2**2, c0, sp.Rational(1, 4), 1, "2D table row, (N1) fails"),
    ("E10 kappa = 1/4 + c2^2", c0**6 + c1**6 + c2**2, -c0**2 + c0*c1**2 - c1**4/4 + c1**5, sp.Rational(5, 6), 1, "2D table row, (N2) fails"),
    ("E11 c0^2+c1^6 + c2^2", c0**2 + c1**6 + c2**2, -c0**2 + c0*c1**2, sp.Rational(5, 6),
     sp.sqrt(sp.Rational(3, 5)) * sp.Rational(2, 5)**sp.Rational(1, 3), "2D table row"),
    # Lojasiewicz exponent of D on the octant: L = 2 / q(D, |c|^2)
    ("E12 L of E5's D", (c0 - c1*c2)**2 + c1**6 + c2**6, c0**2 + c1**2 + c2**2, sp.Rational(1, 3), 2**sp.Rational(2, 3), "L = 6 via R = |c|^2"),
]


def random_pairs(n, seed=7):
    rnd = random.Random(seed)
    out = []
    mons = [c0, c1, c2, c0*c1, c0*c2, c1*c2, c0**2, c1**2, c2**2, c1**3, c2**3, c1*c2**2]
    for k in range(n):
        a1, a2 = rnd.choice([0, 1, 2]), rnd.choice([0, 1, -1])
        b = rnd.choice([1, 2, sp.Rational(1, 2)])
        N = rnd.choice([4, 6, 8])
        D = (c0 - a1*c1*c2 - a2*c1**2)**2 + (c1 - b*c2**2)**2 + c2**N + rnd.choice([0, 1])*c0**4
        terms = rnd.sample(mons, 3)
        R = sum(rnd.choice([-2, -1, 1, 2]) * m for m in terms)
        out.append(("random %d" % k, sp.expand(D), sp.expand(R), "?", "?", "seeded random"))
    return out


def main():
    quick = "--quick" in sys.argv
    ex = EXAMPLES + random_pairs(4 if quick else 10)
    svals = (1e-5, 1e-6, 1e-7) if quick else (1e-5, 1e-6, 1e-7, 1e-8, 1e-9)
    only = [a for a in sys.argv[1:] if not a.startswith("--")]
    for name, D, R, q_exp, B_exp, what in ex:
        if only and not any(name.startswith(o) for o in only):
            continue
        T = time.time()
        print("\n####", name, "--", what)
        print("   D =", D, "   R =", R)
        try:
            rep = polar3.analyse(D, R, name)
        except Exception as e:  # report and go on
            print("   PROCEDURE FAILED:", type(e).__name__, e)
            continue
        q, B = rep["q"], rep["B"]
        if q_exp != "?":
            okq = (q_exp is None and q >= 1) or (q_exp is not None and q == q_exp)
            okB = (B is None and B_exp is None) or (B is not None and B_exp is not None and abs(float(B) - float(B_exp)) < 1e-9)
            tag = "AGREE" if okq and okB else "DISAGREE"
            if rep.get("timeouts"):
                tag += " (NUMERICAL ONLY: eliminant timed out on %s)" % rep["timeouts"]
            print("   expected q =", q_exp, "B =", B_exp, "->", tag)
        qq = None if q == sp.oo or q >= 1 else q
        rows = direct3.check(D, R, qq, None if qq is None else B, svals=svals)
        for s, d, slope, ratio in rows:
            print("   direct: s=%.0e Delta=%.6e slope=%s Delta/pred=%s" % (
                s, d, "-" if slope is None else "%.5f" % slope, "-" if ratio is None else "%.6f" % ratio))
        print("   time %.1fs" % (time.time() - T))


if __name__ == "__main__":
    main()
