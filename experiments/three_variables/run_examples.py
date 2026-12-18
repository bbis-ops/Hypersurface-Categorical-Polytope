"""Run procedure P3 (polar3.py) and the theory-free maximization (direct3.py)
on the three-variable examples of three_variables.md, section 5.

python3 run_examples.py [--quick] > results.txt

The exit status is 1, after the full report, if any example disagrees (see
`direct_problems`): an example with an expected (q, B) that the procedure
does not reproduce (tag DISAGREE), a procedure that raised, or a direct
maximization that does not match the procedure's prediction. For a power law,
Delta/pred at the smallest s must be within 2% of 1 (5% for random 6, whose
correction decays only like s^(1/6); see RATIO_TOL_FOR) and the last local
slope within 0.01 of 1/(1-q); for no response, Delta must be below 1e-200 at every
s. Random pairs 6, 8 and 9 have hand-derived values (HAND); the other random
pairs have none, so only the direct comparison checks them, and it cannot see
an error in q smaller than about 0.01 in the slope. An example where the
procedure declines to answer (UNDETERMINED) is listed at the end and is not
counted as a disagreement; there is then no prediction to compare with.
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
        q_exp, B_exp = HAND.get(k, ("?", "?"))
        out.append(("random %d" % k, sp.expand(D), sp.expand(R), q_exp, B_exp, "seeded random"))
    return out


# Hand-derived values for the random pairs where an earlier version of the
# fallback was wrong (completing squares; see the appendix of results.txt):
# random 6: D = (c0-2c1c2)^2 + (c1-c2^2)^2 + c0^4 + c2^8, R = (c1-c2)^2 + c2^2
# random 8: D = (c0+c1^2-c1c2)^2 + (c1-2c2^2)^2 + c0^4 + c2^8, R = 2c1 + c1^2 - 2c1^3
# random 9: D = (c0+c1^2-2c1c2)^2 + (c1-c2^2)^2 + c0^4 + c2^4, R = c1^2 + 2c1^3 + c2^3
HAND = {6: (sp.Rational(1, 4), 2), 8: (sp.Rational(1, 4), 4), 9: (sp.Rational(3, 4), 1)}


def verdict(rep, q_exp, B_exp):
    """AGREE when q is the expected fraction and B is the expected number:
    exactly for an exact B, within three times its error bar for a
    numerical one (then marked NUMERICAL B).  UNDETERMINED when the
    procedure declined to answer."""
    q, B, Berr = rep["q"], rep["B"], rep.get("B_err")
    if q is None:
        return "UNDETERMINED (" + "; ".join(str(b) for b in rep.get("blocking", [])) + ")"
    okq = (q_exp is None and q >= 1) or (q_exp is not None and q == q_exp)
    if B is None or B_exp is None:
        okB = B is None and B_exp is None
    elif Berr is None:
        okB = abs(float(B) - float(B_exp)) < 1e-9
    else:
        okB = abs(float(B) - float(B_exp)) <= 3 * float(Berr) + 1e-12
    tag = "AGREE" if okq and okB else "DISAGREE"
    if okq and okB and Berr is not None:
        tag += " (NUMERICAL B: |B - expected| = %.1e, error bar %.1e)" % (abs(float(B) - float(B_exp)), float(Berr))
    if rep.get("timeouts"):
        tag += " (eliminant timed out on %s)" % rep["timeouts"]
    return tag


RATIO_TOL = 0.02     # Delta / predicted, at the smallest s
SLOPE_TOL = 0.01     # last local slope against 1/(1-q)
ZERO = 1e-200        # Delta counted as 0 when no response is predicted

# Per-example limits on Delta / predicted, where the 2% default is too tight.
# random 6: along the winning branch R = 2 t^(1/4) - 2 t^(3/8) + ..., so the
# relative correction to rho is of order t^(1/8), which makes Delta / pred
# approach 1 only like s^(1/6). The direct ratio against the hand value
# (1/4, 2) is 0.923, 0.947, 0.963 at s = 1e-7, 1e-8, 1e-9: the gap shrinks by
# about 10^(1/6) per decade, as that correction predicts, and is still 3.7% at
# s = 1e-9, the smallest s here. 5% admits that gap. The slope limit is unchanged.
RATIO_TOL_FOR = {"random 6": 0.05}


def direct_problems(qq, rows, ratio_tol=RATIO_TOL):
    """Problems (empty if none) in the direct check: qq is the predicted q
    (None for no response), rows are direct3.check's (s, Delta, slope, ratio),
    ratio_tol the limit on |Delta/pred - 1| at the smallest s."""
    if qq is None:
        bad = ["%.0e" % s for s, d, _, _ in rows if not d < ZERO]
        return ["no response predicted, but Delta > 0 at s = " + ", ".join(bad)] if bad else []
    s, d, slope, ratio = min(rows, key=lambda r: r[0])
    gam = 1.0 / (1.0 - float(qq))
    out = []
    if not d > 0:
        out.append("power law predicted, but Delta = 0 at s = %.0e" % s)
    if ratio is None or not abs(ratio - 1) <= ratio_tol:
        out.append("Delta/pred = %s at s = %.0e" % (ratio, s))
    if slope is None or not abs(slope - gam) <= SLOPE_TOL:
        out.append("local slope %s at s = %.0e, predicted %.5f" % (slope, s, gam))
    return out


def main():
    quick = "--quick" in sys.argv
    bad = []
    undecided = []   # procedure declined to answer: reported, not counted as a disagreement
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
            bad.append((name, "procedure failed"))
            continue
        q, B = rep["q"], rep["B"]
        print("   result:", rep["status"])
        if q_exp != "?":
            tag = verdict(rep, q_exp, B_exp)
            print("   expected q =", q_exp, "B =", B_exp, "->", tag)
            if tag.startswith("DISAGREE"):
                bad.append((name, "expected q, B not reproduced"))
        if q is None:
            if name not in undecided:
                undecided.append(name)
            # undetermined: still run the direct check, against no prediction
            qq = None
        else:
            qq = None if q == sp.oo or q >= 1 else q
        rows = direct3.check(D, R, qq, None if qq is None else B, svals=svals)
        for s, d, slope, ratio in rows:
            print("   direct: s=%.0e Delta=%.6e slope=%s Delta/pred=%s" % (
                s, d, "-" if slope is None else "%.5f" % slope, "-" if ratio is None else "%.6f" % ratio))
        # with no prediction (procedure undetermined) there is nothing to compare
        tol = RATIO_TOL_FOR.get(name, RATIO_TOL)
        for p in ([] if q is None else direct_problems(qq, rows, tol)):
            print("   DIRECT DISAGREES:", p)
            bad.append((name, p))
        print("   time %.1fs" % (time.time() - T))
    print("\n%d disagreements" % len(bad))
    for name, p in bad:
        print("   %s: %s" % (name, p))
    if undecided:
        print("%d undetermined (not counted): %s" % (len(undecided), ", ".join(undecided)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
