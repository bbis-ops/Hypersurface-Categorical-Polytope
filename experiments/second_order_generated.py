"""Generated examples for the second-order term (companion to docs/RESEARCH_SECOND_ORDER_TERM.md).

second_order_term.py checks the two-term formula on 16 hand-picked examples and,
with --random, on Proposition A's 30 random pairs. This script adds a seeded,
classified set, so that each kind of winner is checked many times:

  medium set (the default), every example of degree at most 6:
    axis   10 pairs whose winner is an axis branch, with a second term
    J      10 pairs whose winner is a J branch reached in one Newton-Puiseux
           slide, with at most 3 branches in all
    tie     8 mild ties between two curved valleys, built by hand: D vanishes
           to second order along c1 = lambda c0 and c1 = mu c0, so both valleys
           have (q, B) = (1/4, 1) exactly, and a higher-order term of R gives
           them different first corrections, so the second term decides
    high    3 pairs with theta >= 4, the kappa=1/4 family
  hard set (--hard): D = Q^2 + c0^4 + a c0^5, R = c0, for curves Q from the
    stress list of feasible_side_polar_branches.py (cusps, contact pairs,
    four-fold clusters, deep contact). With R = c0, J = 2 Q dQ/dc1, so the
    procedure has to resolve exactly those branches. Degrees go up to 18.

The examples are stored in experiments/second_order_generated_examples.txt;
--regenerate rebuilds that file from the fixed seed (slow: it classifies every
draw). A normal run reads the file and, for each example:
 1. recomputes the winner with second_order_term.winner and checks that it is
    still of the stored class (axis, one-slide J, a tie of exactly two
    branches with different first corrections, theta >= 4);
 2. checks the winner independently of that code: the gitcalculator's
    certified measurement (gitcalculator/measure.py) searches for the maximum
    of s R - D with its own floating-point search, proves the gain at the point
    it finds in exact arithmetic, and reports the point. The point must lie on
    the predicted winning branch: on the right axis, or nearest, among all
    branches, to the winner's first Newton-Puiseux term c1 = xi c0^e;
 3. runs the same comparison as second_order_term.py (judge): the measured
    (Delta/Delta0 - 1)/s^theta within 2% of K, and the series within 1e-6.

s values: 1e-6, 1e-8, 1e-10, as in second_order_term.py --random. Ties use
1e-10, 1e-12, 1e-14 and a direct maximization on a 4 times finer grid (2880
points). Two findings from the first run made that necessary: with valleys at
c1 = 1.5 c0 and 2 c0, the default 720-point grid missed the narrow winning
valley at s = 1e-6 (Delta 1.3e-5 too low; the finer grid agrees with the
series to 1e-42), and for valleys at c1 = c0 and 1.5 c0 the 30-term series is
not yet accurate at s = 1e-8 (more terms make it worse, so s is outside its
range) but agrees to 6e-25 at 1e-10 and 2e-42 at 1e-12. When
|K| (1e-6)^theta is below 1e-28, the second term cannot be seen there (the
check needs |K s^theta| >= 1e-30), so the three values move up by decades
until |K| s^theta >= 1e-28 at the largest; the series check still uses only
the values s <= 1e-6. Capping theta instead would drop exactly the kappa=1/4
family.

Run from the repository root (needs sympy and mpmath, as second_order_term.py):
      python experiments/second_order_generated.py            (medium set)
      python experiments/second_order_generated.py --hard     (hard set)
      python experiments/second_order_generated.py tie        (one class, or one name such as "J 03")
      python experiments/second_order_generated.py --regenerate
The exit status is 1, after the report, if any example disagrees in 1, 2 or 3.
Numerical evidence only, like the scripts it reuses.
"""
import math
import os
import random
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import second_order_term as SO  # noqa: E402
import feasible_side_polar_branches as BR  # noqa: E402

sp, mp, NR = SO.sp, SO.mp, SO.NR
c0, c1, Rat = SO.c0, SO.c1, SO.Rat

EXAMPLES_FILE = os.path.join(HERE, "second_order_generated_examples.txt")
SEED = 20261219
SQUARE = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"
QUOTA = {"axis": 10, "J": 10, "tie": 8, "high": 3}
VISIBLE_AT_LARGEST = mp.mpf(10) ** -28
HARD = ["cusp", "real pair, contact 5/2", "negative second term", "cusp and a line",
        "real tacnode", "four-fold cluster", "four-fold, two levels"]
SLIDE = re.compile(r"\((-?\d+)/(\d+),(-?[0-9.eE+-]+)\)")


# ------------------------------------------------------------ the winner and its class
def first_corrections(w):
    """(label, eps, c) of every branch, as second_order_term.run prints them."""
    out = []
    for lab, q, B, L, cs in w["branches"]:
        eps, cc = None, mp.mpf(0)
        for k in range(1, len(cs)):
            if abs(cs[k]) > mp.mpf(10) ** -30:
                eps, cc = Fraction(k, L), cs[k]
                break
        out.append((lab, eps, cc))
    return out


def prediction(w):
    """theta and K of the two-term formula, as second_order_term.run_compact."""
    q, B = w["q"], w["B"]
    qq = mp.mpf(q.numerator) / q.denominator
    eps, c = SO.first_correction(w)
    if eps is None:
        return None, mp.mpf(0)
    theta = eps / (1 - Fraction(q))
    return theta, c / (1 - qq) * (qq * B) ** (mp.mpf(theta.numerator) / theta.denominator)


def classify(D, R):
    """The class of (D, R) from its winner, or a reason it fits none; also the winner."""
    try:
        w = SO.winner(D, R)
    except (RuntimeError, mp.mp.NoConvergence) as exc:
        return None, f"procedure failed: {type(exc).__name__}", None
    if w is None or w.get("none"):
        return None, "no response predicted", w
    theta, K = prediction(w)
    if theta is None:
        return None, "no second term predicted", w
    nbranch, tied = len(w["branches"]), len(w["tied"])
    if theta >= 4:
        return "high", "", w
    if tied == 2:
        corr = {lab: (e, c) for lab, e, c in first_corrections(w)}
        a, b = (corr[lab] for lab in w["tied"])
        mild = a[0] != b[0] or abs(a[1] - b[1]) > mp.mpf(10) ** -20 * (abs(a[1]) + abs(b[1]))
        return ("tie", "", w) if mild else (None, "tie decided only after the first correction", w)
    if tied > 2:
        return None, f"{tied} branches tie", w
    if nbranch > 3:
        return None, f"{nbranch} branches", w
    label = w["label"]
    if label.startswith("axis"):
        return "axis", "", w
    if label.startswith("J") and "exact" not in label and len(SLIDE.findall(label)) == 1:
        return "J", "", w
    return None, "J winner needs more than one slide", w


# ------------------------------------------------------------ independent winner check
def _x(expr):
    return sp.sstr(sp.expand(expr)).replace("c0", "x0").replace("c1", "x1")


def _location(label):
    """('axis0'|'axis1', None, None) for the axes, ('J', e, xi) for the first slide c1 = xi c0^e."""
    if label.startswith("axis c1=0"):
        return ("c1=0", None, None)
    if label.startswith("axis c0=0"):
        return ("c0=0", None, None)
    m = SLIDE.search(label)
    if not m:
        return ("J?", None, None)
    p, q, xi = m.groups()
    return ("J", Fraction(int(p), int(q)), float(xi))


def witness_check(D, R, w):
    """Where gitcalculator's certified measurement finds the maximum, and whether that is the winner.
    Returns (ok, text)."""
    from gitcalculator.certify import certify
    from gitcalculator.measure import measure
    _, model = certify({"system": SQUARE, "base": f"-({_x(D)})", "perturbation": _x(R)}, {})
    m = measure(model, budget="standard")
    rows = [r for r in m.get("rows", []) if r.get("lower_bound", "0") != "0"]
    if not rows:
        return False, "the measurement found no positive gain"
    row = rows[-1]
    a, b = (float(Fraction(v)) for v in row["witness_c"])
    places = []
    for lab, *_ in w["branches"]:
        loc = _location(lab)
        if loc[0] == "c1=0":
            d = 0.0 if b == 0 else math.inf
        elif loc[0] == "c0=0":
            d = 0.0 if a == 0 else math.inf
        elif loc[0] == "J" and a > 0 and b > 0 and loc[2] > 0:
            d = abs(math.log(b) - math.log(loc[2] * a ** float(loc[1])))
        else:
            d = math.inf
        places.append((d, loc, lab))
    best = min(places, key=lambda t: t[0])
    want = _location(w["label"])
    # Branches tied with the winner in (q, B) and in the first correction give the same Delta to
    # the order checked here, so the maximum may sit on any of them.
    corr = {lab: (e, c) for lab, e, c in first_corrections(w)}
    same = {_location(lab) for lab in w["tied"]
            if corr[lab][0] == corr[w["label"]][0]
            and abs(corr[lab][1] - corr[w["label"]][1]) <= mp.mpf(10) ** -20 * (1 + abs(corr[lab][1]))}
    ok = best[0] < math.inf and (best[1] == want or best[1] in same)
    where = f"witness c = ({a:.3e}, {b:.3e}) at s = {row['s']}"
    if want[0] == "J" and a > 0:
        where += f", c1 / (xi c0^e) = {b / (want[2] * a ** float(want[1])):.4f}"
    return ok, where + ("" if ok else f"; nearest branch is {best[2][:50]}")


# ------------------------------------------------------------ s values and one run
def s_values(theta, K, start=6):
    """1e-6, 1e-8, 1e-10 (start=6), moved up by decades while |K| s^theta < 1e-28 at the largest."""
    th = mp.mpf(theta.numerator) / theta.denominator
    k = start
    while k > 2 and abs(K) * mp.mpf(10) ** (-k * th) < VISIBLE_AT_LARGEST:
        k -= 1
    return [Rat(1, 10**k), Rat(1, 10**(k + 2)), Rat(1, 10**(k + 4))]


def run(name, cls, D, R):
    """cls is the stored class, which the winner must still have; None (hard set) only reports it."""
    got, why, w = classify(D, R)
    stored = cls if cls is not None else (got or "-")
    problems = []
    if cls is not None and got != cls:
        problems.append(f"stored as {cls}, but the winner now gives {got or why}")
    if w is None or w.get("none"):
        print(f"{name:12s} {stored:5s} no response   D = {sp.sstr(D)}   R = {sp.sstr(R)}")
        return SO.report(name, problems or ["no response predicted"])
    theta, K = prediction(w)
    start, ngrid = (10, 2880) if stored == "tie" else (6, 720)
    svals = s_values(theta, K, start) if theta is not None else [Rat(1, 10**6), Rat(1, 10**8), Rat(1, 10**10)]
    q, B = w["q"], w["B"]
    rels, sers, meas = [], [], []
    for s in svals:
        sv = mp.mpf(s.p) / s.q
        d = SO.direct_delta(D, R, s, ngrid=ngrid)
        rel = d / SO.delta0(q, B, sv) - 1
        rels.append(rel)
        sers.append(SO.legendre(w, sv) / d - 1)
        th = mp.mpf(theta.numerator) / theta.denominator if theta else None
        meas.append(rel / sv ** th if th else rel)
    ok_w, where = witness_check(D, R, w)
    if not ok_w:
        problems.append("independent winner check: " + where)
    problems += SO.judge(theta, K, svals, rels, sers)
    exps = "/".join(str(round(-math.log10(s.p / s.q))) for s in svals)
    print(f"{name:12s} {stored:5s} q={str(q):5s} theta={str(theta):5s} K={mp.nstr(K, 8):13s} "
          f"s=1e-({exps}) measured: " + "  ".join(mp.nstr(x, 8) for x in meas)
          + f"   series max rel.err {mp.nstr(max(abs(e) for e, s in zip(sers, svals) if s <= Rat(1, 10**6)), 3)}"
          + f"   tied={len(w['tied'])} branches={len(w['branches'])}")
    print(f"             winner {w['label'][:70]};  {where}")
    print(f"             D = {sp.sstr(D)}   R = {sp.sstr(R)}")
    return SO.report(name, problems)


# ------------------------------------------------------------ building the examples
def _tie_candidates(rng):
    ratios = [Rat(1, 2), Rat(1), Rat(3, 2), Rat(2), Rat(3)]
    extras = [c1**2, c0 * c1, c1**3, c0**2 * c1, c0 * c1**2]
    coefs = [Rat(1, 2), Rat(-1, 2), Rat(1), Rat(2), Rat(-1)]
    cands = []
    for i, lam in enumerate(ratios):
        for mu in ratios[i + 1:]:
            for m in extras:
                for nu in coefs:
                    D = sp.expand((c1 - lam * c0)**2 * (c1 - mu * c0)**2 + c0**4)
                    cands.append((D, sp.expand(c0 + nu * m)))
    rng.shuffle(cands)
    return cands


def _high_candidates(rng):
    cands = []
    for alpha in (Rat(1, 2), Rat(1), Rat(2)):
        for beta in (Rat(1), Rat(2), Rat(-1)):
            for Dk in (c0**6 + c1**6, c0**4 + c1**6):
                cands.append((sp.expand(Dk), sp.expand(-(c0 - alpha * c1**2)**2 + beta * c1**5)))
    rng.shuffle(cands)
    return cands


def regenerate():
    rng = random.Random(SEED)
    known = {(sp.expand(D), sp.expand(R)) for D, R in SO.EXAMPLES.values()}
    r30 = random.Random(20261213)
    known |= {NR.random_pair(r30, k % 5 != 4) for k in range(30)}
    chosen = {k: [] for k in QUOTA}
    draws, rejected = 0, {}

    def offer(D, R, only):
        nonlocal draws
        draws += 1
        if (D, R) in known or max(sp.Poly(D, c0, c1).total_degree(), sp.Poly(R, c0, c1).total_degree()) > 6:
            return
        cls, why, _ = classify(D, R)
        if cls in only and len(chosen[cls]) < QUOTA[cls]:
            chosen[cls].append((D, R))
            known.add((D, R))
        else:
            rejected[cls or why] = rejected.get(cls or why, 0) + 1

    while (len(chosen["axis"]) < QUOTA["axis"] or len(chosen["J"]) < QUOTA["J"]) and draws < 600:
        offer(*NR.random_pair(rng, True), ("axis", "J"))
    for D, R in _tie_candidates(rng):
        if len(chosen["tie"]) >= QUOTA["tie"]:
            break
        offer(D, R, ("tie",))
    for D, R in _high_candidates(rng):
        if len(chosen["high"]) >= QUOTA["high"]:
            break
        offer(D, R, ("high",))
    with open(EXAMPLES_FILE, "w") as fh:
        fh.write(f"# Written by experiments/second_order_generated.py --regenerate (seed {SEED}).\n"
                 "# class | name | D | R\n")
        for cls in QUOTA:
            for k, (D, R) in enumerate(chosen[cls]):
                fh.write(f"{cls} | {cls} {k:02d} | {sp.sstr(D)} | {sp.sstr(R)}\n")
    print(f"{draws} draws; chosen " + ", ".join(f"{k} {len(v)}" for k, v in chosen.items())
          + "; rejected " + ", ".join(f"{k}: {v}" for k, v in sorted(rejected.items(), key=str)))
    return all(len(chosen[k]) == QUOTA[k] for k in QUOTA)


def load():
    loc = {"c0": c0, "c1": c1}
    out = []
    with open(EXAMPLES_FILE) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cls, name, D, R = (x.strip() for x in line.split("|"))
            out.append((name, cls, sp.expand(sp.sympify(D, locals=loc)), sp.expand(sp.sympify(R, locals=loc))))
    return out


# a > 0 keeps D > 0 away from the origin on the unit square, where the direct maximization and the
# calculator search: with a = -1 the first run gave D(1, 0) = 0 for "negative second term", a second
# minimum of D that the calculator's winner check caught.
HARD_C5 = [Rat(1), Rat(2), Rat(3, 4), Rat(1, 2), Rat(3), Rat(1, 4), Rat(3, 2)]


def hard_examples():
    """D = Q^2 + c0^4 + a c0^5, R = c0; a differs per curve, so the predicted K differs too."""
    return [(f"hard {k:02d}", "hard", sp.expand(BR.STRESS[n]**2 + c0**4 + a * c0**5), c0)
            for k, (n, a) in enumerate(zip(HARD, HARD_C5))]


if __name__ == "__main__":
    if "--regenerate" in sys.argv:
        sys.exit(0 if regenerate() else 1)
    if "--hard" in sys.argv:
        rows = hard_examples()
        print("hard set: D = Q^2 + c0^4 + a c0^5, R = c0, Q from the stress list: " + "; ".join(HARD))
    else:
        rows = load()
    only = [a for a in sys.argv[1:] if not a.startswith("--")]
    if only:     # names or classes, e.g. "tie" or "J 03"
        rows = [r for r in rows if r[0] in only or r[1] in only]
    bad = 0
    for name, cls, D, R in rows:
        bad += not run(name, None if cls == "hard" else cls, D, R)
    print(f"\n{len(rows)} examples, {bad} disagreements")
    sys.exit(1 if bad else 0)
