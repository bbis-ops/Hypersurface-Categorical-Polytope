"""Exact segment counts against the two-variable polar procedure (Lemma T).

Run from the repository root:
      python experiments/feasible_side_polar_branches.py          (full seeded run)
      python experiments/feasible_side_polar_branches.py --quick  (smaller run)

Lemma T in docs/RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md proves that the
Newton-Puiseux procedure of the feasible-germ note returns every real
half-branch of {f = 0} in the open quadrant, once each, for every irreducible
factor f of J. This script tests that claim, and its implementation in
experiments/feasible_side_polar_numeric.py, against a count that uses no
Puiseux series at all.

For small eps > 0, each real half-branch in the open quadrant crosses the
segment c0 + c1 = eps, 0 < c0 < eps, exactly once. So the number of distinct
real zeros of f on that segment, counted exactly over Q by Sturm-Tarski
sequences, must equal the number of branches the procedure returns. For a pair
(D, R), the zeros of J on the segment, split by the sign of R there, must match
the procedure's branches with R > 0 and with R < 0.

Needs sympy and mpmath, like the script it checks. The counts are exact, but
"eps small enough" is not certified, which is why three values of eps are used
and must agree. Agreement is evidence about the lemma and the implementation,
not a proof.
"""
import importlib.util
from pathlib import Path
import random
import sys

import sympy as sp

MARKER = "All branch counts match."
_spec = importlib.util.spec_from_file_location(
    "feasible_side_polar_numeric_for_branches",
    Path(__file__).resolve().parent / "feasible_side_polar_numeric.py")
num = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(num)
c0, c1 = num.c0, num.c1
x = sp.Symbol("x")
EPS = [sp.Rational(1, 2**k) for k in (24, 48, 96)]


# --------------------------------------------------------- exact counting
def _variations(seq, point):
    signs = [1 if v > 0 else -1 for v in (s.eval(point) for s in seq) if v != 0]
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def tarski_query(P, Q, a, b):
    """Sum of sign Q(r) over the distinct real roots r of P in (a, b).

    Sturm-Tarski: the variation of the signed remainder sequence of (P, P'Q)
    between a and b, valid when P(a) and P(b) are nonzero.
    """
    seq = [P, P.diff(x) * Q]
    while not seq[-1].is_zero:
        r = -seq[-2].rem(seq[-1])
        if r.is_zero:
            break
        seq.append(r)
    seq = [s for s in seq if not s.is_zero]
    return _variations(seq, a) - _variations(seq, b)


def segment_counts(f, R, eps):
    """(#zeros of f with R > 0, #with R < 0) on c0 + c1 = eps, 0 < c0 < eps."""
    P = sp.Poly(sp.expand(f.subs({c1: eps - x, c0: x})), x, domain=sp.QQ)
    Q = sp.Poly(sp.expand(R.subs({c1: eps - x, c0: x})), x, domain=sp.QQ)
    if P.is_zero or P.eval(0) == 0 or P.eval(eps) == 0:
        raise ValueError("f vanishes on the whole segment or at an endpoint")
    t1 = tarski_query(P, Q, 0, eps)
    t2 = tarski_query(P, Q * Q, 0, eps)
    return (t2 + t1) // 2, (t2 - t1) // 2


def strip_axes(expr):
    """Divide by the largest monomial factor c0^i c1^j."""
    p = sp.Poly(expr, c0, c1)
    i0 = min(m[0] for m in p.monoms())
    j0 = min(m[1] for m in p.monoms())
    return sp.expand(expr / (c0**i0 * c1**j0))


# ------------------------------------------------- the two comparisons
def check_factor(f):
    """Branches of one squarefree f: (procedure count, [segment counts])."""
    D, R = c0**2 + c1**2, c0 + c1          # R > 0 on the quadrant: counts all
    found = num.branches_of_factor(num.to_dict(f), num.to_dict(D), num.to_dict(R))
    return len(found), [segment_counts(f, R, e)[0] for e in EPS]


def check_pair(D, R):
    """J-branches of a pair by sign of R: (procedure, [segment counts]) or None."""
    J = sp.expand(sp.diff(R, c0) * sp.diff(D, c1) - sp.diff(R, c1) * sp.diff(D, c0))
    if J == 0:
        return None
    _, _, data = num.predict(D, R)
    interior = [d for d in data if d[0].startswith("J-branch")]
    got = (sum(1 for d in interior if d[2] > 0), sum(1 for d in interior if d[2] < 0))
    return got, [segment_counts(strip_axes(J), R, e) for e in EPS]


# ---------------------------------------------------------------- cases
STRESS = {
    "cusp": c1**2 - c0**3,
    "real pair, contact 5/2": (c1 - c0**2)**2 - c0**5,
    "complex pair, real start": (c1 - c0**2)**2 + c0**5,
    "real tacnode": (c1 - c0**2)**2 - c0**6,
    "complex tacnode": (c1 - c0**2)**2 + c0**6,
    "tangent to the c1-axis": c0 - c1**3,
    "ramified with a tail": c0**2 - c1**3 + c0**2 * c1,
    "deep real contact": (c1 - c0 - c0**3)**2 - c0**9,
    "deep complex contact": (c1 - c0 - c0**3)**2 + c0**9,
    "negative second term": (c1 - c0 + c0**2) * (c1 - c0 - c0**2),
    "cusp and a line": (c1**2 - c0**3) * (c1 - 2 * c0),
    "E8-like": c1**3 - c0**5,
    "cusp and real tacnode": (c1**2 - c0**3) * ((c1 - c0**2)**2 - c0**7),
    "four-fold cluster": (c1 - c0)**4 - c0**9,
    "four-fold, two levels": ((c1 - c0)**2 - c0**3)**2 - c0**8,
    "outside the quadrant": (c1 + c0)**2 - c0**3,
}


def random_cluster_factor(rng):
    """Branches that share a trunk, then split into real or complex pairs."""
    a1 = rng.choice([-1, 1, 2])
    r1, r2 = rng.choice([(1, 2), (1, 3), (2, 3), (2, 5)])
    trunk = a1 * c0**r1 + rng.choice([-2, -1, 1, 2]) * c0**r2
    kind = rng.randrange(3)
    if kind == 0:      # k parallel copies, split by distinct or equal tails
        s = r2 + rng.randint(1, 2)
        f = 1
        for b in rng.sample([-2, -1, 1, 2, 3], rng.choice([2, 3])):
            f *= c1 - trunk - b * c0**s
        f += rng.choice([-1, 1]) * c0**(2 * s + rng.randint(1, 3))
    elif kind == 1:    # a ramified pair c1 = trunk +- sqrt(a) c0^(m + 1/2)
        m = r2 + rng.randint(0, 2)
        f = (c1 - trunk)**2 - rng.choice([-3, -1, 1, 2]) * c0**(2 * m + 1)
    else:              # a repeated trunk perturbed at two levels
        s = r2 + 1
        f = ((c1 - trunk)**2 - rng.choice([-1, 1]) * c0**(2 * s))**2
        f -= rng.choice([-1, 1]) * c0**(4 * s + rng.randint(1, 2))
    f = sp.expand(f)
    if rng.random() < 0.3:                  # transpose: tangent to the c1-axis
        f = sp.expand(f.subs({c0: c1, c1: c0}, simultaneous=True))
    return f


def random_sparse_factor(rng):
    f = 0
    for _ in range(rng.randint(2, 5)):
        i, j = rng.randint(0, 6), rng.randint(0, 5)
        if i + j:
            f += rng.choice([-3, -2, -1, 1, 2, 3]) * c0**i * c1**j
    return sp.expand(f)


def random_rich_pair(rng):
    """A base from the numeric script and a denser R, so J has more factors."""
    D = sp.expand(num.random_base(rng))
    mons = [(i, j) for i in range(6) for j in range(6) if 1 <= i + j <= 5]
    R = sum(rng.choice([-2, -1, 1, 2]) * c0**i * c1**j
            for i, j in rng.sample(mons, rng.randint(2, 4)))
    return D, sp.expand(R)


def usable_factor(f):
    if f == 0:
        return None
    f = strip_axes(sp.sqf_part(f))
    p = sp.Poly(f, c0, c1)
    if p.total_degree() < 1 or p.eval({c0: 0, c1: 0}) != 0:
        return None
    return f


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    quick = "--quick" in argv
    rng = random.Random(20261212)
    n_cluster, n_sparse, n_pairs, n_rich = (40, 20, 20, 20) if quick else (200, 100, 100, 100)
    bad = failures = 0

    def report(label, ok, detail):
        nonlocal bad
        bad += not ok
        if not ok:
            print(f"  MISMATCH {label}: {detail}")

    print("Stress factors: branches returned by the procedure / exact zeros on c0 + c1 = eps")
    for name, f in STRESS.items():
        got, seg = check_factor(sp.expand(f))
        ok = all(s == got for s in seg)
        report(name, ok, (got, seg))
        print(f"  {name:28s} {got}  {seg}  {'ok' if ok else 'MISMATCH'}")

    totals = {}
    for label, maker, count in (("cluster factors", random_cluster_factor, n_cluster),
                                ("sparse factors", random_sparse_factor, n_sparse)):
        done = branches = 0
        while done < count:
            f = usable_factor(maker(rng))
            if f is None:
                continue
            try:
                got, seg = check_factor(f)
            except ValueError:
                continue            # a zero at a segment endpoint: draw again
            except (num.mp.mp.NoConvergence, RuntimeError) as exc:
                failures += 1
                print(f"  FAILED {label}: f = {f}: {type(exc).__name__}")
                done += 1
                continue
            done += 1
            branches += got
            report(f"f = {f}", all(s == got for s in seg), (got, seg))
        totals[label] = (done, branches)

    pairs = 0
    for label, maker, count in (("numeric-script pairs", None, n_pairs),
                                ("denser pairs", random_rich_pair, n_rich)):
        done = 0
        while done < count:
            if maker is None:
                D, R = num.random_pair(rng, done % 5 != 4)
            else:
                D, R = maker(rng)
            try:
                out = check_pair(D, R)
            except ValueError:
                continue
            except (num.mp.mp.NoConvergence, RuntimeError) as exc:
                failures += 1
                print(f"  FAILED {label}: D = {D}, R = {R}: {type(exc).__name__}")
                done += 1
                continue
            if out is None:
                continue
            got, seg = out
            done += 1
            pairs += sum(got)
            report(f"D = {D}, R = {R}", all(s == got for s in seg), (got, seg))
        totals[label] = (done, None)

    for label, (done, branches) in totals.items():
        extra = f", {branches} branches in all" if branches is not None else ""
        print(f"{label}: {done} compared{extra}")
    print(f"J-branches compared in pairs: {pairs}")
    print(f"\n{bad} mismatches, {failures} procedure failures")
    if bad or failures:
        return 1
    print(MARKER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
