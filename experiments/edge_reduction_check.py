"""Seeded comparisons behind the edge reduction of docs/CRITERION_N.md.

Run from the repository root: python experiments/edge_reduction_check.py

Random three-variable inputs go through the calculator. Every answer that rests
on the edge reduction is compared twice:

- with the maximum of -D(c) + s R(c) over the whole cube [0, 1]^3, the dropped
  coordinates included, bounded from both sides by branch and bound at
  s = 2^-1000 and s = 2^-2000. The bounds use no weight, face, lemma or
  localization. An upper bound matters here: the response on a face is never
  larger than the response on P, so an edge dropped by mistake could only make
  the answer too small;
- with Theorem 3 of the feasible-germ note on all three edges, which is exact
  but not independently reviewed.

The bounds are floating point, so agreement is evidence about the statement and
this code, not a proof; the proof is in the document. Uses only the standard
library, and fixed seeds make every run choose the same cases.
"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from heapq import heappop, heappush
from math import inf, log2
from multiprocessing import Pool
import os
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.feasible_germ_check import random_pair_3d  # noqa: E402
from gitcalculator.certify import certify  # noqa: E402
from gitcalculator.germ import germ_gamma  # noqa: E402
from gitcalculator.modes import outcome  # noqa: E402

MARKER = "All edge-reduction comparisons passed."
CLOSE = 0.005  # how far an exponent may lie outside the slopes measured at two finite scales


# ------------------------------------------------------ the direct maximum
# D and R are dicts {exponent tuple: Fraction} in the edge chart. A box is a
# product of intervals of log2(c_i), where -inf stands for c_i = 0, and values
# are kept as log2, so s may be as small as 2^-2000.

def log_sum(values):
    top = max(values, default=-inf)
    return top if top == -inf else top + log2(sum(2.0 ** (v - top) for v in values if v > top - 80))


def log_difference(up, down):
    """log2 of (sum of 2^up - sum of 2^down), or -inf when that is not positive."""
    a, b = log_sum(up), log_sum(down)
    if b >= a:
        return -inf
    return a + log2(1 - 2.0 ** (b - a)) if b > a - 80 else a


def at(monomial, size, corner):
    return size + sum(e * y for e, y in zip(monomial, corner) if e)


def bounds(D, R, bits, slack=4.0, floor=-inf, limit=20000):
    """(lower, upper, boxes) for log2 of the maximum over [0, 1]^n at s = 2^-bits.

    On a box every monomial is largest at the upper corner and smallest at the
    lower one, so the positive terms at the upper corner minus the negative
    terms at the lower corner bound the objective from above. A box is set
    aside once that bound is at most max(lower + slack, floor), which is
    therefore ``upper`` when no box is left; after ``limit`` boxes the search
    gives up with a larger one. lower is -inf when no positive value was found.
    """
    terms = [(m, log2(abs(c)) - bits, c > 0) for m, c in R.items()] + [(m, log2(abs(c)), c < 0) for m, c in D.items()]
    positive = [(m, size) for m, size, up in terms if up]
    negative = [(m, size) for m, size, up in terms if not up]
    if not positive:
        return -inf, -inf, 0
    n = len(terms[0][0])

    def above(lo, hi):
        return log_difference([at(m, z, hi) for m, z in positive], [at(m, z, lo) for m, z in negative])

    def contract(lo, hi, need):
        """The part of a box where the objective can reach 2^need, or None when there is none."""
        lo, hi, share = list(lo), list(hi), need - log2(len(positive))
        for _ in range(4):
            before = lo + hi
            tops = [(m, at(m, z, hi)) for m, z in positive]
            able = [(m, v) for m, v in tops if v >= share]  # one positive term has to reach its share
            if not able:
                return None
            for i in range(n):
                lo[i] = max(lo[i], min(hi[i] - (v - share) / m[i] if m[i] else -inf for m, v in able))
            most = log_sum([v for _, v in tops])  # and no negative term may exceed all positive ones together
            for m, size in negative:
                for i in range(n):
                    rest = size + sum(e * lo[k] for k, e in enumerate(m) if e and k != i)
                    if m[i] and rest > -inf:
                        hi[i] = min(hi[i], (most - rest) / m[i])
            if any(a > b for a, b in zip(lo, hi)):
                return None
            if all(x == y or abs(x - y) < 0.05 * max(1.0, abs(x)) for x, y in zip(before, lo + hi)):
                break
        return tuple(lo), tuple(hi)

    def climb(point, v):
        """Pattern search for a larger value from a point with a positive one."""
        point, step = list(point), max(1.0, bits / 16)
        while step > 0.05:
            moved = False
            for i in range(n):
                for y in (point[i] + step, point[i] - step):
                    w = above(*[point[:i] + [y] + point[i + 1:]] * 2) if y <= 0 else -inf
                    if w > v:
                        point[i], v, moved = y, w, True
            if not moved:
                step /= 2
        return v

    best, count = -inf, 1
    whole = (-inf,) * n, (0.0,) * n
    heap = [(-above(*whole), 0, *whole)]
    while heap:
        upper, _, lo, hi = heappop(heap)
        need = max(best + slack, floor)
        if -upper <= need:
            break
        if count > limit:
            return best, -upper, count
        box = contract(lo, hi, need)
        if box is None or above(*box) <= need:
            continue
        lo, hi = box
        # Halve the side along which a leading term varies most; a side that reaches c_i = 0 counts as long.
        here = [(at(m, z, hi), m) for m, z in positive + negative]
        leading = [m for v, m in here if v >= max(v for v, _ in here) - 4]
        length = [hi[i] - lo[i] if lo[i] > -inf else 4 * (bits + abs(hi[i])) for i in range(n)]
        varies = [max(m[i] for m in leading) * length[i] for i in range(n)]
        i = max(range(n), key=lambda k: (varies[k], length[k]))
        middle = hi[i] - max(bits, abs(hi[i])) if lo[i] == -inf else (lo[i] + hi[i]) / 2
        for a, b in ((lo[i], middle), (middle, hi[i])):
            low, high = lo[:i] + (a,) + lo[i + 1:], hi[:i] + (b,) + hi[i + 1:]
            for point in (high, tuple((x + y) / 2 if x > -inf else y for x, y in zip(low, high))):
                v = above(point, point)  # a box with one point: the value there
                if v > best:
                    best = max(best, climb(point, v))
            u = above(low, high)
            if u > max(best + slack, floor):
                count += 1
                heappush(heap, (-u, count, low, high))
    return best, max(best + slack, floor), count


def direct_exponent(D, R, scales=(1000, 2000), largest=60, slack=4.0):
    """('gamma', least slope, greatest slope) of log2 of the maximum between s = 2^-1000 and s = 2^-2000,
    ('zero', None, None) when both maxima are below s^largest, or ('open', None, None)."""
    found = [bounds(D, R, bits, slack, -largest * bits)[:2] for bits in scales]
    if all(lower == -inf and upper <= -largest * bits for (lower, upper), bits in zip(found, scales)):
        return "zero", None, None
    if any(lower == -inf or upper - lower > slack + 0.001 for lower, upper in found):
        return "open", None, None
    (a, b), (c, d) = found
    return "gamma", (a - d) / (scales[1] - scales[0]), (b - c) / (scales[1] - scales[0])


def confirms(found, gamma):
    """Whether a result of ``direct_exponent`` fits gamma (None for a zero response)."""
    kind, least, greatest = found
    return kind == "zero" if gamma is None else kind == "gamma" and least - CLOSE <= gamma <= greatest + CLOSE


# ------------------------------------------------------------- the inputs

CHARTS = {  # a polytope, and the slacks at its vertex that play the roles of c0, c1, c2
    "cube": ("([[-1,0,0],[0,-1,0],[0,0,-1],[1,0,0],[0,1,0],[0,0,1]], [0,0,0,1,1,1])", ("x0", "x1", "x2")),
    "simplex": ("([[1,1,1],[0,-1,0],[0,0,-1],[-1,0,0]], [1,0,0,0])", ("(1-x0-x1-x2)", "x1", "x2")),
}


def request(D, R, chart="cube"):
    system, names = CHARTS[chart]

    def text(p):
        return " + ".join(f"({c})" + "".join(f"*{names[i]}**{e}" for i, e in enumerate(m) if e) for m, c in sorted(p.items()))

    return {"system": system, "base": f"-({text(D)})", "perturbation": text(R)}


def aimed_pair(rng):
    """(D, R) where edge k mostly has negative terms, and the other two carry the gain."""
    k = rng.randrange(3)
    a, b = rng.sample([i for i in range(3) if i != k], 2)

    def term(powers):
        return tuple(powers.get(i, 0) for i in range(3))

    def size():
        return Q(rng.choice([1, 1, 2, 3]), rng.choice([1, 1, 2, 3]))

    D = {term({i: rng.randint(1 if i == k else 2, 7)}): size() for i in range(3)}
    for _ in range(rng.randint(0, 2)):
        D[term({k: rng.randint(1, 3), a: rng.randint(0, 3), b: rng.randint(1, 3)})] = size()
    if rng.random() < 0.5:  # the shape that V.22 decides
        R = {term({a: 2}): -size(), term({a: 1, b: rng.randint(1, 3)}): size()}
    else:
        R = {term({a: rng.randint(0, 4), b: rng.randint(1, 4)}): size() * rng.choice([-1, 1, 1])
             for _ in range(rng.randint(1, 4))}
        if rng.random() < 0.4:
            D[term({a: rng.randint(1, 3), b: rng.randint(1, 3)})] = size()
    for _ in range(rng.randint(0, 2)):
        R[term({k: rng.randint(1, 3), a: rng.randint(0, 2), b: rng.randint(0, 2)})] = -size()
    if rng.random() < 0.1:  # one positive term, so edge k has to stay
        R[term({k: rng.randint(1, 3), a: rng.randint(0, 2)})] = size()
    return D, R


def inputs(family, count):
    """The first ``count`` cases (D, R, chart) of a family."""
    rng, found = random.Random(2026), []
    while len(found) < count:
        D, R = random_pair_3d(rng) if family == "note" else aimed_pair(rng)
        if R:
            found.append((D, R, "cube" if family == "note" or len(found) % 2 else "simplex"))
    return found


# --------------------------------------------------------- the comparison

def compare(case):
    """(how the calculator decides, what the direct maximum says, what Theorem 3 says); None without the reduction."""
    D, R, chart = case
    asked = request(D, R, chart)
    certificate, model = certify(asked, {})
    reduction = next((link for link in certificate["links"] if link["id"] == "reduction"), None)
    answer = certificate if certificate["status"] != "incomplete" else outcome(asked)
    if answer.get("verdict") in {"unlicensed", "refused"}:
        return "still open", None, None
    if reduction is None:
        return "decided without the reduction", None, None
    positive = [m for m, c in R.items() if c > 0] + [m for m, c in D.items() if c < 0]
    kept = [f"c{i}" for i in range(3) if any(m[i] for m in positive)]
    by = "V.22" if answer.get("verdict") == "proved-v22" else certificate.get("basis") or "the face law"
    if reduction["values"]["kept"] != kept:
        return by, f"WRONG EDGES {reduction['values']['kept']} for {asked}", None
    gamma = None if answer["gamma"] is None else Q(answer["gamma"])
    claim = germ_gamma(asked, (certificate, model))
    theorem3 = ("makes no claim" if claim is None else "agrees" if claim == ("none" if gamma is None else gamma)
                else f"DISAGREES: {gamma} against {claim} for {asked}")
    found = direct_exponent(D, R)
    maximum = ("agrees" if confirms(found, gamma) else f"does not settle {asked}" if found[0] == "open"
               else f"DISAGREES: {gamma} against {found} for {asked}")
    return by, maximum, theorem3


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--note", type=int, default=4000, help="inputs from the feasible-germ note's generator")
    parser.add_argument("--aimed", type=int, default=800, help="inputs aimed at the reduction")
    parser.add_argument("--processes", type=int, default=max(1, (os.cpu_count() or 2) - 3))
    args = parser.parse_args(argv)
    failed = False
    with Pool(args.processes) as pool:
        for family, count in (("note", args.note), ("aimed", args.aimed)):
            results = pool.map(compare, inputs(family, count), chunksize=4)
            how = Counter(by for by, _, _ in results)
            print(f"{count} random three-variable inputs, {family} family:")
            for by in ("decided without the reduction", "still open"):
                print(f"  {how.pop(by, 0)} {by}")
            print(f"  {sum(how.values())} decided by the reduction: " + ", ".join(f"{k} with {by}" for by, k in sorted(how.items())))
            for judge, words in (("the direct maximum", [r[1] for r in results]), ("Theorem 3", [r[2] for r in results])):
                for word, k in sorted(Counter(filter(None, words)).items()):
                    print(f"    {judge}: {k} {word}")
                    failed |= word.startswith(("DISAGREES", "WRONG EDGES", "does not settle"))
    if failed:
        return 1
    print(MARKER)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
