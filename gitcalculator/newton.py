"""Criterion N: the Newton polygon of -D + sR, for a vertex with two edges.

Near the vertex, in the edge chart, P(s, c) = -D(c) + s·R(c), and Δ(s) = max P.
Every term κ·s^h·c0^i·c1^j of P (h = 0 for the loss, h = 1 for the gain) is the
point (h, i, j), negative or positive by the sign of κ. See
docs/CRITERION_N.md for the statement and the proof; this module produces the
certificate that each instance needs, in exact rational arithmetic.

Upper bound, by weighted AM-GM. A positive point p is covered when
p ≥ Σ a_k N_k + a_0·(γ, 0, 0) coordinate by coordinate, with N_k negative
points, a_k, a_0 ≥ 0 and Σ a_k + a_0 = 1. Then |κ|·s^h·c^m ≤ ε·(those negative
terms) + K·s^γ near the vertex, for every ε > 0. With a_0 = 0 and some
coordinate strict, the term is absorbed outright. With a_0 = 0 and every
coordinate tight, p lies on a face spanned by negative points of one height,
whose polynomial is weighted-homogeneous; Sturm's theorem decides its sign on
the open quadrant: < 0 covers its positive terms and leaves a fraction of its
negative terms free, ≤ 0 with an interior zero sets the whole face aside, and
a positive value means p needs a finite γ.

Lower bound, by one monomial curve. Along c = (X·λ^w0, Y·λ^w1), s = λ^σ, P is a
polynomial in λ; a positive lowest coefficient at λ^E gives Δ(s) ≥ k·s^(E/σ).

The criterion proves Δ(s) = Θ(s^γ), or Δ(s) = 0, when the two bounds meet, and
abstains otherwise. Both bounds need the maximizers to stay near the vertex,
which Hypothesis 0 provides (Lemma 1).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import lcm
from typing import Any, Mapping

from . import exact as X

Point = tuple[int, int, int]
RANK = {"x0": 1, "x1": 2, "s": 0}
GRID = [Fraction(1, 2 ** k) for k in range(0, 21)] + [Fraction(2 ** k) for k in range(1, 4)]
SEARCH = 10  # fallback weights w0, w1 ≤ SEARCH and σ ≤ 2·SEARCH


def terms_of(loss: Mapping[X.Signature, Fraction], gain: Mapping[X.Signature, Fraction]) -> dict[Point, Fraction]:
    terms: dict[Point, Fraction] = {}
    for (i, j), c in loss.items():
        terms[(0, i, j)] = terms.get((0, i, j), Fraction(0)) - c
    for (i, j), c in gain.items():
        terms[(1, i, j)] = terms.get((1, i, j), Fraction(0)) + c
    return {p: c for p, c in terms.items() if c != 0}


def _solve(matrix, rhs):
    n = len(matrix)
    a = [[Fraction(x) for x in row] + [Fraction(v)] for row, v in zip(matrix, rhs)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if a[r][col] != 0), None)
        if pivot is None:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col] / a[col][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
    return [a[r][n] / a[r][r] for r in range(n)]


def dominate(point: Point, negatives: list[Point]) -> dict[str, Any]:
    """Every vertex decomposition of one positive point by negative points."""
    h, m0, m1 = point
    rhs = {"x0": m0, "x1": m1, "s": h}
    out: dict[str, Any] = {"zero": None, "critical": [], "gamma": None, "support": None}
    for size in (1, 2, 3, 4):
        for chosen in combinations(negatives, size):
            for tight in combinations(["x0", "x1", "s", "sum"], size):
                matrix = [[1] * size if t == "sum" else [n[RANK[t]] for n in chosen] for t in tight]
                a = _solve(matrix, [1 if t == "sum" else rhs[t] for t in tight])
                if a is None or any(x < 0 for x in a) or sum(a) > 1:
                    continue
                c0 = sum(x * n[1] for x, n in zip(a, chosen))
                c1 = sum(x * n[2] for x, n in zip(a, chosen))
                cs = sum(x * n[0] for x, n in zip(a, chosen))
                if c0 > m0 or c1 > m1:
                    continue
                support = [(x, n) for x, n in zip(a, chosen) if x > 0]
                if sum(a) == 1:
                    if cs > h:
                        continue
                    if c0 < m0 or c1 < m1 or cs < h:
                        out["zero"] = out["zero"] or support
                    else:
                        out["critical"].append(support)
                    continue
                if h - cs <= 0:
                    continue
                gamma = (h - cs) / (1 - sum(a))
                if out["gamma"] is None or gamma > out["gamma"]:
                    out["gamma"], out["support"] = gamma, support
    return out


def face_sign(point: Point, support, terms: Mapping[Point, Fraction]):
    """Exact sign of the face of one height through point and its support.

    Returns ('negative' | 'zeros' | 'positive', the face's terms), or (None, {})
    when the face is not weighted-homogeneous with positive weights.
    """
    points = [point] + [n for _, n in support]
    h = point[0]
    (i0, j0), others = points[0][1:], [q[1:] for q in points[1:]]
    direction = next(((i - i0, j - j0) for i, j in others if (i, j) != (i0, j0)), None)
    if direction is None:
        return None, {}
    w0, w1 = direction[1], -direction[0]
    if w0 < 0 or (w0 == 0 and w1 < 0):
        w0, w1 = -w0, -w1
    if w0 <= 0 or w1 <= 0:
        return None, {}
    level = i0 * w0 + j0 * w1
    if any(i * w0 + j * w1 != level for i, j in others):
        return None, {}
    face = {q: terms[q] for q in sorted(terms) if q[0] == h and q[1] * w0 + q[2] * w1 == level}
    g: dict[int, Fraction] = {}
    for (_, i, _), c in face.items():  # weighted-homogeneous: set c1 = 1
        g[i] = g.get(i, Fraction(0)) + c
    z, roots = X.positive_point(g)
    if z is not None:
        return "positive", face
    return ("zeros" if roots else "negative"), face


def upper(terms: Mapping[Point, Fraction]) -> dict[str, Any]:
    rest = dict(terms)
    faces = []
    # 1. Faces whose polynomial is <= 0 with a zero inside are set aside whole, one
    #    at a time, each decided on the terms still in play; nothing set aside is
    #    used again (a face set aside uses all of its negative terms).
    while True:
        found = None
        negatives = sorted(q for q, c in rest.items() if c < 0)
        for p in sorted(q for q, c in rest.items() if c > 0):
            d = dominate(p, negatives)
            if d["zero"]:
                continue
            for support in d["critical"]:
                sign, face = face_sign(p, support, rest)
                if sign == "zeros":
                    found = face
                if sign in ("zeros", "negative"):
                    break
            if found:
                break
        if not found:
            break
        for q in found:
            del rest[q]
        faces.append({"face": sorted(found), "sign": "≤ 0, vanishing inside"})
    # 2. Faces < 0 on the remaining terms cover their positive terms with a fixed
    #    fraction of their own negative terms. A face is used only if it shares no
    #    negative term with a face already used, so each negative term serves at
    #    most one face and keeps a free fraction for the AM-GM rows.
    negatives = sorted(q for q, c in rest.items() if c < 0)
    covered, used = set(), set()
    for p in sorted(q for q, c in rest.items() if c > 0):
        if p in covered:
            continue
        d = dominate(p, negatives)
        if d["zero"]:
            continue
        for support in d["critical"]:
            sign, face = face_sign(p, support, rest)
            if sign == "negative":
                own = {q for q in face if rest[q] < 0}
                if own & used:
                    continue
                used |= own
                covered |= {q for q in face if rest[q] > 0}
                faces.append({"face": sorted(face), "sign": "< 0"})
                break
    rest = {q: c for q, c in rest.items() if q not in covered}
    negatives = sorted(q for q, c in rest.items() if c < 0)
    rows, gamma, binding = [], None, None
    for p in sorted(q for q, c in rest.items() if c > 0):
        d = dominate(p, negatives)
        if d["zero"]:
            rows.append({"term": p, "kind": "absorbed", "support": d["zero"]})
        elif d["gamma"] is not None:
            rows.append({"term": p, "kind": "gamma", "gamma": d["gamma"], "support": d["support"]})
            if gamma is None or d["gamma"] < gamma:
                gamma, binding = d["gamma"], (p, d["support"])
        else:
            rows.append({"term": p, "kind": "uncovered"})
    status = "open" if any(r["kind"] == "uncovered" for r in rows) else ("zero" if gamma is None else "gamma")
    return {"status": status, "gamma": gamma, "rows": rows, "faces": faces, "binding": binding}


def _integer(weights: list[Fraction]) -> tuple[int, ...]:
    scale = lcm(*(w.denominator for w in weights))
    return tuple(int(w * scale) for w in weights)


def _dual_weights(binding, gamma: Fraction, terms) -> list[tuple[int, int, int]]:
    """Weights (w0, w1, σ) under which the binding term, its support and s^γ
    have one exponent: the normal of the face that sets γ (σ = 1 here)."""
    p, support = binding
    equations = [(q[1], q[2], gamma - q[0]) for q in [p] + [n for _, n in support]]
    candidates = []
    unique = None
    for (a1, b1, r1), (a2, b2, r2) in combinations(equations, 2):
        solution = _solve([[a1, b1], [a2, b2]], [r1, r2])
        if solution is not None:
            unique = solution
            break
    if unique is not None:
        candidates.append(unique)
    else:  # one equation a·w0 + b·w1 = r: walk along it
        a, b, r = equations[0]
        for k in range(1, 4 * SEARCH + 1):
            v = Fraction(k, 2)
            if b != 0:
                candidates.append([v, (r - a * v) / b])
            if a != 0:
                candidates.append([(r - b * v) / a, v])
    out = []
    for w0, w1 in candidates:
        if w0 > 0 and w1 > 0:
            out.append(_integer([w0, w1, Fraction(1)]))
    return out


def _line_point(terms, layer) -> tuple[Fraction, Fraction] | None:
    """An exact point where a layer is positive, on the first line c1 = y or c0 = y of GRID that has one."""
    def positive(part, free, fixed, y):
        line: dict[int, Fraction] = {}
        for q in part:
            line[q[free]] = line.get(q[free], Fraction(0)) + terms[q] * y ** q[fixed]
        return X.positive_point(line)[0]

    # The layer's terms of one height are weighted-homogeneous, so the line c1 = 1 decides their
    # sign on the whole quadrant. If neither height is positive there, the layer is positive nowhere.
    if all(positive([q for q in layer if q[0] == h], 1, 2, Fraction(1)) is None for h in (0, 1)):
        return None
    for y in GRID:
        for free, fixed in ((1, 2), (2, 1)):
            z = positive(layer, free, fixed, y)
            if z is not None:
                return (z, y) if free == 1 else (y, z)
    return None


def _signs(terms, layer, points) -> tuple[tuple | None, list]:
    """The first point where a layer is positive, with its value there, and the points where it vanishes.

    ``points`` are those where every lower layer vanishes, or None for the lowest layer.
    """
    if points is None:
        first = _line_point(terms, layer)  # without one the layer is ≤ 0 on every line, so on the whole grid
        points = [first] if first else [(a, b) for a in GRID[:12] for b in GRID[:12]]
    values = [((x, y), sum(terms[q] * x ** q[1] * y ** q[2] for q in layer)) for x, y in points]
    return next((found for found in values if found[1] > 0), None), [p for p, v in values if v == 0]


def _curve(terms, weights, seen) -> tuple[Fraction, tuple, Fraction] | None:
    """Exact lower bound along one monomial curve, or None.

    The weights only sort the terms into layers of one exponent. At a point, the lowest
    layer that does not vanish there decides, so the bound is the exponent of the first
    layer that is positive at a point where every lower one vanishes. ``seen`` keeps
    these signs for all other weights that put the layers in the same order.
    """
    w0, w1, sigma = weights
    layers: dict[int, list[Point]] = {}
    for q in terms:
        layers.setdefault(q[0] * sigma + q[1] * w0 + q[2] * w1, []).append(q)
    order, points = (), None
    for exponent in sorted(layers):
        order += (tuple(layers[exponent]),)
        if order not in seen:
            seen[order] = _signs(terms, order[-1], points)
        found, points = seen[order]
        if found:
            return Fraction(exponent, sigma), *found
        if not points:
            break
    return None


def lower(terms, target: Fraction | None, binding=None) -> dict[str, Any] | None:
    tried = []
    if binding is not None and target is not None:
        tried = _dual_weights(binding, target, terms)
    best, seen = None, {}
    for weights in tried:
        found = _curve(terms, weights, seen)
        if found and (best is None or found[0] < best["gamma"]):
            best = {"gamma": found[0], "weights": weights, "point": found[1], "coefficient": found[2]}
        if best and target is not None and best["gamma"] <= target:
            return best
    for w0 in range(1, SEARCH + 1):
        for w1 in range(1, SEARCH + 1):
            for sigma in range(1, 2 * SEARCH + 1):
                exponents = [q[0] * sigma + q[1] * w0 + q[2] * w1 for q in terms]
                if best is not None and Fraction(min(exponents), sigma) >= best["gamma"]:
                    continue
                found = _curve(terms, (w0, w1, sigma), seen)
                if found and (best is None or found[0] < best["gamma"]):
                    best = {"gamma": found[0], "weights": (w0, w1, sigma), "point": found[1], "coefficient": found[2]}
                if best and target is not None and best["gamma"] <= target:
                    return best
    return best


def monomial(q, axes=("c0", "c1")) -> str:
    h, *powers = q
    parts = (["s"] if h else []) + [f"{a}^{e}" if e > 1 else a for a, e in zip(axes, powers) if e]
    return "·".join(parts) or "1"


def certificate(loss: Mapping[X.Signature, Fraction], gain: Mapping[X.Signature, Fraction]) -> dict[str, Any]:
    """Criterion N for one two-edge vertex: 'zero', 'gamma' (with the exponent), or 'abstain'."""
    terms = dict(sorted(terms_of(loss, gain).items()))
    up = upper(terms)
    result: dict[str, Any] = {"upper": up}
    if up["status"] == "zero":
        result.update(status="zero")
    elif up["status"] == "gamma":
        low = lower(terms, up["gamma"], up["binding"])
        result["lower"] = low
        if low and low["gamma"] == up["gamma"]:
            result.update(status="gamma", gamma=up["gamma"])
        else:
            result.update(status="abstain", reason="no monomial curve reaches the upper exponent "
                          f"{X.label(up['gamma'])}" + (f" (best {X.label(low['gamma'])})" if low else ""))
    else:
        result.update(status="abstain", reason="a positive term is covered by no AM-GM decomposition")
    return result


def describe(cert: Mapping[str, Any], axes=("c0", "c1")) -> str:
    """One readable line per step of the certificate, with the two edges named by ``axes``."""
    up = cert["upper"]
    pieces = []
    for face in up["faces"]:
        pieces.append(f"the face {{{', '.join(monomial(q, axes) for q in face['face'])}}} is {face['sign']} (Sturm)")
    for row in up["rows"]:
        weights = " + ".join(f"{X.label(a)}·[{monomial(n, axes)}]" for a, n in row.get("support") or [])
        if row["kind"] == "absorbed":
            pieces.append(f"{monomial(row['term'], axes)} ≥ {weights} with room to spare")
        elif row["kind"] == "gamma":
            pieces.append(f"{monomial(row['term'], axes)} = {weights} + "
                          f"{X.label(1 - sum(a for a, _ in row['support']))}·[s^γ], γ = {X.label(row['gamma'])}")
    low = cert.get("lower")
    if cert.get("status") == "gamma" and low:
        (x, y), (w0, w1, sigma) = low["point"], low["weights"]
        curve = "c" if tuple(axes) == ("c0", "c1") else f"({', '.join(axes)})"
        pieces.append(f"lower bound along {curve} = ({X.label(x)}·λ^{w0}, {X.label(y)}·λ^{w1}), s = λ^{sigma}: "
                      f"leading coefficient {X.label(low['coefficient'])} > 0")
    return "; ".join(pieces)
