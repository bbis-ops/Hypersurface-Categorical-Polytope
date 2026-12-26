"""Theorem 3's decision with exact signs everywhere (3 variables included), for docs/RESEARCH_COVER_RULE.md.

decide(D, R) uses the same weights and the same (N1), (N2) logic as
experiments/feasible_germ_check.decide, with exact signs on every face part: the calculator's own
three-variable test where it answers, else exactsign.exact_signs, so it always answers. A piece
with no qualifying weight is "silent" only under (N2'): no part of R has a zero on the open
orthant at any weight.
"""
import importlib.util
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
if str(Path(__file__).parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).parent))
_spec = importlib.util.spec_from_file_location("feasible_germ_check", ROOT / "experiments" / "feasible_germ_check.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)
from exactsign import exact_signs  # noqa: E402


def signs(part):
    """(positive somewhere, has a zero) on the open orthant: the calculator's exact standard-library
    test where it answers both, else the sympy test (tests_numeric checks that the two agree)."""
    sg = fgc.face_signs_3d(part) if len(next(iter(part))) == 3 else None
    if sg is not None and sg[1] is not None:
        return tuple(sg)
    return exact_signs(part)


def weights(D, R):
    rays = sorted(fgc.candidate_rays(D, R))
    import numpy as np
    A = np.array(rays, dtype=np.int64).reshape(len(rays), -1)
    ws = {tuple(w) for w in A[(A > 0).all(axis=1)].tolist()}
    for i in range(len(rays) - 1):
        S = A[i] + A[i + 1:]
        S = S[(S > 0).all(axis=1)]
        ws.update(map(tuple, S.tolist()))
    return sorted(ws)


def _parts(P, W, chunk=100000):
    """Lowest order and face part of P at each weight. Weights go through in blocks of `chunk`, so a
    piece with millions of weights needs one block's weights-by-monomials matrix, not the whole one."""
    import numpy as np
    items = list(P.items())
    M = np.array([m for m, _ in items], dtype=np.int64)
    out = []
    for start in range(0, W.shape[0], chunk):
        dots = W[start:start + chunk] @ M.T
        mins = dots.min(axis=1)
        eq = dots == mins[:, None]
        for k in range(eq.shape[0]):
            out.append((int(mins[k]), tuple(np.flatnonzero(eq[k]).tolist())))
    return out, items


def rows(D, R):
    import numpy as np
    ws = weights(D, R)
    W = np.array(ws, dtype=np.int64).reshape(len(ws), -1)
    pd, di = _parts(D, W)
    pr, ri = _parts(R, W)
    cache = {}
    out = []
    seen = set()
    for w, (od, sd), (orr, sr) in zip(ws, pd, pr):
        key = (Q(orr, od), sd, sr)
        if key in seen:
            continue
        seen.add(key)
        dp = {di[j][0]: di[j][1] for j in sd}
        rp = {ri[j][0]: ri[j][1] for j in sr}
        if ("D", sd) not in cache:
            cache[("D", sd)] = signs(dp)
        if ("R", sr) not in cache:
            cache[("R", sr)] = signs(rp)
        out.append(dict(w=w, r=Q(orr, od), Dw=dp, Rw=rp, rs=cache[("R", sr)], ds=cache[("D", sd)]))
    return out


def decide(D, R):
    """(status, q_all, offending rows): status 'law', 'zero', 'unresolved', 'base' or 'silent'."""
    if not R or all(c < 0 for c in R.values()):
        return "silent", None, []
    rs = rows(D, R)
    q = min((x["r"] for x in rs if x["rs"][0]), default=None)
    base = [x for x in rs if x["ds"][1]]
    if base:
        return "base", q, base
    cut = 1 if q is None else min(q, 1)
    zeros = [x for x in rs if x["rs"][1]]
    if q is None:
        return ("unresolved", None, zeros) if zeros else ("silent", None, [])
    low = [x for x in rs if x["r"] < cut]
    bad = [(z, l) for z in zeros for l in low if set(z["Rw"]) <= set(l["Rw"])]
    if bad:
        return "unresolved", q, bad
    return ("law" if q < 1 else "zero"), q, []


def n1_holds(D):
    """(N1) alone: no face part of D at a positive weight has a zero in the open orthant."""
    import numpy as np
    ws = weights(D, D)
    W = np.array(ws, dtype=np.int64).reshape(len(ws), -1)
    pd, di = _parts(D, W)
    for sd in sorted({s for _, s in pd}, key=len):
        if signs({di[j][0]: di[j][1] for j in sd})[1]:
            return False
    return True


n1_holds_fast = n1_holds  # older name, kept for the scratch scripts
