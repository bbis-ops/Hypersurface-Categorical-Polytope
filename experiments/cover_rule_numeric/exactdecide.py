"""Theorem 3's decision with exact signs everywhere (3 variables included), for docs/RESEARCH_COVER_RULE.md.

decide(D, R) uses the same weights and the same (N1), (N2) logic as
experiments/feasible_germ_check.decide, with exactsign.exact_signs in place of the calculator's
three-variable sign test, so it always answers. A piece with no qualifying weight is "silent" only
under (N2'): no part of R has a zero on the open orthant at any weight.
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


def weights(D, R):
    rays = fgc.candidate_rays(D, R)
    ws = {w for w in rays if min(w) > 0}
    ws |= {w for w in (tuple(x + y for x, y in zip(a, b)) for a, b in combinations(sorted(rays), 2)) if min(w) > 0}
    return sorted(ws)


def rows(D, R):
    out = []
    for w in weights(D, R):
        (od, dp), (orr, rp) = fgc.part(D, w), fgc.part(R, w)
        out.append(dict(w=w, r=Q(orr, od), Dw=dp, Rw=rp, rs=exact_signs(rp), ds=exact_signs(dp)))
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
