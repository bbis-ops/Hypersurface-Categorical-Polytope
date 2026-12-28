"""``python -m gitcalculator germ3d``: the exact law of any cornered germ in 1, 2 or 3 variables.

Input: D and R (polynomials with rational coefficients, PARI syntax in x1, x2, x3) and a cone at the
vertex 0 (named, or rays in cyclic order), or ``--interior`` for an interior point (R^n covered by its
orthants and glued).  Output: a receipt with a verdict, the theorems that prove it, the exact constants
and the arcs that carry the law, pinned to the git blob ids of the code.

The verdict fails closed:
  PROVED      every step ran: (H) verified exactly (Proposition H), the law by Theorem PC
  OUTSIDE     the hypothesis (H) fails: D is not positive on the cone minus 0 near 0
  UNDECIDED   a step could not run (PARI missing, or the implementation gave up); no law is claimed
Proofs: docs/RESEARCH_COMPLETE_3D.md.  Guide: docs/GERM3D.md.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence

CONES = {
    "square": [(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)],
    "kite": [(2, 0, 1), (0, 1, 1), (-1, 0, 1), (0, -1, 1)],
    "orthant": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "quadrant": [(1, 0), (0, 1)],
    "ray": [(1,)],
}

DOC = "docs/RESEARCH_COMPLETE_3D.md"
THEOREMS = {
    "H": "Proposition H or H' (exact test of (H), and D >= c|x|^L), or a Polya certificate",
    "PC": "Theorem PC (rho is the best offer of the polar half-branches) with Lemmas M, S and N",
    "T": "Theorem T (the procedure stops)",
    "A": "Theorem A (Delta from rho: C(q, B) s^(1/(1-q)), or 0 when q >= 1)",
    "S2": "Proposition S2 (exact max gluing over a finite cover)",
}


def parse_rays(text: str) -> List[tuple]:
    return [tuple(Fraction(c) for c in r.split(",")) for r in text.split(";") if r.strip()]


def _engine():
    try:
        from . import polar3d  # noqa: F401
        return polar3d, None
    except ImportError as e:  # cypari2 missing
        return None, "the polar engine needs PARI/GP through cypari2 (pip install cypari2): %s" % e


def decide(D: str, R: str, rays: Optional[Sequence[tuple]] = None, interior_dim: Optional[int] = None,
           seed: int = 12345) -> Dict[str, Any]:
    """The receipt as a dict.  Give rays (one cone) or interior_dim (R^n by orthants)."""
    from . import cone_site as S
    t0 = time.time()
    rec: Dict[str, Any] = {"D": D, "R": R, "theorems": [], "pieces": []}
    polar3d, why = _engine()
    if polar3d is None:
        rec.update(verdict="UNDECIDED", reason=why)
        return rec
    if interior_dim is not None:
        pieces = [c.rays for c in S.orthants(interior_dim)]
        rec["cone"] = "R^%d (interior point), covered by its %d orthants" % (interior_dim, len(pieces))
    else:
        pieces = [tuple(r) for r in rays]
        pieces = [pieces]
        rec["cone"] = "cone(" + "; ".join(",".join(str(c) for c in r) for r in rays) + ")"
    laws = []
    for prays in pieces:
        entry: Dict[str, Any] = {"rays": [[str(c) for c in r] for r in prays]}
        try:
            ok, L, reason = polar3d.check_H(D, list(prays))
        except Exception as e:
            rec.update(verdict="UNDECIDED", reason="the test of (H) could not run: %s: %s" % (type(e).__name__, e))
            return rec
        if not ok:
            entry["H"] = "fails: " + reason
            rec["pieces"].append(entry)
            rec.update(verdict="OUTSIDE", reason="(H) fails on %s: %s" % (entry["rays"], reason))
            rec["theorems"] = [THEOREMS["H"]]
            return rec
        entry["H"] = "holds; D >= c|x|^%s on the cone, and no smaller exponent works: %s" % (L, reason)
        tp = time.time()
        try:
            res = polar3d.Germ(D, R, list(prays), seed=seed).decide(check=False)  # (H) was tested above
        except Exception as e:
            rec["pieces"].append(entry)
            rec.update(verdict="UNDECIDED", reason="the polar engine gave up: %s: %s" % (type(e).__name__, e))
            return rec
        entry["seconds"] = round(time.time() - tp, 2)
        law = S.Law.zero("polar") if res.q is None else S.Law.power(res.q, S.law_constant(res), "polar")
        entry["law"] = law.describe(15)
        entry["arcs"] = [_arc_row(a, res) for a in res.arcs]
        laws.append(law)
        rec["pieces"].append(entry)
    law = S.glue(laws)
    rec["theorems"] = [THEOREMS[k] for k in ("H", "PC", "T", "A")] + ([THEOREMS["S2"]] if len(pieces) > 1 else [])
    rec["verdict"] = "PROVED"
    rec["law"] = _law_fields(law)
    rec["seconds"] = round(time.time() - t0, 2)
    rec["provenance"] = _provenance()
    return rec


def _arc_row(a, res) -> Dict[str, Any]:
    off = a.offers()
    row = {"face": a.face, "curve": a.note or "polar curve", "ord_D": a.alpha,
           "lead_D": a.K.real(a.a).__float__() if a.a is not None else None,
           "ord_R": a.beta, "lead_R": float(a.K.real(a.b)) if a.b is not None else None,
           "field_degree": 1 if a.K.is_q() else int(_deg(a.K.mod))}
    row["offers"] = None if off is None else {"q": str(off[0]), "B": float(off[1])}
    bx = getattr(a, "B_exact_value", None)
    row["carries_the_law"] = bool(off is not None and res.q is not None and off[0] == res.q
                                  and bx is not None and getattr(res, "B_exact", None) is not None
                                  and bx == res.B_exact)   # exact comparison, not as doubles
    return row


def _deg(mod):
    from . import polar3d
    return polar3d.pari.poldegree(mod, polar3d.W)


def _law_fields(law) -> Dict[str, Any]:
    if law.is_zero():
        return {"rho": "0 near 0", "response": "zero", "Delta": "0 for small s"}
    out = {"q": str(law.q), "B": law.B.decimal(30), "B_polynomial": _poly_text(law.B.p),
           "B_interval": [_big(law.B.lo), _big(law.B.hi)]}
    if law.zero_response():
        out.update(response="zero", Delta="0 for small s (q >= 1)", s_star=law.B.inverse().decimal(30) if law.q == 1 else None)
    else:
        C = law.C()
        out.update(response="power", gamma=str(law.gamma()), C=C.decimal(30), C_polynomial=_poly_text(C.p),
                   C_exact=_big(C.exact()) if C.exact() is not None else None)
    return out


def _dec(fr: str, direction: int, digits: int = 24) -> str:
    """A decimal at most (direction -1) or at least (direction 1) the rational fr."""
    x = Fraction(fr)
    scale = 10**digits
    n = x * scale
    k = (n.numerator // n.denominator) if direction < 0 else -((-n.numerator) // n.denominator)
    s = "-" if k < 0 else ""
    k = abs(k)
    return "%s%d.%s" % (s, k // scale, str(k % scale).rjust(digits, "0"))


def _big(x) -> str:
    """str() of a number of any size: Python 3.11+ refuses to print integers over 4300 digits by default,
    and an exact B can have coefficients far larger (the receipt must not fail on them)."""
    get = getattr(sys, "get_int_max_str_digits", None)
    if get is None:
        return str(x)
    old = get()
    sys.set_int_max_str_digits(0)
    try:
        return str(x)
    finally:
        sys.set_int_max_str_digits(old)


def _poly_text(p) -> str:
    terms = []
    for i in range(len(p) - 1, -1, -1):
        c = p[i]
        if c == 0:
            continue
        mono = "" if i == 0 else ("X" if i == 1 else "X^%d" % i)
        coef = _big(c) if (mono == "" or abs(c) != 1) else ("-" if c < 0 else "")
        terms.append(coef + ("*" if coef not in ("", "-") and mono else "") + mono)
    return " + ".join(terms).replace("+ -", "- ")


def _provenance() -> Dict[str, Any]:
    from . import provenance as pv
    from pathlib import Path
    root = pv.ROOT
    files = ["gitcalculator/polar3d.py", "gitcalculator/realalg.py", "gitcalculator/cone_site.py",
             "gitcalculator/germ3d.py", DOC]
    ids = {}
    for f in files:
        p = root / f
        ids[f] = pv.blob_id(p.read_bytes()) if p.exists() else None
    return {"files": ids, "runtime": pv.runtime()}


def text(rec: Dict[str, Any]) -> str:
    out = []
    v = rec["verdict"]
    law = rec.get("law")
    if v == "PROVED":
        if law["response"] == "zero":
            head = "PROVED   Delta(s) = 0 for small s   (zero response)"
        else:
            head = "PROVED   Delta(s) = C s^%s (1 + o(1)),  C = %s" % (law["gamma"], law["C"][:22])
    else:
        head = "%s   %s" % (v, rec.get("reason", ""))
    out.append(head)
    out.append("pair       D = %s" % rec["D"])
    out.append("           R = %s" % rec["R"])
    out.append("cone       %s" % rec.get("cone", ""))
    if law and v == "PROVED":
        if "q" in law:
            out.append("rho        rho(t) = B t^q (1 + o(1)),  q = %s,  B = %s" % (law["q"], law["B"][:22]))
            out.append("exact      B is the root of %s in (%s, %s)" % (law["B_polynomial"], _dec(law["B_interval"][0], -1), _dec(law["B_interval"][1], 1)))
            if law.get("C_polynomial"):
                out.append("           C is a root of %s%s" % (law["C_polynomial"], (" (C = %s)" % law["C_exact"]) if law.get("C_exact") else ""))
            if law.get("s_star"):
                out.append("threshold  q = 1, 1/B = %s (the onset s* of PR 70's Proposition K1; not part of this proof)" % law["s_star"][:22])
        else:
            out.append("rho        0 near 0")
    for i, pc in enumerate(rec.get("pieces", [])):
        lab = "piece %d" % (i + 1) if len(rec["pieces"]) > 1 else "check"
        out.append("%-10s (H) %s" % (lab, pc.get("H", "")))
        if "law" in pc:
            out.append("           law %s   [%s s]" % (pc["law"], pc.get("seconds")))
            shown = set()
            for a in pc.get("arcs", []):
                key = (a["face"], a["ord_D"], a["ord_R"], round(a["lead_D"] or 0, 12), round(a["lead_R"] or 0, 12))
                if a["carries_the_law"] and key not in shown:
                    shown.add(key)
                    out.append("           carried by a half-branch in %s (%s): D ~ %.6g tau^%d, R ~ %.6g tau^%d, field of degree %d"
                               % (a["face"], a["curve"], a["lead_D"], a["ord_D"], a["lead_R"], a["ord_R"], a["field_degree"]))
            out.append("           %d half-branches examined" % len(pc.get("arcs", [])))
    if rec.get("theorems"):
        out.append("proved by  " + "\n           ".join(rec["theorems"]))
        out.append("           (%s)" % DOC)
    if rec.get("provenance"):
        files = rec["provenance"]["files"]
        out.append("code       " + "\n           ".join("%s %s" % (b[:12] if b else "missing", f) for f, b in files.items()))
    if "seconds" in rec:
        out.append("time       %.2f s" % rec["seconds"])
    return "\n".join(out)


def main(args) -> int:
    if args.interior:
        rays, dim = None, args.interior
    else:
        rays = parse_rays(args.rays) if args.rays else [tuple(Fraction(c) for c in r) for r in CONES[args.cone]]
        dim = None
    rec = decide(args.D, args.R, rays=rays, interior_dim=dim)
    if args.json:
        print(json.dumps(rec, indent=2, default=str))
    else:
        print(text(rec))
    return {"PROVED": 0, "OUTSIDE": 3}.get(rec["verdict"], 2)
