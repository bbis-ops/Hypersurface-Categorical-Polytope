"""End-to-end check of the face-selection law against direct maximization.

The central result (README, docs/FORMAL_FACE_SELECTION.md) predicts the
response exponent before any measurement: localize at a simple vertex,
transport the perturbation into the edge chart, select the face of least
weighted degree q*, and scale, gamma = 1/(1 - q*). Its own scope line says
that finite-scale accuracy needs its own bounds. This script supplies that
check, as experiments/second_order_term.py does for the second term, for

1. the two-variable presets: every prediction the calculator and the
   feasible-germ layer make (the face law; Theorem 3 of the feasible-germ note;
   Proposition A's exponent and constant C), against a theory-free direct
   maximization of s R - D at s = 1e-4, 1e-6, 1e-8;
2. where the maximum sits: the direct maximizer's argmax against the
   gitcalculator's certified witness point (shared code: none), and the
   certified lower bound L(s) against the direct value (L <= Delta always; a
   violation means the direct search missed a valley);
3. the term classes: where the backend classifies the terms of G (relevant,
   critical, subleading, inactive), keeping only the dominant terms must leave
   the leading response unchanged; checked on the presets and on seven inputs
   built to carry an inactive, a subleading, a critical and a higher-order
   term, a cancelling pair, and a term the chart suppresses;
4. phase maps: every cell of a grid of a two-parameter family (16 x 16 by
   default), with the face law's answer from `gitcalculator map`, Theorem 3's,
   and the direct maximization at two scales.

A row agrees when the measured exponent (slope between the two smallest s) is
within 0.05 of the predicted gamma and, where a constant is predicted,
Delta / (C s^gamma) is within 2% of 1 at the smallest s; a zero response must
give Delta(s) = 0 at every s. The exit status is 1 on any disagreement.

Floating point: the direct maximization (mpmath, 90 digits; exact inner
maximum over c0 through the real roots of d/dc0, then golden-section
refinement of every local maximum on a 2880-point log grid in c1; the finer
grid follows the narrow-valley miss found on 20 Dec 2026, see PR 49) and the
numeric Proposition A procedure. Theorem 3, the exact Proposition A checker,
the face data and the certified bounds are exact. Agreement here is evidence
about the statements and the code, not a proof.

Run from the repository root (needs sympy and mpmath; gmpy2 speeds them up):
      python experiments/face_selection_end_to_end.py           (presets, classes, two 16x16 maps)
      python experiments/face_selection_end_to_end.py --quick   (presets, classes, two 8x8 maps)
      python experiments/face_selection_end_to_end.py --maps-only --maps quadratic-form --resolution 16
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "experiments"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import feasible_germ_check as T3  # noqa: E402
import feasible_side_polar_numeric as NR  # noqa: E402
from gitcalculator import exact as X  # noqa: E402
from gitcalculator.certify import certify  # noqa: E402
from gitcalculator.germ import germ  # noqa: E402
from gitcalculator.modes import _at2, phase_map  # noqa: E402
from gitcalculator.presets import MAP_PRESETS, PRESETS, preset_request  # noqa: E402
from gitcalculator.receipt import calculate  # noqa: E402

c0, c1 = NR.c0, NR.c1
Rat = sp.Rational
SVALS = (Rat(1, 10**4), Rat(1, 10**6), Rat(1, 10**8))
MAP_SVALS = (Rat(1, 10**6), Rat(1, 10**8))
EXP_TOL, CONST_TOL = 0.05, mp.mpf("0.02")
NGRID = 2880
MARKER = "All end-to-end comparisons agree."
LOCAL_PRESETS = ("tilted-simplex", "sheared-simplex", "signed-channel", "signed-sharp", "curved-cancellation",
                 "interior-zero", "active-set", "tied-faces", "cross-term", "loss-absorption", "critical-layer")
SQUARE = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"
SIMPLEX = "([[-1,0],[0,-1],[1,1]], [0,0,1])"
# Inputs for section 3, each with a term of the class it is named for. Base -(x0^4 + x1^2): weights 1/4, 1/2.
CLASS_INPUTS = {
    "inactive (negative on its face)": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 - x1"},
    "subleading (q = 3/2)": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 + x1**3"},
    "critical (q = 1)": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 + x1**2"},
    "higher order (q = 3/4)": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 + x0*x1"},
    "critical and subleading": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 - x0**2*x1 + x1**3"},
    "cancelling pair": {"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0 + x1 - x1"},
    "suppressed by the chart": {"system": SIMPLEX, "base": "-((x0+x1-1)**2 + x0**4)", "perturbation": "x0 + (x0 + x1 - 1)"},
}
SKIPPED = {
    "tied-maximizers": "F has a second maximizer (1, 0); the local chart cannot see it (Hypothesis 0 fails)",
    "pyramid-apex": "not a simple vertex: no edge chart",
    "cube-3d": "three variables: the direct maximizer here is two-variable; the certified bounds still check it",
}


# ------------------------------------------------------------------ the local data
def chart(inputs):
    """D and R in edge coordinates, as sympy expressions, from the certificate's exact transport."""
    certificate, model = certify(inputs, {})
    if model is None or model.dimension != 2:
        return None, None, certificate, model
    to = lambda poly: sp.Add(*[sp.Rational(c.numerator, c.denominator) * c0 ** s[0] * c1 ** s[1]
                               for s, c in poly.items() if c])
    return sp.expand(to(model.loss)), sp.expand(to(model.gain)), certificate, model


# ------------------------------------------------------------ direct maximization
def direct(D, R, s, ngrid=NGRID):
    """Theory-free max over c >= 0 of s R - D, with its argmax (c0, c1); argmax None when the value is 0."""
    with mp.workdps(90):
        sv = mp.mpf(s.p) / s.q
        g = sp.expand(sp.Symbol("S") * R - D)
        P = sp.Poly(g, c0)
        cf = [sp.lambdify((c1, "S"), x, "mpmath") for x in P.all_coeffs()]
        dP = sp.Poly(sp.diff(g, c0), c0)
        dcf = [sp.lambdify((c1, "S"), x, "mpmath") for x in dP.all_coeffs()]

        def inner(y):
            cs = [f(y, sv) for f in cf]
            best, arg = NR.polyval_desc(cs, mp.mpf(0)), mp.mpf(0)
            dcs = [f(y, sv) for f in dcf]
            while dcs and dcs[0] == 0:
                dcs = dcs[1:]
            while dcs and dcs[-1] == 0:
                dcs = dcs[:-1]
            if len(dcs) > 1:
                for r in NR.polyroots_desc(dcs, maxsteps=2000, extraprec=400):
                    if abs(mp.im(r)) < mp.mpf(10) ** -40 * (1 + abs(r)) and mp.re(r) > 0:
                        v = NR.polyval_desc(cs, mp.re(r))
                        if v > best:
                            best, arg = v, mp.re(r)
            return best, arg

        best, where = inner(mp.mpf(0)), (None, mp.mpf(0))
        best, where = best[0], (best[1], mp.mpf(0))
        grid = [mp.mpf(10) ** (-45 + 45 * mp.mpf(k) / ngrid) for k in range(ngrid + 1)]
        vals = [inner(y) for y in grid]
        top = max(v for v, _ in vals)
        if top > best:
            k = max(range(len(grid)), key=lambda i: vals[i][0])
            best, where = vals[k][0], (vals[k][1], grid[k])
        phi = (mp.sqrt(5) - 1) / 2
        # Refine every local maximum near the top, not only the best grid point. A plateau (equal values to
        # working precision, as along an axis winner where c1 no longer changes the value) counts once, at
        # its edge; at most the eight highest are refined.
        peaks = []
        for k in range(len(grid)):
            v = vals[k][0]
            left = vals[k - 1][0] if k > 0 else -mp.inf
            right = vals[k + 1][0] if k + 1 < len(grid) else -mp.inf
            if v > 0 and v >= top / 2 and ((v > left and v >= right) or (v >= left and v > right)):
                peaks.append(k)
        for k in sorted(peaks, key=lambda i: vals[i][0], reverse=True)[:8]:
            a, b = mp.log(grid[max(k - 1, 0)]), mp.log(grid[min(k + 1, len(grid) - 1)])
            for _ in range(90):
                m1, m2 = b - phi * (b - a), a + phi * (b - a)
                if inner(mp.e ** m1)[0] > inner(mp.e ** m2)[0]:
                    b = m2
                else:
                    a = m1
            y = mp.e ** ((a + b) / 2)
            v, x = inner(y)
            if v > best:
                best, where = v, (x, y)
        return best, (where if best > 0 else None)


def support(point, rel=mp.mpf("1e-3")):
    """Which coordinates the maximizer releases: c0, c1 or both (a coordinate is off below rel times the other)."""
    x, y = (mp.mpf(v) for v in point)
    big = max(x, y)
    return tuple(name for name, v in (("c0", x), ("c1", y)) if v > rel * big)


# ------------------------------------------------------------------ predictions
def predictions(name, inputs, D, R, receipt):
    """Every prediction made before measurement: (label, gamma or 'zero', constant C or None)."""
    out = []
    a = receipt["answer"]
    if a["verdict"] in {"proved", "licensed", "proved-v22", "unlicensed"}:
        tag = {"proved": "face law (proved)", "licensed": "face law (licensed)", "unlicensed": "face law (unlicensed)",
               "proved-v22": "V.22 (proved)"}[a["verdict"]]
        coefficient = (a.get("coefficient") or {}).get("exact")
        out.append((tag, a["gamma"] or "zero", mp.mpf(sp.Rational(coefficient)) if coefficient else None))
    layer = germ(inputs)
    t3, pa = layer["theorem3"], layer["proposition_a"]
    if t3["status"] == "law":
        out.append(("Theorem 3", t3["gamma"], None))
    elif t3["status"] == "zero":
        out.append(("Theorem 3", "zero", None))
    if pa["status"] == "law":
        out.append(("Prop A exact (conditional)", pa["gamma"], mp.mpf(pa["C_power"]["decimal"]) ** (
            mp.mpf(1) / pa["C_power"]["power"])))
    elif pa["status"] == "zero":
        out.append(("Prop A exact (conditional)", "zero", None))
    else:  # the numeric Proposition A procedure, for the constant where the exact checker does not decide
        q, B, _ = NR.predict(D, R)
        if q not in (None, "abstain"):
            if q < 1:
                qq = mp.mpf(q.p) / q.q
                C = (1 - qq) * qq ** (qq / (1 - qq)) * B ** (1 / (1 - qq))
                out.append(("Prop A numeric (conditional)", X.label(1 / (1 - X.to_fraction(str(q)))), C))
            else:
                out.append(("Prop A numeric (conditional)", "zero", None))
    return out


def judge(pred_gamma, C, svals, deltas):
    """(agrees, measured slope, constant ratio at the smallest s) for one prediction."""
    if pred_gamma == "zero":
        return all(d == 0 for d in deltas), None, None
    if any(d <= 0 for d in deltas):
        return False, None, None
    s1, s2 = (mp.mpf(s.p) / s.q for s in svals[-2:])
    slope = mp.log(deltas[-1] / deltas[-2]) / mp.log(s2 / s1)
    g = mp.mpf(sp.Rational(pred_gamma))
    ok = abs(slope - g) <= EXP_TOL
    ratio = None
    if C is not None:
        ratio = deltas[-1] / (C * s2 ** g)
        ok = ok and abs(ratio - 1) <= CONST_TOL
    return ok, slope, ratio


# ------------------------------------------------------------------ 1-2: the presets
def preset_job(name):
    t = time.time()
    inputs = preset_request(name)
    inputs = {k: inputs[k] for k in ("system", "base", "perturbation")}
    D, R, _, _ = chart(inputs)
    receipt = calculate(inputs)
    deltas, args = zip(*(direct(D, R, s) for s in SVALS))
    rows = []
    for label, gamma, C in predictions(name, inputs, D, R, receipt):
        ok, slope, ratio = judge(gamma, C, SVALS, deltas)
        rows.append({"label": label, "gamma": gamma, "C": None if C is None else mp.nstr(C, 10),
                     "slope": None if slope is None else mp.nstr(slope, 6),
                     "ratio": None if ratio is None else mp.nstr(ratio, 8), "agrees": ok})
    # 2. where the maximum sits, and the certified lower bound against the direct value
    witness = None
    usable = [r for r in receipt["measurement"].get("rows", []) if r.get("feasible") and r["lower_bound"] != "0"]
    if usable:
        w = usable[-1]
        s = Rat(w["s_value"])
        value, at = direct(D, R, s)
        lower = mp.mpf(w["lower_bound"])
        same = at is not None and support(at) == support(w["witness_c"])
        close = same and all(abs(mp.mpf(a) - mp.mpf(b)) <= mp.mpf("0.05") * max(abs(mp.mpf(a)), mp.mpf(1e-300))
                             for a, b in zip(at, w["witness_c"]))
        witness = {"s": w["s"], "certified": mp.nstr(lower, 10), "direct": mp.nstr(value, 10),
                   "bound_holds": bool(lower <= value * (1 + mp.mpf(10) ** -9)),
                   "direct_at": [mp.nstr(v, 6) for v in at] if at is not None else None,
                   "witness_at": w["witness_c"], "same_support": same, "within_5pct": close}
    return {"name": name, "rows": rows, "deltas": [mp.nstr(d, 12) for d in deltas],
            "argmax": [support(a) if a is not None else None for a in args], "witness": witness,
            "seconds": round(time.time() - t, 1)}


# ------------------------------------------------------------------ 3: term classes
def class_job(item):
    """The backend's term classes against direct maximization.

    Each excluded term (inactive, critical or subleading) on its own must give no response for small s, and
    each higher-order term on its own a slower one. All of G and its dominant terms alone must give the same
    exponent. The constant can differ, and is reported: the classes are assigned term by term, and the
    backend says that the full sum stays authoritative, because an excluded term's pullback can still overlap
    the winning face (see "suppressed by the chart")."""
    name, inputs = item
    inputs = {k: inputs[k] for k in ("system", "base", "perturbation")}
    receipt = calculate(inputs, budget="quick", include_backend=True)
    analysis = (receipt["backend"].get("response") or {}).get("perturbation_analysis") or {}
    if analysis.get("status") != "classified" or receipt["answer"]["verdict"] not in {"proved", "licensed"}:
        return None
    terms = analysis["terms"]
    lead = set(analysis["dominant_term_indices"])
    dominant = [t["expression"] for t in terms if t["index"] in lead]
    others = [t for t in terms if t["index"] not in lead]
    if not others or not dominant:
        return {"name": name, "dropped": [], "agrees": True, "note": "every term is dominant"}
    D, R, _, _ = chart(inputs)
    _, Rd, _, _ = chart(dict(inputs, perturbation=" + ".join(f"({e})" for e in dominant)))
    full = [direct(D, R, s, ngrid=720)[0] for s in SVALS]
    main = [direct(D, Rd, s, ngrid=720)[0] for s in SVALS]
    slope = lambda ds: (mp.log(ds[-1] / ds[-2]) / mp.log(mp.mpf(10) ** -2)) if all(d > 0 for d in ds[-2:]) else None
    g_full, g_main = slope(full), slope(main)
    ok = (g_full is None) == (g_main is None) and (g_full is None or abs(g_full - g_main) <= EXP_TOL)
    alone = []
    for t in others:
        _, Rt, _, _ = chart(dict(inputs, perturbation=t["expression"]))
        ds = [direct(D, Rt, s, ngrid=720)[0] for s in SVALS] if Rt != 0 else [mp.mpf(0)] * len(SVALS)
        if t["role"] == "excluded":
            fine = all(d == 0 for d in ds)
            seen = "no response" if fine else f"a response, Delta(1e-8) = {mp.nstr(ds[-1], 4)}"
        else:  # higher order: slower than the leading channel
            g_t = slope(ds)
            fine = g_t is None or g_main is None or g_t >= g_main - EXP_TOL
            seen = "no response" if g_t is None else f"slope {mp.nstr(g_t, 5)}"
        ok = ok and fine
        alone.append((t["expression"], t["relevance"], t["role"], seen, fine))
    ratio = full[-1] / main[-1] if main[-1] > 0 else None
    return {"name": name, "dropped": alone, "agrees": bool(ok),
            "slopes": [None if g is None else mp.nstr(g, 5) for g in (g_full, g_main)],
            "constant_ratio": None if ratio is None else mp.nstr(ratio, 8)}


# ------------------------------------------------------------------ 4: phase maps
def cell_job(job):
    family, t, u, face = job
    fam = MAP_PRESETS[family]
    G = _at2(fam["perturbation"], Fraction(t), Fraction(u))
    inputs = {"system": fam["system"], "base": fam["base"], "perturbation": G}
    D, R, _, model = chart(inputs)
    Dq = {tuple(s): c for s, c in model.loss.items() if c}
    Rq = {tuple(s): c for s, c in model.gain.items() if c}
    status, q_all = T3.decide(Dq, Rq) if Rq else ("zero", None)
    deltas = [direct(D, R, s, ngrid=720)[0] for s in MAP_SVALS]
    out = {"t": t, "u": u, "face": face, "theorem3": status}
    checks = []
    if status == "law":
        checks.append(("Theorem 3", X.label(1 / (1 - q_all))))
    elif status == "zero":
        checks.append(("Theorem 3", "zero"))
    if face["verdict"] in {"proved", "licensed", "proved-v22"}:
        checks.append(("face law", face["gamma"] or "zero"))
    verdicts = []
    for label, gamma in checks:
        ok, slope, _ = judge(gamma, None, MAP_SVALS, deltas)
        verdicts.append({"label": label, "gamma": gamma, "agrees": ok,
                         "slope": None if slope is None else mp.nstr(slope, 5)})
    out["checks"] = verdicts
    out["decided_by_face"] = face["verdict"] in {"proved", "licensed", "proved-v22"}
    out["deltas"] = [mp.nstr(d, 8) for d in deltas]
    return out


def map_cells(family, resolution):
    fam = MAP_PRESETS[family]
    m = phase_map(fam["system"], fam["base"], fam["perturbation"], ("-1", "1"), ("-1", "1"), resolution)
    jobs = []
    for idx, key in enumerate(m["grid"]):
        i, j = idx % resolution, idx // resolution
        t = sp.Rational(-1) + sp.Rational(2 * i + 1, resolution)
        u = sp.Rational(-1) + sp.Rational(2 * j + 1, resolution)
        o = m["outcomes"][key]
        jobs.append((family, str(t), str(u), {"verdict": o["verdict"], "gamma": o["gamma"]}))
    return jobs


# ------------------------------------------------------------------ main
def report_presets(presets):
    failures = 0
    for r in presets:
        print(f"\n{r['name']}  ({r['seconds']} s)  Delta at s = 1e-4, 1e-6, 1e-8: {', '.join(r['deltas'])}")
        for row in r["rows"]:
            failures += not row["agrees"]
            extra = f"slope {row['slope']}" if row["slope"] else "Delta = 0 at every s"
            if row["ratio"]:
                extra += f", Delta/(C s^gamma) = {row['ratio']} (C = {row['C']})"
            print(f"  {'agree' if row['agrees'] else 'DISAGREE':8s} {row['label']:28s} gamma = {row['gamma']:5s} | {extra}")
        w = r["witness"]
        if not w:
            print("  no certified positive witness (zero response, or the search found none)")
            continue
        ok = w["bound_holds"] and w["same_support"]
        failures += not ok
        print(f"  {'agree' if ok else 'DISAGREE':8s} witness at s = {w['s']}: certified {w['certified']} <= direct "
              f"{w['direct']} ({'holds' if w['bound_holds'] else 'VIOLATED: the direct search missed the maximum'}); "
              f"argmax {w['direct_at']} vs witness {w['witness_at']}, same support: {w['same_support']}, "
              f"within 5%: {w['within_5pct']}")
    return failures


def report_classes(classes):
    failures = 0
    for r in classes:
        if r is None:
            continue
        failures += not r["agrees"]
        if not r["dropped"]:
            print(f"  agree    {r['name']:32s} {r['note']}")
            continue
        print(f"  {'agree' if r['agrees'] else 'DISAGREE':8s} {r['name']:32s} slope of G {r['slopes'][0]}, of its "
              f"dominant terms {r['slopes'][1]}; Delta(G)/Delta(dominant) at 1e-8 = {r['constant_ratio']}")
        for expression, relevance, role, seen, fine in r["dropped"]:
            print(f"           {'' if fine else 'DISAGREE '}{expression} ({relevance}, {role}) alone: {seen}")
    return failures


def report_map(cells):
    bad = [c for c in cells if not all(v["agrees"] for v in c["checks"])]
    undecided = [c for c in cells if not c["decided_by_face"]]
    by_t3 = [c for c in undecided if c["theorem3"] in {"law", "zero"}]
    unchecked = [c for c in cells if not c["checks"]]
    print(f"  {len(cells)} cells; face law decides {len(cells) - len(undecided)}, Theorem 3 decides "
          f"{sum(c['theorem3'] in {'law', 'zero'} for c in cells)}, of them {len(by_t3)} the face law leaves "
          f"open; {len(unchecked)} with no prediction; {len(bad)} disagreements")
    for c in bad[:10]:
        print(f"  DISAGREE t = {c['t']}, u = {c['u']}: {c['checks']} Delta {c['deltas']}")
    return len(bad)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--quick", action="store_true", help="8 x 8 maps instead of 16 x 16")
    parser.add_argument("--resolution", type=int, help="cells along each axis of a map (overrides --quick)")
    parser.add_argument("--maps", default="quadratic-form,signed-channel", help="comma-separated MAP_PRESETS, or ''")
    parser.add_argument("--maps-only", action="store_true", help="only the phase maps (sections 1 to 3 skipped)")
    parser.add_argument("--json", type=Path, help="also write every row as JSON here")
    parser.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    args = parser.parse_args(argv)
    clock = time.time()
    failures = 0
    print(f"python {sys.version.split()[0]} | sympy {sp.__version__} | mpmath {mp.__version__} on "
          f"{mp.libmp.BACKEND} | workers {args.workers}", flush=True)
    presets, maps = [], {}
    with Pool(args.workers) as pool:
        if not args.maps_only:
            for name, why in SKIPPED.items():
                print(f"skip  {name:20s} {why}")
            print("\n1-2. Presets: predictions against direct maximization; argmax against the certified witness",
                  flush=True)
            presets = pool.map(preset_job, LOCAL_PRESETS)
            failures += report_presets(presets)
            print(f"  ({time.time() - clock:.0f} s so far)", flush=True)
            print("\n3. Term classes: only the dominant terms of G, against all of G", flush=True)
            items = [(n, preset_request(n)) for n in LOCAL_PRESETS] + list(CLASS_INPUTS.items())
            failures += report_classes(pool.map(class_job, items))
            print(f"  ({time.time() - clock:.0f} s so far)", flush=True)
        for family in [f for f in args.maps.split(",") if f]:
            resolution = args.resolution or (8 if args.quick else 16)
            print(f"\n4. Phase map {family}, {resolution} x {resolution}, s = 1e-6, 1e-8", flush=True)
            maps[family] = pool.map(cell_job, map_cells(family, resolution))
            failures += report_map(maps[family])
            print(f"  ({time.time() - clock:.0f} s so far)", flush=True)
    if args.json:
        args.json.write_text(json.dumps({"presets": presets, "maps": maps}, indent=1, default=str), encoding="utf-8")
    print(f"\n{failures} disagreement(s); {time.time() - clock:.0f} s")
    if failures:
        return 1
    print(MARKER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
