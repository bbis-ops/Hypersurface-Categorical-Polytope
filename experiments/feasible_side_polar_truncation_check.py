"""Test the truncation rule on the note's table rows, analytic perturbations of
them, seeded random analytic pairs, and the extremal families.

For each case: the rule (truncation_rule.decide) reads jets and returns L, the
degrees it used and (q, B) or "no response"; direct_max.delta maximizes
s R - D for the analytic pair itself at s = 1e-6, 1e-8, 1e-10.  The exponent is
measured from the last two s values and the constant compared with
(1 - q) q^(q/(1-q)) (B s)^(1/(1-q)).  Also reported: what the note's procedure
returns one degree below the rule's degree in D, and in R.

Run from the repository root (needs sympy and mpmath; about 40 minutes on
four cores for the full run, about 17 for --quick):
    python experiments/feasible_side_polar_truncation_check.py [--quick]
"""
import random
import sys
import time
from multiprocessing import Pool

import mpmath as mp
import sympy as sp

import feasible_side_polar_truncation as tr
import feasible_side_polar_truncation_direct as dm

c0, c1 = tr.c0, tr.c1
Rat = sp.Rational
EXP = None
SVALS = (Rat(1, 10**6), Rat(1, 10**8), Rat(1, 10**10))   # used when no power law is predicted

TABLE = {   # note's table: (D, R, q, B)
    "simplex": (c0**4 + c1**2, c0, Rat(1, 4), 1),
    "box": ((c0 + c1)**2 + c0**4, c0, Rat(1, 2), 1),
    "base condition": ((c0 - c1)**2 + c0**4, c0, Rat(1, 4), 1),
    "kappa=1/4": (c0**6 + c1**6, -c0**2 + c0*c1**2 - Rat(1, 4)*c1**4 + c1**5, Rat(5, 6), 1),
    "audit": (c0**6 + c1**6, -c0**2 + c0*c1**2, Rat(2, 3), Rat(1, 4)),
    "x^2+y^6": (c0**2 + c1**6, -c0**2 + c0*c1**2, Rat(5, 6), (Rat(108, 3125))**Rat(1, 6)),
}

PHI = [sp.exp(c0 - c1), sp.cos(c0 + 2*c1), 1/(1 + c1), sp.exp(c0)*sp.cos(c1),
       sp.log(1 + c0 + c1), sp.sin(c0 - 3*c1), 1 + sp.sin(2*c0 + c1)]


def mono(rng, deg):
    i = rng.randint(0, deg)
    return c0**i * c1**(deg - i)


def perturb(rng, lo, hi, nterms, coefs=(1, -1, 2, Rat(1, 2), -3)):
    out = 0
    for _ in range(nterms):
        out += rng.choice(coefs) * mono(rng, rng.randint(lo, hi)) * rng.choice(PHI)
    return out


def cases(quick):
    rng = random.Random(20261213)
    out = []
    for name, (D, R, q, B) in TABLE.items():
        out.append((f"table: {name}", D, R, (q, B)))
    # high-order analytic perturbations: above floor(L) in D, above the rule's
    # R degree in R.  The answer must not move.
    for name, (D, R, q, B) in TABLE.items():
        o = tr.decide(D, R)
        kD, mR = o["kD"], o["mR"]
        for rep in range(1 if quick else 2):
            Dp = D + perturb(rng, kD + 1, kD + 3, 2)
            Rp = R + perturb(rng, mR + 1, mR + 3, 2)
            out.append((f"table+high {name} #{rep}", sp.expand(Dp), sp.expand(Rp), (q, B)))
    # low-order analytic perturbations: degrees that the rule reads; the answer may move
    for name, (D, R, q, B) in TABLE.items():
        o = tr.decide(D, R)
        kD, mR = o["kD"], o["mR"]
        tries = 0
        while True:
            tries += 1
            Dp = D + perturb(rng, max(2, kD - 1), kD, 1, coefs=(1, 2, Rat(1, 2)))
            Rp = R + perturb(rng, 1 if mR <= 1 else mR - 1, mR, 1)
            od = tr.decide(Dp, Rp, K=18)
            if od["verdict"][0] != "undecided":
                break
        out.append((f"table+low {name}", Dp, Rp, None))
    # named analytic cases
    out.append(("cos valley", 2 - 2*sp.cos(c0 - c1) + c0**4*sp.exp(c1), sp.sin(c0), (Rat(1, 4), 1)))
    out.append(("exp valley", (sp.exp(c0) - sp.exp(c1))**2 + sp.sin(c0)**6, c0 - c0**2*sp.cos(c1), (Rat(1, 6), 1)))
    out.append(("L = 13/2", (c0**3 - c1**2)**2 + c0**5*c1 + c0**7*sp.exp(c1) + c1**8*sp.cos(c0),
                c0 + c0**2*sp.sin(c1), (Rat(2, 13), 1)))
    out.append(("J=0 after truncation", (c0**2 + c1**2)**2 + c0**5 + c1**6*sp.exp(c0),
                c0**2 + c1**2 + c0**3, (Rat(1, 2), 1)))
    out.append(("zero response", c0**4 + c1**2 + c0**5*sp.cos(c1), -c0 + c1**3*sp.exp(c0) - c1**2, None))
    out.append(("zero response, R degree 3 needed", c0**4 + c1**2*sp.exp(c0), -c0**3 + c1**4*sp.sin(c0), None))
    for m in (2, 3, 4, 5):
        out.append((f"family m={m}", (c0 - c1)**2 + c0**(2*m) + c0**(2*m + 1)*sp.exp(c1),
                    c0 + c0**2*sp.sin(c1), (Rat(1, 2*m), 1)))
    # seeded random analytic pairs built on the repository's random polynomial pairs
    n = 8 if quick else 24
    rng2 = random.Random(20261214)
    k = 0
    while k < n:
        D, R = tr.num.random_pair(rng2, k % 4 != 3)
        Dp = sp.expand(D + perturb(rng2, 3, 7, 2, coefs=(1, -1, 2, Rat(1, 2))))
        Rp = sp.expand(R + perturb(rng2, 2, 6, 2))
        od = tr.decide(Dp, Rp, K=18)
        if od["verdict"][0] == "undecided":
            continue
        out.append((f"random {k:02d}", Dp, Rp, None))
        k += 1
    return out


def lower_checks(D, R, o):
    """The note's procedure one degree below the rule in D, and in R."""
    TD, TR = tr.Taylor(D, o["kD"] + 1), tr.Taylor(R, o["mR"] + 1)
    res = {}
    Dlow = TD.jet(o["kD"] - 1)
    Llow, why = tr.loj_exponent(Dlow)
    if Llow == tr.INF:
        res["D-1"] = f"D jet not isolated ({why})"
    else:
        p = tr.num.predict(Dlow, TR.jet(o["mR"]))
        res["D-1"] = f"L={Llow}, q={p[0]}"
    Rlow = TR.jet(o["mR"] - 1)
    if Rlow == 0:
        res["R-1"] = "R jet = 0"
    else:
        p = tr.num.predict(TD.jet(o.get("kD_used", o["kD"])), Rlow)
        res["R-1"] = f"q={p[0]}" + (f", B={mp.nstr(p[1], 6)}" if p[1] is not None else "")
    return res


def run_case(args):
    name, D, R, expected = args
    t0 = time.time()
    tr.load(EXP)
    o = tr.decide(D, R, K=18)
    v = o["verdict"]
    row = {"name": name, "D": sp.sstr(D), "R": sp.sstr(R), "L": o.get("L"),
           "kD": o.get("kD"), "kD_used": o.get("kD_used"), "mR": o.get("mR"), "verdict": v}
    if v[0] == "undecided":
        row["ok"] = False
        return row
    q = v[1] if v[0] == "power" else None
    row["pred_deg"] = tr.predicted_degrees(o["L"], q)
    row["deg_match"] = (row["pred_deg"] == (o["kD"], o["mR"]))
    row["lower"] = lower_checks(D, R, o)
    svals = SVALS
    if v[0] == "power":
        # put the maximizer at |c| about 1e-4, 1e-6, 1e-8: t* ~ s^gamma, |c| <~ t*^(1/L)
        expo = o["L"] * (1 - q)
        svals = tuple(Rat(1, 10**int(sp.ceiling(j * expo))) for j in (4, 6, 8))
    row["svals"] = [str(x) for x in svals]
    deltas = [dm.delta(D, R, s) for s in svals]
    row["deltas"] = [mp.nstr(d, 8) for d in deltas]
    if v[0] == "none":
        row["ok"] = deltas[-1] <= mp.mpf(10) ** -150
        row["meas"] = "zero" if row["ok"] else f"gain {mp.nstr(deltas[-1], 5)}"
    else:
        qq = mp.mpf(q.p) / q.q
        B = mp.mpf(v[2])
        gam = 1 / (1 - qq)
        C = (1 - qq) * qq ** (qq / (1 - qq)) * B ** gam
        if min(deltas) <= 0:
            row["ok"] = False
            row["meas"] = "no gain"
        else:
            sv = [mp.mpf(x.p) / x.q for x in svals]
            meas = (mp.log(deltas[-1]) - mp.log(deltas[-2])) / (mp.log(sv[-1]) - mp.log(sv[-2]))
            ratio = deltas[-1] / (C * sv[-1] ** gam)
            row["gamma"], row["meas"], row["ratio"] = gam, meas, ratio
            row["ok"] = abs(meas - gam) < 0.02 and abs(ratio - 1) < 0.02
    if expected is not None:
        eq, eB = expected
        row["table_match"] = (v[0] == "power" and v[1] == eq
                              and abs(mp.mpf(v[2]) - mp.mpf(sp.N(eB, 50))) < mp.mpf(10) ** -20)
    row["secs"] = round(time.time() - t0, 1)
    return row


def fmt(x):
    if x is None:
        return "-"
    if isinstance(x, mp.mpf):
        return mp.nstr(x, 6)
    return str(x)


if __name__ == "__main__":
    import os
    EXP = os.path.dirname(os.path.abspath(__file__))
    quick = "--quick" in sys.argv
    tr.load(EXP)
    cs = cases(quick)
    with Pool(4) as pool:
        rows = pool.map(run_case, [(n, D, R, e) for n, D, R, e in cs], chunksize=1)
    bad = 0
    for r in rows:
        bad += not r["ok"] or (r.get("table_match") is False) or (r.get("deg_match") is False)
        v = r["verdict"]
        verdict = "none" if v[0] == "none" else (f"q={v[1]}, B={mp.nstr(mp.mpf(v[2]), 7)}" if v[0] == "power" else str(v))
        print(f"## {r['name']}")
        print(f"   D = {r['D']}")
        print(f"   R = {r['R']}")
        print(f"   L = {fmt(r['L'])}; degrees read: D {r['kD']} (used {r.get('kD_used')}), R {r['mR']}; "
              f"predicted floor(L), floor(qL) or ceil(L)-1: {r.get('pred_deg')}")
        print(f"   rule: {verdict}" + (f"; table: {'match' if r['table_match'] else 'MISMATCH'}" if 'table_match' in r else ""))
        print(f"   direct max: s = {r.get('svals')}, Delta = {r.get('deltas')}")
        if "gamma" in r:
            print(f"   gamma {fmt(r['gamma'])}, measured {fmt(r['meas'])}, Delta/predicted {fmt(r['ratio'])}")
        else:
            print(f"   measured: {r.get('meas')}")
        print(f"   one degree lower: {r.get('lower')}")
        print(f"   ok: {'yes' if r['ok'] else 'NO'} ({r.get('secs')} s)")
    print(f"\n{len(rows)} cases, {bad} failures")
    sys.exit(1 if bad else 0)
