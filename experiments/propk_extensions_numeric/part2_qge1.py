"""Part 2: what governs the response at q = 1 and above.

(a) Prop K above 1: under (N1) and (N2') [no R_w with r(w) < q_all has a zero in the open orthant],
    rho(t) ~ B t^{q_all} with Prop K's B, for every q_all (not only below 1). Checked against a
    direct computation of rho(t) = max{R : D <= t} (direct.rho_orthant, no Newton data).
(b) The edge q = 1: local threshold s* = 1/B. With D* = D - s* R:
    - D* > 0 near v off v (finite order): Delta = 0 up to s*, and Delta(s* + e) ~ C' e^{g'} with
      (g', C') Prop K's exponent and constant of the pair (D*, R)   [proved below, threshold law];
      when (D*, R) fails (N1) the pair is restricted to the zero set of the failing face part
      (Conjecture R's recipe applied to D*), labelled as conjecture;
    - D* vanishes on a set through v: the onset is linear and set by the box (non-local);
    - R/D exceeds B arbitrarily close to v: the threshold is below s* and set by the box.
    Checked against direct maximization of s R - D (original pair, no D*) on [0, L]^n.

Usage: python part2_qge1.py  -> outputs/part2.json, outputs/part2.txt
"""
import json
import os
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(__file__))
from newtonk import analyse, parse, sub, to_str, propk_constant  # noqa: E402
from direct import delta_orthant, rho_orthant  # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
mp.mp.dps = 60


def rational_B(B):
    r = sp.nsimplify(sp.Float(mp.nstr(B, 45), 45), rational=True, tolerance=sp.Rational(1, 10**35))
    if abs(mp.mpf(r.p) / r.q - B) < mp.mpf(10) ** -40:
        return Fr(int(r.p), int(r.q))
    return None


# ---------------------------------------------------------------- (a) rho law for q_all >= 1
RHO_CASES = [
    ("S5a", "c0^2+c1^2", "c0^3", 2),                       # PR 48 (S5): q_Gamma = 3/2
    ("S5b", "c0^2+c1^2", "c0^5", 2),                       # PR 48 (S5): q_Gamma = 5/2
    ("critical-layer", "c0^2+c1^2", "c0^2", 2),            # preset, q = 1
    ("loss-absorption", "c0^4+c1^4+c0*c1", "c0*c1", 2),    # preset, q = 1
    ("strict-absorption", "c0^4+c1^4+c0*c1", "c0^2*c1", 2),
    ("signed-3/2", "c0^4+c1^4", "-c0^3 + c0^2*c1^2", 2),   # sign-changing deciding part, B = 4/27
    ("signed-4/3", "c0^6+c1^6", "-c0^4 + c0^3*c1^2", 2),
    ("3d-a", "c0^2+c1^2+c2^2", "c0*c1*c2", 3),
    ("3d-b", "c0^4+c1^4+c2^4", "c0^2*c1^2*c2 - c2^5", 3),
]


def random_rho_cases(k, n, seed):
    rnd = random.Random(seed)
    out = []
    while len(out) < k:
        a = [rnd.choice([2, 3, 4, 6]) for _ in range(n)]
        Dterms = [f"c{i}^{a[i]}" for i in range(n)]
        if rnd.random() < 0.5:
            i, j = rnd.sample(range(n), 2)
            Dterms.append(f"{rnd.choice([1, 2])}*c{i}*c{j}^{rnd.choice([1, 2])}")
        Rt = []
        for _ in range(rnd.choice([1, 2, 3])):
            e = [rnd.randint(0, 4) for _ in range(n)]
            if sum(e) < 2:
                e[rnd.randrange(n)] += 2
            mon = "*".join(f"c{i}^{e[i]}" for i in range(n) if e[i])
            Rt.append(f"{rnd.choice(['1', '-1', '2', '1/2', '-2'])}*{mon}")
        D, R = parse("+".join(Dterms), n), parse("+".join(Rt), n)
        if not R or min(sum(m) for m in R) < 1:
            continue
        A = analyse(D, R, n)
        if A["q_all"] is not None and A["q_all"] >= 1 and A["N1"] and A["N2p"]:
            out.append((f"rnd{n}d-{seed}-{len(out):02d}", "+".join(Dterms), "+".join(Rt), n))
    return out


def run_rho(cases):
    rows, lines = [], []
    for name, d, r, n in cases:
        D, R = parse(d, n), parse(r, n)
        A = analyse(D, R, n)
        q, B = A["q_all"], A["B"]
        ratios = []
        for t in (1e-4, 1e-6, 1e-8, 1e-10):
            v, x = rho_orthant(D, R, n, t)
            pred = B * mp.mpf(t) ** (mp.mpf(q.numerator) / q.denominator)
            ratios.append(float(v / pred) if pred else None)
        rows.append(dict(name=name, D=d, R=r, n=n, q_all=str(q), N1=A["N1"], N2p=A["N2p"],
                         sign_method=A["sign_method"], B=mp.nstr(B, 20), B_weight=str(A.get("B_weight")),
                         rho_over_Btq=ratios))
        lines.append(f"{name}: D = {d}, R = {r}: q_all = {q}, (N1) {A['N1']}, (N2') {A['N2p']} [{A['sign_method']}], "
                     f"B = {mp.nstr(B, 15)} at w = {A.get('B_weight')}; rho/(B t^q) at t = 1e-4..1e-10: "
                     f"{[round(x, 7) if x is not None else None for x in ratios]}")
        print(lines[-1], flush=True)
    return rows, lines


# ---------------------------------------------------------------- (b) threshold and onset at q = 1
ONSET_CASES = [
    # name, D, R, n, box L, zero-set restriction for D* if (N1) fails: (D|, R|, n') or None
    ("critical-layer", "c0^2+c1^2", "c0^2", 2, 0.5, None),
    ("loss-absorption", "c0^4+c1^4+c0*c1", "c0*c1", 2, 0.5, None),
    ("subcritical", "c0^2+c1^2", "c0^2 - c0^3", 2, 0.5, None),
    ("supercritical", "c0^2+c1^2", "c0^2 + c0^3", 2, 0.5, None),
    ("interior-sup", "c0^2+c1^2+c0^4", "2*c0*c1", 2, 0.5, ("c0^4", "2*c0^2", 1)),   # restrict to c0 = c1
    ("boundary-sup-3d", "c0^2+c1^2+c2^2", "c0*c1 + c2^2 - c2^3", 3, 0.5, None),
    ("absorbed-3d", "c0^4+c1^4+c2^4+c0*c1*c2", "c0*c1*c2", 3, 0.5, None),
    ("tilted-q1", "c0^2+c1^4+c0*c1", "c0*c1 - c1^3 + c0^2", 2, 0.5, None),
]


def run_onset(cases):
    rows, lines = [], []
    for name, d, r, n, L, restr in cases:
        D, R = parse(d, n), parse(r, n)
        A = analyse(D, R, n)
        q, B = A["q_all"], A["B"]
        row = dict(name=name, D=d, R=r, n=n, L=L, q_all=str(q), B=mp.nstr(B, 20), N1=A["N1"], N2p=A["N2p"])
        Bq = rational_B(B) if q == 1 else None
        if q != 1 or Bq is None:
            row["note"] = "q_all != 1 or B not rational; skipped"
            rows.append(row); continue
        sstar = 1 / Bq
        Dst = sub(D, R, sstar)
        AD = analyse(Dst, R, n)
        row.update(s_star=str(sstar), D_star=to_str(Dst), D_star_q=str(AD["q_all"]), D_star_N1=AD["N1"],
                   D_star_N2=AD["N2"])
        # predicted onset
        pred = None
        how = None
        strict = AD["D_convenient"] and AD["D_faces_nonneg"] and AD["N1"]
        row["D_star_strict"] = strict
        if strict and AD["q_all"] is not None and AD["q_all"] < 1 and AD["N2"]:
            pred = (AD["gamma"], AD["C"]); how = "Prop K on (D*, R) [proved]"
        elif restr and AD["D_convenient"] and AD["D_faces_nonneg"]:
            Dr, Rr, nr = parse(restr[0], restr[2]), parse(restr[1], restr[2]), restr[2]
            if nr == 1:
                # one variable: D| = a x^k, R| = b x^m, q = m/k, B = b / a^q
                (k,), a = next(iter(Dr.items())); (m,), b = next(iter(Rr.items()))
                qq = Fr(m, k)
                Br = mp.mpf(b.numerator) / b.denominator / mp.power(mp.mpf(a.numerator) / a.denominator, mp.mpf(m) / k)
                pred = (1 / (1 - qq), propk_constant(qq, Br)); how = "restriction to the zero set of D*'s face part [conjecture]"
        # direct: below threshold, and above
        below = delta_orthant(D, R, n, (mp.mpf(sstar.numerator) / sstar.denominator) * (1 - mp.mpf("1e-3")), L=L)[0]
        row["Delta_below"] = mp.nstr(below, 6)
        eps_list = [mp.mpf(10) ** -k for k in (2, 3, 4, 5, 6)]
        vals = []
        for e in eps_list:
            v, x = delta_orthant(D, R, n, (mp.mpf(sstar.numerator) / sstar.denominator) + e, L=L)
            vals.append((e, v, x))
        row["Delta_above"] = [[mp.nstr(e, 3), mp.nstr(v, 12), x] for e, v, x in vals]
        slopes = [float(mp.log(vals[i][1] / vals[i + 1][1]) / mp.log(vals[i][0] / vals[i + 1][0]))
                  for i in range(len(vals) - 1) if vals[i][1] > 0 and vals[i + 1][1] > 0]
        row["onset_slopes"] = slopes
        if pred:
            g, C = pred
            gm = mp.mpf(g.numerator) / g.denominator
            row.update(pred_gamma=str(g), pred_C=mp.nstr(C, 15), how=how,
                       ratio=[float(v / (C * e ** gm)) for e, v, _ in vals])
        else:
            row.update(how="no local power law predicted (D* not strict or nothing decides)",
                       Delta_over_eps=[float(v / e) for e, v, _ in vals])
        rows.append(row)
        lines.append(f"{name}: D = {d}, R = {r} on [0,{L}]^{n}: q_all = {q}, B = {Bq}, s* = {sstar}; D* = {to_str(Dst)} "
                     f"(convenient {AD['D_convenient']}, faces >= 0 {AD['D_faces_nonneg']}, N1 {AD['N1']}; q' = {AD['q_all']}, N2 {AD['N2']}); Delta(s*(1-1e-3)) = {mp.nstr(below, 4)}; "
                     f"onset slopes {[round(x, 4) for x in slopes]}; "
                     + (f"predicted gamma' = {pred[0]}, C' = {mp.nstr(pred[1], 12)} ({how}); Delta/(C' e^g') = "
                        f"{[round(x, 6) for x in row['ratio']]}" if pred else
                        f"{row['how']}; Delta/e = {[mp.nstr(x, 6) for x in row['Delta_over_eps']]}"))
        print(lines[-1], flush=True)
    return rows, lines


def main():
    rc = RHO_CASES + random_rho_cases(10, 2, 7) + random_rho_cases(5, 3, 8)
    r1, l1 = run_rho(rc)
    r2, l2 = run_onset(ONSET_CASES)
    json.dump(dict(rho=r1, onset=r2), open(os.path.join(OUT, "part2.json"), "w"), indent=1, default=str)
    open(os.path.join(OUT, "part2.txt"), "w").write("(a) rho law, q_all >= 1\n" + "\n".join(l1) +
                                                   "\n\n(b) threshold and onset at q = 1\n" + "\n".join(l2) + "\n")


if __name__ == "__main__":
    main()
