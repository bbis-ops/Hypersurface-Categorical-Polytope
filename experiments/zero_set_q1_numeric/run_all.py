"""All checks for the zero-set step at q = 1. Direct side: max of s R - D with s = s* + eps
(direct_q1.py, original pair only). Prediction side: valley rule (valley.py, 2D exact) or
hand-derived constants (3D, stated in the table)."""
import sys, json, random, math
import mpmath as mp
import sympy as sp
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from direct_q1 import compile_poly, delta
import valley as V

mp.mp.dps = 60
EPS = [2, 3, 4, 5, 6]


def onset_ratios(D, R, n, C, g, Lbox=0.5, extra=None):
    global EPS
    Df, Rf = compile_poly(D, n), compile_poly(R, n)
    below = float(delta(Df, Rf, n, 1 - mp.mpf("1e-3"), mp.mpf("1e-12"), Lbox=Lbox)[0])
    rows = []
    for k in EPS:
        e = mp.mpf(10) ** (-k)
        v, x, ch = delta(Df, Rf, n, 1 + e, C * e ** g, Lbox=Lbox)
        r = dict(k=k, Delta=float(v), ratio=float(v / (C * e ** g)), argmax=x)
        if extra:
            r.update(extra(e, v))
        rows.append(r)
    return below, rows


def valley_finite(DV, RV):
    """max over y in (0, 0.5] of e*R_V - D*_V (truncated series), by dense grid + golden refine."""
    fD = sp.lambdify(V.y, DV, "mpmath"); fR = sp.lambdify(V.y, RV, "mpmath")
    def f(e):
        best = (mp.mpf(0), 0)
        for i in range(1, 4001):
            t = mp.mpf(10) ** (-12 + 12 * mp.mpf(i) / 4000) * mp.mpf("0.5")
            v = e * fR(t) - fD(t)
            if v > best[0]:
                best = (v, t)
        if best[1] == 0:
            return mp.mpf(0)
        g = lambda t: -(e * fR(t) - fD(t))
        a, b = best[1] / mp.mpf("1.01"), best[1] * mp.mpf("1.01")
        for _ in range(200):
            m1, m2 = a + (b - a) * 0.382, a + (b - a) * 0.618
            if g(m1) < g(m2):
                b = m2
            else:
                a = m1
        return -g((a + b) / 2)
    return f


def case2d(name, Dstar, R, note, Lbox=0.5):
    p = V.predict(Dstar, R)
    D = f"({Dstar}) + ({R})"
    vC, vg = p["valley"]["C"], p["valley"]["gamma"]
    C, g = mp.mpf(sp.N(vC, 50)), mp.mpf(sp.N(vg, 50))
    fin = valley_finite(p["DV_poly"], p["RV_poly"])
    zr = p["Zrule"]
    def extra(e, v):
        out = {"ratio_to_valley_finite": float(v / fin(e))}
        if zr:
            out["ratio_to_Zrule"] = float(v / (mp.mpf(sp.N(zr["C"], 50)) * e ** mp.mpf(sp.N(zr["gamma"], 50))))
        return out
    below, rows = onset_ratios(D, R, 2, C, g, Lbox=Lbox, extra=extra)
    # independent check of the valley's leading term: numeric min over L of D*(y, L) at small y
    fDs = sp.lambdify((V.y, V.L), V.to_yL(Dstar), "mpmath")
    chk = []
    al, a = p["DV"]
    for yy in (mp.mpf("1e-3"), mp.mpf("1e-4")):
        m = mp.findroot(lambda t: mp.diff(lambda u: fDs(yy, u), t), mp.mpf(sp.N(p["Lv"].subs(V.y, sp.Float(str(yy))), 30)) + yy ** 3)
        vmin = min(fDs(yy, m), fDs(yy, mp.mpf(sp.N(p["Lv"].subs(V.y, sp.Float(str(yy))), 30))))
        chk.append(float(vmin / (mp.mpf(sp.N(al, 30)) * yy ** a)))
    res = dict(case=name, n=2, Dstar=Dstar, R=R, D=D, note=note, Lv=str(p["Lv"]), valley_min_check=chk,
               valley=dict(gamma=str(vg), C=str(vC), Cf=float(C), DV_lead=str(p["DV"]), RV_lead=str(p["RV"])),
               Zrule=(dict(gamma=str(zr["gamma"]), C=str(zr["C"]), Cf=zr["Cf"]) if zr else None),
               Delta_below=below, rows=rows)
    pr(res)
    return res


def case_hand(name, Dstar, R, n, C, g, Cstr, gstr, note, Lbox=0.5, zC=None, zg=None):
    D = f"({Dstar}) + ({R})"
    extra = None
    if zC is not None:
        extra = lambda e, v: {"ratio_to_Zrule": float(v / (zC * e ** zg))}
    below, rows = onset_ratios(D, R, n, C, g, Lbox=Lbox, extra=extra)
    res = dict(case=name, n=n, Dstar=Dstar, R=R, D=D, note=note,
               valley=dict(gamma=gstr, C=Cstr, Cf=float(C)), Delta_below=below, rows=rows)
    pr(res)
    return res


def pr(res):
    print(f"== {res['case']}: D* = {res['Dstar']}, R = {res['R']}; prediction gamma' = {res['valley']['gamma']}, "
          f"C' = {res['valley']['C']} = {res['valley']['Cf']:.8g}; Delta(s*(1-1e-3)) = {res['Delta_below']:.3g}", flush=True)
    if res.get("valley_min_check"):
        print(f"   numeric transverse min of D* / valley lead at y = 1e-3, 1e-4: {res['valley_min_check']}")
    if res.get("Zrule"):
        print(f"   literal zero-set rule: gamma = {res['Zrule']['gamma']}, C = {res['Zrule']['C']}")
    for r in res["rows"]:
        s = f"   eps=1e-{r['k']}: Delta/pred = {r['ratio']:.9f}"
        if "ratio_to_valley_finite" in r:
            s += f", /valley(eps) = {r['ratio_to_valley_finite']:.9f}"
        if "ratio_to_Zrule" in r:
            s += f", /Zrule = {r['ratio_to_Zrule']:.6g}"
        print(s, flush=True)


def random_cases(k, seed):
    rng = random.Random(seed)
    out = []
    for i in range(k):
        j = rng.choice([2, 3])
        a = [rng.choice([-2, -1, 0, 1, 2, sp.Rational(1, 2), sp.Rational(-1, 2)]) for _ in range(3)]
        e = [rng.choice([1, 2, 3, sp.Rational(1, 2)]) for _ in range(2)]
        t = rng.choice([0, 1, -1, 2])
        r = [rng.choice([-2, -1, 0, 1, 2]) for _ in range(4)]
        Ds = (f"(c0 - c1 + ({a[0]})*c0**2 + ({a[1]})*c0*c1 + ({a[2]})*c1**2)**2 + ({e[0]})*c0**{2*j} + ({e[1]})*c1**{2*j}"
              f" + ({t})*(c0-c1)*c0**{j+1}")
        R = f"2*c0*c1 + ({r[0]})*c0**3 + ({r[1]})*c0**2*c1 + ({r[2]})*c1**3 + ({r[3]})*c0*c1*(c0-c1)"
        out.append((f"rnd-{seed}-{i:02d}", Ds, R))
    return out


def main():
    which = sys.argv[1]
    res = []
    if which == "named2d":
        res.append(case2d("interior-sup", "(c0-c1)**2 + c0**4", "2*c0*c1", "Theorem V; valley = Z"))
        res.append(case2d("V1 valley tilt", "(c0-c1)**2 + c0**2*(c0-c1) + c0**4", "2*c0*c1",
                          "Theorem V; Z-rule wrong constant"))
        res.append(case2d("V2 valley curve", "(c0-c1+c0**2)**2 + c0**6", "2*c0*c1",
                          "Theorem V; Z-rule wrong exponent"))
        res.append(case2d("V3 strong ridge in R", "(c0-c1)**2 + c0**4", "2*c0*c1 + 3*c0*(c0-c1)",
                          "Theorem V; R's linear term in L is as large as D >= 0 allows, no effect"))
        res.append(case2d("V4 quartic transverse", "(c0-c1)**4 + c0**6",
                          "4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3", "conjecture (k = 2), no total cancellation"))
        res.append(case2d("TC1 total cancellation", "(c0-c1)**4 + c0**6", "c0**2 + c1**2",
                          "conjecture: D_w = s* R_w at w = (1,1)"))
        res.append(case2d("V5 quartic transverse, curved valley", "(c0-c1+c0**2)**4 + c0**10",
                          "4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3", "conjecture (k = 2); Z-rule wrong exponent"))
        res.append(case2d("TC2 total cancellation, curved valley", "(c0-c1+c0**2)**4 + c0**10", "c0**2 + c1**2",
                          "conjecture (k = 2, D_w = s* R_w); Z-rule wrong exponent"))
    elif which == "deep":
        global EPS
        EPS = [6, 8, 10, 12]
        res.append(case2d("V4 quartic transverse (deep)", "(c0-c1)**4 + c0**6",
                          "4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3", "conjecture (k = 2)"))
        res.append(case2d("TC1 total cancellation (deep)", "(c0-c1)**4 + c0**6", "c0**2 + c1**2", "conjecture"))
        res.append(case2d("V5 (deep)", "(c0-c1+c0**2)**4 + c0**10",
                          "4*c0**3*c1 - 6*c0**2*c1**2 + 4*c0*c1**3", "conjecture (k = 2)"))
        res.append(case2d("TC2 (deep)", "(c0-c1+c0**2)**4 + c0**10", "c0**2 + c1**2", "conjecture"))
    elif which == "named3d":
        import direct_q1
        direct_q1.FAST = True
        res.append(case_hand("boundary-sup-3d", "c0**2 - c0*c1 + c1**2 + c2**3", "c0*c1 + c2**2 - c2**3", 3,
                             mp.mpf(4) / 27, 3, "4/27", "3", "(D*, R) satisfies (N1), (N2): Prop K decides"))
        res.append(case_hand("W1 3D tilted plane", "(c0-c1+c2**2)**2 + c0**4 + c2**4", "2*c0*c1 + c2**2", 3,
                             mp.mpf(5) / 4, 2, "5/4", "2", "Theorem V; valley pair (y0^4+y2^4, 2y0^2+y2^2)",
                             zC=mp.mpf(9) / 8, zg=2))
        res.append(case_hand("W2 3D two-step valley", "(c0-c1)**2 + (c0-c2)**4 + c0**8", "2*c0*c1 + c2**2", 3,
                             mp.mpf(3) ** (mp.mpf(7) / 3) / mp.mpf(4) ** (mp.mpf(4) / 3), mp.mpf(4) / 3,
                             "3^(7/3)/4^(4/3)", "4/3", "Theorem V, then valley rule (k = 2) on the 2D valley pair",
                             zC=mp.mpf(2) ** (mp.mpf(2)) * 0 + 1, zg=mp.mpf(3) / 2))
    elif which.startswith("random"):
        seed = int(which[6:])
        for name, Ds, R in random_cases(10, seed):
            try:
                res.append(case2d(name, Ds, R, "random, Theorem V", Lbox=0.2))
            except Exception as ex:
                print(name, "failed:", ex)
    json.dump(res, open(sys.argv[2], "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
