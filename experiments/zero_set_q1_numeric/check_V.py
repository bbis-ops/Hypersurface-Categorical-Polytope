import sys, json, mpmath as mp
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from direct_q1 import compile_poly, delta
# (name, D, R, n, s*, gamma', C', label of prediction)
cases = [
 ("interior-sup", "c0**2+c1**2+c0**4", "2*c0*c1", 2, 1, 2, 1, "valley = Z (c0=c1): eps^2"),
 ("V1 (a=1/2)", "(c0-c1)**2 + c0**2*(c0-c1) + c0**4 + 2*c0*c1", "2*c0*c1", 2, 1, 2, mp.mpf(4)/3,
  "valley: eps^2/(1-a^2) = 4/3 eps^2; literal Z-rule eps^2"),
 ("V2", "(c0-c1+c0**2)**2 + c0**6 + 2*c0*c1", "2*c0*c1", 2, 1, mp.mpf(3)/2, mp.mpf(4)/3*mp.sqrt(mp.mpf(2)/3),
  "valley: (4/3)sqrt(2/3) eps^(3/2); literal Z-rule eps^2"),
]
out = []
for name, D, R, n, ss, g, C, lab in cases:
    Df, Rf = compile_poly(D, n), compile_poly(R, n)
    row = {"case": name, "D": D, "R": R, "s*": ss, "pred": lab, "ratios": []}
    # below threshold
    v, x, ch = delta(Df, Rf, n, mp.mpf(ss) * (1 - mp.mpf("1e-3")), mp.mpf("1e-12"))
    row["Delta_below"] = float(v)
    for k in range(2, 7):
        e = mp.mpf(10) ** (-k)
        v, x, ch = delta(Df, Rf, n, ss + e, C * e ** g)
        row["ratios"].append([k, float(v / (C * e ** g)), x])
        print(name, k, float(v / (C * e ** g)), x, flush=True)
    print(name, "below:", row["Delta_below"])
    out.append(row)
json.dump(out, open(sys.argv[1], "w"), indent=1)
