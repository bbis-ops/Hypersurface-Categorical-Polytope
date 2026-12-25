"""Theorem RR's constant C_Z = (1-q) q^(q/(1-q)) B^(1/(1-q)), B = sup over Z of Pt_e / D_d^q,
for every case its hypotheses cover, compared with the value recorded in recursive_law.md.
Independent of all earlier scripts: B is maximized on an explicit parametrization of Z by
multistart Nelder-Mead in log coordinates, then polished in mpmath."""
import json, sys
import numpy as np, mpmath as mp
from scipy.optimize import minimize
mp.mp.dps = 40
F = mp.mpf
sq2 = mp.sqrt(2)

# name: (dim of parameter, phi(params)->point on Z, Pt_e, D_d, q, recorded C (str), recorded label)
cases = {
 "C1": (2, lambda u, v: (u*u, u*v, v*v), lambda c: c[1]**5, lambda c: sum(x**6 for x in c), F(5)/6, "3125/11337408", "ridge rule (= Conj R), numeric only"),
 "C2": (2, lambda u, v: (u*u, u*v, v*v), lambda c: c[1]**6/4, lambda c: sum(x**10 for x in c), F(3)/5, "sqrt(5)/2000", "ridge rule, numeric only"),
 "C3": (2, lambda a, b: (a, b, mp.sqrt((a*a+b*b)/2)), lambda c: c[0]*c[1]*c[2]**3, lambda c: sum(x**6 for x in c), F(5)/6, "3125/11337408", "Conj R, numeric only"),
 "K3": (2, lambda u, v: (u*u, u*v, v*v), lambda c: c[1]**5, lambda c: sum(x**8 for x in c), F(5)/8, "0.0274555", "review 8.2, numeric only"),
 "Z1": (2, lambda a, b: (a, a, b), lambda c: c[0]**2*c[2], lambda c: sum(x**4 for x in c), F(3)/4, "1/256", "Theorem RZ"),
 "Z1b": (2, lambda a, b: (a, a, b), lambda c: c[0]*c[1]*c[2], lambda c: sum(x**4 for x in c), F(3)/4, "1/256", "Theorem RZ"),
 "Z5": (2, lambda a, b: (a, a, b), lambda c: c[2]**3, lambda c: sum(x**4 for x in c), F(3)/4, "27/256", "Theorem RZ"),
 "Z8": (1, lambda a: (a, a, a), lambda c: c[0]**3, lambda c: sum(x**4 for x in c), F(3)/4, "1/256", "Theorem RZ"),
 "Z9": (2, lambda a, b: (2*a, a, b), lambda c: c[0]*c[1]*c[2], lambda c: c[0]**4+c[1]**4+c[2]**6, F(2)/3, "2*sqrt(51)/2601", "Theorem RZ"),
 "G1": (2, lambda a, b: (a, b, (a+b)/2), lambda c: c[0]*c[1]*c[2], lambda c: sum(x**4 for x in c), F(3)/4, "1/256", "Theorem RZ"),
 "P4a": (3, lambda a, b, d: (a, a, b, d), lambda c: c[0]*c[2]*c[3], lambda c: sum(x**4 for x in c), F(3)/4, "1/512", "Theorem RZ (numeric 3D sup)"),
 "K1": (2, lambda a, b: (a, a, b), lambda c: c[2]**4/4, lambda c: c[0]**4+c[1]**4+c[2]**6, F(2)/3, "1/432", "chart law (Conj R fails)"),
 "T1": (2, lambda a, b: (a, a, b), lambda c: F(5)/4*c[2]**4, lambda c: sum(x**6 for x in c), F(2)/3, "125/432", "chart law (Conj R fails)"),
 "T2": (2, lambda a, b: (a, a, b), lambda c: F(5)/4*c[2]**4, lambda c: sum(x**6 for x in c), F(2)/3, "125/432", "chart law (Conj R fails)"),
 "N1": (1, lambda a: (a, a, a), lambda c: F(5)/4*c[0]**4, lambda c: sum(x**6 for x in c), F(2)/3, "125/3888", "chart law (Conj R fails)"),
 "G2": (2, lambda a, b: (a, b, (a+b)/2), lambda c: c[2]**4/4 + c[0]*c[1]*c[2]**2, lambda c: sum(x**6 for x in c), F(2)/3, "125/3888", "chart law (Conj R fails)"),
 "P4b": (3, lambda a, b, d: (a, a, b, d), lambda c: (c[2]*c[3])**2/4, lambda c: c[0]**4+c[1]**4+c[2]**6+c[3]**6, F(2)/3, "1/1728", "chart law (Conj R fails)"),
 "E2": (1, lambda a: (a, a), lambda c: c[1]**4/4, lambda c: c[0]**6+c[1]**6, F(2)/3, "1/1728", "chart law (Conj R fails)"),
 # new case, no recorded value: curved non-binomial Z with a ridge term
 "C4": (2, lambda a, b: (a, b, mp.sqrt((a*a+b*b)/2)), lambda c: c[0]**2*c[2]**4/4, lambda c: sum(x**10 for x in c), F(3)/5, None, "new"),
}

def B_of(dim, phi, P, D, q, starts=300, seed=1):
    rng = np.random.default_rng(seed)
    def f(lt, mpm=False):
        lt = [min(max(x, -40), 8) for x in lt]
        t = [mp.e**F(x) for x in lt] if mpm else [float(np.exp(x)) for x in lt]
        c = phi(*t)
        p = P(c)
        if p <= 0: return 0
        return p / D(c)**(q if mpm else float(q))
    best = (-1, None)
    for _ in range(starts):
        x0 = rng.uniform(-6, 3, dim)
        r = minimize(lambda x: -f(x), x0, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16, maxiter=4000))
        if -r.fun > best[0]: best = (-r.fun, r.x)
    # boundary: some parameters -> 0 are reached as x -> -inf; the search covers them to e^-6 and the
    # value there is continuous; polish interior optimum in mpmath
    x = best[1]
    try:
        g = lambda *xx: mp.diff(lambda *yy: f(yy, True), xx) if dim == 1 else None
        if dim == 1:
            xs = [mp.findroot(lambda y: mp.diff(lambda z: f([z], True), y), F(x[0]))]
        else:
            xs = mp.findroot([lambda *yy, i=i: mp.diff(lambda *zz: f(zz, True), yy, tuple(1 if j == i else 0 for j in range(dim))) for i in range(dim)], [F(v) for v in x])
            xs = list(xs) if dim > 1 else [xs]
        val = f(xs, True)
        if val >= F(best[0]) * (1 - F(10)**-8): return val, [mp.e**v for v in xs]
    except Exception:
        pass
    # boundary optimum: set parameters that ran to the clip to exactly 0 and evaluate in mpmath
    t = [0 if v <= -35 else mp.e**F(v) for v in x]
    c = phi(*t)
    val = P(c) / D(c)**q if P(c) > 0 else F(0)
    return (val if val >= F(best[0]) * (1 - F(10)**-8) else F(best[0])), [float(v) for v in t]

def constant(name, starts=300):
    """(gamma, C_Z, recorded value or None) for one case."""
    dim, phi, P, D, q, rec, lab = cases[name]
    B, t = B_of(dim, phi, P, D, q, starts=starts)
    C = (1-q) * q**(q/(1-q)) * B**(1/(1-q))
    recv = None if rec is None else mp.mpf(eval(rec.replace("sqrt", "mp.sqrt"), {"mp": mp, "__builtins__": {}}) if ("/" in rec or "sqrt" in rec) else rec)
    return 1/(1-q), C, recv


def main(path):
  out = {}
  for name, (dim, phi, P, D, q, rec, lab) in cases.items():
      B, t = B_of(dim, phi, P, D, q)
      C = (1-q) * q**(q/(1-q)) * B**(1/(1-q))
      recv = mp.mpf(eval(rec.replace("sqrt", "mp.sqrt"), {"mp": mp, "__builtins__": {}}) if "/" in rec or "sqrt" in rec else rec) if rec else None
      rel = None if recv is None else (C - recv) / recv
      out[name] = dict(q=mp.nstr(q, 6), gamma=mp.nstr(1/(1-q), 8), B=mp.nstr(B, 20), C_RR=mp.nstr(C, 20), recorded=rec,
                       recorded_from=lab, rel_diff=None if rel is None else mp.nstr(rel, 3), argmax_params=[mp.nstr(F(v), 8) for v in t])
      print(f"{name:4s} gamma={out[name]['gamma']:8s} C_RR={out[name]['C_RR']:24s} recorded={rec} rel_diff={out[name]['rel_diff']}  ({lab})")
  json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
