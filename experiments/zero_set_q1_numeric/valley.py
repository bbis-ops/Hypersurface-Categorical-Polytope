"""Valley rule predictions in two variables (exact, sympy). Written for this thread.

Coordinates y = c0, L = c0 - c1 (so the failing face's zero set is Z = {c0 = c1}).
Valley: dD*/dL = 0, solved as a power series L_v(y). Valley pair (D*_V, R_V)(y).
Literal zero-set rule: the pair restricted to Z, (D*(y,0), R(y,0)).
One-variable Prop K: D ~ alpha y^a, R ~ beta y^b, b < a: q = b/a, B = beta/alpha^q,
C = (1-q) q^(q/(1-q)) B^(1/(1-q)), gamma = 1/(1-q).
"""
import sympy as sp

y, L = sp.symbols("y L")
c0, c1 = sp.symbols("c0 c1")


def to_yL(expr):
    return sp.expand(sp.sympify(expr, locals={"c0": c0, "c1": c1}).subs({c0: y, c1: y - L}, simultaneous=True))


def lead(expr, order=40):
    s = sp.series(sp.expand(expr), y, 0, order).removeO()
    P = sp.Poly(s, y)
    terms = sorted(P.terms(), key=lambda t: t[0][0])
    for (k,), c in terms:
        if c != 0:
            return sp.nsimplify(c), k
    return None


def transverse_order(Dstar):
    P = sp.Poly(sp.expand(Dstar.subs(y, 0)), L)
    return min(m[0] for m, c in P.terms() if c != 0)


def valley_series(Dstar, K=14):
    """Quadratic transverse order (2k = 2): the root of dD*/dL. Higher order 2k: the simple root of
    d^(2k-1)D*/dL^(2k-1) (the centre of the 2k-th power); this is the exact valley when the rest of
    D* does not depend on L at the order that matters (true for every case run here, checked by
    comparing D*_V with a numeric transverse minimum in run_all.py)."""
    k2 = transverse_order(Dstar)
    dL = sp.diff(Dstar, L, k2 - 1)
    a = sp.symbols(f"a1:{K+1}")
    Lv = 0
    for k in range(1, K + 1):
        trial = Lv + a[k - 1] * y ** k
        e = sp.expand(dL.subs(L, trial))
        coeff = sp.Poly(e, y).coeff_monomial(y ** k) if e != 0 else 0
        sol = sp.solve(coeff, a[k - 1])
        Lv = Lv + (sol[0] if sol else 0) * y ** k
    return sp.expand(Lv)


def propk1(Dl, Rl):
    (al, a), (be, b) = Dl, Rl
    if be <= 0 or b >= a:
        return None
    q = sp.Rational(b, a)
    B = be / al ** q
    C = (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))
    return dict(q=q, gamma=1 / (1 - q), B=sp.nsimplify(B), C=sp.simplify(C), Cf=float(C))


def predict(Dstar_c, R_c, K=14):
    Ds, R = to_yL(Dstar_c), to_yL(R_c)
    Lv = valley_series(Ds, K)
    DV = sp.expand(Ds.subs(L, Lv)); RV = sp.expand(R.subs(L, Lv))
    DZ = sp.expand(Ds.subs(L, 0)); RZ = sp.expand(R.subs(L, 0))
    return dict(Lv=Lv, valley=propk1(lead(DV), lead(RV)), Zrule=propk1(lead(DZ), lead(RZ)),
                DV=lead(DV), RV=lead(RV), DZ=lead(DZ), RZ=lead(RZ),
                DV_poly=DV, RV_poly=RV)


if __name__ == "__main__":
    for Ds, R in [("(c0-c1)**2 + c0**4", "2*c0*c1"),
                  ("(c0-c1)**2 + c0**2*(c0-c1) + c0**4", "2*c0*c1"),
                  ("(c0-c1+c0**2)**2 + c0**6", "2*c0*c1")]:
        p = predict(Ds, R)
        print(Ds, "|", R, "| Lv =", p["Lv"], "| valley", p["valley"], "| Z", p["Zrule"])
