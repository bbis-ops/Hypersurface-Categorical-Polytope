"""Elementary checks of the quadratic-form law and of the curved sextic.

Nothing here uses Theorem 3 of the feasible-germ note or the gitcalculator.

Part A (exact, symbolic in t and u): for each of the 13 sign cells of
(t, u, u^2 + 4t), either an identity showing G <= 0 on the closed orthant
(zero response), or a point c of the closed orthant with G(c) > 0
(response Theta(s^2)).  The identities are checked by sympy `expand`, and each
sign claim follows from the cell's sign conditions alone, so one check covers
every (t, u) in the cell.

Part B (exact): the scaling bounds that turn Part A into the law.

Part C (exact): an elementary proof that the curved sextic has gamma = 4.

Part D (evidence, floating point): direct maximization of F + sG on the square
at small s, against the closed form Delta(s) = kappa * s^2.
"""

import math
import sys

import sympy as sp

t, u = sp.symbols("t u", real=True)
x0, x1, z, lam, s = sp.symbols("x0 x1 z lambda s", nonnegative=True)
G = t * x0**2 + u * x0 * x1 - x1**2
F = -(x0**4 + x1**4)

failures = []


def check(name, ok):
    print(("ok   " if ok else "FAIL ") + name)
    if not ok:
        failures.append(name)


def law(st, su, sd):
    """The conjecture's rule, read on signs: 2 or 'none'."""
    if st > 0 or (su > 0 and sd > 0):
        return "2"
    return "none"


print("Part A: the 13 sign cells")
cells = []
for st in (-1, 0, 1):
    for su in (-1, 0, 1):
        for sd in (-1, 0, 1):
            # feasibility of the sign pattern of t, u, u^2 + 4t
            if st >= 0 and sd < 0:
                continue
            if st > 0 and sd == 0:
                continue
            if st == 0 and su == 0 and sd != 0:
                continue
            if st == 0 and su != 0 and sd != 1:
                continue
            if st < 0 and su == 0 and sd != -1:
                continue
            cells.append((st, su, sd))
check("there are 13 sign cells", len(cells) == 13)

for st, su, sd in cells:
    tag = f"sign(t)={st:+d} sign(u)={su:+d} sign(u^2+4t)={sd:+d}"
    verdict = law(st, su, sd)
    if verdict == "none":
        if st <= 0 and su <= 0:
            # every coefficient is <= 0 and every monomial is >= 0 on the orthant
            ok = st <= 0 and su <= 0
            check(f"{tag}: none, all coefficients of G are <= 0", ok)
        else:
            # t < 0 < u and u^2 + 4t <= 0: completing the square
            ident = t * (x0 + u * x1 / (2 * t)) ** 2 - (u**2 + 4 * t) / (4 * t) * x1**2
            ok = sp.expand(ident - G) == 0 and st < 0 and sd <= 0
            # t < 0 makes the first term <= 0; (u^2+4t)/(4t) >= 0 makes the second <= 0
            check(f"{tag}: none, G = t(x0 + u x1/(2t))^2 - ((u^2+4t)/(4t)) x1^2 <= 0", ok)
    else:
        if st > 0:
            c, val = (1, 0), t
        elif st == 0:
            c, val = (2 / u, 1), sp.Integer(1)
        else:
            c, val = (-u / (2 * t), 1), -(u**2 + 4 * t) / (4 * t)
        Gcell = G.subs(t, 0) if st == 0 else G
        ok = sp.simplify(Gcell.subs({x0: c[0], x1: c[1]}) - val) == 0
        check(f"{tag}: 2, G{c} = {val} > 0 in this cell", ok)

# The curve u^2 = -4t, u > 0
curve = sp.expand(G.subs(t, -(u**2) / 4) + (x1 - u * x0 / 2) ** 2)
check("on u^2 = -4t: G = -(x1 - u x0/2)^2", curve == 0)

print("\nPart B: scaling bounds")
# Lower bound along a ray: F + sG at lam*c, maximized over lam^2
Fc, Gc = sp.symbols("Fc Gc", positive=True)  # Fc = x0^4+x1^4 at c, Gc = G(c) > 0
w = sp.symbols("w", positive=True)  # w = lam^2
phi = -(w**2) * Fc + s * w * Gc
wstar = sp.solve(sp.diff(phi, w), w)[0]
check("ray maximum is s^2 G(c)^2 / (4 N(c))",
      sp.simplify(phi.subs(w, wstar) - s**2 * Gc**2 / (4 * Fc)) == 0)
# Upper bound: G <= M |x|^2 with M = |t| + |u|/2 + 1, and x0^4 + x1^4 >= |x|^4/2
r2 = x0**2 + x1**2
check("x0^4 + x1^4 - |x|^4/2 = (x0^2 - x1^2)^2 / 2",
      sp.expand(x0**4 + x1**4 - r2**2 / 2 - (x0**2 - x1**2) ** 2 / 2) == 0)
check("|u| x0 x1 <= |u| |x|^2 / 2: |x|^2/2 - x0 x1 = (x0 - x1)^2/2",
      sp.expand(r2 / 2 - x0 * x1 - (x0 - x1) ** 2 / 2) == 0)
R, M = sp.symbols("R M", positive=True)
check("-R^2/2 + s M R <= s^2 M^2 / 2: difference is (R - sM)^2/2",
      sp.expand(s**2 * M**2 / 2 - (-(R**2) / 2 + s * M * R) - (R - s * M) ** 2 / 2) == 0)

print("\nPart C: the curved sextic F = -(x0^6+x1^6), G = -x0^3 + x0 x1^3 + t x1^5")
a = sp.symbols("a", nonnegative=True)  # a = sqrt(x1^3 / 3)
# (i) -x0^3 + x0 y <= 2 a^3 with y = 3a^2, for x0 >= 0
check("(i) 2a^3 + x0^3 - 3a^2 x0 = (x0 - a)^2 (x0 + 2a)",
      sp.expand(2 * a**3 + x0**3 - 3 * a**2 * x0 - (x0 - a) ** 2 * (x0 + 2 * a)) == 0)
# 2a^3 = (2/(3 sqrt 3)) x1^(9/2)
check("    2a^3 = (2/(3 sqrt 3)) x1^(9/2)",
      sp.simplify(2 * sp.sqrt(x1**3 / 3) ** 3 - 2 / (3 * sp.sqrt(3)) * x1**sp.Rational(9, 2)) == 0)
# (ii) -w^4/4 + (p/3) w^3 <= p^4/12 where w = x1^(3/2), p = 3 * (2/(3 sqrt 3)) * s
p = sp.symbols("p", nonnegative=True)
check("(ii) w^4/4 - p w^3/3 + p^4/12 = (w - p)^2 (w^2/4 + p w/6 + p^2/12)",
      sp.expand(w**4 / 4 - p * w**3 / 3 + p**4 / 12
                - (w - p) ** 2 * (w**2 / 4 + p * w / 6 + p**2 / 12)) == 0)
cC = sp.nsimplify((3 * 2 / (3 * sp.sqrt(3))) ** 4 / 12)
check("    p^4/12 with p = 2s/sqrt(3) is (4/27) s^4", sp.simplify(cC - sp.Rational(4, 27)) == 0)
# (iii) t s r^5 - (3/4) r^6 <= q^5 t s / 6 with q = 10 t s / 9
r = sp.symbols("r", nonnegative=True)
q = sp.symbols("q", positive=True)
expr = sp.expand(sp.Rational(3, 4) * r**6 - sp.Rational(9, 10) * q * r**5 + sp.Rational(3, 20) * q**6)
cof = q**4 + 2 * q**3 * r + 3 * q**2 * r**2 + 4 * q * r**3 + 5 * r**4
check("(iii) (3/4)r^6 - (9/10) q r^5 + (3/20) q^6 = (3/20)(r - q)^2 (q^4 + 2q^3r + 3q^2r^2 + 4qr^3 + 5r^4)",
      sp.expand(expr - sp.Rational(3, 20) * (r - q) ** 2 * cof) == 0)
# with q = 10ts/9: (9/10) q = ts and (3/20) q^6 = (3/20)(10/9)^6 t^6 s^6 = (10/9)^5 t^6 s^6 / 6
check("    (3/20)(10ts/9)^6 = (10/9)^5 t^6 s^6 / 6",
      sp.simplify(sp.Rational(3, 20) * (sp.Rational(10, 9) * t * s) ** 6
                  - sp.Rational(10, 9) ** 5 * t**6 * s**6 / 6) == 0)
# lower bound at x = (s/16, s^(2/3)/4)
sv = sp.symbols("sv", positive=True)
Fs = -(x0**6 + x1**6)
Gs = -x0**3 + x0 * x1**3 + t * x1**5
val = sp.expand((Fs + sv * Gs).subs({x0: sv / 16, x1: sv ** sp.Rational(2, 3) / 4}))
target = sv**4 / 2048 - sv**6 / 16**6 + t * sv ** sp.Rational(13, 3) / 1024
check("F + sG at (s/16, s^(2/3)/4) = s^4/2048 - s^6/16^6 + t s^(13/3)/1024",
      sp.simplify(val - target) == 0)
print("    so for every real t:  s^4/4096 <= Delta(s) <= (4/27) s^4 + (10/9)^5 t_+^6 s^6 / 6")
print("    (lower bound for 0 < s <= 1 when t >= 0; for small s when t < 0)")

print("\nPart D: evidence, direct maximization on the square (floating point)")


def kappa(tv, uv):
    """sup over the closed orthant of G_+^2 / (4 (x0^4 + x1^4)), by a fine 1-D scan."""
    best = (max(tv, 0.0) ** 2) / 4  # the ray x1 = 0
    for k in range(1, 200001):
        zz = k / 2000.0  # z = x0/x1 in (0, 100]
        g = tv * zz * zz + uv * zz - 1
        if g > 0:
            best = max(best, g * g / (4 * (zz**4 + 1)))
    return best


def direct_max(tv, uv, sv, n=600):
    """Grid maximum of F + sG over [0, L]^2 with L = 4 sqrt(s), plus a coarse
    grid of the whole square; returns the larger."""
    best, arg = 0.0, (0.0, 0.0)
    for L, m in ((4 * math.sqrt(sv), n), (1.0, 200)):
        for i in range(m + 1):
            a0 = L * i / m
            for j in range(m + 1):
                a1 = L * j / m
                v = -(a0**4 + a1**4) + sv * (tv * a0 * a0 + uv * a0 * a1 - a1 * a1)
                if v > best:
                    best, arg = v, (a0, a1)
    # refine the best grid point by a shrinking pattern search
    if best > 0:
        h = 4 * math.sqrt(sv) / n
        while h > 1e-12:
            moved = False
            for d0, d1 in ((h, 0), (-h, 0), (0, h), (0, -h), (h, h), (-h, -h), (h, -h), (-h, h)):
                a0, a1 = arg[0] + d0, arg[1] + d1
                if 0 <= a0 <= 1 and 0 <= a1 <= 1:
                    v = -(a0**4 + a1**4) + sv * (tv * a0 * a0 + uv * a0 * a1 - a1 * a1)
                    if v > best:
                        best, arg, moved = v, (a0, a1), True
            if not moved:
                h /= 2
    return best


grid = [sp.Rational(k, 6) for k in (-5, -3, -1, 1, 3, 5)]
sv = 1e-4
worst = 0.0
for tv in grid:
    for uv in grid:
        k = kappa(float(tv), float(uv))
        d = direct_max(float(tv), float(uv), sv)
        pred = law(sp.sign(tv), sp.sign(uv), sp.sign(uv**2 + 4 * tv))
        if pred == "none":
            ok = d == 0.0 and k == 0.0
        else:
            ok = k > 0 and abs(d / (k * sv * sv) - 1) < 1e-3
            worst = max(worst, abs(d / (k * sv * sv) - 1))
        if not ok or (tv < 0 < uv):
            print(f"    t={str(tv):>5} u={str(uv):>5}  law={pred:>4}  kappa={k:.6g}  "
                  f"max/s^2={d / sv**2:.6g}")
        if not ok:
            failures.append(f"evidence t={tv} u={uv}")
print(f"    36 grid points, worst relative gap to kappa s^2 on the s^2 cells: {worst:.2e}")


print("\nPart E: evidence for the sextic, direct maximization (floating point)")


def sextic_max(tv, sv, n=400):
    """Maximum of F + sG over [0,1]^2, searched in the scaled chart
    x0 = s X, x1 = s^(2/3) Y with 0 <= X <= 2, 0 <= Y <= 2, then refined."""
    def f(a0, a1):
        return -(a0**6 + a1**6) + sv * (-a0**3 + a0 * a1**3 + tv * a1**5)
    best, arg = 0.0, (0.0, 0.0)
    for i in range(n + 1):
        for j in range(n + 1):
            a0, a1 = 2 * sv * i / n, 2 * sv ** (2 / 3) * j / n
            v = f(a0, a1)
            if v > best:
                best, arg = v, (a0, a1)
    h = sv / n
    while h > 1e-14:
        moved = False
        for d0, d1 in ((h, 0), (-h, 0), (0, h), (0, -h), (h, h), (-h, -h), (h, -h), (-h, h)):
            a0, a1 = arg[0] + d0, arg[1] + d1
            if 0 <= a0 <= 1 and 0 <= a1 <= 1 and f(a0, a1) > best:
                best, arg, moved = f(a0, a1), (a0, a1), True
        if not moved:
            h /= 2
    return best


for tv in (0.25, 0.5, 0.75):
    vals = [(sv, sextic_max(tv, sv)) for sv in (1e-2, 1e-3, 1e-4, 1e-5)]
    for sv, d in vals:
        lo, hi = sv**4 / 4096, 4 / 27 * sv**4 + (10 / 9) ** 5 * tv**6 * sv**6 / 6
        if not (lo <= d <= hi):
            failures.append(f"sextic t={tv} s={sv}")
    slopes = [math.log(vals[k + 1][1] / vals[k][1]) / math.log(vals[k + 1][0] / vals[k][0])
              for k in range(len(vals) - 1)]
    print(f"    t={tv}: Delta/s^4 = " + ", ".join(f"{d / sv**4:.5f}" for sv, d in vals)
          + "; local slopes " + ", ".join(f"{x:.3f}" for x in slopes))

print()
if failures:
    print(f"{len(failures)} FAILED: {failures}")
    sys.exit(1)
print("all checks passed")
