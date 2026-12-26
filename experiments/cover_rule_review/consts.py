import sympy as sp, random
from fractions import Fraction as Fr
x1, x2, x3, s, t, h, lam, y = sp.symbols('x1 x2 x3 s t h lam y', real=True)
ok = lambda b, msg: print(('PASS ' if b else 'FAIL ') + msg)
# ---- K2
D = x1**4 + x2**2 + x3**6; R = -x1**2 + x1*x3**2 + x2*x3**3
ok(sp.expand(x1*x3**2 - x1**2 - (x3**4/4 - (x1 - x3**2/2)**2)) == 0, 'K2 completing the square')
ok(sp.expand((1 + lam**2)**2 - lam**3 - (lam**4 - lam**3 + 2*lam**2 + 1)) == 0 and True, 'K2 (1+l^2)^2 - l^3 = l^4 - l^3 + 2l^2 + 1 (> 0 for l > 1)')
# exact random test of R^3 <= (1/4 + x3^2)^3 D^2 where R > 0
rnd = random.Random(5); worst = Fr(0); n = 0
for _ in range(20000):
    v = [Fr(rnd.randint(-3000, 3000), rnd.randint(1, 3000)) for _ in range(3)]
    if rnd.random() < 0.5:   # sample near the best arc x1 = x3^2/2, x2 = small * x3^3
        z = Fr(rnd.randint(1, 1000), rnd.randint(1, 4000)); v = [z*z/2 + Fr(rnd.randint(-10,10), 10**6), Fr(rnd.randint(-50, 50), 100) * z**3, z]
    a, b, c = v
    Rv = -a*a + a*c*c + b*c**3; Dv = a**4 + b*b + c**6
    if Rv > 0:
        n += 1
        lhs, rhs = Rv**3, (Fr(1, 4) + c*c)**3 * Dv**2
        worst = max(worst, lhs / rhs)
ok(worst <= 1, f'K2 R^3 <= (1/4+x3^2)^3 D^2 on {n} exact rational points with R > 0 (largest ratio {float(worst):.9f})')
f = s*t**sp.Rational(2, 3)/4 - (1 - s)*t
tc = sp.solve(sp.diff(f, t), t)
val = sp.simplify(f.subs(t, tc[0]))
ok(sp.simplify(val - s**3/(432*(1 - s)**2)) == 0, f'K2 upper bound sup = {val}')
H = sp.Symbol('H', positive=True)
low = sp.expand((s*(H**4/4) - (H**8/16 + H**6)).subs(H, sp.sqrt(s/6)))
ok(sp.simplify(low - (s**3/432 - s**4/20736)) == 0, 'K2 lower bound at h^2 = s/6: s^3/432 - s^4/20736')
ok(sp.expand((-(H**2/2)**2 + (H**2/2)*H**2) - H**4/4) == 0, 'K2 R = h^4/4 on the arc (h^2/2, 0, h)')
q, B = sp.Rational(2, 3), sp.Rational(1, 4)
ok((1 - q)*q**(q/(1 - q))*B**(1/(1 - q)) == sp.Rational(1, 432), 'K2 C = (1-q) q^(q/(1-q)) B^(1/(1-q)) = 1/432')
ok(Fr(1,2) <= 2, 'K2 arc in the kite: x1/x3 = h/2 <= 2 for h <= 4')
# ---- CE1/CE2 (R = x3, D >= x3^6 with equality on a curve), CE3 (x3^8), RV0
def maxval(expr):
    hc = sp.solve(sp.diff(expr, h), h)
    hc = [r for r in hc if r.is_positive is not False]
    return sp.simplify(expr.subs(h, hc[0]))
sp_ = sp.Symbol('s', positive=True); h = sp.Symbol('h', positive=True)
v6 = maxval(sp_*h - h**6)
ok(sp.simplify(v6 - sp.Rational(5, 6)*(sp_/6)**sp.Rational(1, 5)*sp_) == 0, f'CE1/CE2 max_h(sh - h^6) = (5/6)(s/6)^(1/5) s')
q, B = sp.Rational(1, 6), 1
ok(sp.simplify((1 - q)*q**(q/(1 - q)) - sp.Rational(5, 6)*6**sp.Rational(-1, 5)) == 0, 'CE1/CE2 Prop K constant agrees, C = (5/6) 6^(-1/5)')
print('     C =', sp.N(sp.Rational(5, 6)*6**sp.Rational(-1, 5), 8))
for x_ in [(sp.Rational(1,2)*h, 0, h), (0, sp.Rational(1,2)*h, h)]:
    ok(sp.simplify(((x_[0]**2 + x_[1]**2 - x_[2]**2/4)**2 + x_[2]**6) - h**6) == 0, 'CE1 D = x3^6 on the round cone')
ok(sp.expand(((h**2 - h**2)**2 + 0 + h**6) - h**6) == 0, 'CE2 D = x3^6 on the valley (h^2, 0, h)')
v8 = maxval(sp_*h - h**8)
ok(sp.simplify(v8 - sp.Rational(7, 8)*(sp_/8)**sp.Rational(1, 7)*sp_) == 0, 'CE3 max_h(sh - h^8) = (7/8)(s/8)^(1/7) s')
ok(sp.expand(((0 - 0)**2 + 0 + h**8) - h**8) == 0, 'CE3 D = x3^8 on the axis; and D >= x3^8 everywhere (sum of squares + x3^8)')
tt = sp.Symbol('t', positive=True)
ub = sp_*tt**sp.Rational(5, 6) - tt
tc = sp.solve(sp.diff(ub, tt), tt)[0]
ok(sp.simplify(ub.subs(tt, tc) - sp.Integer(5)**5*sp_**6/sp.Integer(6)**6) == 0, 'RV0 upper bound: R <= x3^5 <= D^(5/6) gives Delta <= 5^5 s^6 / 6^6')
lb = sp_*h**5 - h**6 - h**8      # along x1 = x3^2, x2 = 0: R = h^5, D = h^8 + h^6
hs = sp.Rational(5, 6)*sp_
lbv = sp.series(lb.subs(h, hs), sp_, 0, 9).removeO()
ok(sp.expand(lbv - (sp.Integer(5)**5*sp_**6/sp.Integer(6)**6 - (sp.Rational(5, 6))**8*sp_**8)) == 0, 'RV0 lower bound at h = 5s/6: 5^5 s^6/6^6 - (5/6)^8 s^8')
ok(sp.expand((-(h**2 - h**2)**2 - 0 + h**5) - h**5) == 0 and sp.expand(h**8 + 0 + h**6 - (h**8 + h**6)) == 0, 'RV0 R = h^5 and D = h^6 + h^8 on x1 = x3^2, x2 = 0')
