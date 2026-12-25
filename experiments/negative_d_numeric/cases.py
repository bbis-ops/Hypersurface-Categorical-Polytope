"""Cases for negative coefficients in D. Group A: (N1) holds. Group B: Theorem RZ setting with
negative D, (N1) holds. Group V: (N1) fails (a 'valley': a face part of D vanishes inside)."""

Z2 = [("A: c0 = c1 + L", {0: "x0+x1", 1: "x1"}), ("B: c1 = c0 + L", {0: "x1", 1: "x0+x1"})]
Z3 = [("A: c0 = c1 + L", {0: "x0+x1", 1: "x1", 2: "x2"}), ("B: c1 = c0 + L", {0: "x1", 1: "x0+x1", 2: "x2"})]
RES2 = ({0: "x0", 1: "x0"}, 1)
RES3 = ({0: "x0", 1: "x0", 2: "x1"}, 2)
Z9C = [("A: c0 = 2c1 + L", {0: "x0+2*x1", 1: "x1", 2: "x2"}), ("B: c0 <= 2c1, c1 = c0/2 + L", {0: "2*x1", 1: "x1+x0", 2: "x2"})]
Z9R = ({0: "2*x0", 1: "x0", 2: "x1"}, 2)
CURV = [("1: c0 = (c1 + L)^2", {0: "(x1+x0)**2", 1: "x1"}), ("2: c0 = X^2, c1 = X + L", {0: "x1**2", 1: "x1+x0"})]
CURVR = ({0: "x0**2", 1: "x0"}, 1)

CASES = [
    # ---------------- Group A: (N1) holds, negative coefficients on compact faces
    dict(name="A1", n=2, D="c0^4 - c0^2*c1^2 + c1^4", R="c0 + c1"),
    dict(name="A2-1", n=2, D="c0^4 - c0^2*c1^2 + c1^4 + c0^6 + c1^6", R="c0 + c1"),
    dict(name="A2-19/10", n=2, D="c0^4 - 19/10*c0^2*c1^2 + c1^4 + c0^6 + c1^6", R="c0 + c1"),
    dict(name="A2-199/100", n=2, D="c0^4 - 199/100*c0^2*c1^2 + c1^4 + c0^6 + c1^6", R="c0 + c1"),
    dict(name="A2-1999/1000", n=2, D="c0^4 - 1999/1000*c0^2*c1^2 + c1^4 + c0^6 + c1^6", R="c0 + c1"),
    dict(name="A3", n=2, D="c0^6 - c0^3*c1^2 + c1^4", R="c1"),
    dict(name="A4", n=2, D="c0^4 - 3/2*c0^3*c1 + c1^4", R="c0 + c1"),
    dict(name="A5", n=2, D="c0^6 - c0^3*c1^3 + c1^6", R="-c0^2 + c0*c1^2"),
    dict(name="A6", n=3, D="c0^4+c1^4+c2^4 - (c0^2*c1^2+c1^2*c2^2+c0^2*c2^2)/2", R="c0*c1*c2"),
    dict(name="A7", n=3, D="c0^4+c1^4+c2^4 - (c0^2*c1^2+c1^2*c2^2+c0^2*c2^2)/2", R="c0 + c1 + c2"),
    dict(name="A8", n=3, D="c0^6+c1^6+c2^6 - c0^2*c1^2*c2^2", R="-c0^2 + c0*c1*c2"),
    # ---------------- Group B: Theorem RZ with negative D, (N1) holds
    dict(name="B0", n=3, D="c0^4+c1^4+c2^4 - 3/2*(c0-c1)*c2^3", R="-(c0-c1)^2 + c2", charts=Z3, restrict=RES3),
    dict(name="B1", n=3, D="c0^4+c1^4+c2^4 - 3/2*(c0-c1)*c2^3", R="-(c0-c1)^2 + c0^2*c2", charts=Z3, restrict=RES3),
    dict(name="B2", n=3, D="c0^4+c1^4+c2^4 - 3/2*(c0-c1)*c2^3", R="-(c0-c1)^2 + c0*c1*c2", charts=Z3, restrict=RES3),
    dict(name="B3", n=3, D="c0^4+c1^4+c2^6 - 4*(c0-2*c1)*c1*c2^3", R="-(c0-2*c1)^2 + c0*c1*c2", charts=Z9C, restrict=Z9R),
    dict(name="B4", n=2, D="c0^6 - c0^3*c1^3 + c1^6", R="-(c0-c1)^2 + c1^5", charts=Z2, restrict=RES2),
    dict(name="B5", n=2, D="c0^4 + c1^4 - 3/2*(c0-c1)*c1^3", R="-(c0-c1)^2 + c1^3", charts=Z2, restrict=RES2),
    dict(name="B6", n=2, D="c0^4 + c1^4 - 6*(c0-c1)*c1^3", R="-(c0-c1)^2 + c1^3", charts=Z2, restrict=RES2),
    dict(name="B7", n=2, D="c0^4 + c1^4 - 6*(c0-c1)*c1^3", R="-(c0-c1)^2 + c1", charts=Z2, restrict=RES2),
    # ---------------- Group V: (N1) fails
    dict(name="V1", n=2, D="(c0-c1)^2 + c0^4", R="c0", charts=Z2, restrict=RES2),
    dict(name="V2", n=2, D="(c0^2-c1^2)^2 + c0^6 + c1^6", R="c0 + c1", charts=Z2, restrict=RES2),
    dict(name="V3", n=2, D="(c0-c1^2)^2 + c1^6", R="c1", charts=CURV, restrict=CURVR),
    dict(name="V4", n=3, D="(c0-c1)^2 + c0^4+c1^4+c2^4", R="(c0-c1)*c2 + c0^2*c2", charts=Z3, restrict=RES3),
    dict(name="V5", n=3, D="(c0-c1)^2 + c0^6+c1^6+c2^6", R="(c0-c1)*c2 + c2^5", charts=Z3, restrict=RES3),
    dict(name="V6", n=3, D="(c0-c1)^2 + c0^4+c1^4+c2^4", R="-(c0-c1)^2 + c0^2*c2", charts=Z3, restrict=RES3),
    dict(name="V7", n=2, D="c1^2*(c0-c1)^2 + c0^8 + c1^8", R="(c0-c1)*c1 + c1^5", charts=Z2, restrict=RES2),
    dict(name="V8", n=2, D="c1^2*(c0-c1)^2 + c0^8 + c1^8", R="c1^3", charts=Z2, restrict=RES2),
    dict(name="V9", n=3, D="(c0-c1)^2 + c0^4+c1^4+c2^4", R="c0*c1*c2", charts=Z3, restrict=RES3),
]
