"""Used by feasible_side_polar_truncation_check.py.

Theory-free maximization of s R - D over the quadrant for ANALYTIC D, R.

No Taylor truncation and no polar curves.  For each c1 on a log grid (and
c1 = 0), the inner maximum over c0 >= 0 is found from the sign changes
(+ to -) of d/dc0 (s R - D) on a fine log grid in c0, each refined by
bisection; c0 = 0 is always a candidate.  The outer maximum over c1 is the best
grid point refined by golden-section search in log c1.  Restricted to
0 <= c0, c1 <= HI.  Numerical evidence only: two critical points inside one
grid cell would be missed.
"""
import mpmath as mp
import sympy as sp

c0, c1 = sp.symbols("c0 c1", real=True)
HI = mp.mpf("0.05")


def make(D, R):
    S = sp.Symbol("S")
    g = S * R - D
    gf = sp.lambdify((c0, c1, S), g, "mpmath")
    dg = sp.lambdify((c0, c1, S), sp.diff(g, c0), "mpmath")
    return gf, dg


def delta(D, R, s, dps=100, ngrid=500, nouter=300, lo_exp=-60):
    gf, dg = make(D, R)
    with mp.workdps(dps):
        sv = mp.mpf(s)
        xs = [HI * mp.mpf(10) ** (lo_exp * (1 - mp.mpf(i) / ngrid)) for i in range(ngrid + 1)]

        def inner(y):
            best = gf(mp.mpf(0), y, sv)
            ds = [dg(x, y, sv) for x in xs]
            for i in range(len(xs) - 1):
                if ds[i] > 0 and ds[i + 1] <= 0:
                    a, b = mp.log(xs[i]), mp.log(xs[i + 1])
                    for _ in range(int(dps * 3.4) + 10):
                        mid = (a + b) / 2
                        if dg(mp.e ** mid, y, sv) > 0:
                            a = mid
                        else:
                            b = mid
                        if b - a < mp.mpf(10) ** (-dps + 10):
                            break
                    best = max(best, gf(mp.e ** ((a + b) / 2), y, sv))
            # the last grid point, in case the max is at the right end
            best = max(best, gf(xs[-1], y, sv))
            return best

        ys = [HI * mp.mpf(10) ** (lo_exp * (1 - mp.mpf(i) / nouter)) for i in range(nouter + 1)]
        v0 = inner(mp.mpf(0))
        vals = [inner(y) for y in ys]
        k = max(range(len(ys)), key=lambda t: vals[t])
        best = max(v0, vals[k])
        if vals[k] >= v0:
            a, b = mp.log(ys[max(k - 1, 0)]), mp.log(ys[min(k + 1, len(ys) - 1)])
            phi = (mp.sqrt(5) - 1) / 2
            for _ in range(80):
                m1, m2 = b - phi * (b - a), a + phi * (b - a)
                if inner(mp.e ** m1) > inner(mp.e ** m2):
                    b = m2
                else:
                    a = m1
            best = max(best, inner(mp.e ** ((a + b) / 2)))
        return best
