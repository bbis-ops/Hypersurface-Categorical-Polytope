"""W2's second step alone: the 2D valley pair of W2 after Theorem V's first step (valley c0 = c1),
E = (y0 - y2)^4 + y0^8, S = 2 y0^2 + y2^2, against the valley rule's 3^(7/3)/4^(4/3) eps^(4/3).
Direct maximum of eps*S - E (direct_q1, s = eps, D = E, R = S)."""
import sys, json
import mpmath as mp
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from direct_q1 import compile_poly, delta
E = compile_poly("(c0-c1)**4 + c0**8", 2); S = compile_poly("2*c0**2 + c1**2", 2)
C = mp.mpf(3) ** (mp.mpf(7) / 3) / mp.mpf(4) ** (mp.mpf(4) / 3); g = mp.mpf(4) / 3
out = []
for k in (2, 4, 6, 8, 10, 12):
    e = mp.mpf(10) ** (-k)
    v, x, ch = delta(E, S, 2, e, C * e ** g)
    out.append([k, float(v / (C * e ** g)), x]); print(k, float(v / (C * e ** g)), x, flush=True)
json.dump(out, open(sys.argv[1], "w"))
