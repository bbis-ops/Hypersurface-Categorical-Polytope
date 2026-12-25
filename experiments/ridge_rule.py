"""Theorem RR (the ridge rule, both bounds): hypotheses, constants and projections, exactly.

Run from the repository root: python experiments/ridge_rule.py

Companion to docs/RESEARCH_RIDGE_RULE.md. Standard library only. For every case the theorem covers it
checks, in exact rational arithmetic:

* the identity R = Pt - sum h_k G_k^2 (Pt = P + sum M_k^2/(4 h_k), G_k = F_k - M_k/(2 h_k));
* (H1): D is a sum of pure powers of one weighted degree d (so D >= |c|_w^d);
* (H2): each F_k is weighted homogeneous of degree m_k, ord Pt = e with 2 m_k < e < d, ord M_k > m_k;
* the constant: Theorem RR's C_Z is Theorem 3 and Proposition K applied to the restricted pair
  (D, Pt) on a parametrization of Z, and it is compared with the recorded value;
* (H3) and (H4) for the curved cases: the projection onto Z and the lift onto the ridge, on a grid of
  rational points (exact for the cone c0 c2 = c1^2; floating point for the quadric, where Z is not
  rational).

The proof of Theorem RR is in the note. Nothing here is independently reviewed.
"""

from __future__ import annotations

import importlib.util
import math
import sys
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("recursive_law_rr", ROOT / "experiments" / "recursive_law.py")
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)
P, require = L.P, L.require

MARKER = "All ridge-rule checks passed."


def cases():
    """name: (D, [F_k], [M_k], P, weights, Z parametrization or None, recorded (gamma, C or C^k))."""
    c0, c1, c2 = L.variables(3)
    u, v = L.variables(2)
    t, = L.variables(1)
    cone = c0 * c2 - c1 ** 2
    quad = c0 ** 2 + c1 ** 2 - 2 * c2 ** 2
    ell = c0 + c1 - 2 * c2
    quartic = c0 ** 4 + c1 ** 4 + c2 ** 4
    sextic = c0 ** 6 + c1 ** 6 + c2 ** 6
    plane = [u, u, v]
    zero = P({}, 3)
    out = {
        "C1": (sextic, [cone], [zero], c1 ** 5, (1, 1, 1), [u ** 2, u * v, v ** 2], (Q(6), Q(3125, 11337408))),
        "C2": (c0 ** 10 + c1 ** 10 + c2 ** 10, [cone], [c1 ** 3], c1 ** 7, (1, 1, 1), [u ** 2, u * v, v ** 2],
               (Q(5, 2), {"k": 2, "value": Q(1, 800000)})),
        "C3": (sextic, [quad], [zero], c0 * c1 * c2 ** 3, (1, 1, 1), None, (Q(6), Q(3125, 11337408))),
        "C4": (c0 ** 10 + c1 ** 10 + c2 ** 10, [quad], [c0 * c2 ** 2], c1 ** 7, (1, 1, 1), None, (Q(5, 2), None)),
        "K3": (c0 ** 8 + c1 ** 8 + c2 ** 8, [cone], [zero], c1 ** 5, (1, 1, 1), [u ** 2, u * v, v ** 2], (Q(8, 3), None)),
        "Z1": (quartic, [c0 - c1], [zero], c0 ** 2 * c2, (1, 1, 1), plane, (Q(4), Q(1, 256))),
        "Z1b": (quartic, [c0 - c1], [zero], c0 * c1 * c2, (1, 1, 1), plane, (Q(4), Q(1, 256))),
        "Z5": (quartic, [c0 - c1], [zero], c2 ** 3, (1, 1, 1), plane, (Q(4), Q(27, 256))),
        "Z8": (quartic, [c0 - c1, c1 - c2], [zero, zero], c0 ** 3, (1, 1, 1), [t, t, t], (Q(4), Q(1, 256))),
        "Z9": (c0 ** 4 + c1 ** 4 + c2 ** 6, [c0 - 2 * c1], [zero], c0 * c1 * c2, (3, 3, 2), [2 * u, u, v],
               (Q(3), {"k": 1, "value": None, "text": "2*sqrt(51)/2601"})),
        "G1": (quartic, [ell], [zero], c0 * c1 * c2, (1, 1, 1), [2 * u, 2 * v, u + v], (Q(4), Q(1, 256))),
        "K1": (c0 ** 4 + c1 ** 4 + c2 ** 6, [c0 - c1], [c2 ** 2], c0 ** 3, (3, 3, 2), plane, (Q(3), Q(1, 432))),
        "T1": (sextic, [c0 - c1], [c2 ** 2], c2 ** 4, (1, 1, 1), plane, (Q(3), Q(125, 432))),
        "T2": (sextic, [c0 - c1], [-(c2 ** 2)], c2 ** 4, (1, 1, 1), plane, (Q(3), Q(125, 432))),
        "N1": (sextic, [c0 - c1, c1 - c2], [zero, c0 ** 2], c0 ** 4, (1, 1, 1), [t, t, t], (Q(3), Q(125, 3888))),
        "G2": (sextic, [ell], [c2 ** 2], c0 * c1 * c2 ** 2, (1, 1, 1), [2 * u, 2 * v, u + v], (Q(3), Q(125, 3888))),
    }
    x, y = L.variables(2)
    out["E2"] = (x ** 6 + y ** 6, [x - y], [y ** 2], y ** 5, (1, 1), [t, t], (Q(3), Q(1, 1728)))
    return out


def wdeg(m, w):
    return sum(Q(a) * b for a, b in zip(m, w))


def order(f: P, w) -> Q:
    return min(wdeg(m, w) for m in f.t) if f.t else Q(10 ** 9)


def hypotheses(name: str) -> dict:
    """Exact checks of the identity, (H1) and (H2); returns d, e, m_k, mu_k and eta."""
    D, Fs, Ms, Pp, w, _, _ = cases()[name]
    h = Q(1)
    R = Pp + sum((-h * F ** 2 + F * M for F, M in zip(Fs, Ms)), P({}, D.n))
    Pt = Pp + sum((M ** 2 / (4 * h) for M in Ms), P({}, D.n))
    G = [F - M / (2 * h) for F, M in zip(Fs, Ms)]
    require((R - (Pt - sum((h * g ** 2 for g in G), P({}, D.n)))).t == {}, f"{name}: identity R = Pt - h G^2")
    degs = {wdeg(m, w) for m in D.t}
    require(len(degs) == 1 and all(sum(1 for a in m if a) == 1 and c > 0 for m, c in D.t.items())
            and len(D.t) == D.n, f"{name}: (H1) D a positive sum of pure powers of one weighted degree")
    d = degs.pop()
    ms = []
    for F in Fs:
        fd = {wdeg(m, w) for m in F.t}
        require(len(fd) == 1, f"{name}: F weighted homogeneous")
        ms.append(fd.pop())
    e = order(Pt, w)
    mus = [order(M, w) for M in Ms]
    require(all(2 * m < e for m in ms) and e < d, f"{name}: (H2) 2m < e < d")
    require(all(mu > m for mu, m in zip(mus, ms)), f"{name}: (H2) ord M > m")
    lead = P({k: c for k, c in Pt.t.items() if wdeg(k, w) == e}, D.n)
    rest = Pt - lead
    eprime = order(rest, w)
    gaps = [e - 2 * m for m in ms] + [mu - m for mu, m in zip(mus, ms)] + [eprime - e]
    eta = min(gaps) / (d - e)
    return {"d": d, "e": e, "m": ms, "mu": mus, "eta": eta, "gamma": d / (d - e), "Pt": Pt, "Pt_e": lead}


def restricted_constant(name: str) -> dict | None:
    """Theorem RR's C_Z as Theorem 3 + Proposition K on (D, Pt_e) restricted to Z (rational parametrizations only)."""
    D, Fs, Ms, Pp, w, param, _ = cases()[name]
    if param is None:
        return None
    hy = hypotheses(name)
    for F in Fs:
        require(F.compose(param).t == {}, f"{name}: the parametrization lies on Z")
    return L.restricted(D, hy["Pt_e"], param)


def closed_forms() -> dict:
    """The three curved constants by hand (docs/RESEARCH_RIDGE_RULE.md, section 2), exactly."""
    # C1: B = 3^(-5/6), C = (1/6) (5/6)^5 B^6
    C1 = Q(1, 6) * Q(5, 6) ** 5 * Q(1, 3 ** 5)
    # C2: B = 3^(-3/5)/4, C^2 = (2/5)^2 (3/5)^3 B^5 = (2/5)^2 (3/5)^3 4^-5 3^-3
    C2sq = Q(2, 5) ** 2 * Q(3, 5) ** 3 * Q(1, 4 ** 5) * Q(1, 3 ** 3)
    # C3: B^6 = (4 sqrt2)^-6 (3/8)^-5 = 3^-5, the same B as C1; and the ratio increases in y = sin 2t:
    B6 = Q(1, 2 ** 15) / Q(3, 8) ** 5
    grid = [Q(i, 50) for i in range(1, 51)]
    h = [y ** 6 / (Q(9, 8) - Q(3, 4) * y ** 2) ** 5 for y in grid]   # (4 sqrt2 B(y))^6
    return {"C1": C1, "C2_squared": C2sq, "C3_B6": B6, "C3_monotone": all(a < b for a, b in zip(h, h[1:]))}


def _rational_points(n=14):
    vals = [Q(0)] + [Q(1, 2 ** k) for k in range(n)] + [Q(3, 7), Q(5, 11), Q(2, 3)]
    return [c for c in product(vals, repeat=3) if any(c)]


def projection_cone() -> dict:
    """(H3) for F = c0 c2 - c1^2 and (H4) for the C2 ridge F = c1^3/2, exactly, sup norm."""
    K3 = Q(0)
    for c in _rational_points():
        F = c[0] * c[2] - c[1] ** 2
        n = max(c)
        if c[1] >= 2 * max(c[0], c[2]):
            z = (Q(0),) * 3
        elif c[0] >= c[2]:
            z = (c[0], c[1], c[1] ** 2 / c[0])
        else:
            z = (c[1] ** 2 / c[2], c[1], c[2])
        require(z[0] * z[2] - z[1] ** 2 == 0 and min(z) >= 0, "projection lands on Z in the orthant")
        require(max(z) <= 4 * n, "|z| <= 4|c|")
        dist = max(abs(a - b) for a, b in zip(c, z))
        if F:
            K3 = max(K3, dist * n / abs(F))
        else:
            require(dist == 0, "points of Z project to themselves")
    K4 = Q(0)
    for u, v in product([Q(1, 2 ** k) for k in range(12)] + [Q(3, 7)], repeat=2):
        z = (u * u, u * v, v * v)
        if z[0] >= z[2]:
            cc = (z[0], z[1], z[2] + z[1] ** 3 / (2 * z[0]))
        else:
            cc = (z[0] + z[1] ** 3 / (2 * z[2]), z[1], z[2])
        require(cc[0] * cc[2] - cc[1] ** 2 == cc[1] ** 3 / 2, "lift lands on the ridge F = M/2")
        K4 = max(K4, max(abs(a - b) for a, b in zip(cc, z)) * max(z) / z[1] ** 3)
    return {"H3_constant": K3, "H4_constant": K4}


def projection_quadric() -> dict:
    """(H3) for F = c0^2 + c1^2 - 2 c2^2 and (H4) for the C4 ridge F = c0 c2^2 / 2, in floating point."""
    K3, K4, res = 0.0, 0.0, 0.0
    for c in _rational_points():
        c = [float(a) for a in c]
        F = c[0] ** 2 + c[1] ** 2 - 2 * c[2] ** 2
        z = (c[0], c[1], math.sqrt((c[0] ** 2 + c[1] ** 2) / 2))
        n = max(c)
        require(max(z) <= n * (1 + 1e-12), "|z| <= |c|")
        if F:
            K3 = max(K3, abs(c[2] - z[2]) * n / abs(F))
        cc = (z[0], z[1], math.sqrt((z[0] ** 2 + z[1] ** 2) / (2 + z[0] / 2)))
        M = z[0] * z[2] ** 2
        if M:
            K4 = max(K4, abs(cc[2] - z[2]) * max(z) / M)
        if max(cc) > 0:
            res = max(res, abs(cc[0] ** 2 + cc[1] ** 2 - 2 * cc[2] ** 2 - cc[0] * cc[2] ** 2 / 2) / max(cc) ** 2)
    return {"H3_constant": K3, "H4_constant": K4, "ridge_residual": res}


def main(argv=None) -> int:
    rows = []
    for name in cases():
        hy = hypotheses(name)
        rc = restricted_constant(name)
        rec = cases()[name][6]
        line = f"{name:4s} d={hy['d']} e={hy['e']} m={[str(m) for m in hy['m']]} gamma={hy['gamma']} eta={hy['eta']}"
        if rc is not None:
            require(rc["status"] == "law" and rc["gamma"] == hy["gamma"], f"{name}: restricted pair gives gamma")
            line += f"  C_Z={L.C_float(rc):.15g}"
            if isinstance(rec[1], Q):
                require(L.exact_C(rc["C_power"]) == rec[1], f"{name}: C_Z equals the recorded {rec[1]}")
                line += f" = {rec[1]} (recorded, exact)"
            elif isinstance(rec[1], dict) and rec[1].get("value") is not None:
                require(rc["C_power"]["k"] == rec[1]["k"] and Q(rc["C_power"]["value"]) == rec[1]["value"],
                        f"{name}: C_Z^k equals the recorded value")
                line += f", C^{rec[1]['k']} = {rec[1]['value']} (recorded, exact)"
            elif isinstance(rec[1], dict):
                require(abs(L.C_float(rc) - L.value_of(rec[1]["text"])) < 1e-12, f"{name}: C_Z equals {rec[1]['text']}")
                line += f" = {rec[1]['text']} (recorded)"
        rows.append(line)
        print(line)
    cf = closed_forms()
    require(cf["C1"] == Q(3125, 11337408) and cf["C2_squared"] == Q(1, 800000)
            and cf["C3_B6"] == Q(1, 3 ** 5) and cf["C3_monotone"], "closed forms for C1, C2, C3")
    print("closed forms:", {k: str(v) for k, v in cf.items()})
    pc = projection_cone()
    require(pc["H3_constant"] <= 2 and pc["H4_constant"] <= Q(1, 2), "cone projection constants")
    print("cone (H3), (H4) constants:", {k: str(v) for k, v in pc.items()})
    pq = projection_quadric()
    require(pq["H3_constant"] <= 0.7072 and pq["H4_constant"] <= 0.5 and pq["ridge_residual"] < 1e-12,
            "quadric projection constants")
    print("quadric (H3), (H4) constants:", pq)
    print(MARKER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
