"""Sketch: an exact replacement for the toy certificate site, built on cones of directions.

Not part of the package. It shows the structure the bridge note proposes for
categorical_polytope/presheaf_site.py and sheaf_certificate.py, without editing them.

Toy (legacy)                          Exact (this sketch)
-----------------------------------   ------------------------------------------------------------
objects U, V, UV with integer stalks  closed subcones sigma of the tangent cone T_v P
covers point small -> large           finite covers sigma = sigma_1 u ... u sigma_k
section = (eps, Phi, delta)           section = the law of (D, R) on sigma: 0 or (gamma, C)
restriction copies the section        restriction to sigma' in sigma can only lower the law
gluing: eps within 35 %               gluing: law(sigma) = max_i law(sigma_i), exactly
global eps = max over objects         global law = max over a cover (the same rule, now a theorem)
(no product structure)                product of cones, separable data: law = law_A (x) law_B

Laws are ordered by size of the response for small s: (gamma, C) > (gamma', C') iff
gamma < gamma', or gamma = gamma' and C > C'; the zero law (no response) is the least element.
  join  (+)  = max in that order                      (union of cones, any data)
  times (x)  = smaller gamma; on a tie, add the C's   (product of cones, separable data)
Both come from operations on the response functions themselves, Delta -> max and Delta -> sum,
so (laws, x, +) is a totally ordered commutative monoid in which x distributes over the join.
"""
from __future__ import annotations

import json
import subprocess
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product


@dataclass(frozen=True, order=False)
class Law:
    gamma: Fr | None      # None = no response (Delta = 0 for small s)
    C: float = 0.0

    def key(self):
        return (0, 0.0) if self.gamma is None else (1, -float(self.gamma), self.C)

    def __le__(self, other):
        return self.key() <= other.key()

    def join(self, other):                      # union of cones
        return self if other <= self else other

    def times(self, other):                     # product of cones, separable data
        if self.gamma is None:
            return other
        if other.gamma is None:
            return self
        if self.gamma == other.gamma:
            return Law(self.gamma, self.C + other.C)
        return self if self.gamma < other.gamma else other


ZERO = Law(None)


@dataclass
class ConeSection:
    """The law of the pair (D, R) on one closed orthant piece, as the calculator reports it."""
    signs: tuple[int, ...]
    law: Law


def calc_gamma(n, D, R):
    A = [[-1 if j == i else 0 for j in range(n)] for i in range(n)] + [[1 if j == i else 0 for j in range(n)] for i in range(n)]
    b = [0] * n + [1] * n
    out = subprocess.run([sys.executable, "-m", "gitcalculator", "calc", "--system", f"({A}, {b})", "--base", f"-({D})",
                          "--perturbation", R, "--json", "--budget", "quick"], capture_output=True, text=True, check=True)
    a = json.loads(out.stdout)["answer"]
    return None if a["gamma"] in (None, "None") else Fr(a["gamma"])


def signed(expr, signs):
    for i, sg in enumerate(signs):
        expr = expr.replace(f"x{i}", f"(X{i})" if sg > 0 else f"(-X{i})")
    return expr.replace("X", "x")


def glue(sections):
    out = ZERO
    for s in sections:
        out = out.join(s.law)
    return out


def certificates_sheaf_condition(sections, candidate: Law) -> bool:
    """A law U certifies sigma (law(sigma) <= U) iff it certifies every piece of a finite cover."""
    return all(s.law <= candidate for s in sections) == (glue(sections) <= candidate)


if __name__ == "__main__":
    # 1. the documented Fisher counterexample: interior point, cover R^2 by its four quadrants.
    #    constants: C on a quadrant is (1/2) max over the quadrant of (g.y)^2 / y^T D y with g = -(Ev).
    D, R = "2*x0**2+2*x1**2", "-x0-x1-x0*x1"
    consts = {(1, 1): 0.0, (1, -1): 1 / 8, (-1, 1): 1 / 8, (-1, -1): 1 / 4}
    secs = []
    for sg in product((1, -1), repeat=2):
        g = calc_gamma(2, f"{signed(D, sg)}", signed(R, sg))
        secs.append(ConeSection(sg, Law(g, consts[sg]) if g is not None else ZERO))
        print(f"quadrant {sg}: calculator gamma = {g}, law = {secs[-1].law}")
    print("glued law on R^2:", glue(secs), "  (exact: gamma = 2, C = 1/2 (Ev)^T D^-1 (Ev) = 1/4)")
    for U in (Law(Fr(2), 0.25), Law(Fr(2), 0.2), Law(Fr(3), 1.0), ZERO):
        print(f"  sheaf condition for the certificate {U}: {certificates_sheaf_condition(secs, U)}")

    # 2. distributivity: K_A x (K_B u K_B') with separable data D = c0^4 + x1^2, R = c0 + x1
    lawA = Law(calc_gamma(1, "x0**4", "x0"), 3 / 4 ** (4 / 3))
    lawBp = Law(calc_gamma(1, "x0**2", "x0"), 1 / 4)
    lawBm = ZERO if calc_gamma(1, "x0**2", "-x0") is None else Law(None)
    left = lawA.times(lawBp.join(lawBm))
    right = lawA.times(lawBp).join(lawA.times(lawBm))
    print("\nlaw_A =", lawA, " law_B+ =", lawBp, " law_B- =", lawBm)
    print("A x (B+ u B-) =", left, "  (A x B+) u (A x B-) =", right, "  equal:", left == right)
    g_full = [calc_gamma(2, signed("x0**4+x1**2", sg), signed("x0+x1", sg)) for sg in ((1, 1), (1, -1))]
    print("calculator on the two product pieces: gamma =", g_full)
    # 3. a tie under (x): D = c0^2 + c1^2, R = c0 + c1 on the quadrant -> C = 1/4 + 1/4
    t = Law(Fr(2), 0.25).times(Law(Fr(2), 0.25))
    print("\ntie: (2, 1/4) x (2, 1/4) =", t, " (direct maximization in algebra_checks.py: C = 0.5)")
