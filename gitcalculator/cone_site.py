"""The exact site of a cornered germ: closed cones of directions, laws as sections, exact max gluing.

Standard library only (exact rationals and gitcalculator.realalg); the laws themselves come from any
exact decision procedure, here gitcalculator.polar3d (Theorem PC).  Proofs: docs/RESEARCH_COMPLETE_3D.md,
section 8.

* A **cone** is a closed pointed polyhedral cone sigma in R^n (n = 1, 2, 3) given by its rays.
* Its **section** is the law of the pair (D, R) on sigma: rho_sigma(t) = sup{R : x in sigma, D <= t} is
  either 0 near 0 or B t^q (1 + o(1)).  Laws are totally ordered by the size of rho for small t:
  zero < (q, B) < (q', B') iff q > q', or q = q' and B < B'.
* **Restriction** to a subcone can only lower the law (Proposition S1).
* **Gluing** over a finite cover is the join (max) of the laws, exactly (Proposition S2): q = min,
  B = max over the pieces at that q.  The presheaf of certificates {U : law(sigma) <= U} is a sheaf.
* **Products**: separable data D = D_A + D_B, R = R_A + R_B on sigma_A x sigma_B give
  law_A (x) law_B (Proposition S3): the smaller q; on a tie q < 1, B = (B_A^g + B_B^g)^(1/g) with
  g = 1/(1 - q) (the constants C of Delta add); on a tie q >= 1, B = max(B_A, B_B).
* **Stalks** at a direction v are limits of laws over cones shrinking to v; they exist in the order's
  completion and need not be laws (Proposition S4), so the module computes them as sequences.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from functools import total_ordering
from itertools import product as _product
from typing import Callable, List, Optional, Sequence, Tuple

from .realalg import RealAlg, as_alg

Q = Fraction
Vec = Tuple[Fraction, ...]


# ---------------------------------------------------------------------- laws

@total_ordering
@dataclass(frozen=True)
class Law:
    """rho ~ B t^q (q, B exact), or rho = 0 near 0 (q = None)."""
    q: Optional[Fraction] = None
    B: Optional[RealAlg] = None
    origin: str = ""

    @staticmethod
    def zero(origin: str = "") -> "Law":
        return Law(None, None, origin)

    @staticmethod
    def power(q, B, origin: str = "") -> "Law":
        B = as_alg(B)
        if B.sign() <= 0:
            raise ValueError("B must be positive")
        return Law(Q(q), B, origin)

    def is_zero(self) -> bool:
        return self.q is None

    def _key_cmp(self, other: "Law") -> int:
        if self.is_zero() or other.is_zero():
            return (not self.is_zero()) - (not other.is_zero())
        if self.q != other.q:
            return 1 if self.q < other.q else -1
        return (self.B > other.B) - (self.B < other.B)

    def __eq__(self, other):
        return isinstance(other, Law) and self._key_cmp(other) == 0

    def __lt__(self, other):
        return self._key_cmp(other) < 0

    def __hash__(self):
        return hash(self.q)

    # the response Delta ------------------------------------------------------
    def zero_response(self) -> bool:
        return self.is_zero() or self.q >= 1

    def gamma(self) -> Optional[Fraction]:
        return None if self.zero_response() else 1 / (1 - self.q)

    def C(self) -> Optional[RealAlg]:
        """C(q, B) = (1 - q) q^(q/(1-q)) B^(1/(1-q)), exactly."""
        if self.zero_response():
            return None
        q = self.q
        return as_alg(1 - q) * as_alg(q).power(q / (1 - q)) * self.B.power(1 / (1 - q))

    # operations --------------------------------------------------------------
    def join(self, other: "Law") -> "Law":
        return self if other <= self else other

    def times(self, other: "Law") -> "Law":
        """The law of separable data on a product of cones (Proposition S3)."""
        if self.is_zero():
            return other
        if other.is_zero():
            return self
        if self.q != other.q:
            return self if self.q < other.q else other
        q = self.q
        if q >= 1:
            return Law(q, max(self.B, other.B), "product")
        g = 1 / (1 - q)
        return Law(q, (self.B.power(g) + other.B.power(g)).power(1 - q), "product")

    def describe(self, digits: int = 12) -> str:
        if self.is_zero():
            return "rho = 0 near 0: zero response"
        b = self.B.decimal(digits)
        if self.zero_response():
            return "rho ~ %s t^%s, q >= 1: zero response" % (b, self.q)
        return "rho ~ %s t^%s; Delta ~ %s s^%s" % (b, self.q, self.C().decimal(digits), self.gamma())


def glue(laws: Sequence[Law]) -> Law:
    out = Law.zero("empty cover")
    for l in laws:
        out = out.join(l)
    return out


def certificate_sheaf_condition(laws: Sequence[Law], U: Law) -> bool:
    """U certifies the union iff it certifies every piece (the sheaf condition, Proposition S2)."""
    return all(l <= U for l in laws) == (glue(laws) <= U)


# ---------------------------------------------------------------------- cones

def _cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


@dataclass
class Cone:
    rays: List[Vec]

    def __post_init__(self):
        self.rays = [tuple(Q(c) for c in r) for r in self.rays]
        self.dim = len(self.rays[0])
        if self.dim == 3:
            if len(self.rays) < 3:
                raise ValueError("a cone in three variables needs at least three rays")
            for i, r in enumerate(self.rays):
                if all(c == 0 for c in r):
                    raise ValueError("ray %d is zero" % i)
                for j in range(i):
                    u = self.rays[j]
                    if all(r[a] * u[b] == r[b] * u[a] for a in range(3) for b in range(3)) and _dot(r, u) > 0:
                        raise ValueError("rays %d and %d are the same ray (positive multiples): list each ray once" % (j, i))
            self.normals = []
            m = len(self.rays)
            for i in range(m):
                nu = _cross(self.rays[i], self.rays[(i + 1) % m])
                others = [self.rays[k] for k in range(m) if k not in (i, (i + 1) % m)]
                if _dot(nu, others[0]) < 0:
                    nu = tuple(-c for c in nu)
                self.normals.append(nu)
            if any(_dot(nu, r) < 0 for nu in self.normals for r in self.rays):
                raise ValueError("rays must be given in cyclic order of a convex cone")
            if any(all(c == 0 for c in nu) for nu in self.normals):
                raise ValueError("two neighbouring rays are proportional: the facet between them is degenerate")
            csum = tuple(sum(nu[k] for nu in self.normals) for k in range(3))
            if any(_dot(csum, r) <= 0 for r in self.rays):
                raise ValueError("the rays do not span a pointed cone (it contains a line, or is not 3-dimensional)")
        elif self.dim == 2:
            if len(self.rays) != 2:
                raise ValueError("a pointed cone in two variables is spanned by two rays")
            (a, b), (c, d) = self.rays
            if a * d - b * c == 0:
                raise ValueError("the two rays are proportional: not a 2-dimensional pointed cone")
            s = 1 if a * d - b * c > 0 else -1
            self.normals = [(s * -b, s * a), (s * d, s * -c)]   # x . n >= 0 on the cone
        else:
            self.normals = []

    def contains_vector(self, x) -> bool:
        if self.dim == 1:
            r = self.rays[0]
            return all(xi * ri >= 0 for xi, ri in zip(x, r))
        return all(_dot(nu, x) >= 0 for nu in self.normals)

    def contains(self, other: "Cone") -> bool:
        return all(self.contains_vector(r) for r in other.rays)

    def polar_rays(self):
        return [tuple(r) for r in self.rays]


# polygon geometry on the plane x3 = 1 (cones in x3 > 0), exact ------------------------------

def _section(cone: Cone):
    if any(r[2] <= 0 for r in cone.rays):
        raise ValueError("cover checks need cones inside x3 > 0")
    return [(r[0] / r[2], r[1] / r[2]) for r in cone.rays]


def _clip(poly, a, b, c, keep_ge=True):
    """Clip a convex polygon by a*x + b*y + c >= 0 (or <= 0)."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp = a * p[0] + b * p[1] + c
        fq = a * q[0] + b * q[1] + c
        if not keep_ge:
            fp, fq = -fp, -fq
        if fp >= 0:
            out.append(p)
        if (fp > 0 > fq) or (fp < 0 < fq):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def _area(poly):
    return abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
                   for i in range(len(poly)))) / 2 if len(poly) >= 3 else Q(0)


def _halfplanes(poly):
    """Edges of a convex polygon as (a, b, c) with a x + b y + c >= 0 inside."""
    n = len(poly)
    cx = sum(p[0] for p in poly) / n
    cy = sum(p[1] for p in poly) / n
    out = []
    for i in range(n):
        (x1, y1), (x2, y2) = poly[i], poly[(i + 1) % n]
        a, b = y1 - y2, x2 - x1
        c = -(a * x1 + b * y1)
        if a * cx + b * cy + c < 0:
            a, b, c = -a, -b, -c
        out.append((a, b, c))
    return out


def covers(cone: Cone, pieces: Sequence[Cone]) -> bool:
    """Exact test that the pieces lie in the cone and their union is the cone (3D, cones in x3 > 0;
    2D, any pointed cones).  A closed cover misses no point once the uncovered part has zero area."""
    if not all(cone.contains(p) for p in pieces):
        return False
    if cone.dim == 2:
        return _covers_2d(cone, pieces)
    rest = [_section(cone)]
    for pc in pieces:
        hp = _halfplanes(_section(pc))
        new = []
        for poly in rest:
            cur = poly
            for k, (a, b, c) in enumerate(hp):
                outside = _clip(cur, a, b, c, keep_ge=False)
                if _area(outside) > 0:
                    new.append(outside)
                cur = _clip(cur, a, b, c, keep_ge=True)
                if _area(cur) == 0:
                    break
        rest = new
        if not rest:
            return True
    return all(_area(p) == 0 for p in rest)


def _covers_2d(cone: Cone, pieces):
    # parametrize directions by t in [0, 1] along the segment between the two rays
    r0, r1 = cone.rays

    def coord(v):
        # v = a r0 + b r1, a, b >= 0; return b / (a + b)
        det = r0[0] * r1[1] - r0[1] * r1[0]
        a = (v[0] * r1[1] - v[1] * r1[0]) / det
        b = (r0[0] * v[1] - r0[1] * v[0]) / det
        return b / (a + b)
    ivs = sorted(tuple(sorted(coord(r) for r in p.rays)) for p in pieces)
    reach = Q(0)
    for lo, hi in ivs:
        if lo > reach:
            return False
        reach = max(reach, hi)
    return reach >= 1


# subdivisions that are covers by construction -------------------------------------------

def star(cone: Cone, center: Vec) -> List[Cone]:
    """The cones (r_i, r_{i+1}, center) for an interior ray center (3D), or (r0, c), (c, r1) (2D)."""
    c = tuple(Q(x) for x in center)
    if cone.dim == 2:
        return [Cone([cone.rays[0], c]), Cone([c, cone.rays[1]])]
    m = len(cone.rays)
    return [Cone([cone.rays[i], cone.rays[(i + 1) % m], c]) for i in range(m)]


def refine(pieces: Sequence[Cone], depth: int = 1) -> List[Cone]:
    """Barycentric-type refinement: each piece is starred at the sum of its rays, depth times."""
    out = list(pieces)
    for _ in range(depth):
        nxt = []
        for p in out:
            c = tuple(sum(r[k] for r in p.rays) for k in range(p.dim))
            nxt.extend(star(p, c))
        out = nxt
    return out


def orthants(n: int) -> List[Cone]:
    """The 2^n closed orthants, a cover of R^n (for an interior point)."""
    out = []
    for signs in _product((1, -1), repeat=n):
        out.append(Cone([tuple(Q(signs[i]) if j == i else Q(0) for j in range(n)) for i in range(n)]))
    return out


# ---------------------------------------------------------------------- the site of a germ

@dataclass
class GermSite:
    """Sections of one pair (D, R): law(sigma) for cones sigma, from an exact engine."""
    D: str
    R: str
    engine: Callable[[str, str, List[Vec]], Law]
    cache: dict = field(default_factory=dict)

    def law(self, cone: Cone) -> Law:
        key = tuple(cone.rays)
        if key not in self.cache:
            self.cache[key] = self.engine(self.D, self.R, [tuple(r) for r in cone.rays])
        return self.cache[key]

    def glued(self, pieces: Sequence[Cone]) -> Law:
        return glue([self.law(p) for p in pieces])

    def check_restriction(self, big: Cone, small: Cone) -> bool:
        """Proposition S1 on this pair: small inside big implies law(small) <= law(big)."""
        if not big.contains(small):
            raise ValueError("not a subcone")
        return self.law(small) <= self.law(big)

    def check_gluing(self, cone: Cone, pieces: Sequence[Cone]) -> Tuple[bool, Law, Law]:
        """Proposition S2 on this pair: law(cone) equals the join over an exact cover."""
        if not covers(cone, pieces):
            raise ValueError("the pieces do not cover the cone")
        whole, joined = self.law(cone), self.glued(pieces)
        return whole == joined, whole, joined

    def stalk_sequence(self, v: Vec, frame: Sequence[Vec], ks: Sequence[int]) -> List[Tuple[int, Law]]:
        """Laws on the cones cone(v + 2^-k w : w in frame), shrinking to the ray v (Proposition S4)."""
        out = []
        for k in ks:
            e = Q(1, 2**k)
            rays = [tuple(Q(a) + e * Q(b) for a, b in zip(v, w)) for w in frame]
            out.append((k, self.law(Cone(rays))))
        return out


def polar_engine(D: str, R: str, rays: List[Vec]) -> Law:
    """law(sigma) by Theorem PC (gitcalculator.polar3d; needs cypari2)."""
    from . import polar3d
    res = polar3d.Germ(D, R, rays).decide()
    if res.q is None:
        return Law.zero("polar")
    return Law.power(res.q, law_constant(res), "polar")


def law_constant(res) -> RealAlg:
    """B of a polar3d result as an exact real algebraic number."""
    from . import polar3d
    if getattr(res, "B_exact", None) is not None:
        return res.B_exact
    mp = res.B_minpoly
    X = polar3d.Xv
    d = int(polar3d.pari.poldegree(mp, X))
    coeffs = [Q(str(polar3d.pari.polcoef(mp, i, X))) for i in range(d + 1)]
    return RealAlg.root_near(coeffs, _dec(res.B))


def _dec(x) -> Fraction:
    """A PARI real as an exact Fraction (its binary value)."""
    from . import polar3d
    k = 900
    return Q(int(polar3d.pari.round(x * polar3d.pari(2) ** k)), 2**k)
