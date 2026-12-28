# A complete decision procedure for cornered germs, by polar curves

26 December 2026. Built on PR 79's head `0f8a688` (draft, stacked 67 → 70 → 75 → 76 → 77 → 78 → 79;
`main` is `1db47ad`). Nothing on GitHub was changed. Code: [`gitcalculator/polar3d.py`](../gitcalculator/polar3d.py), [`germ3d.py`](../gitcalculator/germ3d.py), [`cone_site.py`](../gitcalculator/cone_site.py); checks in [`experiments/complete_3d/`](../experiments/complete_3d/). User guide: [GERM3D.md](GERM3D.md).

An independent review of §2–§3 (27 December; `complete_3d/review/REVIEW.md` in the project files) found
gaps and five inputs on which the engine failed; the corrections are applied below and marked *(review)*.

Labels as in [RESEARCH_COVER_RULE.md](RESEARCH_COVER_RULE.md): **proved** (proof here, by hand, not
read by anyone else), **checked** (exact computation, or direct maximization in code that does not use
the claim), **refuted**, **open**.

## 0. The answer in one screen

For D, R ∈ Q[x1, x2, x3] on a pointed polyhedral cone C with rational rays (or at an interior point),
with D(0) = R(0) = 0 and (H) D > 0 on C ∖ 0 near 0:

| Statement | Status |
| :--- | :--- |
| ρ(t) = sup{R : D ≤ t} is 0 near 0 or B t^q (1 + o(1)), q ∈ Q_{>0}, B > 0 algebraic; Δ(s) = C(q, B) s^{1/(1−q)} or 0 (Theorem A) | proved; reviewed |
| The maximizer lies on the polar set of its face (Lemma M); polar surfaces reduce to curves (Lemma S); degenerate faces need no curve (Lemma N) | proved; M and S reviewed, N proposed by the review and checked here, not reviewed by a second reader |
| q = min and B = max of the offers of the polar half-branches (Theorem PC) | proved; reviewed |
| The procedure stops on every input with (H) (Theorem T) | proved, corrected after the review |
| (H) is decidable exactly, with the Łojasiewicz exponent L (Proposition H, Proposition H′ with a linear form; Pólya shortcut) | proved; H and H′ reviewed |
| Analytic input: the jet of order ⌈L⌉ has the same response law (Proposition J and corollary) | proved; reviewed (corollary reworded) |
| No finite search decides only where (H) fails | proved (corollary) |
| The exact site: restriction lowers the law, gluing is an exact max, products, stalks need not be laws (S1–S4) | proved; not reviewed |
| `python -m gitcalculator germ3d` decides every such germ with a receipt naming these statements | implemented; checked on 21 named cases, 300 random germs, the review's 9 inputs |
| Dimension ≥ 4 | open |

Every germ that the cover-rule notes proved undecidable by straight covers (CE1, CE2, CE3, RV0, PR2) is
decided, and RH1 and M1 get exact constants: B = (16/17)^{3/4}, C = 432/4913 and B = 2^{−1/2}, C = 1/8.

---

## 1. Setting

C ⊂ R³ is a pointed polyhedral cone with rational rays r_1, …, r_m in cyclic order (the vertex of a
polytope moved to 0). D, R ∈ Q[x1, x2, x3] with D(0) = R(0) = 0 and

  **(H)** D > 0 on (C ∖ 0) ∩ B_ε for some ε > 0.

For small t > 0 and s > 0 put

  ρ(t) = sup{ R(x) : x ∈ C ∩ B_ε, D(x) ≤ t },   Δ(s) = sup{ sR(x) − D(x) : x ∈ C ∩ B_ε }.

Both are germs at 0 that do not depend on ε once ε is small (for small t the set {D ≤ t} ∩ C ∩ B_ε lies in
B_{ε/2}; for small s the maximizers of sR − D tend to 0 because D ≤ sR there). ρ ≥ 0 because x = 0 is
allowed. The law of the germ is q and B with ρ(t) = B t^q (1 + o(1)), or "ρ = 0 near 0".

The **faces** of C are the m rays, the m facets cone(r_i, r_{i+1}) and the interior. For a face F, span F
is its linear span, relint F its relative interior, and ∇_F the gradient of the restriction to span F.

## 2. Structure of the answer (proved)

**Theorem A.** Under (H), either ρ(t) = 0 for all small t, or ρ(t) = B t^q (1 + o(1)) with q ∈ Q_{>0} and
B > 0 a real algebraic number. In the second case

  Δ(s) = C(q, B) s^{1/(1−q)} (1 + o(1)),  C(q, B) = (1 − q) q^{q/(1−q)} B^{1/(1−q)},   if q < 1,

and Δ(s) = 0 for all small s if q ≥ 1 or ρ = 0 (zero response).

*Proof.* ρ is a semialgebraic function of t on (0, t0) (Tarski–Seidenberg: its graph is defined by a
first-order formula with rational polynomials), so it is a Puiseux series in t^{1/N} for small t: either
identically 0 or with a leading term B t^q, B ≠ 0. ρ(t) → 0 by (H) (the set {D ≤ t} ∩ C ∩ B_ε shrinks
to {0} and R(0) = 0), so q > 0 *(review)*. B > 0 since ρ ≥ 0, and B is algebraic because the
coefficients of a semialgebraic Puiseux germ defined over Q are. That the arcs of §3 realize ρ gives the
same conclusion constructively (§3.3). For Δ: maximizers of sR − D for small s have D(x) ≤ s·max R → 0,
so Δ(s) = sup_{t ≤ t1(s)} (s ρ(t) − t) with t1(s) → 0. If q < 1 this is the Legendre-type transform of
B t^q, whose maximum is at t ~ (qBs)^{1/(1−q)}, giving C(q, B) s^{1/(1−q)}; the o(1) in ρ passes to Δ.
If q ≥ 1 (or ρ = 0), s ρ(t) ≤ 2sB t^q < t for 0 < t ≤ t1(s) once s < 1/(2B) and t small, so the sup is
attained at t = 0 and Δ = 0. At q = 1 the threshold is genuinely s < 1/(2B) (Δ(s) > 0 for s > 1/B), so
"small s" depends on B there *(review)*. ∎

So for polynomial data a law always exists; the question is only whether a given procedure finds it.

## 3. The polar reduction (proved)

### 3.1 Where the maximum lives

For a face F of dimension k let P_F = { x ∈ relint F : ∇_F D(x) and ∇_F R(x) are linearly dependent }
(for a ray, P_F = relint F).

**Lemma M.** For small t, every maximizer x* of R on K_t = C ∩ B_ε ∩ {D ≤ t} lies in P_F, where F is the
face with x* ∈ relint F.

*Proof.* K_t is compact and lies in B_{ε/2}, so a maximizer exists and only the constraints of span F and
D ≤ t are active at x*. If D(x*) < t, x* is a local maximum of R on the open set relint F, so ∇_F R = 0.
If D(x*) = t and ∇_F D(x*) ≠ 0, the Lagrange condition gives ∇_F R = λ ∇_F D. If ∇_F D(x*) = 0, the rank is
≤ 1 anyway. ∎ (The apex x* = 0 lies in no listed face; it is a maximizer only when ρ(t) = 0, which Theorem PC
covers by "no offer ⇒ ρ = 0" *(review)*.)

P_F is a real algebraic set. If it is a curve, it has finitely many half-branches at 0, and Lemma M already
reduces ρ to them. When P_F contains a surface (or all of relint F), Lemma S replaces that part by curves.

**Lemma S (surface parts).** Let F be the interior and V(g) an irreducible surface through 0 on which all
2 × 2 minors of [∇D, ∇R] vanish, S its real points in int C. Let ℓ be a linear form with
g ∤ det(∇g, ∇D, ∇ℓ). For small u > 0, every connected component K of S ∩ {D = u} ∩ B_ε contains, in its
closure, a point of the curve V(g, det(∇g, ∇D, ∇ℓ)), of the singular curve V(g, ∇g), or of ∂C, and R is
constant on K's closure. One of ℓ = x1, x2, x3 always works unless D ≡ 0 on V(g): det is linear in ℓ, so if
g divides it for the three coordinates it divides it for every ℓ, ∇D is normal to V(g) along it, and D is
constant, hence 0, on V(g) ∋ 0; then by (H) V(g) has no real point in C ∖ 0 near 0 *(review)*. (The earlier
version also claimed this for a facet with det(∇_F D, ∇_F R) ≡ 0 and for the interior when all minors vanish,
with the curve rank[∇D, ∇ℓ] ≤ 1. That "curve" can be a surface: for D = x3², R = x3 every such minor is a
multiple of x3. Those two cases are Lemma N below, which needs no curve.)

*Proof.* At a smooth point of S where d(D|S) ≠ 0, ∇R ∥ ∇D (the minors vanish on V(g)), so dR vanishes on
the tangent line of the level curve: R is locally constant on the regular part of K. For small u, K has only
finitely many non-regular points (points of V(g, ∇g) and critical points of D|S on the level u lie on curves
through 0 along which D is not constant, so each meets {D = u} in finitely many points); K is a finite
union of arcs joined at finitely many points, R is constant on each arc and continuous, so it is constant
on K and on its closure *(review)*. K lies in the compact set C ∩ closed B_ε and misses |x| = ε for small u.
If K is a closed loop in the regular part, ℓ has a maximum on it, where ∇ℓ ∈ span(∇g, ∇D), i.e. det = 0.
Otherwise K's closure adds limit points outside the regular part: points with ∇g = 0, points with
d(D|S) = 0 (which satisfy det = 0 for every ℓ), or points of ∂C. Points of ∂C lie in a lower face, whose
own sup is taken separately. ∎

**Lemma N (degenerate faces; proposed by the review, proof checked here).** Assume (H). (a) If all 2 × 2
minors of [∇D, ∇R] vanish identically, then for small δ and u every connected component K of
{D = u} ∩ int C ∩ B_δ *(second review: B_δ was missing)* has R constant on its closure, and its closure meets ∂C. (b) If F is a facet with det(∇_F D, ∇_F R) ≡ 0, the same
holds for the components of {D_F = u} ∩ relint F, whose closures meet the boundary rays of F. So such a face
may take Γ_F = ∅: a maximizer x* in such a K is matched by a point y of ∂K in a lower face with
D(y) = D(x*) and R(y) = R(x*), itself a maximizer there.

*Proof.* (a) Let Σ = {∇D = 0}. If Σ met C ∖ 0 arbitrarily close to 0, the curve selection lemma would give an
analytic arc γ in Σ ∩ (C ∖ 0) from 0; along it (D ∘ γ)′ = ∇D · γ′ = 0, so D = D(0) = 0 on γ, against (H). So for
small δ, ∇D ≠ 0 on (C ∖ 0) ∩ B_δ; for small u, {D = u} ∩ int C ∩ B_δ is a smooth surface, ∇R = λ∇D on it, and R
is locally constant, hence constant on K and on its closure. If the closure of K missed ∂C (it misses
|x| = δ for small u), K would be a compact connected surface without boundary in int C; the bounded
component U of its complement lies in conv(K), which lies in C ∩ B_δ and misses 0 (0 is an extreme point of
C and D(0) ≠ u); U is open, so U ⊂ int C. D = u on ∂U, so D has an interior extremum in U or is constant
there: a critical point in (C ∖ 0) ∩ B_δ, a contradiction. (b) is the same in the plane span F (Jordan curve
theorem; relint F is convex). ∎

### 3.2 Theorem PC

For each face F let Γ_F be **any** real algebraic curve (a finite union of half-branches at 0 inside
relint F) that contains the curve part of P_F and, for each surface part, the curves of Lemma S; Γ_F = ∅
for the faces of Lemma N. For a
half-branch γ(τ) → 0 (τ → 0+) in relint F put D(γ(τ)) = a τ^α (1 + o(1)) (a > 0 by (H)) and, unless
R ∘ γ ≡ 0, R(γ(τ)) = b τ^β (1 + o(1)). Say γ **offers** (β/α, b a^{−β/α}) when b > 0.

**Theorem PC.** ρ(t) = 0 for small t if no half-branch of ⋃_F Γ_F offers anything. Otherwise
q = min of the offered exponents and B = max of the constants offered at q.

*Proof.* Lower bound: a half-branch γ that offers (β/α, b a^{−β/α}) is an arc of C; along it D is
increasing for small τ, so {τ : D(γ(τ)) ≤ t} is an interval [0, τ(t)] and ρ(t) ≥ R(γ(τ(t))) =
b (t/a)^{β/α} (1 + o(1)). Upper bound: by Lemma M the maximizer x*(t) lies in some P_F; if it lies on the
curve part, it lies on a half-branch γ ⊂ Γ_F with D(x*) ≤ t; if it lies on a surface part, by Lemma S
R(x*) equals R at a point of Γ_F (or of a lower face) with the same value of D; on a face of Lemma N, at
a point of a lower face with the same value of D, which is again a maximizer, so the argument goes down the
faces. On a half-branch with
b > 0, R increases with τ near 0, so R ≤ b (t/a)^{β/α} (1 + o(1)) on its part with D ≤ t; on one with
b < 0 or R ≡ 0, R ≤ 0 there. There are finitely many half-branches, so ρ(t) is at most the largest of
these, plus o of it. ∎

Two remarks that the algorithm uses:

- **Any superset is fine.** Γ_F may contain extra curves: every half-branch of Γ_F is an arc of C, so its
  offer is a valid lower bound. Only the inclusion of the polar curve matters. So projections, resultants
  and combinations that add components never cause a wrong answer.
- **Higher dimensions are open** *(review)*. Lemma M and Lemma N are dimension-free. Lemma S in
  dimension n ≥ 4 replaces level curves by level sets of dimension ≥ 2 on polar strata, where "max of ℓ"
  gives a polar set of dimension ≥ 1 that may again contain non-curves; the recursion this needs is not
  written. Everything here is for n ≤ 3.

### 3.3 The algorithm (implemented in [`polar3d.py`](../gitcalculator/polar3d.py))

0. **Hypotheses.** D(0) = R(0) = 0 and (H) are tested exactly (§3.4); if R ≡ 0, ρ = 0.
1. **Rays.** D(τ r_i), R(τ r_i) are polynomials in τ; read off (α, a, β, b).
2. **Facets.** In plane coordinates x = a r_i + b r_{i+1}, the polar curve is
   J = ∂_a D_F ∂_b R_F − ∂_b D_F ∂_a R_F = 0. If J ≡ 0 the facet contributes nothing (Lemma N (b)). Otherwise
   the irreducible factors of J through 0, without a and b, are plane curves; their real half-branches with
   a > 0, b > 0 come from the real Newton–Puiseux algorithm (step 4).
3. **Interior.** The 2 × 2 minors of [∇D, ∇R]. If all vanish, the interior contributes nothing (Lemma N (a)).
   Otherwise g = their gcd; the curve part is V(minors/g); for each irreducible factor g_i of g through 0,
   add V(g_i, det(∇g_i, ∇D, ∇ℓ)) for the first ℓ ∈ {x1, x2, x3} with g_i ∤ det (none: skip, Lemma S) and
   V(g_i, ∇g_i). Each such curve V(e_1, …, e_r) is computed as follows. First each e_j is replaced by the
   product of its distinct irreducible factors that vanish at 0 (the others are units near 0 and do not
   change the germ of the set at 0); an e_j left with no such factor makes the set empty near 0, and an
   e_j that is a multiple of another e_i is dropped (V(e_i) ⊂ V(e_j)). Then: a rational change of coordinates
   x = Ay; two equations a, b with gcd 1, taken first as a pair (e_i, e_j) of the equations themselves,
   lowest degrees first, and only after that as random combinations of all of them (V(e_i, e_j) is a curve
   containing the set, and extra components are allowed by the superset principle); the resultant h = Res_Z(a, b) ∈ Q[P1, P2]; for each irreducible
   factor h_i through 0, the lift Z = −s_{k,k−1}/(k s_{k,k}) from the first subresultant S_k of (a, b), of any
   order k, that does not vanish on V(h_i), accepted only when S_k is exactly s_{k,k}(Z − z)^k modulo h_i and
   a leading coefficient survives on V(h_i) (otherwise: the next projection); the real half-branches of h_i
   (both signs of P1, and the line P1 = 0 when h_i = P1), lifted. Lifted arcs with Z → 0 that lie in the open
   cone (every facet form has a positive leading coefficient) are kept.
4. **Real Newton–Puiseux**, exact. For f(t, Y) over a real number field K = Q(θ) (a defining polynomial and
   an isolating interval of the real root θ), walk the Newton polygon; for each edge of slope μ = p/q factor
   the edge polynomial over K (`nffactor`); for an irreducible factor of degree ≥ 2, the real roots are the
   real roots ω of the absolute polynomial of K(c) (`rnfequation`, ω = c + kθ) whose image of θ is θ,
   decided by isolating every real root of that rational polynomial (Sturm count plus intervals; when the
   1100-bit approximations cannot separate two roots, by exact Sturm bisection, which depends on no
   precision) and enclosing the image of θ in θ's interval *(review: this replaces a test |Im z| < 10⁻²⁰⁰;
   see §5 for an input where that test and the working precision went wrong)*; substitute
   t ↦ t^q, Y ↦ t^p(c + Y) exactly, and recurse until the root is simple; then the tail is a power series by
   the implicit function theorem, computed by Newton's iteration in K[[t]]. Every coefficient is exact.
5. **Leading terms.** Along each arc, D, R and the facet forms are power series with exact coefficients in
   the arc's field; the first nonzero coefficient is found by exact zero tests. When no nonzero term
   appears within the computed precision, either the function vanishes on the component (tested exactly:
   divisibility in Q[P1, P2] or reduction modulo h_i in Q(P1)[P2]) or the precision is doubled.
   Signs are decided exactly: interval evaluation of the element on θ's isolating interval, halved until the
   enclosure excludes 0, which happens because the element is exactly nonzero *(review: this replaces a
   300-digit evaluation that refused |b| < 10⁻²⁵⁰)*.
6. **Answer.** Theorem PC. Each offer's B is an exact real algebraic number: B^v = b^v/a^u ∈ K, its minimal
   polynomial over Q from the characteristic polynomial, its root isolated by the enclosure of step 5, then
   the v-th root. Offers at the same q are compared exactly *(review: this replaces a numerical max, which
   returned B = 1 instead of 1 + 10⁻⁴⁰⁰)*.

**Theorem T (termination; proved, corrected after the review).** For every input satisfying (H), steps
0–6 stop and return the law, provided the projections and combinations of step 3 are drawn from a sequence
that leaves every proper Zariski closed set (for instance all integer matrices and vectors enumerated by
height).

*Proof.* Each face gives finitely many curves: in step 3 one of x1, x2, x3 works for each g_i unless D ≡ 0
on V(g_i), in which case by (H) V(g_i) has no real point in C ∖ 0 near 0 (Lemma S); faces where everything
degenerates contribute nothing (Lemma N). Newton–Puiseux stops on a squarefree polynomial: along a branch the
multiplicity of the edge root drops to 1 after finitely many steps (the multiplicity is nonincreasing and
cannot stay constant forever for a reduced curve); the real-root step is a finite exact computation. The
projection step fails only for (A, a, b) in a proper Zariski closed set (non-birational projection onto
some component, vanishing leading coefficients, a component on the vertical line, a common factor of a and
b); a sequence that leaves every proper closed set reaches an accepted draw, and since every acceptance test
is exact, the accepted draw is correct. *(The earlier version said a moment curve with integer parameters
does this. That is false: the moment curve is itself a proper algebraic set (review).)* In step 5,
D ∘ γ ≢ 0 by (H), R ∘ γ ≡ 0 or not is decided exactly, so doubling the precision ends; each sign
computation ends because the element is nonzero; the comparison of two B's ends because they are distinct
real algebraic numbers or equal (decided by a gcd). ∎

**What the code does instead of "ends" (caps; second review).** Every loop that the proof lets run until it
stops has a cap in the code, after which it raises and `germ3d` says UNDECIDED; none of them can produce a
wrong answer:

| Step | Cap |
| :--- | :--- |
| projections and equation pairs (step 3) | 3 pairs × 4 projections, then 12 draws from a small range and 48 from growing ranges |
| series precision (steps 4–5) | doubled up to 4096 terms in every loop, including the inside test and the lift on an interior arc (512 for a lift that vanishes along a branch) |
| a sign in a number field, a field element's real value (step 5) | 4000 rounds of 8 halvings of θ's interval (about 32 000 bits) |
| which real root of an extension field restricts to θ (step 4) | 4000 rounds of 8 halvings of both intervals |
| a comparison of two real algebraic numbers | 100 000 refinement steps |
| an isolated power B^{1/v}, a sum or a product of real algebraic numbers | 2000 narrowings |
| real roots of a rational polynomial | approximations at 1100, 2200, 4400 and 8800 bits, each certified by Sturm counts; then exact Sturm bisection (which ends for every squarefree polynomial), capped at 40 000 counts or 120 s |

The second review reached none of these caps on any input (signs were right down to |e| ≈ 10⁻⁶⁸⁹⁰). The third
review found that the series loops of an interior arc and the bisection had no cap (they ended mathematically, not
in bounded time); both are capped now. So the code is a faithful implementation with caps, not an unbounded search.

**Inputs the engine refuses.** A 3-dimensional cone needs at least three rays, none zero, no two positive
multiples of each other, no two neighbours proportional, and a linear form positive on every ray (no line in the
cone); `Germ` and `cone_site.Cone` raise otherwise. Before the third review a repeated ray gave a zero facet
normal, every interior arc was then judged outside the cone, and `germ3d` said PROVED with a wrong law. (H) shown
to fail raises `HypothesisFails` (a `ValueError`); any other exception is a failure to compute.

### 3.4 Checking (H), and analytic input (proved)

**Proposition H (an exact test of (H)).** Put N = |x|². For small r, min{D(x) : x ∈ C, N(x) = r} is attained
on the polar curves of (N, D) in the faces of C (Lemma M with an equality constraint; for N the rank
condition is "x and ∇D are dependent"). So (H) holds if and only if, along every half-branch at 0 of those
curves, D ∘ γ ≢ 0 and its leading coefficient is positive; and then D ≥ c|x|^L on C near 0 with
L = max over the half-branches of 2·ord D / ord N, and no smaller exponent works.

*Proof.* As Lemma M and Theorem PC with the roles of the two functions exchanged and an equality
constraint: the minimizer x*(r) of D on C ∩ {N = r} lies in P_F for (N, D) on its face, and on a half-branch
N is increasing, so D(x*(r)) is the smallest of finitely many Puiseux germs D(γ(τ(r))). ∎

**A fast sufficient test (proved).** If the lowest homogeneous part D_d of D is > 0 on C ∖ 0, then (H) holds
with L = d (D ≥ (m/2)|x|^d near 0 with m = min D_d on the unit sphere in C, and D = O(|x|^d), so no smaller
exponent works). Positivity of D_d is certified exactly by Pólya's theorem: split C into simplicial cones
by a fan from its first ray; on each, H(a, b, c) = D_d(a r_0 + b r_i + c r_{i+1}) is > 0 on the closed simplex
iff every coefficient of (a + b + c)^N H is > 0 for some N. `check_H` tries N = 0, 1, 2, 4, …, 64 first and
falls back to the polar test when no certificate is found (always when D_d vanishes somewhere in C, as for
CE1). On PR2's D = x1⁶ + x2⁶ + x3⁶ the certificate is found at N = 4 in milliseconds, where the polar test
exhausts PARI's 3 GB stack.

**Proposition H′ (the same test with a linear form; proved; reviewed by the third review of PR 81).** Let ℓ = c · x with c · r_i > 0 for
every ray (the sum of the inward facet normals does this: a ray lies on exactly two facets and every other
normal is positive on it). Then C ∩ {ℓ = r} is compact for r > 0, and Proposition H holds with ℓ in place
of N = |x|² and L = max over the half-branches of ord D / ord ℓ. *Proof.* The proof of Proposition H uses
only that N is a constraint whose slices of C are compact and shrink to 0, that ∇_F N ≠ 0 on relint F (the
constraint qualification), and that N is comparable to a power of |x| on C. For ℓ: the slices are compact
because C is pointed; ∇_F ℓ is the projection of c to span F, which is nonzero because ℓ > 0 on F ∖ 0; and
m|x| ≤ ℓ ≤ M|x| on C with m = min of ℓ on the unit sphere in C > 0. On faces where the rank condition holds
identically, Lemma N applies with ℓ in place of D (its proof needs only that the constraint has no
critical point on C ∖ 0, and ℓ has none). ∎ The polar curves of (ℓ, D) are cut out by the 2 × 2 minors of
[c, ∇D], of degree deg D − 1, against degree deg D for [x, ∇D]: on SW1's D = x1²x2² + x1⁶ + x2⁶ + x3⁸ the
test takes 0.2 s against 274–389 s with |x|², and on D = x1⁶ + x2⁶ + x3⁶ (where the |x|² test exhausted
PARI's 3 GB stack: 13 polar lines) the polar set of (x3, D) is the axis alone. `check_H` uses ℓ; the |x|²
version stays available as `method="sphere"`; the two give the same verdict and the same L on all 221 germs where both
finished (third review; the list is in §5).

`check_H(D, rays)` implements both (the polar test with the same code as §3.3). Checked: L = 6 for CE1 and CE2, L = 4 for
x1² + x2² + x3⁴; it reports the failures of (x1² + x2² − x3²/4)² (D ≡ 0 on a polar arc) and of
x1⁴ + x2⁴ − x3⁴/100 + x3⁶ (D < 0 on a polar arc).

**Proposition J (finite determinacy).** Let D, R be analytic near 0 with D ≥ c|x|^L on C near 0, and let
j^K f be the Taylor polynomial of order K. For every K ≥ L, the pair (j^K D, j^K R) satisfies (H) and has
the same law as (D, R): the same q and B when q < 1, and zero response when q ≥ 1 or ρ = 0.

*Proof.* On C near 0, |D − j^K D| ≤ M|x|^{K+1} ≤ (M/c)|x|^{K+1−L} D, so j^K D = D(1 + o(1)) (and j^K D > 0, so
(H) holds), and |R − j^K R| ≤ M|x|^{K+1} ≤ M' D^{(K+1)/L} with (K+1)/L > 1. Write ρ, ρ′ for the two pairs.
For every ε > 0 and small t: {j^K D ≤ t} ⊂ {D ≤ (1 + ε)t}, so ρ′(t) ≤ ρ((1 + ε)t) + M″t^{(K+1)/L}, and the same
the other way round. If q < 1, B t^q dominates t^{(K+1)/L}, so ρ′(t) = B t^q (1 + O(ε) + o(1)) for every ε:
the same q and B. If q ≥ 1 or ρ = 0, then ρ′(t) = O(t^{min(q, (K+1)/L)}) with exponent ≥ 1, so ρ′ is not a
power law with exponent below 1 either, and Theorem A gives zero response for both. ∎

**Corollary (analytic input).** For an analytic germ given by its Taylor coefficients, the procedure
"for K = 2, 3, 4, …: test (H) and compute L_K for j^K D by Proposition H; stop at the first K with
(H) and L_K ≤ K, and decide (j^K D, j^K R) by Theorem PC" stops if and only if D satisfies (H), and
then returns the **response law** of (D, R): q and B when q < 1, zero response otherwise *(review: when q ≥ 1 or ρ = 0
the jet's (q, B) can differ from that of (D, R): D = |x|², R = x3⁵ stops at K = 2 with j²R = 0, so ρ = 0 for the jet while
ρ(t) = t^{5/2} for (D, R); both are zero response; to get ρ's own law, continue to K ≥ L·max(1, q) + 1)*. *Proof.* If (H) holds for D with exponent L, then for K ≥ L the jet
j^K D satisfies (H) with the same exponent L (it is D(1 + o(1))), so the loop stops by K = ⌈L⌉; when it
stops at K with L_K ≤ K, D ≥ (c/2)|x|^{L_K} for the same reason, and Proposition J applies. If (H) fails
for D, every jet either fails (H) or has L_K > K. ∎

So the inputs on which **no finite search can decide** are exactly those outside the problem: D with a zero
in C ∖ 0 arbitrarily close to 0 (or D < 0 there). For polynomial input the loop is not needed.

## 4. Where the earlier methods stop, and why this one does not

Earlier notes decide a germ by Theorem 3 (the face law) in the charts of a cover. That needs (N1) and (N2)
(or Proposition G's single cut) in every piece, and the cover-rule note proves that no straight cover gives
them for CE1, CE2, CE3, RV0 and PR2, and that curved charts that are diffeomorphisms cannot help for CE1
(§2.4, §7.3, §7.5, §8.3, §8.4 there). Those results stand: they are statements about covers. They are not
obstructions to deciding the germ.

Why the polar method does not meet them: a cover has to make *every* weight of *every* piece behave (no
zero of a face part below the cut), including weights that carry nothing. The polar method looks only where
the supremum can be attained. In each of the five counterexamples the maximizing arcs are simple:

| Case | Why covers fail | Where the polar method finds the law |
| :--- | :--- | :--- |
| CE1 | D's lowest form vanishes on a round cone (Lemma F) | the minors of [∇D, ∇R] share the factor x1² + x2² − x3²/4: a polar *surface*; Lemma S's level curves on it give the rays of the round cone, D = x3⁶, R = x3 |
| CE2 | a curved valley x1 = x3² through a forced ray | with R = x3 the polar curve is ∂1D = ∂2D = 0, which is the valley (h², 0, h) itself |
| CE3 | a valley leaves the zero plane tangentially (an arc in S₊) | the polar curve contains the axis, D = x3⁸ |
| RV0 | a curved R-valley below the cut at the axis | a polar branch runs along the channel x1 = x3², x2 = 0 (it is not the channel itself), with R ~ x3⁵ and D ~ x3⁶ |
| PR2 | an arc of zeros of R's edge polynomial | the polar curve contains the axis |

What the polar method gives up: it says nothing about covers, and its arithmetic is heavier (number fields,
resultants of degree about deg D · deg R squared), so it is a decision procedure beside the calculator, not a
replacement for its fast standard-library path.

## 5. Checks

All numbers from the corrected engine (head of the branch) unless marked "first pass".

**Named cases (21).** `germ3d` proves every one with the expected exponent and constant: E1–E4, N1–N3,
K1, K2, CE1–CE3, M1, RH1, RV0, DG1, DR1, SW1, PR1, PR2, boundary-sup-3d. Direct maximization
(`direct3d.py`, which knows nothing about polar curves) gives ratios to C s^γ within 10⁻⁴ of 1 on all
power laws at s = 10⁻⁷ (within 10⁻⁶ except M1, 0.99993, whose correction is O(t^{1/4})). The independent review derived the laws of CE1, CE2, CE3, RV0, DG1, DR1, PR2, RH1,
M1 by hand and found the same (q, B).

**The review's inputs (9).** T2, D = R = (x1 + x2 + x3)², T3, TB1, T5, R ≡ 0 (all failed before the
review's fixes), AD1, LR1, LR2: all now give the review's hand-derived laws, exactly (TB1: B = 1 + 10⁻⁴⁰⁰;
T5: B = 10⁻³⁰⁰). They are regression tests.

**300 random germs** (`families.py`: valleys, round zero cones, curved channels of R, the menus that make
straight covers fail; square and kite cones).

| | First pass (before the review) | After the review (Dec 27) | Present engine (Dec 28) |
| :--- | ---: | ---: | ---: |
| decided | 287 | 299 | 300 |
| power law with q < 1 | 156 | 159 | 160 |
| q ≥ 1 (zero response, exact q and B) | – | 100 | 100 |
| ρ = 0 | – | 40 | 40 |
| timeouts | 10 (600 s) | 1 (seed 231, 1200 s) | 0 (1200 s limit) |
| errors | 3 | 0 | 0 |
| total engine time | – | 19,087 s | 3,867 s |

The present engine (pairs of the equations' factors through 0 in step 3, Proposition H′ for (H)) gives,
on all 299 germs that the Dec 27 run decided, the same q, the same minimal polynomial of B and the same
isolated root; seed 231 is new: q = 1/4, B = 2, attained along (x1, −x1²/2, x1), where D = x1⁴ + O(x1⁵) and
R = 2x1 (direct maximization: 0.99599, 0.99912, 0.99981 at s = 10⁻⁴, 10⁻⁶, 10⁻⁸). The first two runs agree on q and on B's minimal polynomial for all 287 germs that both decided; the
Dec 27 run decided 12 more. Exponents seen: 1/8 … 13/4 (26 values); B has degree up to 24 (seed 27).

**Direct maximization against the laws.** First pass, at s = 10⁻⁴, 10⁻⁶, 10⁻⁸: median |direct/pred − 1| =
1.9·10⁻⁵ on the power laws. 34 germs had a ratio outside [0.99, 1.01] at s = 10⁻⁸. For all 34, the exact
lower bound along the carrying arc (`arc_lower.py`: the Puiseux arc rounded to rationals, tested exactly
inside the cone, sR − D evaluated exactly) tends to 1, from below or above as the o(1) term dictates; at
s = 10⁻¹² the ratios lie in [0.943, 1.019] and move toward 1 (seed 37, the slowest, has q = 1/8). Three
germs (238, 256, 261) have maximizers in channels too thin for the direct grid, which returns 0; the arc
gives 1.000000, 1.000000 and 0.999999. Seed 27 (degree 24): 1.040, 1.011, 1.0029, 1.0008, 1.0001 at
s = 10⁻¹², 10⁻¹⁶, 10⁻²⁰, 10⁻²⁴, 10⁻³⁰. No zero-response germ has a positive direct value at s = 10⁻², 10⁻⁴,
10⁻⁶ (one apparent exception, seed 170, was a float point just outside the cone; the exact inside test
removed it), including the 5 newly decided q ≥ 1 germs.

**Exact real roots (an input where the old code went wrong).** Take the quadrant, D = (x1 + x2)⁸ and R built
so that on each level of D the maximizers lie on the two lines x2 − x1 = ±s(x1 + x2)/(1 ∓ s),
s = 10^{−350}/√2 (J's factor (x2 − x1)² − 2·10^{−700}x1², edge polynomial (c − 1)² − 2·10^{−700}; R carries a
factor 10^{1400} so that B is of order 1). The two roots of the edge polynomial differ by 2.8·10^{−350},
below the 1100-bit working precision. The code before the review returned the same embedding twice (one
branch lost, the other duplicated) and its 300-digit B was 7·10^{−310} from the truth, while the two
candidate maxima differ by 2.4·10^{−351}; turning that B into an exact constant then failed. The present
code isolates the two roots by Sturm bisection, and its exact B is the larger value R(u₋), with R(u₊)
outside its interval. Separately, the old test |Im z| < 10^{−200} counted 4 real roots for
(X − 1)⁴ − 5·10^{−820}, which has 2 (the complex pair has imaginary part about 1.5·10^{−205}); in the old code
this made duplicate branches rather than a wrong law. A scan of 128 near-multiple-root polynomials of this
kind found no other mismatch. Both inputs are regression tests.

**The second review's probes** (`complete_3d/review_pr81/` in the project files; reviewed at 2f233d0, rerun on
the present head). Fixed and now right: the quadrant germ D = c1x1²x2 − 2x1x2² + c3x2³ + x1⁴ with polar
branches 2.8δ apart gave OUTSIDE at δ = 10⁻³⁰⁰ (an arithmetic failure inside the (H) test was read as "(H)
fails"); it is now PROVED, q = 1/3, B = 0.908560296416…, at δ = 10⁻¹⁰⁰, 10⁻²⁰⁰ and 10⁻³⁰⁰, and an arithmetic
failure there now gives UNDECIDED. Real roots of X² − 3·10⁻⁵⁶⁰ (down to −3·10⁻⁸⁰⁰), (X − 1)² − 2·10⁻⁶⁰⁰ (down
to −2·10⁻⁸⁰⁰) and X³ − 3·10⁻⁶⁰⁰X are isolated (they raised before). The cubic near-tie D = |x|² on the quadrant
with two maximizing rays 2.8δ apart is PROVED with q = 3/2 and the direct search's B for δ = 10⁻⁵ … 10⁻⁶⁰ (it was
UNDECIDED from δ = 10⁻³⁰). The square root of the root of (x − 2)² − 2·10⁻²ᵏ in (2, 3) works for 2k up to 200. Rays
out of cyclic order are refused before the Pólya test (it certified D = x3³ + 2x2(x2² − x1²), which is −1 at
(0, −1, 1)). RealAlg.sign returns 0 for an isolated zero. The receipt marks an arc as carrying the law by exact
comparison of B, not as doubles. Unchanged and right: exact signs down to |e| ≈ 10⁻⁶⁸⁹⁰, lifts of order 5, 7, 9,
11, the degree-17 near-tie (3 ∓ ε)^{−1/17} at ε = 10⁻²⁰ and 10⁻³⁰⁰, and the S1–S4 checks against hand laws.

**The third review** (`complete_3d/review_pr81_3/` in the project files; reviewed at 58c430a). Proposition H′,
the bisection fallback's correctness, step 3's pairs, seed 231 and the eight fixes of the second review hold. The
linear and the |x|² test of (H) give the same verdict and the same L on 221 germs (25 hand-made edge cases, 60
random signed D, 77 near-boundary D, 60 family germs; 4 more did not finish with |x|² in 150–240 s), and ℓ gives
L = the Pólya degree on all 24 family germs with a certificate. Pairs and random combinations in step 3 give the
same law on all 35 of seeds 1–37 where both finished (380 s against 1234 s); of 158 arcs from pairs, 24 lay on
extra components, none above the law. Seed 231 was proved by hand (q = 1/4, B = 2). Fixed after it: repeated
or proportional rays (wrong PROVED verdicts: on the square with a ray listed twice, E1 gave q = 1/2, CE1 gave
q = 1/4, B = 1.1547, and (x1² + x2² − x3²/4)² − x3⁶, where (H) fails, was PROVED; all are now refused), the cost
and the cap of exact root isolation (T₈·((X − 1/7)² − 10⁻¹⁶⁰⁰), cluster 2·10⁻⁸⁰⁰: 21 s, did not finish in 600 s;
T₂₀·((X − 1/7)² − 10⁻⁶⁰⁰), degree 22: 41 s, its Sturm sequence alone took 129 s; T₂₀·((X − 1/7)² − 10⁻¹⁶⁰⁰): 251 s,
did not finish in 41 min), the receipt of a B with coefficients over 4300 digits (the second review's germ at
δ = 10⁻⁶⁰⁰: now a receipt), a separate exception for "(H) fails", and PARI errors in the first pass of root
isolation (now passed to the exact fallback).

**Against the straight-cover calculator** (first 11 seeds; stopped because each took up to 900 s): 9 decided
by a cover, all with the same q and B; 2 decided by no cover.

**Running time** of `germ3d` end to end (test of (H), engine, exact constants), one core:

| | median | 90 % | max | under 10 s | under 60 s |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 300 random germs (degrees 4–8 in D, 1–6 in R) | 1.8 s | 47 s | 198 s | 219 | 280 |
| 21 named cases | 0.1 s | 2.6 s | 87 s (DR1) | 20 | 20 |

(On Dec 27, before step 3 took pairs and (H) took a linear form: 10.8 s, 160 s, 1094 s on the random germs
and 0.4 s, 33 s, 390 s on the named cases.)

The cost is in exact elimination: the two subresultants and the resultant over Q[P1, P2] and its
factorization take about 90 % of the engine's time. Before Proposition H′, the polar test of (H) dominated on
SW1 and CE3 (389 s and 33 s, against 0.2 s for the law); with a linear form it takes 0.2 s and 0.03 s. No
pruning is needed for correctness or speed in these runs.

## 6. Relation to the literature, and what is new

What I compared with (a short search, not a survey; I could not identify which 2020 paper by Phạm the
brief meant):

- **Decidability in principle is classical.** ρ is semialgebraic, so its exponent and coefficient can be
  found by quantifier elimination (Tarski–Seidenberg; e.g. Bochnak–Coste–Roy), and exponents of Łojasiewicz
  type are rational for the same reason. Theorem A is this observation.
- **Polar curves and arcs for Łojasiewicz exponents** are the standard tool: Teissier's polar invariants,
  Kuo and Lu, and Kuo–Parusiński's Newton polygon relative to an arc
  ([Kuo–Parusiński](https://math.univ-cotedazur.fr/u/parus/publis/newton.pdf)). Lemma M is the
  real, constrained version of the fact that the extremal arcs lie on the polar curve.
- **Đinh, Guo, Nguyễn, Phạm, [arXiv 2405.06302](https://arxiv.org/pdf/2405.06302)** (2024) give explicit
  formulas and an algorithm (BiLojEx) for the Łojasiewicz exponent of one real analytic germ with respect to
  another, **in two variables**, by curve selection, Newton–Puiseux roots and Kuo–Parusiński's sliding.
  [Hoang–Nguyen, arXiv 2603.15532](https://arxiv.org/pdf/2603.15532) do separation exponents in the real
  plane, without a termination proof for their sliding.
- **Polar varieties in real algebraic computation** (Bank, Giusti, Heintz, Safey El Din, Schost,
  [arXiv 0910.1476](https://arxiv.org/abs/0910.1476v1)) use the same rank condition to find points on real
  varieties.

What is new here, as far as that search goes (proved by hand, not reviewed):

1. The quantity is not a two-sided exponent |g| ≤ C|f|^θ: it is the one-sided supremum of R under D ≤ t,
   on a polyhedral cone, and the answer includes the constant B (hence C for Δ), not only the exponent.
2. A procedure in **three variables** with a termination proof (Theorem T) and an exact implementation, with
   the two devices that make it work: any curve containing the polar curve may be used (§3.2), and polar
   surfaces are replaced by curves (Lemma S; needed for CE1, where the maximizers fill a cone).
3. An exact test of the hypothesis (H) and finite determinacy for analytic input (§3.4), which together say
   precisely where no finite procedure can decide: only where (H) fails.
4. For this repository: every germ that the cover rule proved undecidable by straight covers is decided, and
   two laws that were known only by their exponent now have exact constants (RH1: B = (16/17)^{3/4},
   C = 432/4913; M1: B = 2^{−1/2}, C = 1/8; both confirmed by direct maximization, §5).

None of the ingredients is new; the combination, the constant, the cone and the 3D implementation are what I
did not find elsewhere. A specialist could know a reference I missed.

## 7. The exact site (proved; implemented in [`cone_site.py`](../gitcalculator/cone_site.py))

Fix D, R satisfying (H) on a pointed cone C ⊂ Rⁿ (n ≤ 3). The **site** is the set of closed pointed
polyhedral subcones σ ⊆ C, ordered by inclusion; a **cover** of σ is a finite family σ_1, …, σ_k ⊆ σ with
∪σ_i = σ (`covers()` checks this exactly: polygon clipping on the section x_n = 1, interval sweep for n = 2).
The **section** over σ is the law ℓ(σ) of (D, R) on σ (Theorem A: zero, or q ∈ Q_{>0} and B > 0
algebraic). Laws are **totally ordered** by the size of ρ for small t:

  zero < every power law;  (q, B) < (q′, B′) ⟺ q > q′, or q = q′ and B < B′.

It is the order of the leading terms: ℓ < ℓ′ implies ρ < ρ′ for all small t, and ρ ≤ ρ′ for all small t
implies ℓ ≤ ℓ′ (for q ≠ q′ the smaller exponent dominates; for q = q′ the constants decide). The converse
of the first fails: R = x3 and R = x3 + x3² on the square cone with D = |x|² have the same law (1/2, 1), but
ρ′ > ρ *(second review; the earlier wording said "iff")*. It is a dense total order without a least power law.

**Proposition S1 (restriction).** σ′ ⊆ σ implies ℓ(σ′) ≤ ℓ(σ). *Proof.* ρ_{σ′} ≤ ρ_σ pointwise (a supremum
over a smaller set). ∎ So restriction is a monotone map, not a copy: ℓ(σ′) can be strictly smaller (checked: CE1
on the square cone has q = 1/6, B = 1; on the subcone with rays (3,3,5), (4,3,5), (4,4,5), (3,4,5), which
misses the round cone of maximizers, `germ3d` proves q = 1/4, B = (100/47)^{1/2}, by hand 0.47^{−1/2} from
D ≥ (0.47 x3²)² at the ray (3,3,5)).
What restriction keeps is only the upper bound. The q ≥ 1 caveat of PR 78 concerns the cover calculator,
which reports every q ≥ 1 piece as "zero response" with a lower bound q̂ and no B. In the quotient where
zero and all laws with q ≥ 1 form one class Z, Z is a down-set, so S1 and S2 hold in the quotient too; but
the quotient forgets q and B on Z, so a glued Z cannot be refined to an exact q ≥ 1 law from Z pieces.
The site module keeps exact q ≥ 1 laws (the polar engine computes them), so nothing is lost there.

**Proposition S2 (gluing; the sheaf condition).** For a cover σ = ∪σ_i, ℓ(σ) = max_i ℓ(σ_i): the smallest q
among the pieces, and the largest B among the pieces with that q (zero if every piece is zero).
Equivalently, the presheaf of certificates 𝒞(σ) = {U : ℓ(σ) ≤ U} satisfies 𝒞(σ) = ∩_i 𝒞(σ_i), so it is a
sheaf for finite covers. *Proof.* ρ_σ(t) = max_i ρ_{σ_i}(t) for every t, because a supremum over a finite
union is the maximum of the suprema. If ρ_i = B_i t^{q_i}(1 + o(1)), the maximum of finitely many such germs
is B t^q (1 + o(1)) with q = min q_i and B = max{B_i : q_i = q}; zero pieces do not contribute. The
certificate form is the definition of max in a total order. ∎ This is equality, not a tolerance: it
replaces the toy's 35 % `gluing_ok` with an exact identity, and Theorem PC's "max over faces" is the special
case of the cover of C by its faces' stars. `germ3d --interior n` is S2 on the 2ⁿ orthants.

**Proposition S3 (products of separable blocks).** Let σ = σ_A × σ_B in a splitting x = (y, z) and
D = D_A(y) + D_B(z), R = R_A(y) + R_B(z), each pair satisfying (H) on its block. Then
ℓ(σ) = ℓ_A ⊗ ℓ_B, where ⊗ is: zero is the unit; if q_A ≠ q_B the law with the smaller q; if q_A = q_B = q < 1,
B = (B_A^γ + B_B^γ)^{1/γ} with γ = 1/(1 − q), i.e. C = C_A + C_B for Δ; if q_A = q_B = q ≥ 1, B = max(B_A, B_B).
*Proof.* Δ_σ(s) = sup_y (sR_A − D_A) + sup_z (sR_B − D_B) = Δ_A(s) + Δ_B(s) exactly. For q < 1 on both sides,
Theorem A turns this into the statement on (γ, C): the larger Δ exponent wins, and on a tie the C's add;
C ∝ B^γ inverts to the formula for B. If one side has q ≥ 1 or is zero, its Δ vanishes for small s, and
ρ_σ(t) = sup_{t_A + t_B ≤ t} ρ_A(t_A) + ρ_B(t_B) is then dominated by the side with q < 1 (if any). When
both have q ≥ 1, t ↦ B t^q is convex, so the sup over t_A + t_B = t of B_A t_A^q + B_B t_B^q is at an endpoint:
max(B_A, B_B) t^q (1 + o(1)); with unequal q ≥ 1 the smaller q dominates as before. ∎ Checked: the
bridge note's tie (2, 1/4) ⊗ (2, 1/4) = (2, 1/2) in its (exponent of Δ, C) notation, and the
tests in `tests_numeric/test_germ3d_numeric.py` against direct maximization of the product germ.

**Proposition S4 (stalks).** For a direction v ∈ C, the laws ℓ(σ) over cones σ ∋ v shrinking to v decrease,
and their infimum exists in the Dedekind completion of the order, but **need not be a law**. *Example.*
D = |x|², R = x1, v = e3, σ_θ = the square cone of half-width tan θ around e3. Then ρ_{σ_θ}(t) = sin θ′ ·
t^{1/2} with θ′ → 0 as θ → 0 (the largest x1/|x| on σ_θ), so ℓ(σ_θ) = (1/2, B_θ) with B_θ ↓ 0. Every
(1/2, B) with B > 0 eventually lies above, every law with q > 1/2 lies below; the infimum is the cut
"q = 1/2, B → 0", which is not a law, and there is no largest law below all ℓ(σ_θ). *Proof.* Monotonicity is
S1; the example is a direct computation (the sup of x1 on {|x|² ≤ t} ∩ σ_θ is at the boundary of σ_θ). ∎
So a framing that takes stalks to be laws is wrong for this site; `GermSite.stalk_sequence` returns the
sequence of laws instead of a value. Nothing in Theorem PC needs stalks: it uses finitely many half-branches,
each a finite piece of exact data, and S2 over the faces.

**What the module checks exactly.** `GermSite.check_gluing(σ, cover)` verifies the cover, computes every
piece's law with the polar engine and compares max_i ℓ(σ_i) with ℓ(σ) as real algebraic numbers;
`check_restriction` compares ℓ(σ′) ≤ ℓ(σ). Tests (all pass): CE1 and CE2 over a star cover, a twice-refined
cover and a diagonal cover; a refinement test on the N2 channel; the Fisher quadrants (laws 0, (2, 1/8),
(2, 1/8), (2, 1/4) glue to (2, 1/4)); products and the tie; and the stalk sequence of the example above with
B strictly decreasing.

## 8. What stays open

- **Review.** Theorem A, Lemma M, Lemma S, Theorem PC, Proposition H and Proposition J were checked by the
  first in-project review (errata applied). A second in-project review (of commit 2f233d0) checked Lemma N, the
  Pólya criterion, exact signs and comparisons of B, and S1–S4 (all hold), and found the five code faults
  fixed above. **Proposition H′, the Sturm-bisection fallback, the reduction of step 3 to pairs, and the
  fixes made after the second review have been read by no one but the author.** Both reviews were done by
  other sessions in this project, not by an outside reader.
- **Deterministic projection.** Theorem T needs a sequence of projections that leaves every proper
  Zariski closed set; the code tries pairs of equations with 4 random projections each, then 12 draws from
  a small range and 48 from growing ranges, and reports UNDECIDED after that. It never returns an answer from
  a failed projection.
- **Cost of the polar test of (H).** No input tested so far exhausts memory with the linear form of
  Proposition H′ (the cases that did with |x|² now take under 2 s). There is no bound on its cost beyond that
  of a polar computation of degree deg D − 1, so a large enough D can still be slow.
- **Cost on large inputs.** Time is dominated by resultants and subresultants over Q[P1, P2] and their
  factorization. Seed 231 of the families (1200 s before) takes 14 s once the equations are reduced to their
  factors through 0 and taken in pairs; the 300-germ timings are in §5.
- **Four or more variables (open).** What carries over: Theorem A (semialgebraic), Lemma M and Lemma N
  (their proofs never use n = 3; Lemma N (a) uses Jordan–Brouwer separation for a compact hypersurface),
  Theorem PC's lower bound and its reduction of ρ to the polar sets P_F, and Propositions H, H′ and J. What
  does not: Lemma S. For n ≥ 4 a polar set can have components of any dimension from 1 to n − 1, and on a
  component of dimension k ≥ 2 the level sets of D have dimension k − 1 ≥ 1; the argument "R is constant on a
  level component and its closure reaches a curve where ℓ is extremal" then gives a polar set of the pair
  (D, ℓ) on that component, which can again have dimension ≥ 2. A proof needs an induction on the dimension
  of the polar strata (a Whitney or Thom stratification would supply the finiteness) and a computation of the
  half-branches of a space curve in n variables (the projection and lift of step 3 generalize). Neither is
  written, and the code accepts at most three variables.
- **Non-polyhedral cones and real-analytic input without jets.** Proposition J needs the Taylor jet up to
  order ⌈L⌉; an input given only by evaluation is outside the procedure.
- **Browser.** The browser calculator has no PARI; porting the engine to the standard-library real
  algebraic numbers of `realalg.py` would need an exact Newton–Puiseux over number fields there. Not attempted.

## Files

| File | What it is |
| :--- | :--- |
| [`gitcalculator/polar3d.py`](../gitcalculator/polar3d.py) | the engine: real Newton–Puiseux, faces, space curves, Theorem PC, `check_H` |
| [`gitcalculator/germ3d.py`](../gitcalculator/germ3d.py) | `python -m gitcalculator germ3d`: verdicts and receipts |
| [`gitcalculator/cone_site.py`](../gitcalculator/cone_site.py) | the exact site of §7 |
| [`gitcalculator/realalg.py`](../gitcalculator/realalg.py) | real algebraic numbers, standard library |
| [`experiments/complete_3d/`](../experiments/complete_3d/) | `direct3d.py` (theory-free maximizer), `families.py`, `check_one.py`, `run_families.py`, `run_named.py`, `arc_lower.py` (exact lower bound along the carrying arc), `recheck_flagged.py`, `summarize.py`, `calc_one.py`, `make_regression.py`; `polar_decide.py` re-exports the engine |
| [`tests/test_realalg_and_cone_site.py`](../tests/test_realalg_and_cone_site.py) | standard-library tests of the order, gluing, products, covers |
| [`tests_numeric/test_complete_3d_numeric.py`](../tests_numeric/test_complete_3d_numeric.py), [`test_germ3d_numeric.py`](../tests_numeric/test_germ3d_numeric.py) | named cases, receipts, site with engine laws, 50-germ regression set, the thin-channel arc |
| [GERM3D.md](GERM3D.md) | the user guide |
