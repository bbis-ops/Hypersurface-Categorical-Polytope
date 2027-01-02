# Polar curves in any number of variables: the induction that replaces Lemma S

28 December 2026. Local branch `claude/complete-nd-decision`, stacked on PR 81 (head 33c1126). Builds on
[RESEARCH_COMPLETE_3D.md](RESEARCH_COMPLETE_3D.md) (cited as "the 3D note"). Labels as there: **proved** (by
hand, not reviewed by anyone), **checked**, **open**.

## 0. Summary

| Statement | Status |
| :--- | :--- |
| Theorem PCₙ: for every n, every pointed polyhedral cone C ⊂ Rⁿ with rational rays and D, R ∈ Q[x] with (H), there is a finite set Γ of real half-branches at 0, each inside the relative interior of a face of C, such that ρ's law is the best offer of Γ (q = min, B = max at that q), or ρ = 0 when nothing in Γ offers | proved (§2–§4) |
| The recursion that produces Γ: faces → polar sets → level sets → singular loci, each step lowering the dimension (§3) | proved |
| Lemma Sₙ, which replaces Lemma S: on a polar component W of dimension ≥ 2, every level component of D carries R as a constant and reaches a point of a relative polar curve of a generic linear form, of Sing W, or of a lower face (§2.2) | proved |
| Lemma G: for a linear form ℓ outside a proper Zariski-closed set, the relative polar set of (D, ℓ) on W, off the critical points of D on W, has dimension ≤ 1 (§2.3) | proved |
| 4 variables: an engine that computes Γ when every set in the recursion is a curve, a surface of two equations, a hypersurface or empty, and says UNDECIDED otherwise; curves by an exact Gröbner kernel (§5) | implemented; checked: 8 named cases, all 100 random cube germs decided over all runs (90 or 91 within 400 s each with the power-series route; seeds 99 and 11 with it in 948 s and 327 s), each new law checked against direct maximization or an exact lower bound along its arc, and 30 of 30 orthant overlaps agreeing with PR 73's exact Theorem 3 test (§6) |
| 5 variables, where the polar set of the open cone is a curve (§6) | implemented; 4 named cases, case 17, and 9 of 10 random germs (seeds 0 and 1 past 600 s), all agreeing with PR 73 |
| The general engine (decomposition of arbitrary algebraic sets into components, without Gröbner bases) | open |

No obstruction was found: the induction closes in every dimension. What 3D had that n ≥ 4 does not is that a
2-dimensional polar component was always a hypersurface of the 3-dimensional face, so a gcd found it and one
linear form cut it to curves. In n variables polar components can have any dimension from 1 to n − 1, the
level sets on them have dimension up to n − 2, and the singular loci can again be large; the induction handles
all of them, but computing it needs a decomposition of algebraic sets that PARI does not provide.

## 1. Setting

As in the 3D note, with n variables: C ⊂ Rⁿ a pointed polyhedral cone with rational rays, D, R ∈ Q[x1, …, xn],
D(0) = R(0) = 0, and (H): D > 0 on (C ∖ 0) ∩ B_ε. ρ(t) = max{R(x) : x ∈ C ∩ B̄_δ, D(x) ≤ t}, which for small t is
attained (compact set) and does not depend on δ. Theorem A of the 3D note holds verbatim (its proof never
used n = 3): ρ is 0 near 0 or B t^q (1 + o(1)) with q ∈ Q_{>0}, B > 0 algebraic, and Δ follows.

An **algebraic set** here is the zero set Y ⊂ Cⁿ of finitely many polynomials with rational coefficients;
its components are its Q-irreducible components. For a component V of dimension k, V_reg is the set of
points where V is smooth of dimension k (the Jacobian of generators of its ideal has rank n − k) and that lie
on no other component; Sing V is the rest. A real point of V_reg has a neighbourhood in V ∩ Rⁿ that is a real
analytic manifold of dimension k (implicit function theorem for real generators). For a face G of C,
everything happens inside span G, and relint G is open in span G.

Two facts used throughout, both from (H):

**(F1) No critical points near 0.** For every algebraic set V ⊂ span G, the real points of V_reg ∩ relint G
near 0 where d(D|V) = 0 do not accumulate at 0. *Proof.* If they did, the curve selection lemma would give a
real analytic arc γ: [0, 1) → V_reg-closure with γ(0) = 0, γ(τ) in that critical set for τ > 0; then
(D ∘ γ)′ = dD(γ′) = 0 because γ′ is tangent to V_reg, so D ∘ γ ≡ D(0) = 0, against (H). ∎

**(F2) Sets where D ≡ 0 carry nothing.** If D vanishes identically on a component Z through 0, then by (H) Z
has no real point in C ∖ 0 near 0. (Immediate.)

## 2. The three lemmas

### 2.1 Lemma Mₙ (where the maximum lives)

Let x* be a maximizer of R on C ∩ B̄_δ ∩ {D ≤ t} with x* ≠ 0, G the face with x* ∈ relint G, and V a component
of an algebraic set Y ⊂ span G with x* ∈ V_reg ∩ Y-maximizers (that is, x* maximizes R on
Y ∩ relint G ∩ B̄_δ ∩ {D ≤ t}). Then x* lies in the polar set

  Pol(V) = closure of { x ∈ V_reg : d(D|V)_x and d(R|V)_x are linearly dependent }.

*Proof.* Near x*, V ∩ Rⁿ is a manifold of dimension k inside the open set relint G. If D(x*) < t, x* is a local
maximum of R on it, so d(R|V) = 0. If D(x*) = t, (F1) gives d(D|V) ≠ 0 at x* for small t, and the Lagrange
condition gives d(R|V) = λ d(D|V). ∎

For Y = span G (the whole face) this is Lemma M of the 3D note.

### 2.2 Lemma Sₙ (level sets on a polar component)

Let W be a component of Pol(V) of dimension w ≥ 2 that is not contained in Sing V, and ℓ a linear form.
Put Π_ℓ(W) = closure of { x ∈ W_reg : d(D|W)_x, d(ℓ|W)_x dependent }. For small u > 0 and small δ, let
x ∈ W_reg ∩ V_reg ∩ relint G ∩ B_δ with D(x) = u, and let K be the connected component through x of the real
manifold W_reg ∩ V_reg ∩ relint G ∩ B_δ ∩ {D = u}. Then R is constant on K̄, and K̄ contains a point y with
D(y) = u, R(y) = R(x), and y ∈ Π_ℓ(W) ∪ Sing W ∪ Sing V ∪ ∂(relint G).

*Proof.* By (F1), d(D|W) ≠ 0 on the real points of W_reg ∩ relint G near 0, so K is a manifold of dimension
w − 1 ≥ 1. At a point of W_reg ∩ V_reg, T W ⊂ T V and d(R|V) = λ d(D|V), so d(R|W) = λ d(D|W): R is locally
constant on K, hence constant on K (connected) and on K̄. K̄ is compact and misses |x| = δ for small u (D ≥ c|x|^L
on C). ℓ attains its maximum on K̄ at some y. If y ∈ K, y is a critical point of ℓ on the manifold K, so
d(ℓ|W)_y ∈ R·d(D|W)_y, and y ∈ Π_ℓ(W). Otherwise y ∈ K̄ ∖ K: a limit of K that is not in K is not in the set
W_reg ∩ V_reg ∩ relint G ∩ {D = u} ∩ B_δ (K is a component of it, hence closed in it), so y ∈ Sing W ∪ Sing V ∪
∂(relint G) (D(y) = u and |y| < δ by continuity). ∎

When V = span G and Pol(V) = V (all minors vanish) the point y can be taken in ∂(relint G) (Lemma N of the 3D
note, whose proof works in any dimension: Jordan–Brouwer separation for a compact connected hypersurface
without boundary in relint G), so Π_ℓ is not needed there.

### 2.3 Lemma G (a generic linear form cuts to curves)

Let W be an irreducible complex variety of dimension w ≥ 2 on which D is not constant, and
U = W_reg ∖ Crit(D|W). For ℓ outside a proper Zariski-closed subset of the dual space (Cⁿ)*, the set
Π°_ℓ(W) = { x ∈ U : d(D|W)_x, d(ℓ|W)_x dependent } has dimension ≤ 1.

*Proof.* Let I = { (x, ℓ) ∈ U × (Cⁿ)* : ℓ|T_xW ∈ C·d(D|W)_x }. For fixed x ∈ U, restriction (Cⁿ)* → T_xW* is
onto with kernel of dimension n − w, and C·d(D|W)_x is a line, so the fibre of I over x has dimension n − w + 1,
and dim I = w + n − w + 1 = n + 1. The projection I → (Cⁿ)* has generic fibre of dimension ≤ (n + 1) − n = 1
(or is not dominant, and then the generic fibre is empty). The fibre over ℓ is Π°_ℓ(W). ∎

The full rank locus Π_ℓ(W) is Π°_ℓ(W) together with points of Sing W and of Crit(D|W). On each component of
Crit(D|W) ∩ W_reg D is constant (an algebraic function with zero differential on an irreducible variety), so the
components through 0 have D ≡ 0 and are dropped by (F2); the others do not meet a small ball. So for generic ℓ
the part of Π_ℓ(W) that matters near 0 is a curve. Whether a given ℓ is generic is checked exactly by computing
the dimension; the forms ℓ = a·x with a running through Zⁿ by height leave every proper closed set, so some
ℓ in that sequence works.

## 3. The recursion

For a face G and an algebraic set Y ⊂ span G define a finite set of half-branches LAW(G, Y):

- For each component V of Y: if dim V ≤ 1, its real half-branches at 0 inside relint G. If dim V ≥ 2, the set
  POL(G, V).
- The set LAW(G, Sing Y), where Sing Y is the union of the singular loci of the components and their pairwise
  intersections (dimension < max dim of the components it meets).

POL(G, V), for dim V = k ≥ 2: for each component W of Pol(V) that passes through 0 and on which D ≢ 0:

- if W ⊂ Sing V: LAW(G, W) (dim W < k);
- if dim W ≤ 1: its half-branches;
- if dim W ≥ 2 and W = V = span G: nothing (Lemma N);
- otherwise LEVEL(G, W): the half-branches of the curve part of Π_ℓ(W) for a generic ℓ (Lemma G), and
  LAW(G, Sing W).

Γ is the union of LAW(G, span G) over the faces G of C of dimension ≥ 2, and the rays.

**Termination.** Every call LAW(G, Y) recurses on sets of smaller dimension (Sing Y, or POL on a component and
then LAW on Sing W or on W ⊂ Sing V). POL and LEVEL do not call themselves on a set of the same dimension. So
the depth is at most 2n per face, and each level is finite.

## 4. Theorem PCₙ

**Theorem PCₙ.** For small t, ρ(t) = max(0, max over γ ∈ Γ offering (q_γ, B_γ) of B_γ t^{q_γ}(1 + o(1))). So
ρ = 0 near 0 if nothing offers, and otherwise q = min q_γ and B = max of B_γ at that q.

*Proof.* Lower bound: each γ ∈ Γ is an arc of C, and along it D is increasing near 0; as in the 3D note.

Upper bound. Let x* = x*(t) be a maximizer with R(x*) > 0 (otherwise there is nothing to prove). We follow a
chain of points x* = y₀, y₁, …, each with D(y_j) = D(x*) ≤ t and R(y_j) = R(x*), each a maximizer of R on
C ∩ B̄_δ ∩ {D ≤ t}, and each lying in a set of the recursion, until one lies on a half-branch of Γ:

1. y lies in relint G for a face G; put Y = span G. If y ∈ Sing Y (impossible for Y = span G) or on a component
   V with y ∈ Sing V, pass to LAW(G, Sing Y) with the same point.
2. Otherwise y ∈ V_reg for a component V of Y and is a maximizer on Y ∩ relint G; by Lemma Mₙ y ∈ Pol(V). If
   dim V ≤ 1, y is on a half-branch of V: stop.
3. y lies on a component W of Pol(V) through 0 (y → 0 as t → 0, and only finitely many components do not pass
   through 0; those miss a small ball), and D ≢ 0 on W by (F2), because y ≠ 0 is a point of W in C ∖ 0 near 0.
   If dim W ≤ 1: stop. If W ⊂ Sing V: y is a maximizer on W, pass to LAW(G, W).
4. If dim W ≥ 2 and y ∈ Sing W, pass to LAW(G, Sing W). Otherwise Lemma Sₙ gives y′ with the same D and R in
   Π_ℓ(W) ∪ Sing W ∪ Sing V ∪ ∂(relint G). In the first case, y′ is on the curve part of Π_ℓ(W) (the rest of
   Π_ℓ(W) is in Sing W or in Crit(D|W), and y′ ∈ K is in neither by (F1)); the component of that curve through y′
   passes through 0 (the finitely many that do not miss a small ball), and near 0 each of its half-branches lies
   either inside relint G or outside it, so y′ is on a half-branch of Γ: stop. In the second and third, pass to LAW(G, Sing W) or LAW(G, Sing V). In the fourth, y′ is in a lower face
   G′: go to step 1 with G′.

Each pass either lowers the dimension of the set (steps 1, 3, 4) or the dimension of the face (step 4, last
case), so the chain stops, on a half-branch γ ∈ Γ, at a point y with D(y) ≤ t and R(y) = R(x*) = ρ(t). On a
half-branch where R has a positive leading coefficient, R is increasing in τ and D(γ(τ_y)) ≤ t, so
ρ(t) = R(y) ≤ b_γ (t/a_γ)^{q_γ}(1 + o(1)); on the others R ≤ 0 near 0, against R(y) > 0. There are finitely many
half-branches, so the o(1) is uniform. ∎

**Remarks.** (1) The superset principle of the 3D note holds unchanged: any finite set of real half-branches
in the relative interiors of the faces that contains Γ gives the same law. So the polar sets, Sing loci and
relative polar curves may all be replaced by algebraic sets containing them, as long as each replacement still
has the dimension that the recursion needs (a curve where a curve is used, and a set of smaller dimension
where the recursion descends). (2) For n = 3 the recursion is the 3D note's algorithm: Pol of the interior is
a curve part plus surfaces V(g_i); LEVEL on V(g_i) is Lemma S with ℓ ∈ {x1, x2, x3}; Sing V(g_i) = V(g_i, ∇g_i)
is the singular curve; the facets and rays are LAW on the lower faces. (3) Proposition H′ (the test of (H) with
a linear form) is the same recursion with the roles (ℓ, D), and Proposition J (finite determinacy) never used
n = 3. So the corollary of the 3D note holds in every dimension: no finite search decides exactly where (H)
fails.

## 5. Four variables in the code

[`gitcalculator/polar4d.py`](../gitcalculator/polar4d.py) computes Γ for n = 4 whenever every set the recursion
meets can be certified as a curve, a surface given by two equations, a hypersurface, or a set that meets the cone
only at 0. Otherwise it raises `Undecided` and gives no law. Everything is exact (PARI over Q and number fields;
the same exact signs and real algebraic numbers as the 3D engine).

- **Cone.** `Cone4` finds the facets (triples of rays with a supporting hyperplane, checked exactly against every
  ray), refuses rays that are not extreme and cones that are not pointed, and gives each facet a frame: three of
  its rays as a basis and its rays in cyclic order (by a section of the cone's positive form).
- **Faces.** Every closed facet goes to the 3D engine in the coordinates of its frame, with D and R restricted;
  that covers the 2-faces and the rays as well.
- **A missing variable.** If D and R do not involve x_j, the law on C is the law on the projection of C along
  e_j (D and R factor through it; C ∩ span e_j = {0}, else (H) fails along e_j), and (H) and its exponent are the
  same there. The projected cone's extreme rays are found exactly (an exact convex hull of a section) and the
  3D engine decides it.
- **The open cone.** The polar set is V(six 2 × 2 minors of [∇D; ∇R]). All minors zero: Lemma N, nothing. Their
  gcd g gives hypersurface components V(g_i); the rest must be a curve or a surface.
  - *Equations.* Each is replaced by its factors through 0; an equation c·v + r with c constant is used to
    eliminate v from the others (`_reduce_linear`, exact); a reducible equation splits the set into the union of
    the sets of its factors; an equation that is a linear form of one sign on the rays makes the set meet C only
    at 0.
  - *Curves.* A random rational change of coordinates y = (P1, P2, Z1, Z2) with constant leading coefficients in
    Z1 and Z2; r1 = Res_Z2(a, b), r2 = Res_Z2(a, c); the plane curve h = gcd(Res_Z1(r1, r2), Res_Z1(r1, Res_Z2(b, c)))
    contains the projection. The lifts Z1 = −s10/s11 and Z2 = −t10/t11 come from first subresultants, computed once
    per curve; on a component V(h_i) the lift is accepted only where the leading coefficient and s11 (along the
    arc: t11) are not zero on V(h_i), which makes the common root unique there. A component that is not part of
    the set only adds an arc of the cone, which never raises the law (superset principle), so no membership test
    is needed. Each real half-branch of h_i (exact Newton–Puiseux) is lifted as a series, tested exactly to be
    inside the open cone, and read for the leading terms of D and R.
  - *Surfaces hidden in a larger system.* When r1 and r2 share a factor s_j through 0, the common Z2-root of
    a, b over V(s_j) is lifted the same way and checked exactly to satisfy every equation; then W_j = V(s_j, d·Z2 + n)
    is a polar surface and goes to the surface step, and the curves of the set over V(s_j) lie in W_j or over
    V(s_j, d), which is computed as a curve. Otherwise the part over V(s_j) is computed again with s_j added.
  - *Polar surfaces* V(e1, e2) (gcd 1, so pure of dimension 2; every component polar): taken piece by piece,
    V(f1, f2) for factors f1 | e1, f2 | e2; Sing within V(f1, f2, 2 × 2 minors of [∇f1; ∇f2]) as a curve; level
    curves V(f1, f2, det[∇f1; ∇f2; ∇D; ℓ]) for the first ℓ of ten (the coordinates, then random) that gives a
    curve, with the factors of the determinant that divide D removed (they meet C only at 0).
  - *Polar hypersurfaces* V(g_i), g_i ∤ D: Sing = V(g_i, ∇g_i) as a curve; level curves V(g_i, 3 × 3 minors of
    [∇g_i; ∇D; ℓ]) for the first ℓ that gives a curve, with factors f removed when f divides D or a remainder of
    D by g_i (D = 0 on V(g_i, f): (F2)).
- **The Gröbner kernel** ([`gitcalculator/gb4.py`](../gitcalculator/gb4.py)), tried first for every set that must
  be a curve. A degree-reverse-lexicographic basis of the equations in the original coordinates (python-flint's
  Buchberger, with limits on its length and coefficient size; in the original coordinates these sparse systems
  take milliseconds, after a dense change of coordinates they do not finish) gives the dimension of the set from
  its leading monomials: at most 0 means nothing near 0 but the origin; 2 or more goes to the surface steps. For a
  curve, take a random change y = M x = (u, v, w, z):
  - the projection (u, v) is finite near 0: the basis of I + (u, v) has dimension 0, so no component through 0
    lies in a fibre;
  - an eliminant h(u, v) ∈ I: the least d with a linear dependency among the normal forms of u^i v^j, i + j ≤ d;
  - relations A(u, v) w − B(u, v) ∈ I and A′(u, v) z − B′(u, v) ∈ I with A, A′ not zero on a component V(h_i); then
    every point of V(I) over a generic point of V(h_i) has w = B/A and z = B′/A′, so the curve over V(h_i) is that
    lift, and its half-branches are those of h_i (exact Newton–Puiseux), lifted as series.
  - Normal forms are exact over Q: flint's reduction of m + t, for a marker variable t in no leading monomial,
    gives c (NF(m) + t), and the coefficient of t returns c; each NF(u m) is reduced from u · NF(m). The linear
    algebra runs modulo 62-bit primes with Chinese remaindering and rational reconstruction, and every vector it
    returns is checked over Q; every h and every relation is then certified by reducing it to 0 modulo the basis.
  - Caps: basis length 400, polynomial length 20 000, coefficient size 4096 bits; normal forms of at most 3000
    terms and 1500-bit coefficients; eliminants of degree ≤ 40; relations of degree ≤ deg h + 2; three
    projections. Past a cap the kernel hands the set to the resultant route below.
  - *Modular normal forms* ([`gitcalculator/gbmod.py`](../gitcalculator/gbmod.py)): when the exact normal forms
    pass their caps, the same projection is redone with G reduced modulo 62-bit primes (flint's division by one
    basis element at a time, no coefficient growth), the echelon kernels of several primes combined by Chinese
    remaindering and rational reconstruction, and every result certified over Q as before.
- **Curves of high degree: branches at 0 from coordinate eliminants** (`Germ4._curve_local`, first for every curve
  whose Hilbert degree is over 40, last for the others). The polar curves that the kernel could not finish have
  degree up to 63, mostly far from 0, and their global lifts are large (Singular's modular `std` in a block order
  did not finish one in 10 minutes). Only the arcs at 0 matter, and they need no global lift:
  - take a coordinate x_a with V(I + (x_a)) finite (so x_a vanishes identically on no arc through 0), and for each
    other coordinate x_b an eliminant h_b(x_a, x_b) ∈ I (a coordinate projection keeps it sparse; certified by
    reduction to 0);
  - along an arc of V(I) through 0, x_a = σ τ^L and x_b is a real Puiseux root of h_b(x_a, X) = 0 going to 0, so
    the arc is among the combinations of one real half-branch at 0 of each plane curve h_b (exact Newton–Puiseux,
    a factor x_b giving x_b = 0 exactly), put in one parameter τ and one real field (`_common_field`: PARI's
    `polcompositum`, the embedding fixed by θ_K = β + kα);
  - a combination along which some element of G has a nonzero term is not an arc of V(I) and is dropped. That
    test is certified twice: first by ball arithmetic (flint arb, 1200 bits, the field generators as balls
    around their isolating intervals: a coefficient whose ball excludes 0 is nonzero), then exactly in the
    common field for the combinations that survive;
  - every other combination is an arc of R⁴; in the open cone it gives a valid lower bound (superset principle),
    so the law is the maximum over all of them, as for any set of arcs containing those of Γ.
  A combination whose facet forms, F or G stay zero to the series cap gives UNDECIDED, never a law.
  The least degree of an eliminant is found by rank tests modulo a prime on cached residues, in steps of
  about a eighth of the degree bound, then bisection (a dependency at d persists at every larger degree), so
  the normal forms are computed at most one step past the answer; the kernel at that degree is then
  reconstructed and certified as before.
- **Curves of high degree: the certified power-series route** ([`gitcalculator/ps_route.py`](../gitcalculator/ps_route.py),
  tried before `_curve_local` for every curve of degree above 40, and in 5 variables after the kernel on the
  polar curve; it needs Singular, and returns nothing without it, so the other routes then run as before). It
  puts together the four steps of the power-series route:
  1. `ps_local` ([RESEARCH_PS_LOCAL.md](RESEARCH_PS_LOCAL.md)): n − 1 equations g in the ideal with V(g) a curve
     germ at 0 containing V(I), and e = dim O/(g, x_a) exactly, for each coordinate;
  2. `ps_candidates`: candidate branches at 0, real and complex, from the local Weierstrass polynomial of a
     plane projection over x_a (discovery only; nothing is taken from it on trust);
  3. `ps_lift`: each candidate certified a branch of V(g) by Hensel's lemma in K[[t]] (condition m ≥ 2e + 1),
     or rejected;
  4. `ps_complete` ([RESEARCH_PS_COMPLETENESS.md](RESEARCH_PS_COMPLETENESS.md)): the certified orbits are
     distinct, and their weights Σ n_β [K:Q] add up to e, so no complex branch of V(g) at 0 is missing.

  The route writes the branches with x_a = c t^L for the coordinate a with the least certified e, and leaves
  step 2 to choose its parameter, linear form, rescaling and truncation order (raised until every root is
  isolated and step 3's Hensel orders are in reach). It runs in a child process with a time limit per curve
  (`PS_ROUTE_SECONDS`, 90 s by default), after which the engine goes on with its other routes. Two details matter. When step 4 cannot certify two listed orbits
  distinct (one ramified branch expanded twice, say over Q and over Q(ζ₃)), the second is left out. That can only
  lose completeness, never fake it: the left-out orbit is a certified branch, and if the rest are distinct with
  weights adding up to e, Lemma C (distinct branches weigh at most e) says it is one of them. Then, the orbits
  being distinct, complex conjugation maps the branch at α to the branch at ᾱ, so the real branches are those at
  the real roots of each orbit's minimal polynomial (isolated by Sturm sequences, not taken from step 2's
  numerical labels), with t > 0 and t < 0. The arcs of V(g) that are not on V(I) are arcs of R⁴ all the same, and
  in the open cone they only give valid lower bounds (superset principle), so the best offer is unchanged. Seed
  4's degree-63 polar curve: e = 9 in x4, truncation 20 lists weight 6 (refused, correctly: at that order a
  rational branch and a complex pair are merged), truncation 40 gives orbits of degrees 6, 1 and 2, weight 9 = e,
  and 6 real half-branches; the law is the old one (q = 1/4, B = 1.984673…). Seed 96's degree-101 polar curve:
  e = 3 in x2, one orbit, 2 real half-branches, certified in 75 s; the germ, never decided before, gets
  q = 1/4, B = 3/337^{1/4} = 0.700186… (B⁴ = 81/337) in 145 s (§6).

  Six more pieces decide cube seed 11, 5D case 17 and 5D seed 3 (§6), each sound on its own:
  1. *Saturation by the positive coordinates.* Before step 1, the generators are replaced by those of
     (I : (Π x_k)^∞) over the coordinates x_k that are ≥ 0 on every ray and > 0 on some ray (so x_k > 0 on the
     open cone). Each Singular generator s is certified by x^N s ∈ I (reduction to 0 modulo the Gröbner
     basis, N ≤ 40). Every arc of the open cone has x_k > 0 there, so it stays on the smaller set; what is
     dropped lies in coordinate hyperplanes that do not meet the open cone. Coordinates that vanish on a ray
     are never used: a branch inside x_k = 0 can then be an arc of a facet, which the facet's own engine
     takes. The step 2 thread's runs on the facet curves of 5D seeds 0 and 6 saturated by all four
     coordinates of the facet; on the orthant each of them is positive on the facet's open cone, so that is
     the same rule, and the branches it drops lie in lower faces, which their own engines take.
  2. *Sparse equations.* Step 1's random combinations of all generators are dense. The route also tries
     n − 1 of the sparsest generators themselves, then sums of two of the 2(n − 1) sparsest (every pairing),
     and takes the first set whose multiplicity equals step 1's in every coordinate where step 1's is finite
     (checked modulo p with that cap, then certified exactly by step 1). Any n − 1 elements of I give
     V(g) ⊇ V(I), and step 4 counts against the e of these very equations, so the choice affects only the
     cost. Matching every coordinate keeps out sets with extra or non-reduced components in a coordinate
     hyperplane: three of seed 11's generators (8, 9 and 14 terms) have e = 24 in x1 but no separating linear
     form for step 2. The search has 20 s; when the sparse equations give no certificate, the route runs
     again on step 1's own combinations.
  3. *A ramified cycle over its own field.* An orbit in normal form whose coefficients lie in a proper
     subfield Q(β) of K is written over Q(β) exactly (β a small integer combination of coefficients, its
     minimal polynomial from PARI's factorization of its characteristic polynomial, each coefficient
     solved for exactly as a polynomial in β and checked). Case 17's τ³ cycle came out of step 2 over a
     field twice too large, and step 4 refused it.
  4. *Galois orbits of different size are disjoint.* When each orbit alone passes Lemma D (its d conjugate
     branches distinct, each parametrization primitive), it is the full Galois orbit over Q of any of its
     branches, all with multiplicity n = L. Two Galois orbits are equal or disjoint, and equal ones have the
     same d and n. So a pair of orbits with different (d, n) is disjoint with no computation, and the list is
     distinct when every other pair passes the pairwise test. Seed 11's five orbits have (d, n) = (2, 2),
     (3, 1), (4, 1), (6, 1) and (7, 1); the pairwise Hankel tests still failed at 152 terms, while each orbit
     alone passes at 19.
  5. *Parallel lifts.* Step 3's lifts, and every precision that step 4 asks for, run in forked processes
     (four by default). Seed 11's lifts took over an hour one after another.
  6. *The 5D polar germ near 0.* When polar5d's global polar set has dimension ≥ 2, or its Gröbner basis is
     out of reach, the route runs on the local polar germ: a column j of ∇R that is a unit at 0, or a
     monomial in positive coordinates, and the n − 1 minors (i, j) with that monomial divided out
     (`polar4d.ps_route_local_polar`, `PS_LOCAL_POLAR_SECONDS`, 120 s by default for all columns together, so that the critical set still runs after it). Every arc of Γ in the open
     cone lies on these minors, so V(g) holds all of them (superset principle again). In five variables
     step 1's degree cap is 24.
- **Surface pieces that are not polar.** A piece V(f1, f2) of a two-equation surface on which some 2 × 2 minor of
  [∇F; ∇G] does not vanish identically holds its polar points in V(f1, f2, minors). When that set still has
  complex dimension 2 only through components inside {ℓ = 0} (ℓ the sum of the facet normals, > 0 on the cone
  minus 0), it is taken with t·ℓ = 1 added, in five variables, by the coordinate-branch route.
- **(H).** On every closed facet by the 3D `check_H`; in the open cone by Proposition H′, the same recursion with
  (ℓ, D) for ℓ the sum of the facet normals or one of five positive perturbations of it. On the positive orthant,
  when every coefficient of D is ≥ 0 and D has a pure power of every coordinate, by monomials (§6).
- **Caps (each raises `Undecided`; none can give a wrong law).** 18 projections from pairs of the three
  lowest-degree equations and 8 random combinations per curve; a cost cap on the plane elimination
  (Z1-degree × Z1-degree × total degree ≤ 3000; four times over it ends the curve); a surface factor of degree
  over 24; at most 400 branches from splitting reducible equations; series precision doubled 9 times from 16
  terms; the 3D engine's own caps on facets.


## 6. Checks

All numbers from the engine at the head of this branch, on one core per germ.

**Named cases** (`tests_numeric/test_polar4d_numeric.py`, laws by hand), all right:

| Germ | Cone | What it exercises | q | B |
| :--- | :--- | :--- | :--- | :--- |
| E1₄: D = x1² + x2² + x3² + x4⁴, R = x4 | cube \|x_i\| ≤ x4 | facets and rays | 1/4 | 1 |
| E2₄: same D, R = x1 | cube | a facet carries the law | 1/2 | 1 |
| CE1₄: D = (x1² + x2² + x3² − x4²/4)² + x4⁶, R = x4 | cube | a polar hypersurface (the round cone) and its level curves | 1/6 | 1 |
| S1₄: D = (x1² + x2² − x4²/4)² + x3² + x4⁶, R = x4 | cube | a polar surface (two equations) | 1/6 | 1 |
| S2₄: same D, R = x4 + x1 | cube | R not constant on the level circles of the surface | 1/6 | 3/2 |
| x1² + x2² + x3² + x4², R = x1 + x2 + x3 + x4 | orthant | the simplest interior maximizer | 1/2 | 2 |
| (x2 − x4²/2)² + x3² + x4⁴, R = x4 | cube | D and R miss x1: decided on the projected cone | 1/4 | 1 |

Also tested: R = −2x3² gives ρ = 0; a repeated ray and a cone with a line are refused; (H) fails along an axis
that D ignores; the 4D test of (H) gives L = 4 for x1² + x2² + x3² + x4⁴ and fails for
(x1² + x2² + x3² − x4²/4)² − x4⁶.

**100 random germs on the cube cone** (`experiments/complete_4d/families4d.py`: sums of squares of hyperplanes
through the cone, valleys x_i − a x4², round cones x_i² + x_j² − r²x4², products x_i x_j, plus x4^{2m} and
sometimes x_i⁴; R a short signed sum). Three runs: resultants only (240 s per germ), with the Gröbner kernel
(240 s), and with the kernel, modular normal forms and the coordinate-branch route (400 s, then 900 s for
those left).

| | resultants only | with the kernel | branch route, 400 s | … and 900 s | branch route v2, 400 s | power-series route, 400 s |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| decided | 63 | 75 | 85 | 88 | 87 | 91 |
| power law with q < 1 | 43 | 54 | 63 | 65 | 64 | 67 |
| q ≥ 1 (zero response, exact q and B) | 4 | 4 | 4 | 5 | 5 | 6 |
| ρ = 0 | 16 | 17 | 18 | 18 | 18 | 18 |
| UNDECIDED | 8 | 10 | 1 | 1 | 0 | 0 |
| over the time limit | 29 | 15 | 14 | 11 | 13 | 9 |
| wrong | 0 seen | 0 seen | 0 seen | 0 seen | 0 seen | 0 seen |

"v2" adds the non-polar surface pieces and the faster eliminant search (below). Its 87 include every germ of the
400 s branch-route run with the same q, B and verdict, plus seed 7 (now 176 s, was 590 s) and seed 31 (q = 1/2,
B = 0.747409…, 3.8 s; UNDECIDED before). Seeds 17 and 75 still need more than 400 s (574 s and 540 s in the 900 s
run). Taking the runs together, 89 of the 100 germs are decided: the 87 of v2, and 17 and 75 from the 900 s run.
No 900 s run decides the other 11 (seeds 11, 22, 48, 51, 63, 81, 83, 92, 94, 96, 99); seed 63 crashed once on a
double overflow in the field compositum, now fixed. Times of the 87 decided in v2: median 1.25 s, 60 under 10 s,
slowest 343 s.

**The 11 with up to one hour each** (the v2 code, three germs at a time, `families4d_v7_hour.jsonl`):

| Seed | Verdict | q | B | Seconds | Check |
| ---: | :--- | :--- | :--- | ---: | :--- |
| 22 | zero response | 1 | 0.809016… = (1 + √5)/4 | 24 | (after the fix below) |
| 48 | power | 1/4 | 0.993845… | 1144 | direct max / law: 0.99996, 0.99999, 0.99999 |
| 51 | power | 1/6 | 1/4 | 2175 | direct: 1.00226, 1.00036, 0.99969 |
| 63 | power | 1/2 | 1.414213… = √2 | 1146 | direct: 1.00011, 1.00001, 1.00000 |
| 81 | power | 3/4 | 2.164357… | 1777 | arc bound / law: 0.6698, 0.99647, 0.99996, 0.9999996 |
| 83 | power | 1/2 | 12.499411… | 1475 | arc: 0.2406, 0.8852, 0.99863, 1.0000003 |
| 92 | power | 3/4 | 1.213566… | 946 | direct: 1.00146, 1.00015, 1.00001 |
| 94 | power | 1/2 | 1.117598… | 823 | arc: 1.0986, 1.0081, 1.0008, 1.00008 |
| 11, 96, 99 | over 3600 s | | | | |

With the power-series route (§5), seed 96 is decided: q = 1/4, B = 3/337^{1/4} = 0.700186… in 145 s; direct
maximization gives 1.0363, 1.0166, 1.0064 of the law at s = 10⁻³, 10⁻⁴, 10⁻⁵, and the exact arc bound 1.0788,
1.0166, 1.0035, 1.0008 at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸. Seeds 11 and 99 stay open: step 2's local standard basis
(Singular) does not finish on their curves within the hour. A trial rerun of all 100 germs at 400 s with the
route decided 88 with no law changed (seeds 22, 94 and 96 gained, 94 in 65 s; seeds 7 and 80 lost to a 150 s
route limit); with 90 s per curve, 13 of the 14 germs that meet a curve of degree above 40 are decided in 400 s
with the same laws, and seed 80 needs 441 s. The full rerun at the pushed head (90 s per curve, the last column
of the table above) decides 91 in 400 s with no law changed against v2: it gains seeds 22 (108 s), 81 (59 s, 1777 s
in the hour run), 94 (34 s) and 96 (110 s), and runs over 400 s on 11, 17, 48, 51, 63, 75, 83, 92 and 99 (all but 11
and 99 decided in the longer runs). Times of the 91: median 1.47 s, 60 under 10 s, slowest 352 s. Over all runs,
98 of the 100 are decided.

With step 2's fifth patch (the parameter is chosen without a standard basis of I), seed 99 goes through the
route too, but not within 90 s: step 1 takes 33 s and step 2 167 s (12 candidates, order 17), and the lifting of
its one orbit (degree 9, coefficients of about 300 bits) brings the proof of completeness (weight 9 = e) at
933 s. With `PS_ROUTE_SECONDS=2400` seed 99 is decided for the first time, in 948 s: q = 1/4,
B = (256/481)^{1/4} = 0.854129… (481 B⁴ = 256). The exact arc bound gives 0.99956, 0.99985, 0.9999917 and
0.9999996 of the law at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸, and direct maximization 0.9985, 0.9991, 0.9992 at
s = 10⁻³, 10⁻⁴, 10⁻⁵. So 99 of the 100 cube germs are decided over all runs; seed 11 remains (its three local
equations have e = 24, and step 2's parameter choice does not finish on them).

With step 2's sixth patch (the modular branch route) and the six pieces of §5, seed 11 is decided too, so **all
100 cube germs are decided over all runs**. With `PS_ROUTE_SECONDS=10000` and nothing else running, its curve
piece is saturated by x4 (12 generators, e = 24 in x1), the sparse equations are the sums 0 + 1, 2 + 3, 4 + 5 of
its six sparsest generators (12, 23 and 38 terms; step 1's own combinations are dense, and step 2 had not finished
on them after two hours), step 2 gives 52 candidates at order 36 in 245 s, step 3 certifies 5 orbits by 293 s,
and step 4 proves them complete (weights 4 + 3 + 4 + 6 + 7 = 24 = e, as Galois orbits of different size or
multiplicity, §5) with 20 real half-branches. The germ: **q = 3/2, zero response**, B = 0.0172364…, a root of
994552703883 B⁴ − 516927312 B² + 65792, in 327 s. Direct maximization gives 0 at s = 10⁻³, 10⁻⁴ and 10⁻⁵, as it
should for q ≥ 1 (there is no arc bound to check for a zero response). Step 2's thread had reached the same germ
with three equations of 25, 35 and 40 terms (sums of the curve piece's own generators); Singular confirms that
all three lie in the saturated ideal used here.

The full rerun with all of this (`families4d_v10_all.jsonl`, 400 s per germ, two at a time, 90 s per curve)
decides 90: every verdict and law as in the last run, and one germ less, seed 80 (q = 1/2, B = 8.506854…). Seed 80
took 352 s of its 400 s last time; alone it decides in 435 s with the same law, through the Gröbner kernel and not
the power-series route, so the loss is load: in that rerun the route's child processes of germs that had hit their
limit kept running and took cores from later germs. The route's child now ends its whole process group when its
parent is gone. Total time on the decided germs fell from 2467 s to 2163 s. Seeds 11 and 99 need a longer route
limit than the 90 s default; 17, 48, 51, 63, 75, 83 and 92 still run over 400 s (all decided in the longer runs).

Direct maximization (s = 10⁻³, 10⁻⁴, 10⁻⁵) found nothing for 81 and stays near 0.56–0.88 and 0.80 for 83 and 94,
whose maximizers lie in thin regions; for those three the exact arc of the law, followed in rational arithmetic
at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸, gives a lower bound whose ratio to the law tends to 1. Seed 22 had crashed: the
3D engine's test of which real embedding of a field extension is meant refined both isolating intervals by the
same 8 halvings, and when the enclosure of the image a(w) is far wider than θ's interval that ratio never
shrinks; w is now refined by the extra bits of that ratio (θ by 2), and a regression test runs seed 22. Over all
runs, 97 of the 100 cube germs are decided; 11, 96 and 99 remain.

The branch-route run decides 11 germs that no earlier run decided: seeds 4 (q = 1/4, B = 1.984673…), 18 (1/4,
0.624659…), 25 (3/4, 0.249270…), 32 (3/4, 0.184446…), 38 (1/4, 0.988086…), 68 (3/4, 1.870494…), 78 (3/4,
10.277841…), 80 (1/2, 8.506854…), 88 (1/4, 3.939832…), 90 (1/4, 0.622543…) and 69 (ρ = 0); with 900 s also seeds 7
(q = 1, B = 1.207106… = (1 + √2)/2, zero response) and 75 (q = 1/2, B = 1/2). The 74 germs that it and the kernel
run both decide in 400 s get the same q, B and verdict; seed 17 (q = 1/6, B = 0.890898…, 215 s before) needs 574 s
on this route and gets the same law. The one UNDECIDED (seed 31) is a polar surface whose level sets were not
cut to a curve; the 11 over 900 s are seeds 11, 22, 48, 51, 63, 81, 83, 92, 94, 96, 99. Times of the 85 decided in
400 s: median 1.25 s, 59 under 10 s, slowest 384 s.

One bug was found and fixed on the way: the power cache of the ball-arithmetic filter could reuse x³ for x, so
it called a true arc of seed 4 off the curve and gave B = 1.675287… instead of 1.984673…. Direct maximization had
already shown 1.9847 (below), the exact test with the filter off gave it too, and a regression test now checks
powers met in any order. Every number in this section is from runs after the fix.

The 63 germs that both runs decide get the same q, the same B and the same verdict; none decided by the first run
is lost. The kernel decides 12 more: seeds 12 (q = 1/4, B = 1/4), 17 (1/6, B = 0.890898…), 24 (3/4, 0.310201…),
26 (1/2, 0.555005…), 34 (1/2, 0.249516…), 40 (1/4, 0.834452…), 55 (1/4, 0.810580…), 64 (1/2, 0.586961…), 71 (1/4,
1), 76 (1/4, 1.681792…), 93 (1/2, 1/2) and 79 (ρ = 0). Two of the 29 germs over the time limit became UNDECIDED at a
stated cap instead.

Exponents seen (with the kernel): 1/6 (9), 1/4 (24), 1/3 (7), 1/2 (7), 2/3 (2), 3/4 (5), and q ≥ 1: 1, 5/4 (2), 2. Of the
41 power laws of the first run checked along their arcs, 15 are carried by an arc of the open cone (the 4D
recursion), the rest by the interior or boundary of a facet (the 3D engine in a facet's frame); of the 11 new
ones, 5 are carried by a curve that only the kernel computed. Median time of a decided germ 1.1 s, 59 of 75 under
10 s, the slowest 222 s.

**Against direct maximization** (`direct4d.py`, which knows nothing about polar curves; its value is s R − D at a
rational point of the cone, evaluated exactly, so it is a lower bound for Δ(s)):
- All 20 zero-response germs (ρ = 0 or q ≥ 1): direct value 0 at s = 10⁻², 10⁻³, 10⁻⁴.
- The 43 power laws at s = 10⁻⁴: median ratio to C s^{1/(1−q)} 1.000, 21 within 1 %. No ratio grows as s shrinks.
  Twelve are above 1 at s = 10⁻² and come down: seed 56 (q = 1/6, B = 1/4) 1.79, 1.20, 1.05, 1.016 at s = 10⁻⁴ …
  10⁻¹⁰; seed 53 (q = 1/3, B = 1/2) 1.13, 1.014, 1.0015, 1.00015; seed 0 (q = 1/3, B = 2/3) 1.44, 1.11, 1.03, 0.98.
  So the o(1) term is positive there, as the arc shows. Three (36, 85, 87) have maximizers in channels too thin
  for the random search, which returns 0 (the arc below gives ratios → 1).
- **Exact lower bound along the carrying arc** (`arc_lower4d.py`: the engine's carrying half-branch truncated,
  rounded to rationals, tested exactly to lie in the cone, s R − D maximized over the arc and evaluated exactly):
  on all 41 power laws of the first run, the ratio at s = 10⁻⁸ lies in [0.979, 1.053] and moves toward 1 from
  s = 10⁻² (for example seed 2: 0.70, 0.93, 0.983, 0.996; seed 21: 1.16, 1.015, 1.0015, 1.00015). On the 11 new
  power laws: ten lie in [0.9967, 1.0000] at s = 10⁻⁸ (seed 24, carried by a kernel curve: 0.75, 0.94, 0.986, 0.997);
  seed 55 rises slowly (0.003, 0.014, 0.067, 0.31 at s = 10⁻² … 10⁻⁸) and reaches 0.99993, 0.999997 and 0.99999999
  at s = 10⁻¹², 10⁻¹⁶, 10⁻²⁴.
- **The 13 laws of the branch route.** Direct maximization at s = 10⁻³, 10⁻⁴, 10⁻⁵: seed 4 1.00049, 1.00011,
  1.00002; seed 18 1.0036, 1.0008, 1.00016; seed 38 0.9985, 0.9996, 0.9998; seed 90 1.00015, 1.00003, 1.00001;
  seed 75 1.215, 1.052 (then 0: channel too thin); seed 80 0.32, 0.63, 0.91; seeds 7 and 69 (zero response) 0.
  Seeds 25, 68, 78 are too thin for the random search (0), and 32 and 88 stay below the law (0.84; 0.66, 0.42,
  0.13). The exact arc bound settles those: at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸ seed 25 gives 1.0019, 1.00002, 1.0, 1.0;
  32 gives 0.9916, 0.99992, 1.0, 1.0; 68 gives 0.9868, 1.0, 1.0, 1.0; 78 gives 0.351, 0.9997, 1.0, 1.0; 88 gives
  0.209, 0.737, 0.947, 0.99947. No ratio is above 1 beyond a correction that shrinks.

Together: the arc shows the law is attained (ρ is at least B t^q (1 + o(1))), and direct search, which does not
use the answer, finds nothing above it beyond a correction that shrinks. Neither replaces the proof; they are
the checks a wrong q or B would fail.

**Against PR 73's exact Theorem 3 test** (`compare_pr73.py`; PR 73's `experiments/exact_theorem3.py` loaded
from its branch, sympy 1.14.0). 40 random germs on the positive orthant (`random_orthant_case`: a pure even power
of every coordinate, a few positive mixed monomials, sometimes the square of a binomial x_i − c x_j^k; R one to
three signed monomials; 150 s per germ for polar4d). Two runs of polar4d: with the kernel, and with the
kernel and the branch route. (H) there is certified by monomials when every coefficient
of D is ≥ 0 (each monomial is ≥ 0 on the orthant, D ≥ Σ c_i x_i^{k_i}, and the pure power along an axis shows that
L = max k_i is exact); otherwise by Proposition H′.

| | polar4d, kernel | polar4d, branch route | polar4d, branch route v2 | polar4d, power-series route, 400 s | PR 73 (Theorem 3) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| law with q < 1 | 9 | 14 | 15 | 15 | 18 |
| zero response (q ≥ 1, or ρ = 0) | 10 (8 and 2) | 12 (8 and 4) | 12 (8 and 4) | 14 (9 and 5) | 17 |
| undecided ("base": (N1) fails, for PR 73) | 4 | 0 | 0 | 1 | 5 |
| over the time limit (150 s; last run 400 s) | 17 | 14 | 13 | 10 | 0 (all under 0.5 s) |

At PR 83's head 7c2f0e2 (`orthant4d_v7.jsonl`, `compare_pr73_orthant_v7.jsonl`, 400 s per germ, two at a time),
polar4d decides 33 of the 40 (29 before), every earlier verdict and law unchanged, and both decide 29 germs and
**agree on all 29**. New: seed 7 (q = 1/4, B = 1, 9 s; Theorem 3 too), seed 29 (q = 5/4, zero response; Theorem
3 too), seed 36 (q = 1, zero response; Theorem 3 too) and seed 11 (q = 1/3, B = 2.604749…, 92 s), where Theorem 3
does not apply ((N1) fails). Checks (`direct_orthant4d.py`, which samples the open orthant in log coordinates and
recomputes the best value exactly, and `ARC_FAMILY=orthant arc_lower4d.py`): seed 7's direct maximization and
exact arc bound are both at ratio 1.0000 from s = 10⁻² to 10⁻⁸; seed 11's arc bound gives 0.0995, 0.320, 0.979 and
0.9994 at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸ (direct maximization 0.87, 0.87, 0.43 at s = 10⁻³, 10⁻⁴, 10⁻⁵, a lower bound
that misses the thin region where the maximum lives); seeds 29 and 36 give 0, as a zero response should.
After the step 2 changes of §6 (`orthant4d_v10_open.jsonl`: the 7 open germs, 1800 s each, the route 900 s),
**seed 14 is decided too: q = 3/4, B = 1.240806…, in 475 s**, as Theorem 3 says (q = 3/4), so both decide 30
and agree on all 30, and polar4d decides 34 of the 40. Direct maximization gives 1.0295, 1.0092 and 1.0029 of the
law at s = 10⁻³, 10⁻⁴, 10⁻⁵, and the exact arc bound (the arc inside the cone at every s) 1.0977, 1.0092,
1.00092 and 1.000092 at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸. Seed 1 stays UNDECIDED (its elimination is too large) and
seeds 19, 22, 24, 32 and 38 run past 1800 s.

With the power-series route and 400 s per germ, both decide 26 germs and **agree on all 26** (the 25 below and
seed 21, ρ = 0, as Theorem 3 says). polar4d also decides seed 12 (zero response, q = 9/4), where Theorem 3 does not
apply ((N1) fails), and seed 1 now ends UNDECIDED (over 150 s before; Theorem 3: zero response). With v2, both
decide 25 germs and **agree on all 25**: the 24 below and seed 20 (q = 1/2, as Theorem 3 says);
no other verdict moved. With the first branch route, both decided 24 germs and agreed on all 24: q = 1/2 (five germs), 1/3 (three), 1/4 (two),
2/3 (two), 3/4, 1/6, and zero response with q = 3/2 (five), q = 1 (two) and ρ = 0 (three). It decides 7 germs that
the kernel run did not (seeds 4: q = 2/3; 13: 3/4; 17: 1/3; 23: 1/2; 33: 1/3; 5 and 30: zero response), each as
Theorem 3 says; two germs that were UNDECIDED before (21, 36) now run over 150 s. With the kernel only, both
decided 17 germs and agreed on all 17. polar4d also decides two germs where Theorem 3 does not apply ((N1)
fails): seed 18 (ρ = 0; R = −x3²x4 ≤ 0) and seed 31 (zero response, q = 3/2; random sampling of sR − D on the
orthant finds nothing positive at s = 10⁻², 10⁻⁴, 10⁻⁶). Theorem 3 is much faster where it applies, and polar4d
is slow on these germs because their polar curves have high degree.

**Five variables** ([`gitcalculator/polar5d.py`](../gitcalculator/polar5d.py), with the kernel in any number of
variables, [`gitcalculator/gbn.py`](../gitcalculator/gbn.py)). Facets go to the 4D engine in a frame of four of
their rays. In the open cone, the polar curve first (the curve kernel above with three lifts, with modular
normal forms past the caps); when the polar set has dimension ≥ 2, or its curve is out of reach, the critical
set C = {(x, s) : ∇D = s ∇R} in six variables: every arc of Γ in the open cone lies where ∇R = 0 (then R ≡ R(0) = 0
along it and sR − D < 0: no contribution) or is the x-projection of an arc of C. C always holds the line
{0} × (s-axis); the fibre checks add t·ℓ(x) = 1 (ℓ the sum of the facet normals, > 0 on the cone minus 0), which
removes exactly x = 0. When C is a curve its x-arcs come from the coordinate-branch route of §5, with the 2 × 2
minors of [∇D; ∇R] as the test equations, and with recursion on the coordinates that vanish identically on a
piece (the arcs with x_a ≡ 0 are those of C + (x_a)). Named germs, all right: x1² + … + x5² with R = x1 + … + x5 on the
orthant (q = 1/2, B = √5); x1² + x2² + x3² + x4² + x5⁴ with R = x5 on the orthant and on the cone over the
4-cube (q = 1/4, B = 1); x1² + x2² + x3⁴ + x4⁴ + x5⁶ with R = x1x5 + x3 on the orthant (q = 1/4, B = 1). 10 random
orthant germs, 600 s each: 3 decided, all agreeing with PR 73 (seed 4: q = 1/6, B = 1; seed 9: q = 1/4, B = 2;
seed 8, whose polar set has dimension 3: q = 3/2, B = 0.384900…, zero response, which Theorem 3 also gives); the
other 7 run over 600 s. The rerun with the power-series route (600 s each) gives the same three and stopped on
seed 2 with a PARI error: on a facet, the 4D kernel's lift z1 had a denominator with no nonzero term below the
series precision. The precision is now raised there (or the component retried when that denominator vanishes on
it exactly), and seed 2 is decided in 181 s: zero response, as Theorem 3 says. So 4 of the 10 are decided, all
agreeing with PR 73; seeds 0, 1, 3, 5, 6 and 7 ran over 600 s. With the six pieces of §5 the rerun
(`orthant5d_v5b.jsonl`, 600 s each) decides **5 of the 10, all agreeing with PR 73**: seed 3 for the first time
(zero response, 51 s: once saturated by the five coordinates, all positive on the orthant, its polar curve's 34
generators have a unit at 0, so the polar curve misses 0), and seeds 2 (zero, 333 s), 4 (q = 1/6), 8 (q = 3/2) and
9 (q = 1/4) as before. Seed 5 is decided too once polar5d saturates a polar set larger than a curve by the
coordinates positive on the open cone (each generator certified as for the route): its polar set has dimension 3
(Gröbner basis of 79 elements in 0 s), and after saturation by x1, …, x5 (97 generators, 2 s) dimension 1, so the
curve routes take it: **q = 5/12, B = 0.755465…, in 140 s**, as Theorem 3 says (q = 5/12). Every arc of Γ in the
open cone has those coordinates positive, so it lies on the saturation; a saturation of dimension ≤ 0 leaves no
such arc. The rerun with it (`orthant5d_v6.jsonl`, 600 s each) decides **6 of the 10, all agreeing with PR 73**:
seeds 2 (zero, 104 s), 3 (zero, 59 s), 4 (q = 1/6), 5 (q = 5/12, 163 s), 8 (q = 3/2, now 0.5 s, 118 s before: its
polar set of dimension 3 saturates to a curve, and the critical set is no longer needed) and 9 (q = 1/4). Seed 2 first ran over 600 s in this rerun: the local polar germ had 600 s per column before
the critical set, which is what decides it; it now has one 120 s budget for all columns. Seed 7 is decided too, after three
changes. (1) Step 1 in five variables: the local length searched from the degree Π(order of g_i) + 2, a lower
bound for e rather than for the degree k0 where the Hilbert function stops (26 for orders 2, 2, 2, 3, against
the Macaulay degree Σ(order − 1) + 2 = 5), and the route also paid for step 1's whole-ideal diagnostics (the
local length of all generators, and whether the germ is the point 0 alone), which it never uses. Now the search
starts at the Macaulay degree and grows (the same k0, h and e for any start) and the route skips the
diagnostics: seed 1's saturated polar curve of 35 generators takes 0.9 s and 42 MB in step 1, where it took 319 s
and 10 GB; seed 7's 115 generators take 8 s, where step 1 ran out of memory. The sparse search also tries random
combinations of only the k sparsest generators for growing k (seed 1: the 27 sparsest of 35 give the same
multiplicities with about half the terms). (2) Saturation coordinate by coordinate: seed 7's polar curve saturates by all five
coordinates in 403 s, past the route's 300 s, and by x5 alone in 1.4 s; when all at once does not finish in 60 s,
the coordinates are now taken one at a time and a stage that does not finish is skipped (any partial saturation
is sound in the same way). (3) A certified branch of V(g) on which some generator of the polar ideal is exactly
nonzero is dropped: g is a set of n − 1 elements of the ideal, such a branch is not on the polar set, and no arc
of Γ follows it (before, a branch of seed 7's g inside x5 = 0 left the precision cap with no verdict; the cap now
says which function vanished). Seed 7: its polar curve has no arc in the open cone, and the germ is **q = 1/4,
B = 1, in 139 s**, as Theorem 3 says (q = 1/4). Direct maximization on the open orthant (`direct_orthant5d.py`,
which knows nothing of polar curves) gives 1.005, 1.001 and 1.0002 of the law at s = 10⁻³, 10⁻⁴, 10⁻⁵; for seed 5
it gives 0.56, 0.66, 0.75, 0.81, 0.86 and 0.90 at s = 10⁻³ to 10⁻⁸, rising toward 1.

Seed 1 is decided, and seeds 0 and 6 are past their first obstacle; four changes to step 2 and one to the
saturation did it. (1) **A bug in step 2's batched normal forms.** They gather the reduction terms of one level
in chunks, and a chunk is extended so that a monomial's terms stay together, but the next chunk still started
at the fixed offset, so a monomial whose terms crossed a boundary was overwritten with the sum of its second
part only. This is what broke seed 0: at K = 16, 75 of the 256 normal forms x1 · m were wrong, the change of
basis came out of rank 246 instead of 256, and step 2 said "singular matrix mod p", where Singular's own
reductions show A_K free of rank 16 over F_p[s]/s^K with the expected basis. It only shows when a level has more
terms than one chunk, which is why the 4D germs never met it (step 3 would have refused a wrong candidate, so no
verdict rested on it). (2) **The parameter as the last variable.** When the standard monomials of I + y^K are
not x_a^k times those of I + y (seed 0 with y = x1: 352 of 384 outside at K = 24), step 2 reduced every monomial
it met with a dense vector of length μK (7 GB and 457 s per worker at K = 24). With x_a the last ring variable, ds
puts the powers of x_a last within each degree and the basis is a product (0.0 s in Singular), so step 2 now
reads both bases before any normal form, reorders when that gives a product basis, and maps the result back:
53 s and 0.9 GB at K = 24, the same W = det(Y − M_l) (checked at K = 16). (3) **Compact term arrays** in the
product case (32- and 16-bit integers: seed 1 at K = 36 in 0.9 GB instead of 2.7 GB), and (4) the structure of the
reduction (which monomials, which terms, which order), which depends only on the supports of the standard basis,
is **kept from one prime to the next**: a later prime costs 7 s instead of 19 s for seed 1 at K = 24, with the
same matrices. The real difficulty of these germs is then visible: **their branches are reduced but agree to
very high order.** The trace form tr(l^(i+j)) over F_p[s]/s^K has exact invariants (elimination with pivots of
least order keeps the precision), and they keep appearing as K grows: seed 1 separates 2, 3, 4 of its 6 points at
K = 16, 24, 36 and all 6 at K = 54 (discriminant order 150); seed 0 separates 8, 10, 14 of 16 at K = 16, 24, 36 and
all 16 at K = 54 (discriminant order 296, 2626 s and 6.3 GB in one process); seed 6's 4-variable facet curve of
weight 10 separates 2, 5, 6, 9 at K = 16, 36, 54, 81 and all 10 at K = 128 (discriminant order 440), so step 2's
cap on the order goes from 96 to 160. **Seed 1: q = 1/2, B = 2, in 2764 s**, as Theorem 3 says (q = 1/2): its
5D polar germ (e = 6 in x5) gets 24 candidates at K = 57, step 3 certifies 2 branches and step 4 proves 2 orbits
complete (sum 6 = e, 12 real half-branches, 3533 s for the germ alone); direct maximization gives exactly the law
(ratio 1.0000 at s = 10⁻³ to 10⁻⁶). (5) **Monomial factors out of the basis.** A basis element x^c h with x^c a
monomial in the coordinates positive on the open cone gives h in the saturation; saturated_basis now divides
these out, recomputes the basis, and repeats while the dimension is above 1, before Singular's saturation. Seed
6's polar basis of 117 elements has 4 with a factor x4 or x5, and one round brings the polar set from dimension 2
to a curve (113 elements, 426 s), where Singular's saturation never finished. Seed 6 now gets past both facet
curves (the weight-10 one in 2703 s: 1 orbit, 4 real half-branches) and stops at the 5D polar curve, whose step 1
crawls because the curve still has branches inside some coordinate hyperplanes (the local length in those
coordinates grows by 15 per order up to its cap, and after 2744 s no coordinate has a certified local
multiplicity), and at the 5D critical curve (elimination too large: 12376 monomials). Seed 0's 5D polar germ is certified by the route: step 2 finds its linear form at order 54, takes the exact
route (a Newton edge of W is not simple: Singular's Puiseux expansions of W over Q) at orders 27 and 42, and
gives 16 candidates; step 3 certifies 3 branches and step 4 proves 3 Galois orbits complete (sum 16 = e) with
**no real half-branch**, so no arc of its polar curve lies in the open cone (15999 s with one worker). The whole
germ: **seed 0 is zero response (q = 1, B = 1), in 16581 s** with one step 2 worker, as Theorem 3 says (zero);
direct maximization gives exactly 0 at s = 10⁻³ to 10⁻⁶. Two more
route changes: step 1's multiplicity mod p is an upper bound of e, which is all step 4 needs (certified distinct
branches summing to a bound of e are all of them), so the route no longer requires the exact value (seed 6's e ≤
75 in x4, whose exact kernel lift does not finish); and step 2 no longer tries as its parameter a form in the
coordinates where step 1 found no finite e (seed 6 spent its 600 s on x1, whose local standard basis has no
highest corner). Seed 6 then reaches step 2 with 75 points, at 7.7 GB at order 36 with no separation yet, past
what fits in 15 GB at order 54. **Seed 6 stays open, with this obstruction.** (a) *A non-reduced axis.* The
x4-axis lies on its 113-element polar curve with length 24 over Q(t) (Singular at the generic axis point, local
order in x1, x2, x3, x5), and the curve needs 5 generators there, so it is not a complete intersection and step
1's four equations, combinations of the generators, have length at least 25 there (25 mod p). So W = Y^25 W_t and
every g_b = Y^25 g_t exactly, and no linear form separates the fibre at any order. Step 2 now divides the factor
off when the parameter's axis is non-reduced (m ≥ 2) and that certified lower bound equals the length mod p, step
4 counts the other branches against e − m, and the axis is listed with the branches (`_axis_length`,
`ps_candidates._STRIP_AXIS`; the test `test_parameter_axis_on_the_curve_is_split_off` fails on the old code with no
separating form up to order 160). (b) *Sparse equations.* Step 1's combinations of all 113 generators have about
26,400 terms each (order 16 in 887 s, out of memory at order 36); combinations of the 15 sparsest, found after 193
s, have 84 to 97 terms with the same e = 75 and axis length 25 mod p (orders 16, 24, 36 in 34, 132, 639 s), so
the sparse search now gets 900 s when step 1's equations have more than 20,000 terms. (c) *Clustering.* The other
50 points still do not separate at orders 16, 24, 36: the Newton polygon of W_t has slope 4 from the start
(e_2, e_4, e_6, e_8 at orders 8, 16, 24, 32), so all 50 lie within s^4 of the axis (x1, x2 of order 4, x3 and x5
about 8), tr(l^k) has order at least 4k, and the Hermite matrix is singular modulo s^K unless K is above about
196 (cap 160). (d) *What was tried beyond that, none of which finished.* The chart x_b = x4^4 y_b by saturation
in x4 (mod p, global in y, local in x4: 20 min); the weighted initial ideal (weights 4,4,4,1,4, local: 22 min,
and 12 min with x4^40); removing the axis by local quotient or global saturation with the axis ideal (40 min
each); the chart's fibre algebra as the span of y_b = x_b/x4^4 inside step 2's x-algebra, whose span grows for
8 rounds on the axis block at order 36, 4 orders a round (the axis block has nilpotency 9 for both a generic form
and the maximal ideal, so order 60 or more is needed, and the x-algebra has 61,549 and 115,639 monomials at orders
24 and 30, about K^2.9: order 54 needs about 10 GB and ran out of memory twice, order 70 about 28 GB); x3
eliminated exactly by the implicit function theorem (one equation has the term 2 x3), after which the weighted
standard basis of the other three equations takes 0.6 s at weight 24 and shows the branches meeting the first
chart only at x1 = 0 and x1 = ±√8 x4^4, bunching again there, but gives no answer in 10 min at weight 32 or 18 min
at weight 40; local elimination to a plane curve in x4 and a generic form cut at x4^60 (30 min, 6.8 GB).
Direct maximization gives 0.0 at s = 10⁻³ to 10⁻⁵, as PR 73's zero response says, which is not a proof. Case 17 (`run5d.case(17)`), whose polar curve has
a ramified cycle, is decided: **zero response (q = 1, B = 1) in 1676 s**, as Theorem 3 says. Its facets go through,
and its 5D polar curve, saturated to 9 generators, has e = 12 in x4; step 2 gives 18 candidates, and the τ³ cycle,
which step 2 wrote over a field twice too large, is rewritten over its own field (§5), so step 4 proves the one
orbit complete (weight 12, 4 real half-branches). Before, its 5D polar curve had 19 generators, step 1 took 331 s
and its four combined equations had e = 27, and step 2's Singular call stopped at its 10-minute cap.
The first run (120 s, polar curves only) decided 2 and left 5 UNDECIDED and 3 over the
limit. PR 73 decides all 10 (6 zero response, 4 laws) in under a second each.

## 7. What stays open

- **The general engine.** The recursion of §3 needs the components of algebraic sets of any dimension. The 4D
  engine finds them when they are curves (by the Gröbner kernel, or locally by coordinate branches), surfaces
  given by two equations, hypersurfaces, or sets split by factoring the equations. All 100 random cube
  germs are decided over all runs, but seeds 99 and 11 need the power-series route for about 15 and 5 minutes,
  past its 90 s default, and seven more run over 400 s. A decomposition of surfaces of any shape is the next step.
- **Five or more variables.** Theorem PCₙ is proved for every n; polar5d codes n = 5 where the polar set or the
  critical set of sR − D in the open cone is a curve, after saturation by the positive coordinates (9 of 10
  random germs, seeds 0 and 1 with longer limits (4.6 and 0.8 hours), and case 17 decided). Seed 6 is open (§6):
  after its non-reduced axis (length 25) is split off, its other 50 polar points lie within s^4 of the axis, and
  separating them needs either step 2 at order about 200 (or the chart's lattice at order 60 to 80, about 28 GB)
  or weighted standard bases at each meeting point of repeated weighted blow-ups, which Singular does not finish
  past weight 24. A weighted standard-basis step of the engine's own, one meeting point at a time, is the next
  step.
- **Review.** Theorem PCₙ, Lemmas Mₙ, Sₙ and G, the Gröbner kernel and the 4D and 5D engines have not been
  reviewed by anyone else.

