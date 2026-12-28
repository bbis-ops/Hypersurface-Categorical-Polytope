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
| 4 variables: an engine that computes Γ when every set in the recursion is a curve, a hypersurface or empty, and says UNDECIDED otherwise (§5) | implemented; checked (§6) |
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
- **(H).** On every closed facet by the 3D `check_H`; in the open cone by Proposition H′, the same recursion with
  (ℓ, D) for ℓ the sum of the facet normals or one of five positive perturbations of it.
- **Caps (each raises `Undecided`; none can give a wrong law).** 18 projections from pairs of the three
  lowest-degree equations and 8 random combinations per curve; a cost cap on the plane elimination
  (Z1-degree × Z1-degree × total degree ≤ 3000; four times over it ends the curve); a surface factor of degree
  over 24; at most 400 branches from splitting reducible equations; series precision doubled 9 times from 16
  terms; the 3D engine's own caps on facets.


## 6. Checks

__CHECKS__

## 7. What stays open

__OPEN__
