# Power-series route, step 4: is the list of branches complete? A count over C

29 December 2026. Local branch `claude/ps-step4` off PR 83's head (83c4660). Code:
[`gitcalculator/ps_complete.py`](../gitcalculator/ps_complete.py); tests:
[`tests/test_ps_complete.py`](../tests/test_ps_complete.py) (standard library only). Labels as in
[RESEARCH_COMPLETE_ND.md](RESEARCH_COMPLETE_ND.md): **proved** (by hand, not reviewed by anyone),
**checked**, **open**.

## 0. Summary

| Statement | Status |
| :--- | :--- |
| Lemma C (counting): e = dim C{x}/(g, x_a) ≥ Σ m_β n_β over all complex branches β of V(g) at 0, n_β = ord_t x_a(β(t)), m_β ≥ 1 the multiplicity of the component; equality when the local ring is Cohen–Macaulay, in particular for r = n − 1 equations | proved (§2) |
| Lemma D (distinctness): if disc_y F ≠ 0, where F is the monic polynomial over Q[[x]] whose roots are the D Puiseux series L(branch) of the listed orbits over every embedding and every n-th root of unity, then the orbits give distinct complex branches with primitive parametrizations and Σ n_β = D = Σ (deg K)·n | proved (§3) |
| Lemma H: a determinant over F_p[[x]] known modulo x^M is certified nonzero, with its exact order, by elimination with least-valuation pivots when every pivot has valuation < M | proved (§3.3) |
| Proposition (completeness): D = e proves that the list holds every complex branch, each reduced | proved (§4) |
| Proposition O (obstruction): D < e with r = n − 1 and every listed branch reduced (Lemma R, a Jacobian minor ≢ 0 along it) proves that branches of total weight e − D are missing; otherwise D < e leaves three causes open | proved (§4) |
| Real branches of a complete list: the orbits' real embeddings (real roots of their fields' polynomials) | proved (§4.2) |
| Lemma N (normal form): every branch has a primitive parametrization over its field of definition k with x_a = c t^n, c ∈ k; the canonical scaling t = λs puts any primitive parametrization there; on such input, with enough terms, Lemma D succeeds for all but finitely many forms L | proved (§4.3) |
| The implementation | checked: 23 tests on hand-made germs with known branches and e, among them a 10-branch germ over four fields (ord disc = 81 by hand, found 81), duplicates, reparametrizations, non-primitive and conjugate-repeated parametrizations, non-reduced and non-CM germs, 4 and 5 variables (§5) |
| Integration into polar4d / polar5d (step 3's branches → orbits, e from step 1) | open: hook described in §6, left to the PR 83 thread |

## 1. Setting and inputs

O = C{x_0, …, x_{n−1}}, g_1, …, g_r ∈ Q[x] with g_i(0) = 0, A = O/(g), a a coordinate, and

  e = dim_C O/(g_1, …, g_r, x_a) < ∞  (step 1's output).

Finite e forces dim A ≤ 1 (dim A/x_aA ≥ dim A − 1). A *branch* of V(g) at 0 is a minimal prime p of A with
dim A/p = 1; its normalization is C{t} and gives a primitive parametrization β(t), β(0) = 0. Write
n_β = ord_t x_a(β(t)) = dim C{t}/(x_a∘β) (the intersection multiplicity of the branch with the hyperplane
x_a = 0) and m_β = length A_p (1 exactly when V(g) is reduced along β).

**Input from step 3** (`BranchOrbit`): a monic m ∈ Q[α] of degree d, K = Q[α]/(m), n ≥ 1,
and series x_j(t) ∈ K[t] exact modulo t^N with x_a = c t^n (c a unit of K, rational or not) and x_j(0) = 0, such that substituting any complex
root of m for α gives a branch of V(g) at 0 (true for every root as soon as it is for one when m is
irreducible: the g_i are rational). The orbit stands for those d parametrizations. Real and complex branches
are handled alike. Membership in V(g) is step 3's certificate (Hensel lifting); this step only re-checks it
below t^N, modulo a prime, and raises if a term is nonzero.

Formal versus convergent: all lengths are the same in Ô = C[[x]] (finite-length quotients do not change under
completion), and an analytic local domain is analytically irreducible (C{x} is excellent and Henselian), so the
branches of Ô/(g) are the completions of those of A. Everything below may be read in C[[x]] and C[[t]].

## 2. Lemma C (counting)

**Lemma C.** e ≥ Σ_β m_β n_β, the sum over all branches of V(g) at 0, with equality when A is Cohen–Macaulay
(depth A = dim A = 1). If r = n − 1 and dim A = 1, A is a complete intersection, hence Cohen–Macaulay.

*Proof.* If dim A = 0 there are no branches and the claim is e ≥ 0. Let dim A = 1. Then x_a is a parameter
(A/x_aA has finite length). Let H = H⁰_m(A) (elements killed by a power of the maximal ideal), a module of
finite length, and A′ = A/H. A′ has depth 1, its associated primes are the branches p, and x_a lies in none of
them (else A/(p + x_a) would not have finite length), so x_a is a nonzerodivisor on A′. Hence

  e = ℓ(A/x_aA) ≥ ℓ(A′/x_aA′) = e(x_a; A′),

the inequality because A/x_aA surjects onto A′/x_aA′, the equality because for a nonzerodivisor
ℓ(A′/x_a^k A′) = k ℓ(A′/x_aA′). If A is Cohen–Macaulay then H = 0 and equality holds throughout. The
associativity formula for multiplicities gives e(x_a; A′) = Σ_p ℓ(A′_p) e(x_a; A′/p), and A′_p = A_p because
H_p = 0 for p ≠ m. For a branch B = A/p with normalization B̄ = C{t}, B̄/B has finite length and B̄ has rank 1,
so e(x_a; B) = e(x_a; B̄) = ℓ(B̄/x_aB̄) = dim_C C{t}/(x_a∘β) = n_β. Hence e ≥ Σ m_β n_β, with equality when
A is Cohen–Macaulay. For r = n − 1: O is Cohen–Macaulay and ht(g) = n − 1 = r, so g is a regular sequence and
A is a complete intersection. ∎ (**proved**)

Since m_β ≥ 1 and n_β ≥ 1: any list S of distinct branches has Σ_{β∈S} n_β ≤ e, and **Σ_{β∈S} n_β = e forces
S = all branches, every m_β = 1 and (if A is not known CM) H = 0.**

## 3. Lemma D (the listed branches are distinct and primitive)

Fix a rational linear form L in the coordinates other than x_a. For an orbit, ψ = L(x(t)) ∈ K[[t]]. Its *roots*
over x = x_a are the Puiseux series ψ_{σ,ζ} = σ(ψ)(ζ (x/c)^{1/n}) for the d embeddings σ of K and the n roots
of unity ζ. Let F be the monic polynomial of degree D = Σ_orbits d n whose roots are all of them, over all
orbits.

**Lemma D.** If disc_y F ≠ 0, then each parametrization σ(x(t)) is primitive (it is the normalization of its
branch, so n_β = n), and distinct pairs (orbit, σ) give distinct branches. Hence the listed orbits give
Σ d over distinct branches, with Σ n_β = D.

*Proof.* For a branch β with a primitive parametrization and x_a∘β = c t^n, the n series L∘β(ζ (x/c)^{1/n})
are the values of L over x on the branch: they depend on β only (another primitive parametrization with
x_a = c′ t^n differs by t ↦ (c′/c)^{1/n} ζ t, which permutes them). Call this set R(β).
(i) Primitive: the n roots of one (orbit, σ) are distinct, so ψ_σ has n distinct conjugates under the Galois
group μ_n of C((t)) over C((x)) and generates C((t)) over C((x)). The fraction field of the image of
C[[x]] → C[[t]] contains ψ_σ and x, hence is C((t)): the parametrization is birational onto its image, so
C[[t]] is the normalization of that branch.
(ii) Distinct: if two pairs gave the same branch β, both root sets would be R(β), so F would have repeated
roots. ∎ (**proved**)

### 3.1 F from traces

E = K((t)) with t^n = x/c is a free Q((x))-module of rank dn (basis α^i t^j), and its embeddings over Q((x))
are exactly the pairs (σ, ζ) (char 0, m squarefree). So the power sums of F's roots are traces:

  P_k = Σ_orbits Tr_{E/Q((x))}(ψ^k),  Tr(α^i t^j) = Tr_{K/Q}(α^i) · (n (x/c)^{j/n} if n | j, else 0),

with Tr_{K/Q}(α^i) from Newton's identities (no division). All P_k lie in Q[[x]]. If every series is exact
modulo t^N, ψ^k is exact modulo t^N and P_k is exact modulo x^M, M = min ⌈N/n⌉.

### 3.2 The discriminant as a Hankel determinant

For monic F with roots r_1, …, r_D, the Gram matrix of the power sums is H = (P_{i+j})_{0≤i,j<D} = VᵀV with V
the Vandermonde matrix, so det H = Π_{i<j}(r_i − r_j)² = disc F. This is an identity of integer polynomials,
so it holds for the reduction modulo a prime p not dividing the denominators; a nonzero reduction proves
disc F ≠ 0. (Any of 2⁶¹ − 1, 2³¹ − 1, … is used, the first that divides no denominator; a second prime is tried
before a form is given up.)

### 3.3 Lemma H (exact order of a determinant known to finite precision)

**Lemma H.** Let H be a D × D matrix over F_p[[x]] known modulo x^M. Eliminate with, at each step, a pivot of
least valuation v in the remaining block (row and column swaps), subtracting f·(pivot row) with
f = (a_ik / x^v)/(pivot / x^v), computed modulo x^{M−v}. Every computed entry stays exact modulo x^M. If
every pivot has valuation v_k < M, then det H = ± x^{Σ v_k} · unit; in particular det H ≠ 0.

*Proof.* f is exact modulo x^{M−v} and the pivot row's entries have valuation ≥ v, so f·(row) is exact modulo
x^M. Applying the same elementary operations (with the computed f, exact series) to the true matrix keeps
true ≡ computed modulo x^M, so at the end true = U + x^M E with U upper triangular, U_kk = x^{v_k}·unit and
every entry of row k of U of valuation ≥ v_k. Then U + x^M E = diag(x^{v_k}) · W with W ≡ unit upper
triangular modulo x (because M − v_k ≥ 1), so det W is a unit. ∎ (**proved**)

The module reports `disc_order` = Σ v_k and `max_pivot`; F modulo x^M settles the question once
M > max_pivot. When a pivot reaches x^M the answer is "not certified", which happens for a repeated or
non-primitive branch (disc F = 0), an unlucky form L (four are tried), or too few terms.

## 4. The completeness check

**Proposition.** Let the orbits pass Lemma D, D = Σ d n. Then D ≤ e (else the inputs are inconsistent and the
module raises), and D = e proves that the listed orbits give every complex branch of V(g) at 0, each with
m_β = 1. *Proof.* Lemma D and Lemma C. ∎ (**proved**)

This holds for any number r of equations (the full polar ideal included); only the obstruction below needs
r = n − 1.

**Lemma R (reduced along a branch).** If some (n − 1)-minor Δ of the Jacobian (∂g_i/∂x_j) is not 0 along β,
then m_β = 1. *Proof.* Let q ⊂ R = C[[x]] be the prime of β; R_q is regular of dimension n − 1 and
Δ ∉ q. Let f_1, …, f_{n−1} be the g_i of Δ's rows. If Σ a_k f_k ∈ q²R_q with not all a_k in qR_q, applying
∂/∂x_j (which maps q²R_q into qR_q, and f_k ∈ q) gives Σ a_k ∂f_k/∂x_j ∈ qR_q for every j: a nonzero vector in
the kernel of the transposed Jacobian modulo q, against Δ ∉ q. So the f_k are independent in qR_q/q²R_q, which
has dimension n − 1: they form a regular system of parameters and generate qR_q. Hence (g)R_q = qR_q and
A_q = κ(q), of length 1. ∎ (**proved**) In the code, "Δ ≢ 0 along every branch of the orbit" is certified
modulo p by gcd(m, coefficients of the minors) = 1 (a common factor over Q would survive reduction).

**Proposition O (obstruction).** Let D < e. (a) If r = n − 1 and every listed orbit passes Lemma R, then
branches of V(g) at 0 are missing, of total weight Σ_missing m_β n_β = e − D ≥ 1. (b) Otherwise the deficit
e − D = Σ_missing m n + Σ_listed (m_β − 1) n_β + ℓ(H) is not split by this step: a branch may be missing, a
listed branch may be non-reduced, or (r > n − 1) A may have an embedded component. *Proof.* (a) A is Cohen–
Macaulay (Lemma C) and the listed m_β are 1. (b) The proof of Lemma C. ∎ (**proved**)

So the check never declares a list complete that is not: an overcount would need two listed parametrizations
of one branch or a non-primitive one, which Lemma D excludes, or a wrong e or a wrong branch, which are the
inputs' certificates.

### 4.1 Precision

F is known modulo x^M with M = min ⌈N/n⌉. Certification needs M > max_pivot. On the 10-branch test germ
(roots of valuations 2/3 to 2, ord disc = 81) the largest pivot is 20, so N = 72 terms (M = 24) suffice and
N = 60 (M = 20) does not. The practical rule: ask step 3 for N terms, and double N when the answer is "not
certified"; a genuine repeat never certifies, so cap the doubling.

### 4.2 Reading off the real branches

Once Lemma D holds, the complex conjugate of the branch of (orbit, σ) is the branch of (orbit, σ̄) (c and the
coefficients lie in K, so conjugation acts on them through σ), so it is real exactly when σ is a real
embedding: the real branches are (orbit, real root of m), `real_roots(m)` gives isolating intervals, and each
real branch has the real parametrization x_a = σ(c) t^n over t ∈ (−ε, ε), i.e. the engine's two half-branches
t > 0 and t < 0. Normal forms (§4.3) are real at real embeddings automatically (y² = −x³ is x = −t², y = t³).
A form over a field larger than the field of definition, such as x = t², y = √2 t³ over Q(√2) for y² = 2x³,
lists the branch once per embedding and is caught by Lemma D (test
`test_ramified_branch_over_a_field_and_its_normal_form`).

### 4.3 Lemma N: the normal form, and which step makes it

Step 3 reported (29 Dec) that the cusp-type branch x = τ², y = √2 τ³ over Q(√2), as its lifting produces it,
is refused here whatever e is: its two embeddings are the same branch (τ → −τ). The fix belongs to step 3,
with two helpers from this side, for the reason in (iii).

**Lemma N.** (i) Let β be a branch of V(g) at 0 and k its field of definition (the field fixed by the
automorphisms of C that map β to itself; a number field, since the g_i are rational). Then β has a primitive
parametrization over k with x_a = c t^n, c ∈ k^×, and its [k : Q] embeddings are pairwise distinct branches.
(ii) For a primitive parametrization over any K with x_a = c t^n, choose exponents k_1, …, k_r with nonzero
coefficients a_i (in any coordinates) and integers u_0, …, u_r with u_0 n + Σ u_i k_i = 1 (possible exactly
because the parametrization is primitive), and put λ = c^{−u_0} Π a_i^{−u_i}, t = λ s. The scaled series do not
depend on which of the n parametrizations t ↦ ζt was given; so their coefficients, and c λ^n, lie in k.
(iii) On orbits given over their fields of definition this way, with enough terms, disc F ≠ 0 for all forms L
outside a proper Zariski-closed set.

*Proof.* (i) Let q be β's prime in C[[x]] and q_k = q ∩ k[[x]]; B = k[[x]]/q_k is a complete local domain of
dimension 1 and its normalization B̄ is a complete discrete valuation ring with residue field k′ ⊇ k. Because
normalization commutes with the separable extension k ⊂ C and β has a single point over 0, B̄ ⊗_k C is local, so
k′ = k and B̄ = k[[s]]. Then x_a = u s^n with u = u_0(1 + …) a unit; s′ = s (u/u_0)^{1/n} ∈ k[[s]] (binomial
series, characteristic 0) gives x_a = u_0 s′^n. The embeddings of k give distinct branches because k is the
field of definition. (ii) Replacing t by ζt (ζ^n = 1) multiplies a_i by ζ^{k_i} and leaves c, so λ becomes
λ ζ^{−Σ u_i k_i} = λ ζ^{u_0 n − 1} = λ ζ^{−1}, and a_k λ^k and c λ^n do not change. Two embeddings σ, σ′ that
give the same branch give parametrizations that differ by such a ζ, so the scaled coefficients b satisfy
σ(b) = σ′(b): b lies in the field fixed by β's stabilizer, which is k. (iii) The branches are distinct with
primitive parametrizations (i), so the D roots are distinct series as soon as L separates them; two given roots
coincide only for L on a proper linear subspace, and there are finitely many pairs. ∎ (**proved**)

So the rejection of the √2 form is right (counting it as two branches would overcount, and the module cannot
certify from truncations that two embeddings are the same branch, since equality of two infinite series is
not decided by finitely many terms). Two ways were considered:

- **This side counts distinct roots instead** (step 3's second suggestion): it would have to prove that two
  roots are *equal*, which truncations cannot do without step 3's uniqueness order for each lift and explicit
  automorphisms of K. Rejected.
- **Step 3 emits normal forms** (its first suggestion, made general by Lemma N): chosen. To make it easy here:
  * `BranchOrbit` now takes c ∈ K, not only rational (needed: y² = √3 x³ has normal form x = √3 t², y = 3 t³
    over Q(√3), with no rational c); step 3's `orbit_data` can pass its c as it is and drop its
    "c must be rational" refusal.
  * `normal_form(orbit)` applies the canonical scaling (ii) and returns the orbit over Q when every scaled
    coefficient is rational (the √2 form becomes x = s²/2, y = s³/2 over Q, which then checks complete with
    e = 2). When the field of definition is a proper subfield other than Q, the scaled orbit comes back over K
    and step 3 rewrites it over the subfield the scaled coefficients generate (PARI, `nfsubfields` or a
    primitive element of the coefficients).
  * When the check refuses a list, `repeated_orbits` names the orbits that fail on their own (not in normal
    form, non-primitive, too few terms) and `clashing_pairs` the pairs that fail together (one branch listed
    twice, such as conjugates as two orbits, or two branches agreeing past the precision).

## 5. Checks

`python -m pytest -q tests/test_ps_complete.py`: 29 pass in 1.1 s. Germs are lifts of plane curves
h(x_0, x_1) = 0 to C⁴ or C⁵ by graphs (x_2 = x_0x_1, x_3 = x_1, x_4 = x_0² + x_1), for which e = ord_y h(0, y)
and the branches are the Puiseux branches of h, plus the monomial curve (t³, t⁴, t⁵, 0) (4 equations, CM,
e = 3).

| Case | Expected | Result |
| :--- | :--- | :--- |
| cusp y² = x³ | complete, e = 2, ord disc 3 | as expected |
| (y² + x²)(y − x²): orbit over Q(i) + one rational | complete, e = 3, 1 real | as expected; also in C⁵ |
| y³ = 2x³ over Q(∛2) | complete, 1 real of 3 | as expected |
| y² = 2x³ as x = 2t², y = 4t³ / as x = t², y = √2 t³ | complete / not certified | as expected |
| y² = −x³ with c = −1 | complete, real | as expected |
| monomial curve, 4 equations | complete | as expected |
| same branch twice; t → −t; t → t² (non-primitive); y = ix and y = −ix as two orbits over Q(i) | never complete | not certified in each |
| a series off the curve | error | ValueError |
| D > e | error | ValueError |
| a branch dropped (CI, reduced) | missing certified, deficit = its weight | as expected, in C⁴ and C⁵ |
| (y − x²)² = 0 | incomplete, not called missing, Jacobian vanishes | as expected |
| monomial curve with e raised to 4 (4 equations) | incomplete, not called missing | as expected |
| contact orders 3, 1, 1 over Q; α x + x² (α² = 2) with ±x^{3/2} | ord disc 10; 13 | 10; 13 |
| agreement up to x⁵ with N = 8 / 12 | not certified / ord 10 | as expected |
| 10 branches: (y² + x²)(y³ − 2x²)(y − x)(y² − 3x⁴ − x⁵)(y² − x³ − x⁴) over Q, Q(i), Q(√3) | complete, e = 10, 5 real, ord disc 2 · 40.5 = 81 by hand; dropping each orbit leaves a certified gap of its weight | as expected (81) |
| 40 random lists with injected t → −t duplicates | never certified when a duplicate is present | 0 false certificates |
| y⁴ = 3x⁶ as one orbit x = √3 t², y = 3t³ over Q(√3) (c not rational) | complete, e = 4, 2 real | as expected |
| step 3's x = t², y = √2 t³ next to y = x | refused; diagnosis names that orbit | as expected |
| ±i as two orbits next to y = x² | refused; diagnosis names the pair | as expected |
| `normal_form` of the √2 form | over Q: x = s²/2, y = s³/2; complete with e = 2 | as expected |
| `normal_form` of y = ix over Q(i); of y = ±t³ + t⁴ (x = t²) | stays over Q(i), complete; both signs give the same scaled series | as expected |
| c = α with m = α² − α; c = 0 | ValueError (not a unit) | as expected |

Speed: the 10-branch check takes 0.02 s at N = 72; random orbits with D = 21 over fields of degree up to 4 and
N = 150 take 2.5 s (pure Python).

## 6. Hook for the PR 83 thread (not done here: shared files untouched)

1. From step 1: the equations g (dicts exponent tuple → rational, n entries), the coordinate a and e.
2. From step 3: for each branch in normal form (Lemma N, §4.3): the field polynomial (pari `K.mod`, made monic,
   coefficients lowest first), c ∈ K, n, and the coefficient lists of the lifted series (pari polmods lifted to
   coefficient lists in α), all to one precision N. `ps_complete.normal_form` does the scaling and the case of
   a branch defined over Q.
3. `r = ps_complete.check_completeness(orbits, e, equations=g)`.
   * `r.complete`: the real branches are (orbit, each of `real_roots(orbit.minpoly)`); match the engine's real
     embedding (`theta0`) to the isolating interval and evaluate them as today (`_eval_combo`-style). Extra
     branches from a V(g) larger than the polar set only add valid lower bounds.
   * `r.status == "not_certified_distinct"`: ask step 3 for twice the terms and retry (cap it); then UNDECIDED.
   * `r.status == "incomplete"`: UNDECIDED; with `r.missing_certified`, step 2 missed branches of weight
     `r.deficit` (report it as a bug in the candidate search, not a property of the germ).
4. Receipts can record `r.D`, `r.e`, `r.distinct.disc_order`, `r.distinct.form`, `r.distinct.prime`.

## 7. Open

- The Hankel determinant needs more terms than the deepest contact order (max pivot 20 against contact 2 in
  the 10-branch test). Pairwise blocks (disc of each orbit's F and resultants between orbits) would be smaller
  matrices; not needed so far.
- e for a coordinate x_a; any linear form ℓ with (g, ℓ) of finite colength works the same way once the branches
  are given with ℓ = c t^n.
- Not reviewed by anyone outside this thread.
