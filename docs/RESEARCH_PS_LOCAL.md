# Power-series route, step 1: local equations of a curve germ and their exact local multiplicity

29 December 2026. Local branch `claude/ps-step1` on PR 83's head (83c4660). Module
`gitcalculator/ps_local.py`, tests `tests/test_ps_local.py` (standard library; numpy, when present, only makes
the linear algebra mod p faster). Labels as in [RESEARCH_COMPLETE_ND.md](RESEARCH_COMPLETE_ND.md): **proved**
(by hand, not reviewed by anyone), **checked**, **open**.

## 0. Summary

| Statement | Status |
| :--- | :--- |
| Lemma 1: n − 1 equations g vanishing at 0 with μ_ℓ = dim O/(g, ℓ) < ∞ cut out a curve germ at 0 (every component of dimension exactly 1), a complete intersection; then μ_ℓ = Σ_β m_β · ord_t ℓ(β(t)) over the complex branches β of V(g) at 0 (m_β the multiplicity of the scheme along β) | proved (§2) |
| Lemma 2 (Nakayama): h(k) = dim Q[x]/(J + m^k) is non-decreasing, ≤ dim O/J, and h(k) = h(k + 1) gives dim O/J = h(k) | proved |
| Lemma 3: every h(k), k ≤ K, is read off one echelon form of the Macaulay matrix of degree K with columns in ascending degree | proved |
| Lemma 4 (upper bound): one prime p gives dim O/J ≤ h_p(k₀) at the first k₀ with h_p(k₀) = h_p(k₀ + 1); in particular dim O/J < ∞ | proved |
| Lemma 5 (equality): μ rational vectors in the kernel of M_{k₀}, checked exactly, give dim O/J = h_p(k₀) | proved |
| Lemma 6 (Plücker): if G_j(0) ≠ 0, the n − 1 minors m_ij (i ≠ j) generate the ideal of all 2 × 2 minors of [∇F; ∇G] in O, also after dividing all minors by a common factor | proved; the relation is also checked exactly in the code |
| Implementation: `local_length`, `local_curve_equations`, `polar_local_curve`, `with_first_coordinate` | checked: 14 tests (both elimination back-ends), and the cube germs of §5 |
| Seed 4: μ = 18 for x₁, 9 for x₄ (polar ideal = 3 minors with column 4) | checked, exact; equals PR 83's flint numbers 18 and 9 |
| Seed 11: on the curve piece of the polar ideal (every monomial factor of the minors removed) dim O/(I, x₁) = dim O/(I, x₃) = 17 | checked, exact; equals PR 83's flint number 17 |
| The engine's own curve pieces (10 seeds, dumped by the PR 83 thread) | checked, all exact; equal to the emulation except seed 63 (27, engine piece from another branch) (§5) |

## 1. What step 1 hands to steps 2–4

Input: generators of an ideal I ⊂ Q[x₁..x_n] (dicts exponent tuple → rational) whose zero set near 0 is
expected to be a curve, and optionally the rows (∇F, ∇G) when I is the ideal of 2 × 2 minors (polar case).

Output (`LocalCurve`):

- `eqs`: n − 1 equations g₁..g_{n−1} ∈ I, and `combo`, the integer matrix with eqs = combo · gens (in the
  pivot case the minors' indices, with sign);
- `exact_ideal`: True when (g)O = IO (pivot case of Lemma 6), so V(g) and V(I) are the same germ as schemes
  and there is no residual branch;
- `mu[ℓ]`: a `LocalLength` for each form ℓ (the coordinates x₁..x_n and one generic form with small integer
  coefficients): μ_ℓ(g) = dim O/(g, ℓ), with k₀, the prime, `exact`, h_p(1..k₀ + 1), the standard monomials;
  None where no certificate was found under the caps (typically ℓ vanishes on a branch);
- `mu_ideal[ℓ]` = dim O/(I, ℓ) (all generators) — smaller than μ_ℓ(g) when the n − 1 equations add residual
  branches;
- `point_length` = dim O/I when it is finite: then (V(I), 0) = {0}, the piece has no branch at all;
- `best`: the form with the least μ.

How steps 3 and 4 use it. Step 3 lifts branches of V(g) (n − 1 equations: the Jacobian criterion and Hensel's
lemma work on a square system of n − 1 equations in the n − 1 coordinates other than the branch parameter).
Step 4 (ps_complete.py, Lemma C there) compares the weights Σ n_β, n_β = ord_t ℓ(β), of certified distinct
branches with e:

- e = μ_ℓ(g) and the branches of V(g): D = e proves the list complete for V(g), every branch reduced;
- e = μ_ℓ(I) and only the branches that lie on V(I) (every generator vanishes along them): D = e proves that
  list complete for V(I) (Lemma C of step 4 holds for any number of equations: e ≥ Σ m_β n_β). This target is
  never larger (g ⊂ I), and it does not count residual branches; but if O/I is not Cohen–Macaulay (an embedded
  point at 0), D < e even when the list is complete — the check then fails safe and the μ_ℓ(g) count remains.

When no coordinate has a finite μ (every coordinate hyperplane contains a branch, e.g. seed 51), steps 2–4 can
work in coordinates y = A x with y₁ = ℓ(x): `with_first_coordinate(eqs, n, ℓ)` returns the equations in y
(A integer with det ±1, x = U y) and μ_{y₁} of the new equations equals μ_ℓ of the old ones (checked in the
tests).

## 2. Proofs

O is the local ring of Q[x] at 0 (or of C[x], C{x}, C[[x]]: all the lengths below are lengths of Artinian
quotients supported at 0, which do not change under these completions and field extensions), m its maximal
ideal.

**Lemma 1.** Let g₁..g_{n−1} vanish at 0 and ℓ a linear form with μ_ℓ = dim O/(g, ℓ) < ∞. Then (V(g), 0) is
pure of dimension 1, A = O/(g) is Cohen–Macaulay of dimension 1, ℓ is a non-zerodivisor on A and
μ_ℓ = Σ_β length(A_β) · ord_t ℓ(β(t)).
*Proof.* By Krull's height theorem every minimal prime of (g) has height ≤ n − 1, so every component through
0 has dimension ≥ 1. A/ℓA has finite length, so dim A ≤ 1. Hence dim A = 1 and g is a system of parameters
of a regular local ring's quotient by n − 1 elements, i.e. a regular sequence: A is a complete intersection,
so Cohen–Macaulay. ℓ is a parameter of A, hence a non-zerodivisor (CM), and length(A/ℓA) = e(ℓ; A) (Serre). The
associativity formula gives e(ℓ; A) = Σ_p length(A_p) e(ℓ; A/p) over the minimal primes p (the branches over
C after completion), and e(ℓ; A/p) = e(ℓ; C{t}) = ord_t ℓ(β(t)) because the normalization C{t} of A/p is finite
and birational (rank 1). ∎ (**proved**) A consequence used everywhere: V(I) ⊆ V(g) for g ⊂ I, both of
dimension ≤ 1 at 0, so every branch of (V(I), 0) is a branch of (V(g), 0).

**Lemma 2.** For an ideal J with 0 ∈ V(J), let h(k) = dim Q[x]/(J + m^k). Then h is non-decreasing,
h(k) ≤ dim O/JO, and if h(k) = h(k + 1) then m^k O ⊆ JO and dim O/JO = h(k).
*Proof.* J + m^{k+1} ⊆ J + m^k gives monotonicity, and O/JO → O/(JO + m^k O) = Q[x]/(J + m^k) (a finite-length
quotient supported at 0) gives h(k) ≤ dim O/JO. If h(k) = h(k + 1), the inclusion is an equality:
m^k ⊆ J + m^{k+1}, so m^k O ⊆ JO + m · m^k O and Nakayama gives m^k O ⊆ JO; then O/JO = Q[x]/(J + m^k). ∎
(**proved**) With J = (g, ℓ) and ℓ = Σ c_i x_i, c_a ≠ 0, substituting x_a = −Σ_{i≠a} c_i x_i / c_a makes
Q[x]/(J + m^k) = Q[x']/((g') + m'^k) in the other n − 1 coordinates (ℓ homogeneous of degree 1, so
truncation by degree commutes with the substitution). If eventually h(k) < h(k+1) for every k, the value is
infinite; the code cannot certify that and reports `NotCertified` at its caps.

**Lemma 3.** Let M_K be the Macaulay matrix: columns the monomials of degree < K (ascending degree), rows the
truncations below degree K of x^α g'_i (all α). The row space W of M_K is (g') + m^K modulo m^K, and its
projection to the columns of degree < k is (g') + m^k modulo m^k, for every k ≤ K (rows whose lowest term has
degree ≥ k project to 0). In a row echelon form of M_K (pivot = leftmost non-zero entry), the projection of W to
the first c columns has rank = the number of pivots among those columns. So h(k) = #{monomials of degree < k}
− #{pivots in degree < k}, and h(k + 1) = h(k) exactly when every monomial of degree k is a pivot. ∎ (**proved**:
the echelon rows with pivots beyond c project to 0, those with pivots among the first c stay independent.)

**Lemma 4 (one prime: an upper bound).** M_K has integer entries (each g' is scaled to coprime integers). For
any prime p, rank_{F_p}(M_K mod p) ≤ rank_Q(M_K) (a non-zero minor mod p is a non-zero integer), so
h_p(k) ≥ h_Q(k) for every k. M_K mod p is the Macaulay matrix of g' mod p, and Lemma 2 holds over F_p: at the
first k₀ with h_p(k₀) = h_p(k₀ + 1), J_p + m^K = J_p + m^{k₀} for all K ≥ k₀, so h_p is constant from k₀ on.
Then h_Q is non-decreasing and bounded by h_p(k₀), so it is eventually constant, and by Lemma 2 over Q
dim O/JO = lim h_Q = h_Q(K) ≤ h_p(K) = h_p(k₀) for K large. ∎ (**proved**) In particular dim O/JO < ∞, which
is all that Lemma 1 needs: one prime certifies that V(g) is a curve at 0 (and that V(I) is, for g ⊂ I).

**Lemma 5 (equality).** Let P be the pivot columns of degree < k₀ of the mod-p echelon form and Φ the other
columns of degree < k₀ (|Φ| = h_p(k₀) = μ_p). If rational vectors v_f (f ∈ Φ), with (v_f)_f = 1, (v_f)_{f'} = 0
for the other f' ∈ Φ, satisfy M_{k₀} v_f = 0 exactly, then rank_Q M_{k₀} ≤ #columns − μ_p, so
h_Q(k₀) ≥ μ_p, and h_Q(k₀) ≤ dim O/JO ≤ μ_p (Lemmas 2, 4) gives dim O/JO = μ_p. ∎ (**proved**) The code
finds the v_f mod several primes from reduced echelon forms of the rows that were independent mod p
(skipping primes with another pivot set), combines them by the Chinese remainder theorem, rationally
reconstructs and checks M_{k₀} v_f = 0 over Z on every row. How the vectors were found plays no role in the
proof; a failed lift (cap: 400 primes or 600 s) leaves `exact = False` with the certified upper bound μ_p, never
a wrong value.

**Lemma 6 (Plücker).** With m_ab = F_a G_b − F_b G_a, G_j m_ik = m_ij G_k − m_kj G_i for all i, j, k (expand). If
G_j(0) ≠ 0, G_j is a unit of O and every minor is an O-combination of the n − 1 minors m_ij (i ≠ j): (those
minors) O = (all minors) O. The identity is linear in the minors, so it survives division of all minors by a
common factor c (c m'_ab = m_ab). The same with F in place of G. ∎ (**proved**; `plucker_check` also verifies
the identity exactly before the minors are used.) Then exact_ideal = True and μ_ℓ(g) = μ_ℓ(I).

When no entry of ∇G or ∇F is a unit at 0, n − 1 random integer combinations (coefficients in [−3, 3]) of the
generators are tried, and the one with the least μ on the generic form is kept. Any choice in I is valid
(Lemma 1 needs only g ⊂ I); a bad one only adds residual branches (larger μ_ℓ(g) − μ_ℓ(I)).

## 3. Algorithm and costs

`local_length(eqs, n, ℓ)`: restrict to ℓ = 0, truncate below K + 1, build M_{K+1} (sparse rows), echelon mod
p = 2³¹ − 1 (numpy int64 dense, or pure Python sparse), read h, and if no degree is full raise K (K ← max(K +
4, 3K/2)) up to `kmax` (default 60) or until h_p exceeds `mu_cap` (k₀ ≤ μ when μ is finite, so this loses nothing
below the cap) or the column count exceeds `COL_BUDGET` = 8000. Then Lemma 5 on M_{k₀}. Starting K: the product
of the n − 1 least orders of the equations, + 2 (Bézout's lower bound for μ).

`local_curve_equations`: the generic form is computed first; once a form has a finite μ_best, the others are
followed only while h_p ≤ 2 μ_best + 4 (steps 2–4 only need a small one). Random trials are compared on the
generic form with degree cap 18 (`trial_kmax`).

Timings in this container (4 cores, numpy): every μ of §5 below 0.5 s, including the exact lift (mostly one or
two primes); seed 11's curve piece 0.9 s for 5 forms of the ideal and of the 3 equations; a failed point-length
check (a curve piece: dim O/I = ∞) up to 15 s at the degree cap 12 in 4 variables.

## 4. Tests (tests/test_ps_local.py, 14, all pass with numpy and with numpy hidden)

Known by hand: the monomial curve (t, t², t³, t⁵) (μ = 1, 2, 3, 5); the cusp y² = x³, z = 0, w = xy (μ_x = 2,
μ_y = 3, μ_w = 5, μ_z = ∞ not certified, generic 2); a double line (length 2 counted); two lines, with an extra
generator, and the x₁-axis with an embedded point at 0 (dim O/(I, x) = 2); a point of length 3; a curve not
through 0 (μ = 0); large coefficients (3⁴¹, 10⁶) where the lift needs two primes; numpy against pure Python
(same h, k₀, μ, exact on 4 random systems); the pivot case for D = x₁² + x₂² + x₃² + x₄⁴, R = x₄ (the x₄-axis,
μ_{x₄} = 1, the others ∞; combo picks minors (1,4), (2,4), (3,4)); random combinations for the three
coordinate axes (μ_I = 3 on the generic form, μ_g ≥ μ_I, eqs = combo · gens); five variables (a monomial curve
μ = 1, 2, 3, 4, 7, and a polar germ with ∂R/∂x₅(0) ≠ 0); the unimodular change (A U = 1, μ preserved); seeds 4
and 11 against PR 83's numbers.

## 5. The hard cube germs (experiments/complete_4d/ps_step1_seeds.py)

Outputs: /mnt/project-files/hypersurface/power_series/step1/outputs/cube_hard_all.jsonl (one line per piece, with
the equations' combination, every LocalLength and the timings). Forms: x₁, x₂, x₃, x₄ and ℓ = x₁ + 3x₂ − 3x₃ + x₄.

**grad R(0) ≠ 0 (polar ideal exactly, 3 minors, Lemma 6):**

| seed | pivot | μ for x₁, x₂, x₃, x₄, ℓ | all exact |
| :--- | :--- | :--- | :--- |
| 4 | column 4 (∂R/∂x₄ = 2) | 18, –, –, 9, 9 | yes |
| 48 | column 4 (1) | –, –, –, 9, 9 | yes |
| 51 | column 2 (−1) | –, –, –, –, 14 | yes |
| 94 | column 2 (−1) | 12, 9, 6, 9, 6 | yes |
| 96 | column 2 (1) | 5, 3, 6, 3, 3 | yes |
| 99 | column 2 (1) | 9, 9, 9, 9, 9 | yes |

"–": no certificate under the caps; in every such case h_p grows by a constant from some degree on, the sign of
a branch inside that coordinate hyperplane. Seed 51 by hand (D = L² + x₁²x₃² + x₄⁶ with L = x₁ − 2x₂ + x₄/2,
R = −x₂ − x₃², local ideal (D₁, D₄, D₃ − 2x₃D₂)): three branches, the line L = x₃ = x₄ = 0 and the x₃-axis, each
of multiplicity 5 in the scheme (x₄⁵ = 0 along them), and the reduced branch x₁ = 4x₃², x₄⁵ = (2/3)x₃⁴ (x₃ = t⁵,
x₄ ∝ t⁴, ord_t ℓ = 4). So μ_ℓ = 5·1 + 5·1 + 4 = 14, as computed, and every coordinate vanishes on one of the
lines. Step 4's D = e cannot close this germ without the multiplicities m_β = 5 (its Lemma R certifies m_β = 1
only).

**grad R(0) = 0 (seeds 11, 22, 63, 81, 83, 92).** The six minors also vanish on surfaces where ∇R = 0 (seed 11:
R = −x₂(x₁x₃x₄ + x₂), and ∇R = 0 on {x₂ = 0, x₁x₃x₄ = 0}, three planes inside V(minors)), so (V(minors), 0) is not a curve and no
choice of equations from the minors can have finite μ. The engine first splits the minors on their factors
(polar4d.curve_arcs). Here that splitting is emulated on monomial factors only (V(x_i c, rest) = V(x_i, rest) ∪
V(c, rest)): of seed 11's 27 pieces, 6 have no certificate (they contain the surfaces), 7 are the point 0 alone
(point_length 2 to 31, so no branch), and the rest are curves. The piece with every monomial factor removed (the
one PR 83's engine meets with degree 75) has

| ideal | x₁ | x₂ | x₃ | x₄ | ℓ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| I (all 6 generators) | 17 | 31 | 17 | 21 | 15 |
| g (best of 4 random triples) | 24 | 38 | 24 | 28 | 22 |

all exact. 17 is PR 83's flint number; the triple adds residual branches of weight 7 for x₁.

The other five, on the same emulated pieces (every value exact; "none" = not certified under the caps; the
main piece is the one with every monomial factor removed):

| seed | pieces | no certificate | point 0 only | curves | main piece μ_I for x₁, x₂, x₃, x₄, ℓ | main piece μ_g | time (all pieces) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 11 | 27 | 4 | 7 | 16 | 17, 31, 17, 21, 15 | 24, 38, 24, 28, 22 | 50 s |
| 22 | 72 | 2 | 39 | 31 | 10, 6, 14, 5, 5 | 12, 8, 16, 6, 6 | 70 s |
| 63 | 144 | 2 | 107 | 35 | 24, 24, 32, none, 24 | 24, 24, 32, none, 24 | 99 s |
| 81 | 288 | 132 | 23 | 133 | 4, 4, 8, 4, 4 | 4, 4, 8, 4, 4 | 739 s |
| 83 | 18 | 3 | 2 | 13 | none, none, none, 17, 13 | none, none, none, 20, 16 | 40 s |
| 92 | 36 | 13 | 2 | 21 | none, none, 22, none, 22 | none, none, 36, none, 29 | 44 s |

The largest generic μ_I over the curve pieces is the main piece's in every case (15, 5, 24, 4, 13, 22). These are
the sizes a power-series method works at, against global curve degrees up to 75. The emulated pieces are not the
engine's: pari also splits non-monomial factors, so the engine's pieces are finer and their μ can only be smaller
or equal on each component; the numbers above are for checking step 1, not a substitute for the engine's split.

**On the engine's own pieces.** The PR 83 thread dumped the generators that reach `_curve_local` (head 2188457,
240 s per seed; power_series/step1/engine_pieces.jsonl). `local_curve_equations` on them (exact throughout;
outputs/engine_pieces_mu.jsonl):

| seed | engine curve degree | gens | μ_I for x₁, x₂, x₃, x₄, ℓ | μ_g (3 equations) | time |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 4 | 63 | 6 | 18, –, –, 9, 9 | same | 1.9 s |
| 11 | 75 | 12 | 17, 31, 17, 21, 15 | 24, 38, 24, 28, 22 | 8.2 s |
| 22 | 42 | 4 | 10, 6, 14, 5, 5 | 12, 8, 16, 6, 6 | 2.2 s |
| 48 | 75 | 8 | –, –, –, 9, 9 | same | 4.3 s |
| 63 | 27 | 10 | 27, 27, 27, –, 27 | same | 7.8 s |
| 81 | 66 | 7 | 4, 4, 8, 4, 4 | same | 12.4 s |
| 83 | 75 | 6 | –, –, –, 17, 13 | –, –, –, 20, 16 | 5.3 s |
| 94 | 72 | 5 | 12, 9, 6, 9, 6 | same | 2.7 s |
| 96 | 101 | 7 | 5, 3, 6, 3, 3 | same | 21.4 s |
| 99 | 63 | 13 | 9, 9, 9, 9, 9 | same | 28.3 s |

Every value equals the emulation's main piece and the polar-ideal numbers above, except seed 63, whose engine
piece (from the Gröbner-failure branch) is not the emulated one: 27 against 24. Seeds 51 and 92 did not reach
`_curve_local` in 240 s. The PR 83 thread's flint numbers (18 and 9 for seed 4, 17 for seed 11) were taken on
these same pieces, uncertified; here they are exact.

## 6. Hook for the integration (PR 83 thread)

In polar4d, where a curve piece goes to `_curve_local` (degree > SPLIT_DEGREE), convert the piece's generators
to dicts (flint `fmpz_mpoly.to_dict()` or the pari polynomial's terms; `normalize` accepts integer, Fraction,
flint and pari coefficients through their strings) and call

    lc = ps_local.local_curve_equations(gens, 4)           # or polar_local_curve(D, R, 4, common=g)

then give `lc.eqs` and the coordinate `a` of `lc.best` (or `with_first_coordinate(lc.eqs, 4, lc.best)` for a
generic form) to steps 2 and 3, and e = `lc.mu[lc.best].mu` (or `lc.mu_ideal`, see §1) to step 4. Require
`lc.mu[...].exact` before step 4 declares completeness (an upper bound alone suffices for completeness too:
D ≥ μ_p ≥ μ_Q ≥ D, but the exact value is cheap here). 5 variables: the same calls with n = 5 (polar5d's critical
set with its extra variables: pass all variables, the curve is then in C^{n+k}).

## 7. Open

- Seeds 51 and 92: their pieces did not reach `_curve_local` in the PR 83 thread's 240 s dump.
- Fewer residual branches when no entry is a unit: smarter combinations (e.g. a column w with w·∇R(0) ≠ 0 does
  not exist then; other generating sets), or using μ_I for step 4 (§1).
- Non-reduced polar schemes (seed 51): μ counts lengths, so step 4's D = e needs m_β known (Lemma R of step 4
  certifies m_β = 1 only).
- Speed for larger μ: dense numpy elimination is O(rows · cols²) per degree cap; flint's nmod_mat would be the
  natural back-end inside the engine (not used here: python-flint is not installed in this container).
- No outside review of the proofs.
