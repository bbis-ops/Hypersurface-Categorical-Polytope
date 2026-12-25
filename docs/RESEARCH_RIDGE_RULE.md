# The ridge rule, proved: Theorem RR

**Status.** Derived on 25 Dec 2026 by one Claude session. Nothing here has been
independently reviewed. Each result carries its own label:

- **proved**: the proof is written here, and only here. Theorem RR uses neither
  [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3) nor
  [Proposition K](PROPOSITION_K.md);
- **checked exactly**: [`ridge_rule.py`](../experiments/ridge_rule.py) checks the
  hypotheses, the constants and the projections in rational arithmetic, run by
  the `suite` job ([`test_ridge_rule.py`](../tests/test_ridge_rule.py));
- **checked numerically**: direct maximization of sR − D with no Newton data
  ([`ridge_rule_numeric/`](../experiments/ridge_rule_numeric/)), run by the
  `numeric` job ([`test_ridge_rule_numeric.py`](../tests_numeric/test_ridge_rule_numeric.py));
- **conjecture**.

This closes the gap left in [the recursive law](RESEARCH_RECURSIVE_LAW.md),
section 5: the ridge rule on curved zero sets had only a lower bound. Notation is
that of that note.

Setting: D ≥ 0 and R polynomials on the orthant O = [0,∞)^n, D(0) = R(0) = 0, and
Δ(s) = sup (s·R(c) − D(c)) over a fixed compact neighbourhood of 0 in O (such as
[0,1]^n) on which D vanishes only at 0. For small s only points near 0 compete.

## 0. The answer

1. **The ridge rule is a theorem** (Theorem RR below, **proved**) whenever R = −Σ h_k F_k² + Σ F_k M_k + P
   with F_k weighted homogeneous, D bounded below by a weighted norm, the penalty strictly lowest
   (2·deg F_k < ord P̃) and two explicit "projection" conditions on Z = {F = 0}. The proof is about one
   page, uses neither Theorem 3 nor Prop K, and gives an error rate: Δ(s) = C_Z s^γ (1 + O(s^η)).
2. **C1, C2 and C3 are decided**, with exact constants (**proved**, hypotheses checked by hand and by machine):
   - C1: γ = 6, C = 3125/11337408
   - C2: γ = 5/2, C = √5/2000
   - C3: γ = 6, C = 3125/11337408
3. **Direct maximization agrees to s = 1e-20** on C1, C2, C3, K3 and a new curved ridge case C4
   (**checked numerically**). The gap Δ − Δ_Z shrinks at exactly the rate s^η the proof gives, in all five.
4. **The same theorem reproduces all 18 recorded constants it covers**: the curved C1–C3 and K3, the
   Theorem RZ cases (Z1, Z1b, Z5, Z8, Z9, G1, P4a) and the cases where Conjecture R fails (K1, T1, T2, N1,
   G2, P4b, E2). For the last seven it proves the chart law's value without any charts.
5. **A second-order term, checked numerically:** when M = 0, Δ(s) − Δ_Z(s) = λ²/(4hs)·(1 + o(1)), with λ
   the Lagrange multiplier of the restricted problem. This gives (125/108)s for C1, (5/108)s for C3 and
   (50/27)σ for K3, matching direct maximization to every printed digit.

## 1. Theorem RR

**Notation.** Weights w ∈ (0,∞)^n, quasi-norm |c|_w = max_i |c_i|^{1/w_i}. A polynomial Q has *order ≥ k* if
every monomial c^α in it has ⟨w,α⟩ ≥ k; Q_k is its part of weighted degree exactly k.

**Data.** Polynomials D, P, F_1…F_r, M_1…M_r and constants h_k > 0, with

    R = −Σ_k h_k F_k² + Σ_k F_k M_k + P,      P̃ = P + Σ_k M_k²/(4h_k),
    Z = {c ∈ O : F_1 = … = F_r = 0},          W = {c ∈ O : F_k = M_k/(2h_k) for all k}  (the ridge).

Completing the square gives the identity **R = P̃ − Σ_k h_k G_k²**, G_k = F_k − M_k/(2h_k). So R = P̃ on
the ridge W and R ≤ P̃ everywhere.

**Hypotheses.**
- **(H1)** D has order ≥ d and D(c) ≥ δ₀|c|_w^d on O near 0, for some δ₀ > 0.
- **(H2)** P̃ has order ≥ e with 0 < e < d. Each F_k is weighted homogeneous of degree m_k with
  **2m_k < e**. Each M_k has order ≥ μ_k with **μ_k > m_k**.
- **(H3) projection onto Z:** there are K, r₀ > 0 such that every c ∈ O with |c|_w < r₀ has a z ∈ Z with
  |z|_w ≤ K|c|_w and |c_i − z_i| ≤ K Σ_k |F_k(c)|·|c|_w^{w_i − m_k} for every i.
- **(H4) lift onto the ridge:** every z ∈ Z with |z|_w < r₀ has a c ∈ W with |c|_w ≤ K|z|_w and
  |c_i − z_i| ≤ K Σ_k |M_k(z)|·|z|_w^{w_i − m_k}. (When every M_k = 0, take c = z.)

Put q = e/d, γ = 1/(1 − q) = d/(d − e),

    B = sup over z ∈ Z∖{0} of  P̃_e(z) / D_d(z)^q,     C_Z = (1 − q)·q^{q/(1−q)}·max(B,0)^{1/(1−q)},

and let d′ > d, e′ > e be the orders of D − D_d and P̃ − P̃_e (∞ if zero).

**Theorem RR (proved).** Under (H1)–(H4),

    Δ(s) = C_Z s^γ + O(s^{γ+η}),   η = min over k of {e − 2m_k, μ_k − m_k, e′ − e, d′ − d} / (d − e) > 0.

In words: restrict to Z, add the fibre maximum M²/(4h) of the terms linear in F, and apply the power law
there. That is the ridge rule of the recursive law's section 5, now with both bounds.

### Proof

**Lemma L (weighted Lipschitz).** If Q has order ≥ k and |x|_w, |y|_w ≤ ρ ≤ 1, then
|Q(x) − Q(y)| ≤ L_Q Σ_i ρ^{k − w_i} |x_i − y_i|, with L_Q depending only on Q.
*Proof.* Every point of the segment [x, y] has |·|_w ≤ ρ, since each coordinate lies between x_i and y_i.
For a monomial with α_i ≥ 1, |∂_i c^α| = α_i|c^{α−e_i}| ≤ α_i ρ^{⟨w,α⟩ − w_i} ≤ α_i ρ^{k − w_i}. Apply the
mean value theorem. ∎

**Step 1 (a priori scale).** Δ(s) ≥ 0 (take c = 0). If s·R(c) − D(c) ≥ 0 then, using R ≤ P̃ and (H1),
δ₀|c|_w^d ≤ D(c) ≤ s·P̃(c) ≤ s K₁|c|_w^e, so |c|_w ≤ ρ_s := (K₁s/δ₀)^{1/(d−e)}. The same bound holds for
z ∈ Z with s·P̃(z) − D(z) ≥ 0. Note ρ_s^{d−e} is a constant times s, and s ρ_s^e is a constant times s^γ.

**Step 2 (upper bound).** Take c with s·R(c) − D(c) ≥ 0, so |c|_w ≤ ρ_s, and z from (H3); put ρ = K|c|_w.
By the identity and Lemma L applied to P̃ (order e) and D (order d),

    sR(c) − D(c) = sP̃(c) − D(c) − s Σ h_k G_k(c)²
                 ≤ [sP̃(z) − D(z)] + Σ_i (s L_P ρ^{e−w_i} + L_D ρ^{d−w_i}) |c_i − z_i| − s Σ h_k G_k(c)².

The bracket is at most Δ_Z(s) := sup_{z∈Z} (sP̃(z) − D(z)). By (H3), ρ^{e − w_i}|c_i − z_i| ≤ K′ Σ_k ρ^{e − m_k}|F_k(c)|,
and ρ^{d − m_k} = ρ^{d−e}ρ^{e−m_k} ≤ K″ s ρ^{e−m_k}. So the middle sum is at most Σ_k A_k|F_k(c)| with
A_k ≤ K₂ s ρ_s^{e − m_k}. Now |F_k| ≤ |G_k| + |M_k(c)|/(2h_k) ≤ |G_k| + K₃ρ_s^{μ_k}, and maximizing over |G_k|,

    A_k|F_k| − s h_k G_k² ≤ A_k²/(4 s h_k) + K₃ A_k ρ_s^{μ_k} ≤ K s^{1 + (2e − 2m_k)/(d−e)} + K s^{1 + (e − m_k + μ_k)/(d−e)}.

Against s^γ = s^{1 + e/(d−e)} the two terms are smaller by s^{(e − 2m_k)/(d−e)} and s^{(μ_k − m_k)/(d−e)}.
Hence Δ(s) ≤ Δ_Z(s) + O(s^{γ+η}).

**Step 3 (lower bound).** If Δ_Z(s) ≤ 0 there is nothing to prove. Otherwise take z ∈ Z with
sP̃(z) − D(z) close to Δ_Z(s), so |z|_w ≤ ρ_s, and c ∈ W from (H4). On W, R = P̃, so by Lemma L and (H4)

    sR(c) − D(c) = sP̃(c) − D(c) ≥ sP̃(z) − D(z) − Σ_k K₂ s ρ_s^{e − m_k}·K|M_k(z)| ≥ sP̃(z) − D(z) − O(s^{γ+η}).

Hence Δ(s) ≥ Δ_Z(s) − O(s^{γ+η}).

**Step 4 (the restricted problem).** On |z|_w ≤ ρ_s, |P̃ − P̃_e| ≤ K|z|_w^{e′} and |D − D_d| ≤ K|z|_w^{d′},
which change Δ_Z by O(sρ_s^{e′} + ρ_s^{d′}) = O(s^{γ+η}). (H1) gives D_d ≥ δ₀|z|_w^d (take the limit along
τ^w z). Each F_k is weighted homogeneous, so Z is invariant under z ↦ τ^w z. Writing z = τ^w ζ with
|ζ|_w = 1, s·P̃_e(z) − D_d(z) = sτ^e P̃_e(ζ) − τ^d D_d(ζ), whose sup over τ > 0 is
(1−q) q^{q/(1−q)} (P̃_e(ζ)/D_d(ζ)^q)^{1/(1−q)} s^γ when P̃_e(ζ) > 0 and 0 otherwise. Taking the sup over ζ
gives exactly C_Z s^γ. ∎

**Remarks.**
- The proof never uses (N1), (N2), Theorem 3, Prop K or a chart. The only geometry is (H3) and (H4).
- (H2)'s 2m_k < e says the negative sum of squares is the strictly lowest part of R, which is exactly why
  (N2) fails and Theorem 3 abstains on these germs. When 2m_k ≥ e Theorem 3 normally applies directly.
- What (H3) rules out: Z singular away from 0 inside O (two sheets crossing along a ray, a cuspidal ray),
  where the distance to Z is not of the order |F|/|c|^{m−1}. Untested.

## 2. C1, C2, C3 decided

All three have w = (1,1,1) and D = Σ c_i^d ≥ |c|_∞^d, so (H1) holds with δ₀ = 1.

| Case | D | R | F, M, P | d, e, m, μ | γ | C | η |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| C1 | c0⁶+c1⁶+c2⁶ | −(c0c2−c1²)² + c1⁵ | c0c2−c1², 0, c1⁵ | 6, 5, 2, – | 6 | 3125/11337408 | 1 |
| C2 | c0¹⁰+c1¹⁰+c2¹⁰ | −F² + F·c1³ + c1⁷ | c0c2−c1², c1³, c1⁷ | 10, 6, 2, 3 | 5/2 | √5/2000 | 1/4 |
| C3 | c0⁶+c1⁶+c2⁶ | −(c0²+c1²−2c2²)² + c0c1c2³ | c0²+c1²−2c2², 0, c0c1c2³ | 6, 5, 2, – | 6 | 3125/11337408 | 1 |

For C2, P̃ = c1⁶/4 + c1⁷, so e = 6 (the ridge term) and e′ = 7.

**(H3) for the cone F = c0c2 − c1² (C1, C2), proved.** In sup norm. If c1 ≥ 2·max(c0, c2), take z = 0: then
|F| ≥ c1² − c1²/4 = (3/4)c1² and |c − z| = c1 ≤ (4/3)|F|/|c|. Otherwise, if c0 ≥ c2, take z = (c0, c1, c1²/c0):
it lies on Z ∩ O, |c|_∞ ≤ 2c0, |c − z| = |F|/c0 ≤ 2|F|/|c|_∞ and |z|_∞ ≤ 4|c|_∞. If c2 > c0, the mirror
image. So K = 4.

**(H4) for C2, proved.** For z ∈ Z with z0 ≥ z2 (so z0 = |z|_∞, as z1 = √(z0z2) ≤ z0), take
c = (z0, z1, z2 + z1³/(2z0)). Then F(c) = z1³/2 = M(c)/2, so c is on the ridge, and |c − z| = |M(z)|/(2|z|_∞).
Mirror image if z2 > z0.

**(H3) for the quadric F = c0² + c1² − 2c2² (C3), proved.** Take z = (c0, c1, ρ) with ρ = √((c0²+c1²)/2).
Then |c2 − ρ| = |F|/(2(c2 + ρ)), and c2 + ρ ≥ |c|_∞/√2, so |c − z| ≤ |F|/(√2|c|_∞), and |z|_∞ ≤ |c|_∞.

**The constants, exactly (proved).**
- C1: on Z = {(u², uv, v²)}, P̃_e/D^{5/6} = ((uv)⁶/D)^{5/6} and (uv)⁶/D = 1/(x + 1 + 1/x) with x = (u/v)⁶,
  at most 1/3. So B = 3^{−5/6} and C = (1/6)(5/6)⁵·3^{−5} = 3125/11337408.
- C2: P̃_e = c1⁶/4, and the same substitution gives (1/4)((uv)^{10}/D)^{3/5} ≤ (1/4)·3^{−3/5}. So
  C = (2/5)(3/5)^{3/2}·4^{−5/2}·3^{−3/2} = √5/2000.
- C3: on Z put c0 = r cos t, c1 = r sin t, c2 = r/√2 and y = sin 2t. Then P/D^{5/6} =
  y / (4√2·(9/8 − 3y²/4)^{5/6}), which increases in y, so the sup is at y = 1: B = 1/(4√2·(3/8)^{5/6}) = 3^{−5/6},
  the same B as C1. So C3's constant equals C1's.

**Machine check of (H3)/(H4)** (200,000 random points over 12 decades, random coordinate supports;
also a rational grid in [`ridge_rule.py`](../experiments/ridge_rule.py)): worst constant 1.9992 for the cone projection (bound 2 in the region where z ≠ 0),
0.7071 for the quadric, lift constants 0.5001 (C2) and 0.1773 (C4); every z lands in O with
|F(z)| ≤ 4.4e-16·|z|², every lift satisfies F = M/2 to 7.8e-16·|c|².

## 3. Checks

### 3.1 Theorem RR's constant against every recorded value ([`rr_constants.py`](../experiments/ridge_rule_numeric/rr_constants.py))

B maximized on an explicit parametrization of Z (multistart Nelder–Mead in log coordinates, mpmath polish
or exact boundary evaluation), then C_Z by the formula. No earlier script is used.

| Case | γ | C_Z (Theorem RR) | Recorded | Recorded by | Relative difference |
| :--- | :--- | :--- | :--- | :--- | :--- |
| C1 | 6 | 2.7563619479867e-4 | 3125/11337408 | ridge rule, numeric only | 7e-17 |
| C2 | 5/2 | 1.1180339887499e-3 | √5/2000 | ridge rule, numeric only | 7e-18 |
| C3 | 6 | 2.7563619479867e-4 | 3125/11337408 | numeric only | 1e-16 |
| K3 | 8/3 | 0.027455490406958 | 0.0274555 | Prop K review, numeric only | 3e-7 (recorded to 6 digits) |
| Z1, Z1b | 4 | 1/256 | 1/256 | Theorem RZ | exact |
| Z5 | 4 | 27/256 | 27/256 | Theorem RZ | 1e-16 |
| Z8 | 4 | 1/256 | 1/256 | Theorem RZ | exact |
| Z9 | 3 | 0.0054912944471687 | 2√51/2601 | Theorem RZ | 3e-40 |
| G1 | 4 | 1/256 | 1/256 | Theorem RZ | 6e-18 |
| P4a | 4 | 1/512 | 1/512 | Theorem RZ | exact |
| K1 | 3 | 1/432 | 1/432 | chart law (Conj R fails) | 6e-17 |
| T1, T2 | 3 | 125/432 | 125/432 | chart law (Conj R fails) | 3e-17 |
| N1 | 3 | 125/3888 | 125/3888 | chart law (Conj R fails) | 2e-17 |
| G2 | 3 | 125/3888 | 125/3888 | chart law (Conj R fails) | 2e-17 |
| P4b | 3 | 1/1728 | 1/1728 | chart law (Conj R fails) | 4e-17 |
| E2 | 3 | 1/1728 | 1/1728 | chart law (Conj R fails) | 6e-17 |
| C4 (new) | 5/2 | 1.2923357491288e-3 | none | – | – |

Hypotheses for the linear and weighted cases: (H3) is a coordinate projection (for example c1 := c0 for
F = c0 − c1; c2 := (c0+c1)/2 for G1/G2; c1 := c0/2 for Z9; z = (c0,c0,c0) for the line in Z8 and N1) and
(H4) shifts one coordinate (c0 += c2²/2 for K1, T1, G2; c1 += c2²/2 for T2; c2 := c1 − c0²/2 for N1;
c0 += c2c3/2 for P4b; c0 += c1²/2 for E2). K1, Z9 and P4b need weights (3,3,2) or (3,3,2,2), which make D
weighted homogeneous of degree 12. In every case 2m < e and μ > m.

### 3.2 Direct maximization ([`direct_rr.py`](../experiments/ridge_rule_numeric/direct_rr.py))

Δ(s) by a theory-free search: one coordinate eliminated exactly (roots of a univariate polynomial), a log
grid plus Nelder–Mead over the other two, then a Newton polish of the full gradient in mpmath at 60 digits.
The second version works in scaled coordinates c = s^a x, adds a continuation start and a ridge-lift
start, and keeps the best value. Extra starts can only raise Δ, so they cannot make the upper bound look
true. Δ_Z(s) is the ridge rule's value with every term of P̃, computed on Z's parametrization.

| Case | s | Δ/(C s^γ) | Δ_Z/(C s^γ) | (Δ − Δ_Z)/(C s^γ) |
| :--- | ---: | ---: | ---: | ---: |
| C1 | 1e-4 | 1.0001157496719 | 1 | 1.15750e-4 |
| C1 | 1e-10 | 1.00000000011574 | 1 | 1.15741e-10 |
| C1 | 1e-20 | 1.0 | 1 | 1.15741e-20 |
| C3 | 1e-4 | 1.00000462961927 | 1 | 4.62962e-6 |
| C3 | 1e-10 | 1.00000000000463 | 1 | 4.62963e-12 |
| C3 | 1e-20 | 1.0 | 1 | 4.62963e-22 |
| K3 | 1e-4 | 1.05210745505158 | 1 | 0.0521075 |
| K3 | 1e-10 | 1.00050967350091 | 1 | 5.09674e-4 |
| K3 | 1e-20 | 1.00000023651528 | 1 | 2.36515e-7 |
| C2 | 1e-4 | 1.38173659091944 | 1.57284478907178 | −0.191108 |
| C2 | 1e-10 | 1.01124450462767 | 1.01504505968273 | −0.00380056 |
| C2 | 1e-16 | 1.00035468256583 | 1.00047296211901 | −1.18280e-4 |
| C2 | 1e-20 | 1.00003546560498 | 1.00004728799352 | −1.18224e-5 |
| C4 | 1e-4 | 1.34575081001014 | 1.37732586848154 | −0.0315751 |
| C4 | 1e-10 | 1.0075506005339 | 1.0086331281539 | −0.00108253 |
| C4 | 1e-20 | 1.0000236148212 | 1.0000270399076 | −3.42509e-6 |

These runs went to s = 1e-20 with the full search; CI repeats s = 1e-4, 1e-8, 1e-12 with a lighter one.

- **The rate is the theorem's η, in every case.** C1 and C3: the gap falls by 100 per factor 100 in s (η = 1).
  K3: by 10^{1/3} per decade (η = 1/3). C2 and C4: by 10^{1/4} per decade (η = 1/4); at s = 1e-16 and 1e-20
  the C2 gap is −1.1828e-4 and −1.1822e-5, a factor 10.005 over four decades.
- **C2 matches the earlier thread:** its ratio 1.011244505 at s = 1e-10 (the recursive law's section 5) is reproduced
  to all ten digits by this search.
- **The sign of the gap differs**, as the proof allows. With M = 0 the gap is ≥ 0 (Z points are feasible
  with R = P̃). With M ≠ 0 the ridge point sits off Z, D and P̃ move at first order there, and the gap is
  negative (C2, C4); Step 3 bounds it by O(s^{γ+η}).
- **A first version of the search** (no rescaling, no continuation) lost the optimum for C1 below
  s = 1e-8; with continuation added it holds for C1, C3 and K3 (the rows above), but it followed a wrong
  local maximum for C2 and C4, whose rows come from the rescaled search. The wrong runs were discarded.
  The rescaled search was also rerun on C1, C3 and K3 at all 19 scales and gives the same ratios to
  every printed digit.

### 3.3 The second-order term (checked numerically, derivation sketched)

When M = 0 and the maximizer z*(s) of the restricted problem is a point of Z where ∇F ≠ 0, write
∇(sP − D)(z*) = λ∇F(z*) (Lagrange). Moving off Z by F = φ changes s·R − D by λφ − shφ² to second order,
which adds λ²/(4hs). At z* = σ(1,1,1):

| Case | σ | λ | predicted gap / Δ_Z | observed |
| :--- | :--- | :--- | :--- | :--- |
| C1 | 5s/18 | −6σ⁴ | 15σ²/s = (125/108)s | 1.15741e-k at s = 1e-k, k = 6…20 |
| C3 | 5s/18 | −(6/5)σ⁴ | (3/5)σ²/s = (5/108)s | 4.62963e-(k+2) at s = 1e-k |
| K3 | (5s/24)^{1/3} | −8σ⁶ | (50/27)σ | 2.36515e-7 at s = 1e-20 (formula: 2.3652e-7) |

A full proof needs a second-order version of Steps 2–3; not written.

## 4. What stays open

- **Independent review** of Theorem RR, Lemma L, and the (H3)/(H4) verifications.
- **Higher powers:** R = −hF^{2k} + Σ_{j<2k} F^j M_j + P with k ≥ 2 (Q1, Q2, S1, K2b). The fibre maximum
  is no longer a polynomial, so the identity R = P̃ − hG² has no direct analogue. I expect the same
  projection argument to work with a Young-type bound, but have not written it.
- **(H1) is restrictive:** H0 and H1 (curved graphs c0 = c1 + c2²) need weights (2,2,1) to make F
  homogeneous, and then Σ c_i⁸ is not bounded below by |c|_w^8. The chart law decides those two.
- **A general criterion for (H3):** I expect "Z∖{0} smooth and transverse to the faces of O" to imply it by
  compactness, but I verified (H3) case by case. A singular Z (two sheets crossing along a ray inside O) is
  untested and is where the rule could fail.
- **D with negative coefficients** is allowed by Theorem RR as long as (H1) holds (unlike Theorem RZ), but
  no such case was run.
- **Into the calculator:** B is a sup over Z of a scale-invariant ratio, so in 2D and on parametrized Z it is
  the same kind of computation as Prop K. The hard part to automate is checking (H3)/(H4).

## Files

- [`experiments/ridge_rule.py`](../experiments/ridge_rule.py): the identity, (H1),
  (H2), η, Theorem RR's constant through the calculator's Theorem 3 and
  Proposition K on the restricted pair, the closed forms and the projections
  (standard library). Tests: [`tests/test_ridge_rule.py`](../tests/test_ridge_rule.py), 36 tests.
- [`experiments/ridge_rule_numeric/rr_constants.py`](../experiments/ridge_rule_numeric/rr_constants.py):
  C_Z for 19 cases against the recorded values (numpy, scipy, mpmath).
- [`experiments/ridge_rule_numeric/direct_rr.py`](../experiments/ridge_rule_numeric/direct_rr.py):
  direct maximization (numpy, scipy, sympy, mpmath).
- [`tests_numeric/test_ridge_rule_numeric.py`](../tests_numeric/test_ridge_rule_numeric.py):
  23 tests, run by the `numeric` job (about 1 minute with `-n auto`).
