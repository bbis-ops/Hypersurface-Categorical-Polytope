# The zero-set step at q = 1: the valley rule

**Status.** Derived on 25 Dec 2026 by one Claude session, on top of
[Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md) (PR 70). Nothing here has been
independently reviewed. Each result carries its own label:

- **proved**: the proof is written here, and only here; it uses Theorem T of PR 70 (not
  independently reviewed) and, for one corollary, [Proposition K](PROPOSITION_K.md);
- **proved given Prop K**: the only extra input is Proposition K applied to a lower-dimensional pair;
- **checked numerically**: by direct maximization of the original sR − D at s = s* + ε in
  [`experiments/zero_set_q1_numeric/`](../experiments/zero_set_q1_numeric/), which uses no D*, no
  valley and no Newton data, and shares no code with `gitcalculator/` or the PR 70 scripts; the parts
  listed in §5.4 run in CI in the `numeric` job;
- **conjecture**.

Notation is that of PR 70's note: D ≥ 0 and R in the edge chart, ρ(t) ~ Bt, s* = 1/B,
D* = D − s*R, and Proposition K's C = (1−q) q^{q/(1−q)} B^{1/(1−q)}, γ = 1/(1−q).

---

## 0. The answer in one screen

**The zero-set step as stated in PR 70 is false. A corrected version, "restrict to the valley of D*",
is proved whenever D* is nondegenerate (quadratic) across its zero set, and it needs no ridge
correction from R.**

| Question | Answer | Status |
| :--- | :--- | :--- |
| Is "restrict to the zero set Z of D*'s failing face part, then reapply" right? | **No.** V1: right exponent, wrong constant (C′ = 4/3, rule says 1). V2: wrong exponent (γ′ = 3/2, rule says 2). | **Proved** (exact closed forms), checked numerically |
| What replaces it? | Restrict to the **valley** of D*: the points where D* is smallest across Z (∂D*/∂L = 0 in a transverse coordinate L). Δ(s* + ε) is squeezed between Δ_V(ε) and Δ_V(ε(1 + O(ε))), where Δ_V is the response of the pair (D*, R) restricted to the valley. | **Proved** when ∂²D*/∂L² is positive definite at the vertex, D ≥ 0 near the vertex and the valley projection keeps P (Theorem V) |
| Does it need the ridge repair (Conjecture R′ of the Prop K review, Theorem RR of PR 71)? | **No.** R's slope across the valley is bounded by D ≥ 0 (Glaeser's inequality), so leaving the valley gains at most κε²(D* + s*R), which only moves ε by a factor 1 + O(ε). | **Proved** inside Theorem V |
| Why the difference from Conjecture R? | There R vanishes at leading order on Z, so a ridge term competes with what is left. Here R_w = D_w/s* > 0 on Z, so a ridge only perturbs a positive leading term. | Proved (the proof of Theorem V); same picture for k ≥ 2 checked numerically |
| interior-sup | Valley = Z (D* has no term linear in L), Δ(1 + ε) ~ ε². Exact: (2ε + ε²)²/4. | **Proved** (Theorem V) |
| boundary-sup-3d | Not a zero-set case: (D*, R) satisfies (N1) and (N2), so Prop K already gives 4ε³/27 (Theorem T(2)). Theorem V also gives it, with the valley on the c2 axis. | **Proved** (two ways) |
| Quartic (or higher) vanishing across the valley, total cancellation, valleys reached in two steps | Valley rule holds in 5 of 5 cases (V4, V5, TC1, TC2, W2); the ridge shows up only in the correction term, of relative size ε^{1/3} (k = 2, no total cancellation: V4, V5) or a slower, case-dependent power (ε^{1/6} in TC1, ε^{1/4} in TC2, ε^{2/9} in W2's second step). | **Conjecture**, checked to ε = 1e-12 in two variables and to 1e-6 in three |

**About the calculator.** In PR 70's tests, the calculator's Theorem 3 on the renormalised pair
(D*, R) abstains on interior-sup ("base", because (D*, R) fails (N1)) and on boundary-sup-3d
("undecided", because its exact three-variable sign test cannot settle the mixed-sign face part
c0² − c0c1 + c1²). Theorem V decides the first. The second was never a zero-set case; it needs a
better sign test, not this note. On the original pairs, the Python calculator at `1db47ad` (and on
PR 70's branch) answers "proved, Δ(s) = 0 for all sufficiently small s > 0", which is correct, since
the response starts only at s* = 1. **Side finding:** on V1 and V2 the calculator (on `main` and on
PR 70's branch) answers "licensed, Δ(s) = Θ(s^102333.49)" and "Θ(s^51173.372)". Both are wrong:
D − sR = D* + (1 − s)R ≥ 0 on the whole box for s ≤ 1, so Δ(s) = 0 for s ≤ 1. The cause is a
numerically measured edge order (2.000078 against the true 2) that turns q* = 1 into 0.99998 and
γ = 1/(1 − q*) into a five-digit number. This pull request does not change the calculator.

---

## 1. Setting and an identity

Setting of [Theorem T(2)](RESEARCH_PROPK_EXTENSIONS.md#22-the-edge-q--1-a-local-threshold-and-an-onset-law): v = 0 a simple vertex in its edge chart, P ∩ U = [0, δ)ⁿ, D and R
analytic near 0, ρ(t) ~ Bt, s* = 1/B, **D* = D − s*R > 0 on P ∖ {0}** with D* ≥ a|x|^N (sub-critical
onset). Theorem T(2) proves Δ(s* + ε) = sup_P (εR − D*), the response of the pair (D*, R).

**Identity (proved, one line).** εR − D* = (ε/s*)·D − (1 + ε/s*)·D*. So the onset is also the
response of the pair (D*, D), whose two members are both ≥ 0:

  Δ(s* + ε) = (1 + ε/s*) · sup_P (ηD − D*),  η = ε/(s* + ε).

This is what makes q = 1 different from Conjecture R: the function that multiplies ε is a
nonnegative function D, not a signed R.

**When the step is needed.** At a weight w with r(w) = 1 and no total cancellation,
D*_w = D_w − s*R_w. It vanishes at ξ in the open orthant exactly when the q = 1 sup of R_w/D_w is
attained there (PR 70's remark), and then R_w(ξ) = D_w(ξ)/s* > 0. So on the zero set of the failing
face part, **R is positive at leading order**. That is the fact the whole note runs on.

## 2. The literal rule is false (proved)

PR 70's conjecture: restrict D* and R to the zero set Z of the failing face part of D* and reapply.
Two counterexamples, both with s* = 1, Z = {c0 = c1}, and D = D* + R:

**V1 (constant).** D* = (c0 − c1)² + c0²(c0 − c1) + c0⁴, R = 2c0c1. Then D = c0² + c1² + c0³ − c0²c1 + c0⁴
≥ 0, (N1) holds for (D, R), R ≤ D, R/D → 1 along c0 = c1, so s* = 1 and the onset is sub-critical.
Put y = c0, L = c0 − c1. Then εR − D* = 2εy² − 2εyL − L² − y²L − y⁴, a quadratic in L. Its maximum over
L is at L = −(εy + y²/2), so

  Δ(1 + ε) = max_y [(2ε + ε²)y² + εy³ − (3/4)y⁴] ~ (4/3) ε².

The rule restricts to L = 0: max_y (2εy² − y⁴) = ε². Wrong constant by 4/3. In general,
D* = (c0 − c1)² + 2a c0²(c0 − c1) + c0⁴ gives C′ = 1/(1 − a²) against the rule's 1.

**V2 (exponent).** D* = (c0 − c1 + c0²)² + c0⁶, R = 2c0c1 (so D = c0² + c1² + 2c0³ − 2c0²c1 + c0⁴ + c0⁶).
With M = L + y², εR − D* = (2ε)y² + 2εy³ − 2εyM − M² − y⁶; maximizing over M (M = −εy) gives

  Δ(1 + ε) = max_y [(2ε + ε²)y² + 2εy³ − y⁶] ~ (4√6/9) ε^{3/2} = 1.0886621 ε^{3/2}.

The rule gives ε² (D* = y⁴ + y⁶ on Z). Wrong exponent: the true response is larger by a factor that
grows like ε^{−1/2} (1136 at ε = 1e-6, table in §5).

Both formulas are exact reductions (the L- or M-maximization is a quadratic), and direct maximization
confirms them (§5). **What went wrong:** D* has a term linear in L (c0²(c0 − c1) in V1; the cross term
of the square in V2), so the bottom of D* across Z is not on Z. The valley is L = −y²/2 in V1 and
L = −y² in V2, where D* is (3/4)y⁴ and y⁶.

## 3. The valley rule (Theorem V, proved)

**Theorem V.** In the setting of §1, assume:

- **(V1)** D ≥ 0 on a full neighbourhood of 0 in ℝⁿ, not only on P. (It holds whenever D's lowest
  homogeneous part is positive definite, as in every example here.)
- **(V2)** there are analytic coordinates x = Φ(y, L), y ∈ ℝ^{n−m}, L ∈ ℝ^m, Φ(0) = 0, in which
  ∂²D*/∂L² is positive definite at 0. By the implicit function theorem there is a unique analytic
  L_v(y) with ∂D*/∂L(y, L_v(y)) = 0 near 0. The **valley** is V = {Φ(y, L_v(y))}.
- **(V3)** the projection π(Φ(y, L)) = Φ(y, L_v(y)) maps P into P near 0.

Let Δ_V(ε) = sup over valley points x ∈ P near 0 of (εR − D*)(x). Then there are κ, κ′, ε0 > 0 with

  Δ_V(ε) ≤ Δ(s* + ε) ≤ (1 − κε²) · Δ_V(ε(1 + κ′ε))  for 0 < ε ≤ ε0.

In particular, if Δ_V(ε) ~ C′ε^{γ′} (for instance from Prop K on the valley pair
(D*∘Φ(y, L_v(y)), R∘Φ(y, L_v(y))) in the variables y), then **Δ(s* + ε) ~ C′ε^{γ′}**, with no
correction from R's behaviour off the valley.

*Proof.* Lower bound: valley points of P are points of P. Upper bound: by Theorem T's localization
only x near 0 matter for small ε. Fix such an x = Φ(y, L), let v = π(x) ∈ P (by (V3)) and ℓ = L − L_v(y).
Work in a small convex coordinate box where ∂²D*/∂L² ≥ 2h, |∂²R/∂L²| ≤ 2M_R and
|∂²(D∘Φ)/∂L²| ≤ M_D.

1. ∂D*/∂L(v) = 0, so by Taylor with integral remainder, D*(x) − D*(v) ≥ h|ℓ|².
2. R(x) − R(v) ≤ ∂R/∂L(v)·ℓ + M_R|ℓ|².
3. Since D* = D − s*R and ∂D*/∂L(v) = 0, ∂R/∂L(v) = ∂D/∂L(v)/s*.
4. **Glaeser's inequality.** g(L′) = D(Φ(y, L′)) is ≥ 0 on a ball around L_v(y) by (V1). If
   |∇g| > 0, take t = |∇g|/M_D and u = ∇g/|∇g|: 0 ≤ g(L_v − tu) ≤ g − t|∇g| + M_D t²/2, so
   |∂D/∂L(v)|² ≤ 2M_D·D(v). (The step t fits in the ball for v near 0, because ∇D(0) = 0.)
5. For ε ≤ h/(2M_R), steps 1 to 4 give

     ε(R(x) − R(v)) − (D*(x) − D*(v)) ≤ (ε/s*)·√(2M_D D(v))·|ℓ| − (h/2)|ℓ|² ≤ κε²·D(v),

   with κ = M_D/(h s*²) (the maximum of aℓ − hℓ²/2 is a²/(2h)).
6. D(v) = D*(v) + s*R(v), so

     (εR − D*)(x) ≤ ε(1 + κs*ε)R(v) − (1 − κε²)D*(v) = (1 − κε²)·(ε̃R − D*)(v),

   with ε̃ = ε(1 + κs*ε)/(1 − κε²) = ε(1 + κ′ε). Take the sup over x. ∎

**What the proof shows about ridges.** Steps 3 to 5 are the whole ridge analysis: leaving the valley
can raise R only through its slope there, the slope equals D's slope over s*, and D ≥ 0 caps D's
slope by √D. The best excursion therefore earns κε²(D* + s*R), which is ε times smaller than εR. In
Conjecture R the analogous slope term M is not tied to anything that stays positive, which is why
R′ needs the extra M²/4.

**Corollaries.**

- **When the literal rule is right.** If D* has no term linear in L along Z (∂D*/∂L(y, 0) ≡ 0), the
  valley is Z itself, and restricting to Z is exact. That covers interior-sup and V3 below. More
  generally the rule is right whenever D* on Z and D* on the valley have the same leading term.
  V1 and V2 show both ways this can fail.
- **R can be restricted to Z.** On the valley, R = R|_Z + O(|L_v|·|∂R/∂L|), which is lower order
  than R|_Z (R is positive at leading order there). Only D* needs the valley. So the practical rule is:
  **take R on Z, and take D* at its minimum across Z.**
- **Two variables reduce to one.** With Z an interior line, y = c0 and L the transverse coordinate,
  (V3) holds near 0 and every point of P projects to the valley curve. So Δ(s* + ε) ~ the response of
  the one-variable pair D*_V(y) ~ αy^a, R_V(y) ~ βy^b, that is γ′ = a/(a − b) and
  C′ = (1 − q)q^{q/(1 − q)}B^{1/(1 − q)} with q = b/a, B = β/α^q. [`valley.py`](../experiments/zero_set_q1_numeric/valley.py) computes it
  exactly (L_v as a power series).
- **interior-sup** (D* = (c0 − c1)² + c0⁴, R = 2c0c1): valley = Z, D*_V = y⁴, R_V = 2y², so
  Δ(1 + ε) ~ ε² (exact: (2ε + ε²)²/4). **Proved.**
- **boundary-sup-3d** (D* = c0² − c0c1 + c1² + c2³, R = c0c1 + c2² − c2³): with y = c2 and
  L = (c0, c1), ∂²D*/∂L² is positive definite, the valley is the c2 axis, D*_V = c2³, R_V = c2² − c2³, so
  Δ(1 + ε) ~ 4ε³/27. This agrees with Prop K on (D*, R), which satisfies (N1) and (N2), so it was never
  a zero-set case. **Proved.**
- **W1, a 3D tilted plane** (D* = (c0 − c1 + c2²)² + c0⁴ + c2⁴, R = 2c0c1 + c2²): valley c1 = c0 + c2²,
  valley pair (y0⁴ + y2⁴, 2y0² + y2² + 2y0y2²). Prop K in two variables gives q = 1/2, B = √5,
  **C′ = 5/4, γ′ = 2**. The literal rule (D* = y0⁴ + 2y2⁴ on Z) gives 9/8. **Proved given Prop K.**

**Relation to Lemma RZ\* (a sketch in an independent review of PRs 69 and 70, not in the repository).**
The review argues, as here, that the vanishing square sits in D* and is not multiplied by ε, so a
ridge costs an extra power of ε. Its Lemma RZ\* restricts to Z itself and needs two conditions:
(a\*) D*'s terms of low order in the transverse variable are o(E_F) after Young, and (c\*) a ridge
condition on R's low-order transverse terms. My findings fit it and sharpen it:

- **(a\*) is exactly what V1 and V2 break.** In the chart c1 = c0 + x, V1 has E = x² − c0²x + c0⁴, so
  the term c0²x has ν = 4 and y^ν = c0⁴ is not o(E_F) = o(c0⁴); V2 has E = x² − 2c0²x + c0⁴ + c0⁶, the
  same. So Lemma RZ\* correctly excludes them, and without (a\*) its conclusion is false. Theorem V drops
  (a\*) by moving from Z to the valley.
- **(c\*) is not needed at k = 1** when D ≥ 0 near the vertex: Theorem V's steps 3 to 5 bound every
  ridge by κε²(D* + s*R), whatever R's transverse terms are (V3, with R's slope as large as D ≥ 0
  allows, is the test). The review's heuristic that (c\*) "holds whenever ord E_F ≥ 3" is consistent
  with this.
- I agree with the review that boundary-sup-3d is not an (N1) failure (its D* face part c0² − c0c1 +
  c1² has discriminant −3).

## 4. Beyond Theorem V (conjecture)

Theorem V needs a nondegenerate square across the valley. Three situations fall outside it:

1. **Higher transverse order** (D* ~ |L − L_v|^{2k}, k ≥ 2, no total cancellation): V4, V5.
2. **Total cancellation** (D_w = s*R_w at the weight, so D*'s face comes from higher order): TC1, TC2.
3. **A valley reached in two steps**, where the valley pair itself fails (N1): W2. Its first step is
   Theorem V; its second step has k = 2.

**Conjecture V (valley rule, general form).** In the sub-critical case, the onset law is the
response of (D*, R) on the valley of D* (D* minimized across the zero set of its failing face part,
recursively if the valley pair fails (N1) again), with no ridge correction at leading order.

**Heuristic for why, and the size of the correction.** Scale c = τ^w u near ξ. Across the valley D*
costs ~ τ^d hλ^{2k}, while R gains ετ^d(R_w(ξ) + λm). The best λ is ~ (εm/h)^{1/(2k−1)}, which earns a
fraction ~ ε^{1/(2k−1)} of εR_w(ξ). So the ridge changes ε by a factor 1 + O(ε^{1/(2k−1)}): relative
correction ε^{1/3} for k = 2. With total cancellation D* is of higher order than R at the weight,
so the transverse cost is weaker relative to εR; the same count, done at the scale of the optimum,
gives ε^{1/6} for TC1, which is what the direct run shows. TC2's ε^{1/4} and W2's ε^{2/9} are
observed (§5), and the count gives ε^{2/9} for W2 too. This is not a proof: making it one needs a
weighted Glaeser bound on the higher L-derivatives of D across the valley, uniform near the boundary
of the orthant.

## 5. Checks

Every row: direct maximum of the original sR − D on [0, 0.5]ⁿ (random cases [0, 0.2]²) at
s = s*(1 − 10⁻³) and s = s* + ε, divided by the prediction. "Valley(ε)" is the finite-ε maximum of
the valley pair (series to order 14), which removes the slow corrections that belong to the valley
itself. Δ below threshold is 0 in every case.

### 5.1 Named cases in two variables ([`named2d.txt`](../experiments/zero_set_q1_numeric/outputs/named2d.txt), [`deep.txt`](../experiments/zero_set_q1_numeric/outputs/deep.txt))

| Case | D* | R | Status of prediction | Prediction (valley) | Literal rule | Δ/pred at ε = 1e-2 … 1e-6 | Δ/valley(ε) at 1e-6 | Δ/literal at 1e-6 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| interior-sup | (c0−c1)² + c0⁴ | 2c0c1 | Thm V | ε² | ε² | 1.010025, 1.001, 1.0001, 1.00001, 1.000001 | 1.000001 | 1.000001 |
| V1 tilt | (c0−c1)² + c0²(c0−c1) + c0⁴ | 2c0c1 | Thm V | (4/3)ε² | ε² | 1.134, 1.038, 1.0117, 1.0037, 1.0012 | 1.000001 | **1.335** |
| V2 curved valley | (c0−c1+c0²)² + c0⁶ | 2c0c1 | Thm V | (4√6/9)ε^{3/2} | ε² | 1.509, 1.264, 1.143, 1.078, 1.044 | 1.0000007 | **1136** |
| V3 strong ridge in R | (c0−c1)² + c0⁴ | 2c0c1 + 3c0(c0−c1) | Thm V | ε² | ε² | 1.0025, 1.00025, 1.000025, 1.0000025, 1.00000025 | 1.00000025 | 1.0 |
| V4 quartic | (c0−c1)⁴ + c0⁶ | 4c0³c1 − 6c0²c1² + 4c0c1³ | Conj. V | (32/27)ε³ | same | 3.60, 1.667, 1.248, 1.105, 1.047; then 1.0098, 1.0021, 1.00045 at 1e-8, 1e-10, 1e-12 | (same as pred) | same |
| V5 quartic, curved | (c0−c1+c0²)⁴ + c0¹⁰ | as V4 | Conj. V | (12·10^{1/3}/25)ε^{5/3} = 1.0341287 ε^{5/3} | ε² | 1.61, 4.92, 2.73, 1.83, 1.46; then 1.175, 1.074, 1.033 | 1.0317; 1.0060, 1.0012, 1.00026 | **151**; 10684 at 1e-12 |
| TC1 total cancellation | (c0−c1)⁴ + c0⁶ | c0² + c1² | Conj. V | (4√6/9)ε^{3/2} | same | 1.59, 1.37, 1.24, 1.15, 1.10; then 1.046, 1.021, 1.0096 | (same as pred) | same |
| TC2 total canc., curved | (c0−c1+c0²)⁴ + c0¹⁰ | c0² + c1² | Conj. V | (8·2^{1/4}5^{3/4}/25)ε^{5/4} = 1.2724332 ε^{5/4} | (3·2^{2/3}/4)ε^{4/3} | 1.00, 1.52, 1.57, 1.38, 1.26; then 1.129, 1.068, 1.037 | 1.027; 1.0083, 1.0026, 1.00081 | **4.25**; 11.1 at 1e-12 |

Notes on the rates. V1 and V2 approach the leading law like ε^{1/2} and ε^{1/4}: these corrections
belong to the valley pair (its next terms), since the ratio to valley(ε) is 1 + O(ε). In V4 the excess
over 1 falls by 10^{−2/3} every two decades (0.0466, 0.0098, 0.0021, 0.00045), the ε^{1/3} of §4; an
explicit expansion gives Δ = (32/27)ε³(1 + 4.5ε^{1/3} + …). In TC1 it falls by 10^{−1/3} every two
decades, the ε^{1/6} of §4. The literal rule's ratio diverges in V2, V5 and TC2 and settles at 4/3 in V1.

### 5.2 Three variables ([`named3d.txt`](../experiments/zero_set_q1_numeric/outputs/named3d.txt))

Direct maximization in three variables (log charts on every support plus offset charts
c_j = c_i ± e^b, Nelder–Mead on float values, every winner re-evaluated in mpmath).

| Case | D* | R | Status of prediction | Prediction | Literal rule | Δ/pred at ε = 1e-2 … 1e-6 | Δ/literal at 1e-6 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| boundary-sup-3d | c0² − c0c1 + c1² + c2³ | c0c1 + c2² − c2³ | Prop K on (D*, R); Thm V (valley = c2 axis) | (4/27)ε³ | (not a zero-set case) | 0.980296, 0.998003, 0.999800, 0.999980, 0.999998 (= (1+ε)⁻², exact) | — |
| W1 tilted plane | (c0−c1+c2²)² + c0⁴ + c2⁴ | 2c0c1 + c2² | Thm V + Prop K in 2D | (5/4)ε² | (9/8)ε² | 1.0970, 1.0270, 1.0082, 1.0025, 1.0008 | **1.112** (→ 10/9) |
| W2 two-step valley | (c0−c1)² + (c0−c2)⁴ + c0⁸ | 2c0c1 + c2² | Thm V, then Conj. V (k = 2) | (3^{7/3}/4^{4/3})ε^{4/3} = 2.0442607 ε^{4/3} | same, if applied twice | 1.1436, 1.1337, 1.0761, 1.0442, 1.0260 | — |

**W2's second step alone** ([`w2_step2.py`](../experiments/zero_set_q1_numeric/w2_step2.py), [`outputs/w2_step2.txt`](../experiments/zero_set_q1_numeric/outputs/w2_step2.txt)): the two-variable valley
pair ((y0 − y2)⁴ + y0⁸, 2y0² + y2²) against the same prediction gives 1.1396, 1.0760, 1.0260, 1.0092,
1.0033, 1.0012 at ε = 1e-2, 1e-4, …, 1e-12. At 1e-4 and 1e-6 these equal the full 3D ratios (1.0761
and 1.0260) to four digits, so Theorem V's first step costs nothing visible, and the excess falls
by 10^{−4/9} every two decades: the heuristic rate for k = 2 at that scale (ε^{2/9}).

### 5.3 Random two-variable cases ([`random11.txt`](../experiments/zero_set_q1_numeric/outputs/random11.txt), [`random12.txt`](../experiments/zero_set_q1_numeric/outputs/random12.txt))

20 cases from `random_cases` (seeds 11 and 12): D* = (c0 − c1 + a1c0² + a2c0c1 + a3c1²)² + e0c0^{2j} +
e1c1^{2j} + t(c0 − c1)c0^{j+1} with j ∈ {2, 3}, R = 2c0c1 + random cubic terms, D = D* + R. Every case has
D's quadratic part c0² + c1² (so (V1) holds), ∂²D*/∂L² = 2 (so (V2) holds) and a valley
c1 = c0 + O(c0²) (so (V3) holds): **Theorem V applies to all of them**, and the check is a test of the
theorem and of my series code.

- **rnd-12-05 was excluded:** its valley term t(c0 − c1)c0⁴ is of the same order as e0c0⁶ + e1c1⁶ there
  and makes D* = −3y⁶ < 0 along the valley. That is Theorem T's super-critical case, not a sub-critical
  onset (the valley computation flagged it as a complex constant).
- **19 of 19 agree with the valley rule.** Δ/valley(ε) at ε = 1e-4, 1e-5, 1e-6 is 1.0001, 1.00001,
  1.000001 in every case (worst 1.000178 at 1e-4, rnd-12-00): the error is 1 + O(ε), exactly the size of
  Theorem V's squeeze. Against the leading constant the ratios at 1e-6 run from 0.80 to 1.19, moving
  monotonically to 1; those are the valley pair's own next-order terms (as in V2).
- **The literal rule is right in 3 of 19** (rnd-11-09, rnd-12-03, rnd-12-07, where D* has no
  leading term linear in L), **has the wrong constant in 8** (ratio at 1e-6 between 1.06 and 4.98) and
  **the wrong exponent in 8** (ratio 2700 to 10,000 at 1e-6 and growing).
- Exponents seen: γ′ = 2 (10 cases), 3/2 (7), 7/5 (2).

| Case | γ′, C′ (valley) | Literal rule | Δ/pred at 1e-6 | Δ/valley(ε) at 1e-6 | Δ/literal at 1e-6 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| rnd-11-00 | 7/5, 0.865515 | 2, 1 | 1.0412 | 1.0000008 | 3588 |
| rnd-11-01 | 2, 1/3 | 2, 1/4 | 1.0019 | 1.000001 | 1.336 |
| rnd-11-02 | 2, 1/2 | 2, 4/9 | 0.999998 | 1.000001 | 1.125 |
| rnd-11-03 | 3/2, 4√42/63 = 0.411476 | 2, 1/9 | 0.9685 | 1.000001 | 3587 |
| rnd-11-04 | 3/2, 8√39/117 = 0.427008 | 2, 4/25 | 1.0127 | 1.000001 | 2703 |
| rnd-11-05 | 2, 2/3 | 2, 4/7 | 0.9981 | 1.000001 | 1.164 |
| rnd-11-06 | 2, 1 | 2, 1/5 | 0.9950 | 1.000001 | 4.975 |
| rnd-11-07 | 3/2, 8/9 | 2, 1/4 | 0.8961 | 1.000001 | 3186 |
| rnd-11-08 | 2, 1/4 | 2, 4/25 | 1.0004 | 1.000001 | 1.563 |
| rnd-11-09 | 3/2, 4√2/9 | same | 1.00002 | 1.000001 | 1.00002 |
| rnd-12-00 | 7/5, 0.510108 | 2, 4/25 | 0.8027 | 1.000001 | 10,190 |
| rnd-12-01 | 3/2, 4√6/9 | 2, 1/4 | 0.9915 | 1.000001 | 4317 |
| rnd-12-02 | 2, 1/3 | 2, 4/13 | 0.9982 | 1.000001 | 1.081 |
| rnd-12-03 | 2, 2/3 | same | 1.0033 | 1.000001 | 1.003 |
| rnd-12-04 | 2, 1/3 | 2, 4/13 | 1.0033 | 1.000001 | 1.087 |
| rnd-12-06 | 3/2, 4√2/9 | 2, 1/9 | 1.1908 | 1.000001 | 6736 |
| rnd-12-07 | 2, 2/3 | same | 0.9984 | 1.000001 | 0.9984 |
| rnd-12-08 | 2, 1/4 | 2, 4/17 | 0.9995 | 1.000001 | 1.062 |
| rnd-12-09 | 3/2, 2√6/9 | 2, 4/25 | 1.0217 | 1.000001 | 3476 |

A second, independent check of the valley's leading term (numeric minimum of D* across Z at
y = 1e-3 and 1e-4, divided by the series' leading term) gives 1 + O(y) in all 27 two-variable cases (8 named, 19 random).

## 6. What stays open

- **Conjecture V for k ≥ 2 and for total cancellation.** Five cases fit, with the predicted
  correction rates. A proof needs a weighted version of step 4 (Glaeser for higher L-derivatives),
  uniform where the valley meets the boundary of the orthant.
- **Hypothesis (V1) in general.** Theorem V uses D ≥ 0 off P only on small transverse balls around
  valley points. When D ≥ 0 only on P and the valley runs along a face of the orthant, I have no
  proof and no counterexample.
- **Curved zero sets that are not graphs.** Theorem V allows any analytic (y, L), but finding them
  (and checking (V3)) is by hand here. The calculator does not compute valleys.
- **Independent review** of Theorem V and of the counterexamples.
- **The calculator's q = 1 exponents** (side finding): five-digit γ on V1 and V2 from a numerically
  measured edge order. Not fixed; worth a guard that snaps q* to 1 when the exact Newton data say 1.

### 5.4 What runs in CI

[`tests_numeric/test_zero_set_q1_numeric.py`](../tests_numeric/test_zero_set_q1_numeric.py), in the
`numeric` job:

- **exact (sympy):** the valley series and predicted constants for interior-sup, V1, V2, V5 and TC2
  (C′ = 1, 4/3, 4√6/9, 12·10^{1/3}/25, 8·2^{1/4}5^{3/4}/25), the literal rule's different answers
  for V1 and V2, and the exact reductions of §2 (maximizing εR − D* over L or M gives the stated
  one-variable polynomials);
- **direct:** for interior-sup, V1, V2 and V3 at ε = 1e-4, Δ over the finite-ε valley value is 1 to
  1e-3, while for V1 and V2 Δ over the literal rule's value is above 1.3 and above 100; Δ = 0 at
  s = s*(1 − 10⁻³); W1 in three variables at ε = 1e-4 within 2% of 5/4 and more than 10% above the
  literal rule's 9/8.

## Files

- [`direct_q1.py`](../experiments/zero_set_q1_numeric/direct_q1.py): theory-free max of sR − D
  (log and offset charts, mpmath objective).
- [`valley.py`](../experiments/zero_set_q1_numeric/valley.py): exact valley series and the
  one-variable Prop K prediction, plus the literal zero-set rule for comparison.
- [`run_all.py`](../experiments/zero_set_q1_numeric/run_all.py): every run (`named2d`, `deep`,
  `named3d`, `random11`, `random12`); [`w2_step2.py`](../experiments/zero_set_q1_numeric/w2_step2.py):
  W2's second step; [`check_V.py`](../experiments/zero_set_q1_numeric/check_V.py): the first quick
  check of V1 and V2.
- [`outputs/`](../experiments/zero_set_q1_numeric/outputs/): the runs quoted in §5.

---

[← All documents](README.md) · [Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md)
