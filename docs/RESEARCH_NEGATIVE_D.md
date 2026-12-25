# Negative coefficients in D: Theorem 3, Proposition K, the chart law and Theorem RZ

Written 25 Dec 2026 against `main` at `1db47ad` and PR 67's head `2e0138d`, on which this note's branch is
based. The chart law, Lemmas 1 and 2 and Theorem RZ are those of PR 69's `docs/RESEARCH_RECURSIVE_LAW.md`;
Proposition K is [PROPOSITION_K.md](PROPOSITION_K.md); Proposition K1 is PR 70's.

**Nothing here has been independently reviewed.** Labels: **proved** (proof written here, not independently reviewed),
**proved given Theorem 3 and Prop K**, **checked numerically** (direct maximization of sR − D in code that
uses no Newton data, weights or charts), **conjecture**.

Setting as before: D ≥ 0 near 0 on the orthant with a strict zero at 0, R(0) = 0, Δ(s) = sup(sR − D),
ρ(t) = sup{R : D ≤ t}, Prop K's C = (1−q) q^{q/(1−q)} B^{1/(1−q)}, γ = 1/(1−q). "Negative coefficients"
always means D still satisfies D ≥ 0; only its coefficients change sign.

---

## 0. The answer in eight lines

1. **There are only two regimes.** D ≥ 0 forces every face part D_w ≥ 0 on the open orthant, so a negative
   coefficient either leaves (N1) intact or creates a **valley**: a face part of D that vanishes inside.
2. **When (N1) holds, signs do not matter.** Theorem 3, Prop K, Lemma 1, Lemma 2 and so the chart law never use
   the sign of a coefficient of D (proof inspection, §2). 11 hand cases and 30 random 2D germs agree with
   direct maximization, 41 of 41; the calculator's own Prop K (PR 67) gives the same exact constants in 2D.
3. **Theorem RZ needs more than (N1).** Its hypothesis (a) is used only as D∘φ ≥ D_F. Without it, restriction
   to Z can be wrong even with (N1): **B0** (3D, an explicit cubic term) has C = 0.8237, Theorem RZ's formula
   gives 0.4725, and the direct maximum agrees with the first (ratio 0.99965 at s = 1e-10).
4. **The right replacement is a D-ridge condition** (**proved given Theorem 3 and Prop K**, Theorem RZ⁻, §3):
   every negative monomial −b·x^j y^β of D∘φ must satisfy q_β + |j|·q_Z/(2k) > 1. It passes on the six RZ
   cases where restriction is right (B1 to B6) and fails on the two where it is wrong (B0, B7). In two
   variables it holds automatically whenever (N2) fails on the line itself.
5. **Valleys: the chart law still works,** but (N1) must now be checked in every chart, since Lemma 2 has
   nothing to carry over. In all 9 valley cases the valley charts have nonnegative coefficients, so (N1) holds
   there exactly, and the chart law matches direct maximization in all 9.
6. **Restricting to the valley is right under a valley-ridge condition** (**proved given Theorem 3 and Prop K**,
   Theorem V, §4). It holds in 6 cases (V1, V2, V3, V6, V8, V9), ties in one (V4: constant ×9) and fails in two
   (V5: γ 6 → 3; V7: γ 8/3 → 2), exactly as the test predicts.
7. **Without (N1), Theorem 3's exponent is only a lower bound**, and the true response can be far larger: γ 2 → 4/3
   (V1), 4/3 → 6/5 (V2, V3), 4 → 8/5 (V8), and a nonzero response s⁴/256 where the face law sees no qualifying
   weight or q_all = 5/4 (V6, V9).
8. **Calculator (fixed on this branch, §5):** one wrong licensed verdict here, and a second from another study. On V3 (a curved valley) the Python CLI **licenses Δ = Θ(s^{4/3})** at
   both main and PR 67; the true law is (5/6)·6^{−1/5}·s^{6/5}, attained exactly along c0 = c1². Its own receipt
   shows the contradiction (H2 fails exactly, the homogeneity probe "blocks", and its own measured lower bound at
   s = 0.01 is 2.31840e-3, the valley law's value). The germ layer abstained ("undecided") on every 3D case with
   a negative coefficient on a 2-face of D, including the four where (N1) holds; with an AM–GM certificate and
   exact rational witnesses it now decides all 11 correctly, in both engines.

---

## 1. The dichotomy (proved)

**Lemma 0.** If D ≥ 0 near 0 on the orthant, then D_w ≥ 0 on (0,∞)^n for every w > 0.
*Proof.* D(τ^w ξ) = τ^{ord_w D}(D_w(ξ) + o(1)) as τ → 0. ∎ (This is the remark at the start of Theorem 3's
proof; it uses no sign of a coefficient.)

So a negative coefficient on a compact face either keeps every face part positive inside, which is (N1), or
makes some D_w vanish at an interior point while staying ≥ 0: a valley, where D is much smaller than its
Newton polyhedron suggests. Groups A and B below are the first regime, group V the second.

## 2. When (N1) holds: nothing changes

**Proposition S (proved, by inspection).** Theorem 3 (`docs/RESEARCH_FEASIBLE_GERM_LAW.md`), Prop K
([PROPOSITION_K.md](PROPOSITION_K.md)), Prop K1 (PR 70), Lemma 1 and Lemma 2 (PR 69, §1) hold verbatim when D has
negative coefficients, provided D ≥ 0 with a strict zero and (N1) holds.

- Theorem 3 and Prop K use D only through D_w ≥ 0 (Lemma 0) and D_w(ξ) > 0 (N1) along arcs.
- Lemma 1 is an identity about suprema.
- Lemma 2: along x = τ^w ξ the chart's coordinates have leading terms ξ′τ^{w′} with ξ′ > 0 because the **chart's**
  coefficients are nonnegative; then D(φ(x)) = τ^{ord_{w′}D}(D_{w′}(ξ′) + o(1)) with D_{w′}(ξ′) > 0 by (N1). The
  sign of D's coefficients never enters. Convenience: D∘φ on each axis is a nonzero polynomial ≥ 0, so its
  lowest term is positive.
- Hence the chart law holds for every D with (N1) whose charts satisfy (N2).

**Checked numerically, group A** (direct maximum by exact elimination of c0, `run_cases.py`):

| Case | D | R | q_all | γ | C (Prop K) | Direct/(C s^γ) at s = 1e-4, 1e-6, 1e-8, 1e-10 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| A1 | c0⁴ − c0²c1² + c1⁴ | c0 + c1 | 1/4 | 4/3 | C³ = 27/16 | 1, 1, 1, 1 |
| A2, a = 1 | c0⁴ − a c0²c1² + c1⁴ + c0⁶ + c1⁶ | c0 + c1 | 1/4 | 4/3 | C³ = 27/(16(2 − a)) | 0.99910, 0.999958, 0.9999981, 0.9999999 |
| A2, a = 19/10 | same | | 1/4 | 4/3 | C³ = 135/8 | 0.9643, 0.99807, 0.99991, 0.999996 |
| A2, a = 199/100 | same | | 1/4 | 4/3 | C³ = 675/4 | 0.6668, 0.9334, 0.99588, 0.99981 |
| A2, a = 1999/1000 | same | | 1/4 | 4/3 | C³ = 3375/2 | 0.3314, 0.5876, 0.8858, 0.99130 |
| A3 | c0⁶ − c0³c1² + c1⁴ | c1 | 1/4 | 4/3 | C³ = 9/64 | 1, 1, 1, 1 |
| A4 | c0⁴ − (3/2)c0³c1 + c1⁴ | c0 + c1 | 1/4 | 4/3 | 1.74298038687 (irrational root) | 1, 1, 1, 1 |
| A5 | c0⁶ − c0³c1³ + c1⁶ | −c0² + c0c1² | 2/3 | 3 | 1/432 | 1, 1, 1, 1 |
| A6 | Σc_i⁴ − ½Σ_{i<j} c_i²c_j² | c0c1c2 | 3/4 | 4 | **1/32** (1/256 without the negative terms) | 1, 1, 1 |
| A7 | same | c0 + c1 + c2 | 1/4 | 4/3 | C³ = 729/128 (1.785826183) | 1, 1, 1 |
| A8 | Σc_i⁶ − c0²c1²c2² | −c0² + c0c1c2 | 2/3 | 3 | 1/1728 | 1.000002, 1, 1 |

- A5 and A8 keep the constants of the positive signed channels (1/432 and 1/1728): the negative term is not on
  the face that attains B. A6 and A7 change because it is.
- **Random:** 30 seeded 2D germs (`random2d.py 30 7`), each D with negative coefficients on its compact edges,
  (N1) and (N2) checked exactly, exponents 6/5 to 12. **30 of 30 agree** with direct maximization. 26 settle
  by s = 1e-10; four needed deeper scales: r7-08 (a search miss, 1.0 to 16 digits
  once c1 is eliminated), r7-12 (maximizer below the first grid, then 1.0), r7-18 and r7-10 (slow approach:
  r7-10 reads 8.14 at 1e-4, 1.157 at 1e-20, 1.0042 at 1e-40, 1.00012 at 1e-60).
- **The calculator's Prop K (PR 67) on the same pairs:** `feasible_germ_check.decide` returns "law" and
  `gitcalculator.propk.constant` returns the same C, to 1e-9 or exactly, on all 30 random germs and on the 2D hand
  cases A1 to A5 and B7. Exact values it prints include (27/16)^{1/3}, (135/8)^{1/3}, (9/64)^{1/3} and 1/432.

### The valley onset, exactly (proved)

For D_a = c0⁴ − a c0²c1² + c1⁴ + c0⁶ + c1⁶ and R = c0 + c1, write c0 = m + δ, c1 = m − δ. At fixed m,
D_a = 16m²δ² + (2 − a)(m² − δ²)² + c0⁶ + c1⁶ increases in δ² for a > −6 (its δ²-derivative is at least
16m² − 2(2 − a)m² > 0, and c0⁶ + c1⁶ increases too), while R = 2m is fixed. So the maximizer is on the diagonal:

    Δ_a(s) = max over 0 ≤ t ≤ 1 of [ 2st − (2 − a)t⁴ − 2t⁶ ],   −6 < a ≤ 2.

- For a < 2 this gives Prop K's γ = 4/3 with **C(a) = (3/4)·2^{2/3}·(2 − a)^{−1/3}**, which blows up as a → 2.
- At a = 2 the face part (c0² − c1²)² vanishes on the diagonal, (N1) fails, and **Δ_2(s) = (5/3)·6^{−1/5}·s^{6/5}
  exactly** for small s (the direct maximum agrees to 12 digits at every scale from 1e-2 to 1e-20).
- The two laws cross at s* = (C_V/C(a))^{15/2} ∝ (2 − a)^{5/2}: 2.7e-3, 8.5e-6 and 2.7e-8 for 2 − a = 0.1,
  0.01, 0.001. Above s* the valley law is the better description, below it Prop K's
  (checked again in CI at s = 1e-6 for a = 19/10, 199/100 and 2):

| s | a = 19/10: direct/Prop K, direct/valley | a = 199/100 | a = 1999/1000 |
| ---: | :--- | :--- | :--- |
| 1e-2 | 0.747, 0.890 | 0.385, 0.987 | 0.181, 0.9987 |
| 1e-4 | 0.964, 0.622 | 0.667, 0.927 | 0.331, 0.992 |
| 1e-6 | 0.998, 0.348 | 0.933, 0.702 | 0.588, 0.952 |
| 1e-8 | 0.99991, 0.189 | 0.9959, 0.405 | 0.886, 0.777 |
| 1e-12 | 0.9999998, 0.055 | 0.99999, 0.119 | 0.99958, 0.257 |
| 1e-20 | 1.0, 0.0047 | 1.0, 0.010 | 1.0, 0.022 |

So the tie crossover's lesson (findings §2 of the Prop K review) repeats with signs: an asymptotic constant can be off by a large factor at every
practical scale when D is close to having a valley.

## 3. Theorem RZ with negative D

Theorem RZ (PR 69's `docs/RESEARCH_RECURSIVE_LAW.md`, §2) assumes **(a) D has nonnegative
coefficients**, and uses it only as D∘φ_σ(x_T, y) ≥ D_F(y). With negative coefficients D∘φ_σ can dip below D_F
off Z, and the maximizer can follow it.

**Counterexample (proved: Theorem 3 decides it; checked numerically).** B0: D = c0⁴ + c1⁴ + c2⁴ − (3/2)(c0 − c1)c2³,
R = −(c0 − c1)² + c2. (N1) holds: the face part on the c0–c2 edge, c0⁴ − a c0c2³ + c2⁴, is positive iff
a < 4·3^{−3/4} ≈ 1.7548, and the full face part is at least that plus c1⁴ + a c1c2³. Hypotheses (b), (c), (d) of
Theorem RZ hold. Theorem 3 applies directly ((N2) holds) with q = 1/4, and Prop K's B is the sup of
c2/D^{1/4}, where D's minimum over (c0, c1) at c2 = 1 is 1 − 3(a/4)^{4/3}, reached off Z at c0 = (a/4)^{1/3}, c1 = 0:

    C = 3·4^{−4/3}·(1 − 3(3/8)^{4/3})^{−1/3} = 0.8236778965,

against Theorem RZ's restricted value 3·4^{−4/3} = 0.4724703937. Direct (cancellation-free maximizer, §6):
Δ/(C s^{4/3}) = 0.9657, 0.99243, 0.99836, 0.99965 at s = 1e-4 … 1e-10, and Δ/(restricted value) → 1.7427, which is
B^{4/3}. B7 (2D, D = c0⁴ + c1⁴ − 6(c0 − c1)c1³, R = −(c0 − c1)² + c1) behaves the same way (C = 0.38495715158 vs
0.375, direct ratio 0.9999933 at 1e-10), though there (b) also fails in the second chart.

**Lemma N (comparison, proved).** If P ≥ 0 near 0 on the orthant satisfies (N1), then P ≥ κ·Σ_v c^v near 0 for
some κ > 0, the sum running over the vertices v of N(P).
*Proof.* Otherwise curve selection on {(c, ε) : P(c) < ε·P̂(c)}, P̂ = Σ_v c^v, gives an arc c(τ) → 0, ε(τ) → 0.
Let S be the coordinates not identically 0 on it; P̂ > 0 on the arc, so P|_S ≢ 0, and c(τ) = τ^w(ξ + o(1)) on S.
N(P|_S) = N(P) ∩ R^S, so P̂|_S is the vertex sum of P|_S and ord_w agrees. The face parts of P|_S are face parts
P_{w′} of P for finite weights w′ that are large off S, so (N1) gives (P|_S)_w(ξ) > 0, and P/P̂ along the arc tends
to (P|_S)_w(ξ)/(P̂|_S)_w(ξ) > 0, a contradiction. ∎

**Theorem RZ⁻ (proved given Theorem 3 and Prop K).** Keep Theorem RZ's setting and (b), (c), (d), and replace (a) by

- **(a⁻)** D satisfies (N1), and in every chart every monomial −b·x_T^j y^β of D∘φ_σ with b > 0 and j ≠ 0
  satisfies the **D-ridge condition**

      q_β + |j|·q_Z/(2k) > 1,   q_β = min over w > 0 of ⟨w, β⟩ / ord_w(D_F),

  with 2k the order in (b) and q_Z the restricted pair's q.

Then ρ(t) ~ B_Z t^{q_Z} and Δ(s) ~ C_Z s^{γ_Z}: restriction to Z is exact.

*Proof.* Lower bound: restriction (unchanged). Upper bound in one chart, as a level-set bound. Let
D∘φ ≤ t and R∘φ ≥ 0 near 0.
1. D∘φ has (N1) (Lemma 2). The vertices of N(D_F) are vertices of N(D∘φ) ({x_T = 0} cuts a face), so Lemma N gives
   D∘φ ≥ κΣ_{v ∈ vert N(D_F)} y^v ≥ κ′D_F(y). Hence D_F(y) ≤ t/κ′.
2. As in Theorem RZ's proof, (b) and Young give R∘φ ≤ R_F(y) + KΣ_i y^{μ_i} − (h/2)|x_T|^{2k}. By Prop K for
   (D_F, R_F), R_F ≤ (B_Z + 1)(t/κ′)^{q_Z}; by (c), q_{μ_i} > q_Z, and y^μ ≤ K D_F^{q_μ} (μ ∈ q_μ·N(D_F) and
   Lemma N for D_F), so those terms are o(t^{q_Z}). With R∘φ ≥ 0 this forces |x_T| ≤ K t^{q_Z/(2k)}.
3. Dropping the positive x_T-terms of D∘φ, D_F(y) ≤ t + Σ b x_T^j y^β ≤ t + K Σ t^{|j|q_Z/(2k)} D_F(y)^{q_β}
   ≤ t + K′ Σ t^{|j|q_Z/(2k) + q_β} = t(1 + o(1)) by (a⁻).
4. So R∘φ ≤ sup{R_F + KΣ y^{μ_i} : D_F ≤ t(1 + o(1))} = (1 + o(1)) B_Z t^{q_Z}. Max over charts, then Theorem 2. ∎

**Corollary (two variables, proved).** Let Z be the line c0 = λc1, D's lowest homogeneous part have degree m, and
R_F(t) = R(λt, t) have order p > 2k, that is q_Z > 2k/m: the penalty face −L^{2k} sits below q_Z, which is the
setting where (N2) fails. Then (a⁻) is automatic. Indeed (N1) at the weight (1,1) gives D_F order exactly m, so
q_β = β/m and q_Z = p/m; every monomial L^j t^β of D∘φ has j + β ≥ m because the chart is linear; and
β/m + j·p/(2km) > (β + j)/m ≥ 1 since j ≥ 1. B0 and B7 escape because there q_Z = 1/4 < 2k/m = 1/2.

**Checked mechanically ([`conditions.py`](../experiments/negative_d_numeric/conditions.py)) and numerically:**

| Case | D | R | D-ridge in chart A | Restriction (γ, C) | Direct/restriction at s = 1e-4 … |
| :--- | :--- | :--- | :--- | :--- | :--- |
| B0 | Σc_i⁴ − (3/2)(c0−c1)c2³ | −(c0−c1)² + c2 | 3/4 + 1/8 = **7/8, fails** | 4/3, 0.47247 | 1.684, 1.730, 1.740, 1.743 (**wrong**) |
| B1 | same | −(c0−c1)² + c0²c2 | 3/4 + 3/8 = 9/8, passes | 4, 1/256 | 1.000047, 1.0000005, 1, 1 |
| B2 | same | −(c0−c1)² + c0c1c2 | 9/8, passes | 4, 1/256 | 1.0000035, 1, 1, 1 |
| B3 | c0⁴+c1⁴+c2⁶ − 4(c0−2c1)c1c2³ | −(c0−2c1)² + c0c1c2 | 3/4 + 1/3 = 13/12, passes | 3, 2√51/2601 | 1.000146, 1.000015, 1.0000015, 1.0000001 |
| B4 | c0⁶ − c0³c1³ + c1⁶ | −(c0−c1)² + c1⁵ | no negative term in either chart | 6, 3125/46656 | 1, 1, 1, 1, 1 |
| B5 | c0⁴ + c1⁴ − (3/2)(c0−c1)c1³ | −(c0−c1)² + c1³ | negatives cancel in both charts | 4, 27/2048 | 1.000033, 1.0000003, 1, 1, 1 |
| B6 | c0⁴ + c1⁴ − 6(c0−c1)c1³ | same | 3/4 + 3/8 = 9/8, passes | 4, 27/2048 | 1.000021, 1.0000002, 1, 1, 1 |
| B7 | same D | −(c0−c1)² + c1 | **7/8, fails** ((b) fails in chart B too) | 4/3, 0.375 | 1.0259, 1.0264, 1.0265, 1.0265 (**wrong**) |

The chart law (Theorem 3 and Prop K in each chart, (N1) by Lemma 2, (N2) checked per chart) gives the right answer
in all eight, including B0 and B7. B4 and B5 show that (a) is really a condition on the charts: D has negative
coefficients but every chart pullback is nonnegative, so the original Theorem RZ already applies.

## 4. Valleys: (N1) fails

### The chart law still applies, chart by chart (proved given Theorem 3 and Prop K)

Lemma 1 is an identity, so Δ = max over charts holds for any cover. Lemma 2 now has nothing to carry over, so the
chart law needs **(N1) and (N2) in every chart**, checked there. Cutting along the valley usually supplies it:
D = P² + (nonnegative terms) with P a binomial becomes L² + (nonnegative terms) in the charts L = P.
In every valley case here, every chart pullback has only nonnegative coefficients, so (N1) holds in the charts
exactly, and (N2) is decided exactly in 2D and by the numeric test in 3D.

### Theorem V: when restricting to the valley is exact (proved given Theorem 3 and Prop K)

Let V be the zero set of the failing face part, with a chart cover (linear, graph or power charts) whose
transverse block x_T satisfies φ_σ({x_T = 0}) ⊂ V. Write D_V(y) = D∘φ_σ(0, y), R_V(y) = R∘φ_σ(0, y). Assume

- **(V1)** each D∘φ_σ has nonnegative coefficients and contains h·x_t^{e_t} for every t ∈ T (so
  D∘φ_σ ≥ D_V(y) + hΣ x_t^{e_t});
- **(V2) valley-ridge condition:** for every positive monomial a·x_T^j y^β of R∘φ_σ with
  θ = Σ j_t/e_t < 1, put p = 1/(1 − θ) and μ = pβ; then q_μ ≥ 1, or p/(1 − q_μ) > γ_V, where q_μ is the q of the
  pair (D_V, y^μ) (0 if μ = 0);
- **(V3)** (D_V, R_V) satisfies Theorem 3's hypotheses with q_V < 1.

Then Δ(s) ~ C_V s^{γ_V}.

*Proof.* Lower bound: points of V are in the box. Upper bound in a chart: drop negative terms of R∘φ; a term with
θ ≥ 1 is ≤ (h/4N)Σx_t^{e_t} near 0 (s ≤ 1); weighted Young gives s a x^j y^β ≤ (h/4N)Σ x_t^{e_t} + K(s y^β)^p. So

    sR∘φ − D∘φ ≤ sR_V(y) − D_V(y) + Σ_i K s^{p_i} y^{μ_i}
               ≤ (1 − ε)Δ_V(s/(1 − ε)) + Σ_i sup_y [K s^{p_i} y^{μ_i} − (ε/N) D_V(y)].

Each bracket is the response of a monomial pair at parameter s^{p_i} (D_V has nonnegative coefficients, so (N1);
fractional μ by y = Y^M): it is 0 for small s when q_μ ≥ 1 (y^μ ≤ K D_V by Lemma N), and ~ c·s^{p/(1−q_μ)} =
o(s^{γ_V}) otherwise, by (V2). Let ε → 0. ∎

Unlike Theorem RZ, the transverse penalty here is D's own and does not carry a factor s, so a positive R-term linear
in x_T only buys s^p with p > 1. That is why (V2) is weaker than RZ's (c). It fails in two ways: a term whose
y-part is too low (V5), or a degenerate transverse curvature, where the smallest pure power e is large because the
quadratic term carries a y-factor (V7: D ⊃ c1²(c0 − c1)², so e = 8 and p = 8/7).

### Cases (chart law and restriction from `run_cases.py`; direct from the cancellation-free maximizer, §6)

| Case | D | R | Theorem 3 on D (no licence) | Valley ridge | Restriction (γ, C) | Chart law (γ, C) | Direct/chart law, s = 1e-4 … |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| V1 | (c0−c1)² + c0⁴ | c0 | q_all 1/2, γ 2 | passes | 4/3, 3·4^{−4/3} | same | 1, 1, 1, 1, 1 |
| V2 | (c0²−c1²)² + c0⁶ + c1⁶ | c0 + c1 | 1/4, γ 4/3 | passes (p = 4/3 > 6/5) | 6/5, (5/3)6^{−1/5} | same | 1, 1, 1, 1, 1 |
| V3 (curved) | (c0−c1²)² + c1⁶ | c1 | 1/4, γ 4/3 | passes | 6/5, (5/6)6^{−1/5} | same | 1, 1, 1, 1, 1 |
| V4 | (c0−c1)² + Σc_i⁴ | (c0−c1)c2 + c0²c2 | 3/4, C 1/64 | **tie** (p·γ_μ = 4 = γ_V) | 4, 1/256 | **4, 9/256** | 1.000088, 1.0000009, 1, 1 |
| V5 | (c0−c1)² + Σc_i⁶ | (c0−c1)c2 + c2⁵ | 2/3, C √3/36 | **fails** (3 < 6) | 6, 3125/46656 | **3, √3/36** | 1.0094, 1.00093, 1.000093, 1.0000093 |
| V6 | (c0−c1)² + Σc_i⁴ | −(c0−c1)² + c0²c2 | no qualifying weight | passes | 4, 1/256 | same | 1, 1, 1, 1 |
| V7 | c1²(c0−c1)² + c0⁸ + c1⁸ | (c0−c1)c1 + c1⁵ | 1/2, C 1/4 | **fails** (4/3 < 8/3) | 8/3, 0.053965 | **2, 1/4** | 1.00031, 1.00002, 1.000001, 1, 1 |
| V8 | same | c1³ | 3/4, γ 4 | passes | 8/5, (5/8)(3/16)^{3/5} | same | 1.00079, 1.00002, 1.0000005, 1, 1 |
| V9 | (c0−c1)² + Σc_i⁴ | c0c1c2 | q_all 5/4 ("zero") | passes | 4, 1/256 | same | 1, 1, 1, 1 |

(2D cases at s = 1e-4 … 1e-12, 3D at 1e-4 … 1e-10. Direct/restriction for the three failures at the smallest s:
9 (V4), 7.2e29 (V5), 4.6e8 (V7).)

- **V2 is an exact identity:** sR − D ≤ (sc0 − c0⁶) + (sc1 − c1⁶), with equality on the diagonal, so
  Δ(s) = (5/3)·6^{−1/5}·s^{6/5} for small s.
- **V4's constant exceeds both lower bounds.** In the chart c0 = c1 + L at weight (2,1,1), R_w = (L + c1²)c2 and
  D_w = L² + 2c1⁴ + c2⁴; by Cauchy–Schwarz (L + c1²)² ≤ (3/2)(L² + 2c1⁴), against c1⁴ ≤ (1/2)(2c1⁴) on the valley,
  so B rises by √3 and C by 9: **C = 9/256** (restriction 1/256, Theorem 3's own face 1/64). The direct maximum
  confirms 9/256 to 7 digits.
- **V5 and V7:** Theorem 3's candidate happens to equal the chart law (exponent and constant), while the valley
  restriction is off by many orders. In V1, V2, V3 and V8 it is the other way round. Neither lower bound is the
  answer in general; the chart law is.
- **V6 and V9:** the face law alone would say Δ = 0 (no qualifying weight; q_all = 5/4), but the valley carries a
  response s⁴/256.

## 5. The calculator on these inputs

Run on [0,1]^n with F = −D, G = R, at main and at PR 67's head, Python CLI (`--budget quick`) and browser engine.
The receipts show no Theorem 3 here, because Hypothesis 0 is only probed on the box, so the germ layer
(`feasible_germ_check.decide` and PR 67's `propk.constant`) was also called directly on (D, R). main and PR 67
gave identical verdicts and exponents on all 28 cases, in both engines. **This branch fixes the two problems
found**; the table is the behaviour before the fix.

| Verdict (Python, before) | Cases | Right? |
| :--- | :--- | :--- |
| licensed | A1, A2 (a = 1, 19/10, 199/100), A3, A4, A6, A7, B7, V4, V5 | exponents right |
| **licensed** | **V3: Θ(s^{4/3})** | **wrong: true γ = 6/5** |
| unlicensed | A2 (a = 1999/1000) 4/3, B0 1.333, B1, B2, B5, B6 4 | candidates right |
| unlicensed | V1 2 (true 4/3), V2 4/3 (true 6/5) | candidates wrong, correctly not licensed |
| refused | A5, A8, B3, B4, V6, V9; V7 (candidate 8/5, true 2); V8 (candidate 4, true 8/5) | no claim |

- **V3 was a wrong licensed verdict.** The curve c0 = t², c1 = t gives sR − D = st − t⁶ exactly, so
  Δ(s) ≥ (5/6)·6^{−1/5}·s^{6/5}, which is ≫ s^{4/3}. The receipt licensed from the backend's homogeneity probe
  while its own checks said H2 "failed" and the `homogeneity-probe` counter-argument "blocks". Its own
  measurement agreed with the valley law (lower bound 2.31840e-3 at s = 0.01, the value of (5/6)6^{−1/5}·s^{6/5}),
  but the measurement's tolerance (0.15 in the exponent) cannot separate 6/5 from 4/3.
  **Fix:** a verdict is `licensed` only if no counter-argument blocks it; otherwise it is `unlicensed`, with the
  backend's exponent as a candidate and the blocking counter-argument named in the headline
  (`gitcalculator/receipt.py`). The browser engine never licenses (it has no backend), so it needed no change.
  Of the presets and recorded calculations none changes (`tape verify`: 18 of 18 unchanged); the one receipt in
  the tests that was licensed beside a blocking counter-argument, the separated tie on the cube, now reads
  `unlicensed` with the same candidate 4/3 and Theorem 3's law beside it.
- **The exact sign test returned "undecided" on all 11 three-variable cases**, because `face_signs_3d` left
  "has a zero" open for any face part with mixed signs, so a 3D D with a negative coefficient on a 2-face never
  reached Theorem 3, even with (N1) (A6, A7, A8, B0). **Fix** (`experiments/feasible_germ_check.py` and its port in
  `gitcalculator/web/engine.js`, identical step for step). A face part is now also decided when
  - its exponents lie on one line: it is then a polynomial in one monomial ratio, decided exactly as in two
    variables (Sturm sequences, odd-multiplicity roots);
  - exact rational sample points (x, y, 1), x, y ∈ {1/4, 1/3, 1/2, 2/3, 1, 3/2, 2, 3, 4}, show both signs (so it
    has a zero) or an exact zero (fixing the last coordinate loses nothing, since a face part is weighted
    homogeneous);
  - an **AM–GM certificate** proves f > 0 or −f > 0 on the open orthant: each negative term −b·c^α is paid for by
    two or three positive terms whose exponents contain α in their relative interior with weights λ, each
    positive coefficient split equally among the negative terms that use it, and Π(a_i/λ_i)^{λ_i} > b checked
    exactly as Π(a_i/λ_i)^{Nλ_i} > b^N; equality suffices when a positive term is left unused, and equality
    alone proves f ≥ 0 (then an exact zero sample gives "never positive, has a zero").
  Every decided answer is exact (a witness or a certificate); anything else is still undecided. After the fix
  all 11 three-variable cases are decided and right: A6, A7, A8, B0 "law" (with Prop K's constants 1/32,
  1.785826183, 1/1728, 0.823677896505), B1, B2, B3 "unresolved", V4, V5, V6, V9 "base". On 700 random weighted
  homogeneous face parts the Python and browser versions return the same answer every time, and a dense float
  grid contradicts none of the decided ones. The script's own seeded comparisons still pass unchanged (0
  undecided signs skipped). It still abstains on a nonnegative part whose zeros inside are all irrational, for
  example (c0² − 2c1²)² + (c1² − c0c2)².
- **A second wrong license, found by the separate q = 1 zero-set study** (its cases, not this note's; its claim that
  Δ(s) = 0 for s ≤ 1 is unreviewed): D = (c0 − c1)² + c0²(c0 − c1) + c0⁴ + 2c0c1 and D = (c0 − c1 + c0²)² + c0⁶ + 2c0c1,
  both with R = 2c0c1, were licensed as Θ(s^{102333.49}) and Θ(s^{51173.372}). The backend reads q* from measured
  edge orders (2.000039 and 2.000078), which turned the critical layer q = 1 into 0.99999 and 0.99998, while the
  exact face data find no qualified face and say so in the certificate (`agreement.q_star` false). **Fix:** a
  `licensed` verdict whose q* the exact face data contradict becomes `unlicensed`, and only the exact data's
  exponent, if any, is shown (here none).
- The germ layer was already right in two variables: "law" with the correct exact or 12-digit constant on every
  2D case where (N1) and (N2) hold (A1 to A5, B7 and 30 random germs); "base" on V1, V2, V3, V7, V8;
  "unresolved" on B4 to B6.

## 6. How it was checked

- **Prop K and Theorem 3 data:** an independent implementation (exact (N1)/(N2) and sup in two variables, numeric in
  three) written for the Prop K extensions, and, for the 3D cases after the fix, the calculator's own
  `propk.constant`.
- **Charts and restriction:** the substitutions listed per case in
  [`experiments/negative_d_numeric/cases.py`](../experiments/negative_d_numeric/cases.py): two linear charts per
  plane (c0 = c1 + L and c1 = c0 + L, or c0 = 2c1 + L and c1 = c0/2 + L for B3), power charts for V3
  (c0 = (c1 + L)² and c0 = X², c1 = X + L).
- **Direct maximum, two independent routes.** (i) Exact elimination of one coordinate in the original monomials,
  log-grid search, mpmath re-evaluation (the PR 69 note's maximizer). (ii)
  [`direct_shift.py`](../experiments/negative_d_numeric/direct_shift.py): write c0 = g + u (g = c1, 2c1 or c1²) and
  expand sR − D **exactly** in u before any float arithmetic, so a quantity like (c0 − c1)² is never formed by
  cancelling c0² − 2c0c1 + c1²; maximize over u ∈ [−g, 1 − g] (the whole box, both sides of Z) by real roots plus
  ends, outer log-grid plus Nelder–Mead, final value the mpmath evaluation of the **original** sR − D. Route (i)
  lost the maximizer at small s in four cases (B4 from 1e-6, V4, V6, V9 at 1e-8), always by float cancellation in a
  near-zero square; route (ii) agrees wherever (i) worked and settles all of them. Neither uses Newton data,
  weights or charts.
- **Conditions (a⁻) and (V2):** [`conditions.py`](../experiments/negative_d_numeric/conditions.py), exact rational
  arithmetic, minima of ⟨w, ·⟩/ord_w over primitive weights with entries ≤ 30.
- **In CI:** [`tests/test_negative_d.py`](../tests/test_negative_d.py) (standard library: Theorem 3's status and
  Prop K's constants on the cases above, the onset family's C(a)³ = 27/(16(2 − a)), and the browser engine against
  Python) and [`tests_numeric/test_negative_d_numeric.py`](../tests_numeric/test_negative_d_numeric.py) (the
  `numeric` job: direct maximization against the proved constants of A6, B0, B1, V1 to V5 and V7, B0's
  restriction off by 1.743, the condition checker on all 17 zero-set cases, and the onset formula). The full runs
  behind the tables (28 hand cases at four or five scales, 30 random germs, both engines at main and PR 67) took
  about 7 minutes on 4 cores and are not repeated in CI.

## 7. What stays open

- **Independent review** of Proposition S (inspection), Lemma N, Theorem RZ⁻ and Theorem V. Each is short, but
  nobody else has read them.
- **(N1) and (N2) in 3D charts** are decided by the numeric sign test whenever a chart pullback has mixed signs
  (B0 to B3 chart A). Where pullbacks have nonnegative coefficients (all V cases) (N1) is exact.
- **The D-ridge condition in n ≥ 3** is not shown automatic in RZ's natural setting; the 2D corollary is. I found
  no 3D case where (N2) fails on Z and (a⁻) fails; B0 needs q_Z < 2k/m, where (N2) holds anyway.
- **Valleys that are not binomial or not graphs** (a curved valley in 3D, a valley of a quartic factor) were not
  tested. The polynomial-chart limits of PR 69's §4 apply unchanged.
- **Valley and ridge at once** (V6: both D and R degenerate on the same plane) was tested in one case only.
- **Calculator:** after the fixes above, the calculator abstains on V3 but does not yet give the valley law;
  applying Theorem V (or the chart law) inside the calculator is not done. The 3D sign test still abstains on
  nonnegative face parts with only irrational zeros, and its AM–GM search tries at most 200 assignments with
  equal coefficient splits, so it can miss a certificate that a better split would find.

## Files

- [`experiments/negative_d_numeric/cases.py`](../experiments/negative_d_numeric/cases.py): the 28 hand cases with
  their charts and restrictions.
- [`experiments/negative_d_numeric/direct_shift.py`](../experiments/negative_d_numeric/direct_shift.py): route (ii).
- [`experiments/negative_d_numeric/conditions.py`](../experiments/negative_d_numeric/conditions.py): the D-ridge and
  valley-ridge tests, chart by chart.
- [`tests/test_negative_d.py`](../tests/test_negative_d.py), [`tests_numeric/test_negative_d_numeric.py`](../tests_numeric/test_negative_d_numeric.py).
