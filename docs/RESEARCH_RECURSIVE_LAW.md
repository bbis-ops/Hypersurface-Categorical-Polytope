# Where (N2) fails: re-charting along the zero set

**Status.** Derived on 24 Dec 2026 by one Claude session. Nothing here has been
independently reviewed. Each result carries its own label:

- **proved**: the proof is written here, and only here;
- **proved given Theorem 3 and Proposition K**: the only inputs are
  [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3) and
  [Proposition K](PROPOSITION_K.md), neither independently reviewed;
- **checked by the calculator**: the calculator's own Theorem 3
  ([`feasible_germ_check.decide`](../experiments/feasible_germ_check.py)) and
  Proposition K ([`gitcalculator/propk.py`](../gitcalculator/propk.py)) decide
  it, as [`test_recursive_law.py`](../tests/test_recursive_law.py) runs in CI;
- **checked numerically**: by direct maximization of sR − D in
  [`direct_inner.py`](../experiments/recursive_law_numeric/direct_inner.py), which
  uses no Newton data, and in four variables by a numeric Theorem 3 and
  Proposition K ([`newton4d.py`](../experiments/recursive_law_numeric/newton4d.py)).
  Both run in the `numeric` CI job
  ([`test_recursive_law_numeric.py`](../tests_numeric/test_recursive_law_numeric.py)),
  with pinned numpy, scipy, sympy and mpmath, and fail it on any disagreement;
- **conjecture**.

Notation is that of the feasible-germ note: D ≥ 0 and R in the edge chart, with
a strict zero of D at 0, Δ(s) = sup (sR − D), ρ(t) = sup{R : D ≤ t}, and
Proposition K's constant C = (1−q) q^{q/(1−q)} B^{1/(1−q)}, γ = 1/(1−q).

## 1. The answer

When (N2) fails, the failing face part R_w is ≤ 0 and vanishes on a set Z_w
inside the orthant. An earlier, unpublished conjecture (called Conjecture R in
the session's notes) proposed: restrict D and R to the zero set Z of that
negative square, apply Theorem 3 and Proposition K there, and read off γ and C.

1. **That conjecture is false.** Nine pairs below have a larger response than
   the restriction predicts: five with a smaller exponent, four with a larger
   constant. Each is refuted by an explicit curve with an exact lower bound
   (**proved**, no theorem used).
2. **One kind of term causes every failure.** A positive term L^j·M beside
   −L^{2k}, with 1 ≤ j < 2k and L the distance from Z, lets the maximizer leave
   Z along a ridge. For −L² + L·M the ridge adds M²/4.
3. **The restriction is right under a ridge condition** (Theorem RZ, **proved
   given Theorem 3 and Proposition K**). It covers hyperplanes and their
   intersections, in any number of variables, for D with nonnegative
   coefficients.
4. **What decides the answer is re-charting, not restriction.** Cut the orthant
   into charts along Z and apply Theorem 3 and Proposition K in each. Δ is
   exactly the maximum over the charts (**proved**). The chart law decides all
   sixteen three-variable cases below, with every chart **checked by the
   calculator**. On each original pair, the calculator alone abstains.
5. **No non-terminating recursion was found.** In two variables the recursion
   always applies. It ends in all six cases tried, and the argument that it
   always ends is a sketch. In three variables, curved zero sets that are not
   graphs or pure-power binomials have no polynomial chart. There the
   recursion cannot start, which is a gap rather than a loop.

What this says about the face law: where the Newton data run out, the deciding
set is the polar set near Z, where dR and dD are parallel, which is what
Proposition A uses in two variables. Z itself is the deciding set only when no
low-order term pulls the maximizer off it.

## 2. Charts

**Lemma 1 (chart cover, proved).** Let φ_1, …, φ_m map the closed orthant to
itself. Take each with polynomial components that have nonnegative
coefficients and are not identically 0, with φ_σ(0) = 0 and φ_σ(x) → 0 only as
x → 0. If the images of small neighbourhoods of 0 cover a neighbourhood of 0,
then for all small s

    Δ(s) = max over σ of Δ_σ(s),   Δ_σ(s) = sup near 0 of  s·R(φ_σ(x)) − D(φ_σ(x)).

*Proof.* sR − D ≥ 0 forces D ≤ s·max|R|, so for small s every competing point
is close to 0, by the strict zero of D. The same holds in each chart, because
φ_σ⁻¹(0) = {0} near 0. A sup over a union is the max of the sups. ∎

The charts used here are of four kinds:

- **linear:** c = Mx with M's columns rays of the orthant; a triangulation of
  the two sides of a hyperplane covers the orthant;
- **power:** c_i = x_i^m;
- **graph:** c0 = c1 + p(c2) + L, with p a polynomial with nonnegative
  coefficients;
- **compositions** of these.

**Lemma 2 (what carries over, proved).** In such a chart D∘φ ≥ 0, and it has a
strict zero at 0. It is convenient, and **(N1) carries over**.

*Proof of (N1).* Along x = τ^w ξ, each c_i = φ_i(x) has leading term
ξ'_i τ^{w'_i} with ξ'_i > 0, because the coefficients are nonnegative and
nothing cancels. Since w' depends only on w, the order of D along the curve is
ord_{w'}D for every ξ, and (D∘φ)_w(ξ) = D_{w'}(ξ') > 0. ∎

(N2) does not carry over. Repairing it is what the charts are for, and the
calculator checks it in every chart.

**Chart law (proved given Theorem 3 and Proposition K).** Suppose every chart
pair (D∘φ_σ, R∘φ_σ) satisfies (N2). If every q_σ ≥ 1, then Δ(s) = 0 for small
s. Otherwise

    γ = 1/(1 − min q_σ),   C = max{ C_σ : q_σ = min q_σ }.

## 3. Restricting to Z: what is true

**Lower bound (proved).** Δ(s) ≥ Δ_Z(s) for any parametrized zero set Z. So the
restriction can only predict too little.

**Theorem RZ (proved given Theorem 3 and Proposition K).** Let Z be a
hyperplane through the open orthant, or an intersection of such. Take a linear
chart cover in which each chart has a block T of transverse coordinates, with
φ_σ({x_T = 0}) ⊂ Z. Write y for the other coordinates and
D_F(y) = D∘φ_σ(0, y). Assume:

- **(a)** D has nonnegative coefficients, so D∘φ_σ(x_T, y) ≥ D_F(y);
- **(b)** in each chart, the lowest-degree pure-x_T part of R∘φ_σ is −Q_{2k},
  with Q_{2k}(x_T) ≥ h|x_T|^{2k} on the x_T-orthant for some h > 0;
- **(c) the ridge condition:** take every monomial a·x_T^j y^β of R∘φ_σ with
  a > 0 and 1 ≤ |j| < 2k. Then β ≠ 0, and its **ridge exponent**
  μ = 2kβ/(2k − |j|) satisfies ⟨w, μ⟩ > q_Z·ord_w(D_F) for every weight w > 0;
- **(d)** the restricted pair (D_Z, R_Z) satisfies Theorem 3 with q_Z < 1.

Then Δ(s) ~ C_Z s^{γ_Z}, which is what restricting to Z predicts.

*Proof.* The lower bound is the one above. For the upper bound, work in one
chart σ. Every term with |j| ≥ 2k, other than the pure part −Q_{2k}, is at most
(h/4)|x_T|^{2k} near 0. Negative terms are dropped. Young's inequality bounds
each of the N positive low-order terms:
a·x_T^j y^β ≤ (h/(4N))|x_T|^{2k} + K·y^μ. So near 0

    R∘φ_σ ≤ R_F(y) + K Σ y^{μ_i},   D∘φ_σ ≥ D_F(y),

and for every ε in (0, 1)

    Δ_σ(s) ≤ (1−ε)·Δ_F(s/(1−ε)) + Σ_i sup_y [ sK y^{μ_i} − (ε/N) D_F(y) ].

Δ_F ≤ Δ_Z, because the chart maps the face into Z, so the first term is at
most (1 + o(1))(1−ε)^{1−γ_Z} C_Z s^{γ_Z}. Each term of the sum is a pair whose
response is a positive monomial. After the substitution y = Y^N it is a
polynomial pair, with (N2) vacuous and (N1) by Lemma 2. By (c) and Lemma 4 its
q is above q_Z, so by Theorem 3 it is o(s^{γ_Z}). Let ε → 0 and take the max
over charts. ∎

The test (c) is exact in [`recursive_law.py`](../experiments/recursive_law.py)
(`ridge_test`). The ratio is linear-fractional on each cone of D_F's normal
fan, so its infimum is a minimum over that fan's rays.

## 4. The cases

Every three-variable row is **checked by the calculator** through the chart law.
The original pair makes the calculator's Theorem 3 abstain, every chart is then
decided by the calculator's exact sign tests, and the calculator's own
Proposition K gives the constant. In three variables that constant is numeric,
and it matches the closed form to 1e-9.

**Where restricting to Z is right** (Theorem RZ, or the chart law for H0)

| Case | D | R | γ, C | Worst ridge ratio vs q_Z |
| :--- | :--- | :--- | :--- | :--- |
| Z1 | c0⁴+c1⁴+c2⁴ | −(c0−c1)² + c0²c2 | 4, 1/256 | 1 vs 3/4 |
| Z1b | same | −(c0−c1)² + c0c1c2 | 4, 1/256 | 1 vs 3/4 |
| Z5 | same | −(c0−c1)² + c2³ | 4, 27/256 | no ridge term |
| Z8 (a line) | same | −(c0−c1)² − (c1−c2)² + c0³ | 4, 1/256 | 1 vs 3/4 |
| Z9 | c0⁴+c1⁴+c2⁶ | −(c0−2c1)² + c0c1c2 | 3, 2√51/2601 | 5/6 vs 2/3 |
| G1 (oblique plane) | c0⁴+c1⁴+c2⁴ | −(c0+c1−2c2)² + c0c1c2 | 4, 1/256 | 1 vs 3/4 |
| Q2 (fourth power) | c0⁸+c1⁸+c2⁸ | −(c0−c1)⁴ + c0²c2⁴ | 4, 1/128 | 5/6 vs 3/4 |
| S1 (sixth power) | c0¹⁰+c1¹⁰+c2¹⁰ | −(c0−c1)⁶ + c0c2⁶ | 10/3, 0.0397875401853 | 18/25 vs 7/10 |
| H0 (curved graph) | c0⁶+c1⁶+c2⁶ | −(c0−c1−c2²)² + c2⁵ | 6, 3125/46656 | graph charts, chart law |
| P4a (4 variables) | c0⁴+c1⁴+c2⁴+c3⁴ | −(c0−c1)² + c0c2c3 | 4, 1/512 | 1 vs 3/4 |

Notes on the charts:

- **Z8** uses the six chambers c_{p0} ≥ c_{p1} ≥ c_{p2}.
- **G1** needs a triangulated, non-unimodular chart: the side c0 + c1 ≥ 2c2 is
  the cone on e0, e1, (2,0,1), (0,2,1), split along e1–(2,0,1).
- **H0** uses three graph charts:
  - c0 = c1 + (c2 + x0)²;
  - c0 = c1 + x0², with c2 = x0 + x2;
  - c1 = c0 + x1.
- **P4a** is outside the calculator's Theorem 3, which is implemented for two
  and three variables. There the calculator decides only the restricted
  three-variable pair; the ridge test is exact.

**Where restricting to Z is wrong** (proved by the curve; the chart-law value
is proved given Theorem 3 and Proposition K)

| Case | D | R | Restriction gives | True γ, C | Curve |
| :--- | :--- | :--- | :--- | :--- | :--- |
| K1 | c0⁴+c1⁴+c2⁶ | −(c0−c1)² + (c0−c1)c2² + c0³ | 4, 27/2048 | **3, 1/432** | c2 = τ, c1 = 0, c0 = τ²/2 |
| T1 | c0⁶+c1⁶+c2⁶ | −(c0−c1)² + (c0−c1)c2² + c2⁴ | 3, 4/27 | **3, 125/432** | c2 = τ, c1 = 0, c0 = τ²/2 |
| T2 | same | −(c0−c1)² − (c0−c1)c2² + c2⁴ | 3, 4/27 | **3, 125/432** | c2 = τ, c0 = 0, c1 = τ²/2 |
| Q1 (fourth power) | c0⁸+c1⁸+c2⁸ | −(c0−c1)⁴ + (c0−c1)c2⁴ + c2⁶ | 4, 27/256 | **3, 1/64** | c2 = σ³, c1 = 0, c0 = κσ⁴, κ³ = 1/4 |
| N1 (a line, nested) | c0⁶+c1⁶+c2⁶ | −(c0−c1)² − (c1−c2)² + (c1−c2)c0² + c0⁴ | 3, 4/243 | **3, 125/3888** | c0 = c1 = τ, c2 = τ − τ²/2 |
| G2 (oblique plane) | c0⁶+c1⁶+c2⁶ | −ℓ² + ℓc2² + c0c1c2², ℓ = c0+c1−2c2 | 3, 4/243 | **3, 125/3888** | c0 = τ + τ²/2, c1 = c2 = τ |
| H1 (curved graph) | c0⁸+c1⁸+c2⁸ | −F² + F·c2³ + c2⁷, F = c0−c1−c2² | 8, 0.0490869880 | **4, 27/65536** | c2 = τ, c1 = 0, c0 = τ² + τ³/2 |
| P4b (4 variables) | c0⁴+c1⁴+c2⁶+c3⁶ | −(c0−c1)² + (c0−c1)c2c3 + c0³ | 4, 27/2048 | **3, 1/1728** | c2 = c3 = τ, c1 = 0, c0 = τ²/2 |
| E2 (2 variables) | c0⁶+c1⁶ | −(c0−c1)² + (c0−c1)c1² + c1⁵ | 6, 3125/1492992 | **3, 1/1728** | c1 = τ, c0 = τ + τ²/2 |

Along each curve R ~ aτ^p and D ~ bτ^k exactly, so
Δ(s) ≥ (1 + o(1)) C′ s^{k/(k−p)}, and C′ is computed in exact rationals. In
every case C′ equals the chart law's value, so the chart law's answer is
attained. Three more observations:

- **Exponent or constant.** When the ridge monomial's ratio is below q_Z, the
  exponent drops: K1, Q1, H1, P4b and E2. When it ties, only C changes, by
  (5/4)³ = 125/64: T1, T2, N1 and G2.
- **Sign.** The sign of the linear term does not matter (T2). The ridge moves to
  the other side of Z, where the second chart sees it.
- **Two variables.** E2 shows that restricting to Z fails in two variables too.
  Proposition A does not fail there, because the ridge is part of its polar set.

**Direct maximization (checked numerically, in the `numeric` CI job).**
[`direct_inner.py`](../experiments/recursive_law_numeric/direct_inner.py) eliminates
one coordinate exactly and searches the others on a log grid. It shares no code
with the calculator or with `recursive_law.py`. Below are the ratios of Δ(s) to
the chart law's C·s^γ at s = 10⁻⁴, 10⁻⁶, 10⁻⁸ and 10⁻¹⁰, from the first,
finer search; every row is in
[`direct_output.txt`](../experiments/recursive_law_numeric/direct_output.txt). CI
reruns two scales per case with a coarser search and per-case tolerances.

| Case | Ratios | Restriction's ratio at the last scale |
| :--- | :--- | :--- |
| K1 | 1.0014, 1.000014, 1.00000014, 1.000000001 | 1.8e9 |
| T1 | 1.0 at all four scales | 125/64 |
| Q1 | 1.58, 1.16, 1.049, 1.015 | 1.5e9 |
| Q2 | 1.069, 1.015, 1.0032, 1.0007 | same |
| S1 | 1.226, 1.206, 1.180, 1.152; with every point scored in mpmath, 1.0101, 1.0022, 1.00048, 1.00010 at 10⁻³⁰ to 10⁻⁶⁰ | same |
| N1 | 1.011, 1.0011, 1.0001, 1.000009 | 1.953 |
| G1 | 1.0, 1.0, 0.99999999, 0.9999963 | same |
| G2 | 0.9958, 0.99958, 0.999958, 0.9999923 | 1.953 |
| H0 | 1.0, 1.0, 0.9999999999, 0.9999999956 | same |
| H1 | 1.072, 1.0070, 1.0007, 1.000065 | 8.4e37 |
| P4a | 1.0000063, 1.00000006 (s = 10⁻⁴ and 10⁻⁶ only) | same |
| P4b | 1.0039, 1.000039 (s = 10⁻⁴ and 10⁻⁶ only) | 4.4e4 |

S1 approaches 1 slowly, because its ridge ratio 18/25 is only 0.02 above
q_Z = 7/10. Its first float search gave 1.00023 at 10⁻⁴⁰, an underestimate: near
c0 = c1 the expanded −(c0 − c1)⁶ loses most float digits, so CI scores the points of Q1, Q2 and
S1 in mpmath. Ratios a few millionths below 1 are the search missing the peak.

## 5. Curved zero sets (checked numerically; the ridge rule is a conjecture)

No polynomial chart along Z exists here, and the calculator abstains on all
three cases.

| Case | D | R | Prediction | Direct ratios, s = 10⁻⁴ to 10⁻¹⁰ |
| :--- | :--- | :--- | :--- | :--- |
| C1, cone c0c2 = c1² | c0⁶+c1⁶+c2⁶ | −(c0c2−c1²)² + c1⁵ | restriction: 6, 3125/11337408 | 1.00012, 1.0000012, 0.9999999993, 0.9999963 |
| C2, same cone with a ridge | c0¹⁰+c1¹⁰+c2¹⁰ | −F² + F·c1³ + c1⁷, F = c0c2−c1² | ridge rule: 5/2, √5/2000 | 1.38, 1.115, 1.036, 1.011 |
| C3, quadric cone c0²+c1² = 2c2² | c0⁶+c1⁶+c2⁶ | −(c0²+c1²−2c2²)² + c0c1c2³ | restriction: 6, 3125/11337408 | 1.0000046, 1.000000045 |

The **ridge rule** (conjecture): restrict to Z and add the fibre maximum of the
terms linear in F, which is M²/4 for −F² + F·M. Without such terms it is the
plain restriction. What is proved here are lower bounds:

- **C1 and C3:** the restriction's value.
- **C2:** the ridge curve c1 = c2 = σ², c0 = σ² + σ⁴/2 gives the ridge rule's
  value exactly, C′² = 1/800000, and refutes the restriction's γ = 10/3.

The upper bounds are not proved.

## 6. The recursive law

**Procedure.** Apply Theorem 3 and Proposition K. If (N2) fails at a weight w,
re-chart along the zero set Z_w of the failing part:

- **Z_w a hyperplane or an intersection of hyperplanes:** linear cones (§2).
- **Z_w a pure-power binomial x^a = λy^b:** substitute x = λX^a and y = Y^b,
  which puts the zero on X = Y, then cut along X = Y. When b = 1, the side
  x ≥ λy^a needs no substitution.

Then recurse in every chart, and take γ = min and C = max at that γ.

**Two variables** (`recurse2d`, exact; **checked by the calculator** in every
chart). Every weighted-homogeneous R_w factors into pure-power binomials, so
the recursion always applies. Single rational roots are implemented, and no
other kind occurred.

| Case | D | R | γ, C | Charts, depth |
| :--- | :--- | :--- | :--- | :--- |
| E1 Puiseux chain | c0⁸+c1⁸ | −(c0(1−c1) − c1)² + c1⁷ | 8, 7⁷/(8⁸·2⁷) | 7, 4 |
| E1b longer chain | c0¹²+c1¹² | −(c0(1−c1) − c1)² + c1¹¹ | 12, (1/12)(11/12)¹¹2⁻¹¹ | 11, 6 |
| E2 | see §4 | | 3, 1/1728 | 3, 2 |
| V.22, κ = 1/4 | c0⁶+c1⁶ | −(c0 − c1²/2)² + c1⁵ | 6, 3125/46656, the known value | 3, 2 |
| E3 nested square | c0⁸+c1⁸ | −(c0 − c1 − c1²)² + c1⁷ | 8, as E1 | 5, 3 |
| E4 double factor | c0⁴+c1⁴ | −(c0(1−c1) − c1)²(2c1 − c0) + c0³ | 4, 27/16 | 1, 1 |

E1 and E1b equal, exactly, the restriction to the true zero set
c0 = c1/(1 − c1). That zero set is not a polynomial curve.

**Termination in two variables (proof sketch, not checked).**

1. Along a chain of failures, the failing weight follows a real root of
   successive Newton-polygon edge polynomials. Its slopes are the exponents
   e_1 < e_2 < … of a Puiseux expansion with bounded denominators, so
   e_j → ∞.
2. A failing R_w has a root of even multiplicity, so ord_w R ≥ 2e_j when c1's
   weight is 1. Meanwhile ord_w D ≤ k, because D contains c1^k. So
   r(w) ≥ 2e_j/k, and once that reaches 1, (N2) no longer constrains those
   weights.
3. If the root is an exact factor, the chart turns it into the boundary face
   L = 0, which (N2) ignores.

**The depth is not bounded**: E1 and E1b need about ord(R|_Z)/2 levels.

**Three or more variables.** The recursion ended on every linear and graph case
here, including the nested failures Z8 and N1. It also ended on H0 and H1,
where the first chart's failing part is −(L − c2²)², a pure-power binomial. It
cannot start on C1, C2 or C3. Closing that gap looks like embedded resolution
of singularities with a local law on normal-crossing charts. That is an
outline, not a result.

## 7. What stays open

- **Review:** independent review of Lemmas 1 and 2, Theorem RZ and the
  two-variable termination sketch.
- **(N2) in four variables:** checked only numerically (seeded sampling and a
  touch-zero search in `newton4d.py`), in the `numeric` CI job. The weights come
  from the exponent differences, so q_all cannot fall outside them, and when no
  weight qualifies (N2) is still checked below 1. An exact test in any number of
  variables, which found both of those gaps in an earlier version, is in a
  separate PR.
  In three variables the calculator's exact sign test decides every chart here.
- **Negative coefficients in D:** this is Theorem RZ's (a). Moving off Z can
  then lower D at a linear rate. The chart law still applies, but Theorem RZ
  does not. Untested.
- **The ridge rule** on curved zero sets in three variables: a conjecture with
  three numerical confirmations.
- **Termination** in three or more variables.

## Files

- [`experiments/recursive_law.py`](../experiments/recursive_law.py): exact
  polynomials, charts, the chart law, the ridge test, the curves and `recurse2d`
  (standard library; Theorem 3 and Proposition K are the calculator's).
- [`tests/test_recursive_law.py`](../tests/test_recursive_law.py): 116 tests,
  run by the `suite` job.
- [`experiments/recursive_law_numeric/`](../experiments/recursive_law_numeric/):
  the direct maximization, the numeric four-variable Theorem 3 and Proposition K,
  and the recorded output of the first direct runs (numpy, scipy, sympy, mpmath).
- [`tests_numeric/test_recursive_law_numeric.py`](../tests_numeric/test_recursive_law_numeric.py):
  28 tests, run by the `numeric` job.
- [`experiments/recursive_law_output.txt`](../experiments/recursive_law_output.txt):
  a run of the script.
