# Proposition K past its edges: non-simple vertices, q ≥ 1, and absorption

**Status.** Derived on 24 Dec 2026 by one Claude session. Nothing here has been
independently reviewed. Each result carries its own label:

- **proved**: the proof is written here, and only here; it rests on
  [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3),
  [Proposition K](PROPOSITION_K.md) and PR 47's Theorem D, none of them independently reviewed;
- **checked by the calculator**: the calculator's own Theorem 3
  ([`feasible_germ_check.decide`](../experiments/feasible_germ_check.py)) and
  Proposition K ([`gitcalculator/propk.py`](../gitcalculator/propk.py)) reproduce it, as
  [`test_propk_extensions.py`](../tests/test_propk_extensions.py) runs in CI (§6);
- **exact**: an identity in rational arithmetic, with its certificate, also run in CI;
- **checked numerically**: by direct maximization of sR − D (or a direct ρ) in
  [`experiments/propk_extensions_numeric/`](../experiments/propk_extensions_numeric/), which uses
  no Newton data; it needs numpy, scipy, sympy and mpmath, and the parts listed in §6 run in CI
  in the separate `numeric` job;
- **conjecture**.

Notation is that of the feasible-germ note: D ≥ 0 and R in the edge chart, Δ(s) = sup(sR − D),
ρ(t) = sup{R : D ≤ t}, and Proposition K's C = (1−q) q^{q/(1−q)} B^{1/(1−q)}, γ = 1/(1−q).

## 0. The answer in one screen

**One idea runs through all three items: whenever a Newton law stops, the same law restarts on a
new pair.**

| Where Prop K stopped | What takes over | Status |
| :--- | :--- | :--- |
| Non-simple vertex (no chart) | B = max over the pieces of any simplicial cover of B_k, never a sum; intrinsically, B = max over analytic arcs of lim R/D^q | Proved (Prop K-D, Prop K0) |
| q_all ≥ 1 (zero response) | ρ(t) ~ B t^{q_all} with the same B formula, for every q_all, under (N1) and a strengthened (N2') | Proved (Prop K1) |
| q = 1 exactly | Δ = 0 up to the local threshold s* = 1/B, then Δ(s* + ε) ~ C′ ε^{γ′} with (γ′, C′) Prop K's data of the **renormalised pair (D − s*R, R)** | Proved (Theorem T), with a four-way classification of the onset |
| Absorption (Lemma A) | Lemma A forces q_all ≥ 1. Strict absorption: ρ law with q_all > 1, no local threshold. Shared monomial: q_all = 1 and Theorem T, with s* ≥ Lemma A's s0 | Proved (Prop A1–A3) |
| Renormalised pair fails (N1) | Restrict to the zero set of the failing face part and reapply | Conjecture (1 case here, exact; plus X1 from the Prop K review). PR 69 shows restriction alone can give the wrong answer where (N2) fails, so this is not expected to hold in general |

The loss-absorption preset gets an exact closed form: **Δ(s) = max(0, s − 1)²/8 for 0 < s ≤ 5**
on the unit square. The calculator proves Δ = 0 for small s there and stops.

---

## 1. Non-simple vertices

### 1.1 Statements

Setting of PR 47 (`docs/RESEARCH_DEGENERATE_CORNERS.md` on that branch): P bounded and full-dimensional, v a
vertex (not necessarily simple) and the unique maximizer of F on P, F and G real analytic near v,
C_1, …, C_m a simplicial cover of T_vP, P_k = P ∩ (v + C_k), φ_k the linear chart of piece k, and
(D_k, R_k) = (D∘φ_k, R∘φ_k) in the orthant.

**Proposition K-D (proved).** Suppose every piece k either is *silent* (no weight qualifies in its
chart and (N2') holds there, see §2) or satisfies (N1) and (N2) in its chart. Let
q = min_k q_all,k over the non-silent pieces.

- If q < 1, then Δ(s) ~ C s^γ with γ = 1/(1−q), C = (1−q) q^{q/(1−q)} B^{1/(1−q)} and
  **B = max { B_k : q_all,k = q }**, where B_k is [Proposition K](PROPOSITION_K.md)'s constant of piece k.
- If q ≥ 1, or every piece is silent, then Δ(s) = 0 for small s.

*Proof.* In a non-silent piece, Theorem 3 gives the case and q_k = q_all,k, and Prop K gives
ρ_k ~ B_k t^{q_k} when q_k < 1. In a silent piece ρ_k ≡ 0 near 0 (Prop K1 with q_all = ∞, §2).
Theorem D(b) of PR 47 then gives q = min q_k and B = max of the B_k attaining it. ∎

**The constant never adds across pieces.** ρ = max_k ρ_k holds exactly (Theorem D(a)), and covers
may overlap, so a sum would count a shared wall twice. Within one piece, terms add only inside one
weight's face part (the findings' §2 tie). The runs below print `C_if_summed` beside `C` for every
cover; the direct maximum matches `C` every time and `C_if_summed` never.

**Proposition K0, the arc formula (proved; any vertex, no chart, no Newton conditions).** Assume
the finite-order hypothesis and analytic F, G near v, and that ρ ≢ 0 near 0. Then ρ(t) ~ B t^q
with q = ord_0 ρ (PR 47's Proposition E) and

  B = max over real-analytic arcs γ : [0, ε) → P with γ(0) = v and R∘γ > 0 of
      lim_{τ→0} R(γ(τ)) / D(γ(τ))^q,

where every arc has ord(R∘γ) ≥ q·ord(D∘γ) (so each limit is finite, and 0 when the inequality is
strict), and the maximum is attained.

*Proof.* (≤) For an arc γ put t(τ) = D(γ(τ)); it is continuous, positive for small τ > 0 (v is
the only zero of D near v) and tends to 0, so ρ(t(τ)) ≥ R(γ(τ)) and
R(γ)/D(γ)^q ≤ ρ(t(τ))/t(τ)^q → B. An arc with ord(R∘γ) < q·ord(D∘γ) would make this ratio
tend to ∞, so none exists. (≥, attained) ρ is definable in ℝ_an (PR 47, proof of Prop E), so
M = {(x, t) ∈ U × (0, δ) : D(x) ≤ t, R(x) = ρ(t)} is globally subanalytic and (v, 0) lies in its
closure. Curve selection ([DM, 1.17]) gives an analytic arc (x(τ), t(τ)) in M tending to (v, 0).
Then R(x(τ)) = ρ(t(τ)) > 0, so x(τ) ≠ v, and R(x)/D(x)^q ≥ ρ(t)/t^q → B because D(x) ≤ t.
So the arc x(τ) reaches B. ∎

This is the cover-free form of Prop K-D. An analytic arc eventually lies in one closed piece (each
linear form has eventually constant sign along it), and in that piece's chart it is
c_i = ξ_i τ^{w_i}(1 + …) or c_i ≡ 0; Prop K says that under (N1), (N2) the best arcs of a piece
are monomial ones, which gives B_k. The same formula holds at q ≥ 1 (the proof never used q < 1).

### 1.2 Checks ([`part1_nonsimple.py`](../experiments/propk_extensions_numeric/part1_nonsimple.py), [`outputs/part1.txt`](../experiments/propk_extensions_numeric/outputs/part1.txt))

Cones: PR 47's square pyramid {|x1| ≤ x3, |x2| ≤ x3, x3 ≤ 1} at its apex (four facets), and a
new irregular one, the "kite" cone over the quadrilateral (2,0), (0,1), (−1,0), (0,−1). Covers:
the two diagonal triangulations (`diag02`, `diag13`), PR 47's star around the centroid ray (`star`),
an 8-piece star through the vertices and edge midpoints (`star8`, new), and for the kite an 8-piece
star around the x3 axis (`axis8`, new; on the square it coincides with `star8`). Every piece's
chart is expanded exactly and analysed by `newtonk.py` (the note's own Newton code, numeric signs in three variables). A cover **decides** when every piece is
silent or meets (N1), (N2). Direct side: max of sR − D over the pyramid itself, by slices x3 = h
on a log grid (e^−45 … 1), a uniform grid of the base polygon plus signed log offsets 10⁻¹² … 1
around its vertices, edge midpoints, centroid and the axis point, then Nelder–Mead in
(log h, p) and an mpmath re-evaluation. It uses no Newton data and no pieces.

Ratios Δ/(C s^γ) at s = 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰ (direct over predicted). `summed` is what the
constant would be if the B_k of the pieces attaining q were added.

| Case | D | R | Covers that decide | q, B | C (exact) | Δ/(C s^γ) | C if summed |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| E1 (PR 47) | x1² + x2² + x3⁴ | x3 | star, star8 | 1/4, 1 | 3·4^{−4/3} = 0.472470 | 1.000000 ×4 | 3.0 (star), 7.56 (star8) |
| E2 (PR 47) | x1² + x2² + x3⁴ | x2 | star, star8 | 1/2, 1 | 1/4 | 1.000000 ×4 | 1.457, 2.914 |
| E3 (PR 47) | x3⁴ + (x1 − x2)² | x1 + x2 − 2x3 + x3² | diag02, star, star8 | 1/2, 1 | 1/4 | 1.000000 ×4 | 1.0 |
| E4 (PR 47) | x3⁶ + (x1 − x2)² | −y² + y x3², y = (x1+x2)/2 | star, star8 | 2/3, 1/4 | 1/432 | 1.000000 ×4 | 1/54 |
| N1 tie on two edges | x3⁴ + (x1 − x2)² | x1x2 | diag02, star, star8 | 1/2, 1 (edges a and c) | 1/4 | 1.000000 ×4 | 1.0 (diag02), 4.0 (stars) |
| N2 channel off every wall | x2² + x3⁶ | −x1² + x1x3² | **star8 only** | 2/3, 1/4 | 1/432 | 1.000000 ×4 | 1/54 |
| N3 unequal pieces | x1² + x2² + x3⁴ | x1 + x2/2 | star, star8 | 1/2, √5/2 | 5/16 | 1.000000 ×4 | 1.603, 4.065 |
| K1 kite | x1² + x2² + x3⁴ | x1 | **axis8 only** | 1/2, 1 | 1/4 | 1.000000 ×4 | 3.59 |
| K2 kite, signed | x1⁴ + x2² + x3⁶ | −x1² + x1x3² + x2x3³ | **axis8 only** | 2/3, 1/4 | 1/432 | 0.999998, 1.0, 1.0, 1.0 | 1/54 |
| 8 random, square cone (seed 2412) | | | star or star8 decides all 8; the diagonals none | 5 power laws (γ = 2 ×4, γ = 4/3) and 3 zero responses | 16/15, 8/95, 1/16, 3/4 and 3·4^{−4/3} | within 5e-4 at s = 1e-4, 1.000000 at 1e-10; Δ = 0 at all four s for the zero responses | always larger |
| 4 random, kite (seed 2412) | | | **axis8 only**, all 4 | γ = 2, 3, 6/5 and one zero response | 1/4, 4/27, 1.33790 | within 5e-4 at s = 1e-4, 1.000000 at 1e-10 | 2.49, 75.9, 16.2 |

**Result: 21 of 21 cases are decided by at least one cover, and in all 21 the direct maximum
agrees with Prop K-D's prediction (power laws to 10⁻⁶ at s = 10⁻¹⁰, zero responses exactly).** In
every case where two covers decide they give the same q and B, and the summed constant is wrong in
every case where more than one piece attains q (it would overstate C by a factor between 4 and 512).

**Which cover decides (checked numerically; a heuristic, not proved).** A piece fails (N1) when
D's lowest face part vanishes on a direction inside it; E1, E2, K1 and the random cases all have
lowest part x1² + x2² (or a positive quadratic form in x1, x2), which vanishes on the x3 axis. The
covers that decide are exactly those with **a ray on that axis** (`star` and `star8` on the square,
where the centroid is the axis; `axis8` on the kite, where it is not). A piece fails (N2) when R's
channel runs through its interior; N2's channel x2 = 0, x1 = x3²/2 lies on a wall of `star8` and of
no other cover. Rule of thumb from 21 of 21: put a ray on every direction where D's lowest part
vanishes, and a wall through every curved channel of R.

*Update ([Choosing a cover](RESEARCH_COVER_RULE.md)):* this rule is not sufficient as written (E4
under `diag02` meets it and fails, because R's channel has its tangent inside a wall), and two pairs
there have no deciding straight cover at all. What every deciding cover must do is proved there
(Lemma F), with a cover that always works for D (Theorem S). With exact signs, K2's `axis8`
decision is now exact, and K2 itself is proved without a cover (C = 1/432).

**A bug found on the way.** The first full run (kept as
[`outputs/part1_first_run_with_sign_bug.txt`](../experiments/propk_extensions_numeric/outputs/part1_first_run_with_sign_bug.txt)) had two kite cases where the diagonal cover claimed to
decide and disagreed with the direct maximum (γ = 3 and 6/5 against "zero" and 2). The cause was in
my 3D zero test: it polished |f| to a zero but then did not use the result. With the fix, (N1) fails
in those pieces (the face part (2c0 − c2)² vanishes inside) and the diagonals abstain. I added a
guard that treats any numeric sup above 10⁸ as a missed zero, since Prop K1 proves B < ∞ under the
conditions. Every number above is from the run after the fix.

---

## 2. q = 1 and above

### 2.1 Prop K holds for every q_all

**(N2')** No R_w with r(w) < q_all has a zero in the open orthant. For q_all ≤ 1 this is (N2);
above 1 it is stronger.

**Proposition K1 (proved).** Simple vertex, edge chart, analytic data, (N1) and (N2'). Let
B = max over weights w with r(w) = q_all of sup_ξ R_w(ξ)/D_w(ξ)^{q_all}. If q_all < ∞, then
0 < B < ∞ and **ρ(t) ~ B t^{q_all}**, for every q_all ∈ (0, ∞). If q_all = ∞, then R ≤ 0 near v and
ρ ≡ 0.

*Proof.* Lower bound and B > 0 exactly as in Prop K (witness curves c = τ^wξ with D_w(ξ) > 0 by
(N1); a qualifying weight with r = q_all exists by Lemma 4). Upper bound: let M > B and suppose
ρ(t_k) ≥ M t_k^q along t_k → 0 (q = q_all = a/b). The maximizers x_k lie in
A = {R > 0, R^b ≥ M^b D^a} and tend to v, so curve selection gives an analytic arc in A; write it with
weights w and coefficients ξ (with the Λ device for coordinates that vanish identically, as in
Theorem 3). By (N1), D_w(ξ) > 0. If r(w) > q, R/D^q → 0. If r(w) = q, R/D^q → R_w(ξ)/D_w(ξ)^q ≤ B < M.
If r(w) < q, w does not qualify, so R_w ≤ 0 on the open orthant; R > 0 on the arc forces
R_w(ξ) ≥ 0, hence R_w(ξ) = 0, which (N2') forbids. Each case contradicts R/D^q ≥ M. So
limsup ρ/t^q ≤ B. B < ∞: by Lemma P (PR 47) ρ(t) = B″ t^{q″}(1 + o(1)) or ρ ≡ 0; if some ratio
R_w/D_w^q were unbounded the lower bound would force q″ < q, and the upper-bound argument at
exponent q″ gives an arc with r(w) ≤ q″ < q_all, again ruled out by (N2'). q_all = ∞: the same
curve selection on {R > 0} gives an arc with R_w ≤ 0 and R_w(ξ) = 0, ruled out by (N2'). ∎

So q_Γ = ord_0 ρ = q_all and the constant B are read from Newton data **inside the zero-response
layer** too. This answers PR 48's (S5) ("in the no-response case the exact q_Γ is not
determined" by the truncation rule) for Newton-nondegenerate pairs: (S5)'s two pairs have
q_Γ = 3/2 and 5/2 with B = 1, which the direct ρ confirms to 7 digits.

**What it does not say.** For q_all > 1, Δ ≡ 0 near the threshold, and ρ's law is not visible in Δ
at small s. It governs how sup_U R/D decays as U shrinks (so how the box threshold grows, §3, A5)
and whatever quantity is built on ρ itself.

### 2.2 The edge q = 1: a local threshold and an onset law

Write s* = 1/B when ord_0 ρ = 1 and ρ(t) ~ B t (under (N1), (N2') B is Prop K1's constant at
q_all = 1). Put **D* = D − s* R**.

**Theorem T (proved).** Setting of Theorem 2 with analytic data near v, ρ(t) ~ B t.

1. *Local threshold.* For every neighbourhood U, Δ_U(s) > 0 for every s > s*. For every s < s*,
   Δ_U(s) = 0 once U is small enough. So s* = lim_{U↓v} 1/sup_{U∖v}(R/D).
2. *Sub-critical onset.* If D* > 0 on P ∖ {v} and D* ≥ a|x − v|^N near v, then Δ(s) = 0 for
   0 < s ≤ s*, and Δ(s* + ε) ~ C′ ε^{γ′} as ε ↓ 0, where q′ ∈ (0, 1), γ′ = 1/(1 − q′), and (q′, C′)
   are the Theorem 2 data of the pair (D*, R). When (D*, R) satisfies (N1), (N2) in the chart,
   q′ = q_all(D*, R) and C′ is Prop K's constant of (D*, R).
3. *Flat onset.* If D* ≥ 0 near v but vanishes on a set Z with points arbitrarily close to v, the
   onset is linear and set by U: Δ_U(s* + ε)/ε → max_{Z∩U} R.
4. *Super-critical.* If R/D > B at points arbitrarily close to v, then Δ_U(s*) > 0 for every U:
   the threshold 1/sup_U(R/D) lies below s* and moves to s* only as U shrinks.

*Proof.* (1) sup_U R/D ≥ limsup_{t→0} ρ(t)/t = B, and ρ(t)/t → B, so for s > s* some small t has
sρ(t) > t. For s < s* pick δ with s(B + δ) < 1 and t_δ with ρ(t) ≤ (B + δ)t on (0, t_δ]; on
U′ = {x ∈ U : D(x) < t_δ}, sR − D ≤ (s(B + δ) − 1)D ≤ 0. (2) sR − D = (s − s*)R − D*. For s ≤ s*,
on {R ≥ 0} this is ≤ −D* ≤ 0 and on {R < 0} it is ≤ −D ≤ 0, so Δ = 0. For s = s* + ε,
Δ(s) = max_P(εR − D*), the response of the pair (D*, R), to which Theorem 2 applies (v is the unique
minimizer of D* and D* has finite order). Case 1 is impossible: R ≤ K D* near v would give
R(1 + K s*) ≤ K D, so R/D ≤ K/(1 + K s*) < B on {R > 0}, contradicting ρ(t)/t → B. So case 2 holds
with q′ < 1. (3) Δ_U(s* + ε) = max_U(εR − D*) ≥ ε max_{Z∩U} R, and ≤ ε max_{U∩{D*≤η}} R + o(ε)
for every η > 0, by compactness. (4) is (1) with sup_U R/D > B. ∎

**When the renormalised pair abstains (remark, proved).** At a weight with r(w) = 1 and no total
cancellation, D*_w = D_w − s* R_w. It has a zero in the open orthant exactly when the sup of R_w/D_w
is attained there. So (D*, R) fails (N1) precisely when the q = 1 sup is attained inside the
orthant, and Theorem 3 on (D*, R) then gives only an upper bound on q′. Example `interior-sup`
below: Theorem 3 on (D*, R) reads q′ = 1 (no response), while the truth is γ′ = 2. Restricting to
the zero set c0 = c1 of the failing part gives the right law (**conjecture** in general; proved for
this case by the identity in §2.3).

### 2.3 Checks ([`part2_qge1.py`](../experiments/propk_extensions_numeric/part2_qge1.py), [`outputs/part2.txt`](../experiments/propk_extensions_numeric/outputs/part2.txt))

**(a) ρ law at q_all ≥ 1 (checked numerically, 24 cases).** ρ(t) computed directly as
max{R : D ≤ t} on [0, 1]^n (SLSQP in log coordinates from a grid, winner rechecked in mpmath), against
B t^{q_all} from Prop K1. Ratios at t = 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰:

| Case | D | R | q_all | B (exact where known) | ρ/(B t^q) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| PR 48 (S5a) | c0² + c1² | c0³ | 3/2 | 1 | 1.0000000 ×4 |
| PR 48 (S5b) | c0² + c1² | c0⁵ | 5/2 | 1 | 1.0000000 ×4 |
| critical-layer preset | c0² + c1² | c0² | 1 | 1 | 1.0000000 ×4 |
| loss-absorption preset | c0⁴ + c1⁴ + c0c1 | c0c1 | 1 | 1 | 0.9998, 0.999998, 1.0000000, 1.0000000 |
| strict absorption | c0⁴ + c1⁴ + c0c1 | c0²c1 | 5/4 | 4·5^{−5/4} = 0.5349922 (w = (1,3)) | 1.0000000 ×4 |
| signed, q > 1 | c0⁴ + c1⁴ | −c0³ + c0²c1² | 3/2 | 4/27 (w = (2,1), R_w changes sign) | 0.99997, 0.9999997, 1.0000000, 1.0000000 |
| signed, q > 1 | c0⁶ + c1⁶ | −c0⁴ + c0³c1² | 4/3 | 27/256 (w = (2,1)) | 0.99998, 0.9999998, 1.0000000, 1.0000000 |
| 3D | c0² + c1² + c2² | c0c1c2 | 3/2 | 3^{−3/2} | 1.0000000 ×4 |
| 3D | c0⁴ + c1⁴ + c2⁴ | c0²c1²c2 − c2⁵ | 5/4 | 0.2032531 (numeric) | 1.0000000 ×4 |
| 10 random 2D, seed 7 | | | 1 to 7/2 | | 9 within 1e-6 at t = 1e-10; rnd2d-7-05 (q = 7/2) 0.957, 0.995, 0.9995, 0.99995 |
| 5 random 3D, seed 8 | | | 13/12 to 43/12 | | 4 equal to 1 at all t; rnd3d-8-04 (q = 11/4) 0.963, 0.988, 0.996, 0.9988 |

Every ratio tends to 1; the two slow ones move monotonically. **24 of 24 agree.** (One 3D case first
read 0.14 at t = 1e-8: a grid too coarse for the constrained search. A finer grid gives the numbers above.)

**(b) Threshold and onset at q = 1 (checked numerically, 8 cases).** Direct maximization of the
original sR − D on [0, L]^n (L = 0.5) at s = s*(1 − 10⁻³) and at s = s* + ε, ε = 10⁻² … 10⁻⁶. No
D* is used on the direct side.

| Case | D | R | s* | D* | Type | Δ(s*(1−10⁻³)) | Prediction | Δ / prediction at ε = 1e-2 … 1e-6 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| loss-absorption | c0⁴ + c1⁴ + c0c1 | c0c1 | 1 | c0⁴ + c1⁴ | sub-critical | 0 | ε²/8 (Prop K on D*) | 1.000000 ×5 (exact identity §3) |
| sub-critical | c0² + c1² | c0² − c0³ | 1 | c1² + c0³ | sub-critical | 0 | 4ε³/27 | 0.980296, 0.998003, 0.9998, 0.99998, 0.999998 (= (1+ε)⁻², exact) |
| boundary-sup-3d | c0² + c1² + c2² | c0c1 + c2² − c2³ | 1 | c0² − c0c1 + c1² + c2³ | sub-critical | 0 | 4ε³/27 | same as above |
| absorbed-3d | c0⁴ + c1⁴ + c2⁴ + c0c1c2 | c0c1c2 | 1 | c0⁴ + c1⁴ + c2⁴ | sub-critical | 0 | ε⁴/256 | 1.000000 ×5 |
| interior-sup | c0² + c1² + c0⁴ | 2c0c1 | 1 | (c0 − c1)² + c0⁴ | sub-critical, (D*, R) fails (N1) | 0 | ε² (zero-set restriction c0 = c1) | 1.010025, 1.001, 1.0001, 1.00001, 1.000001 (= (1+ε/2)², exact) |
| critical-layer preset | c0² + c1² | c0² | 1 | c1² | flat (D* = 0 on the c0 axis) | 0 | Δ/ε → max over the axis of R = L² = 0.25 | Δ/ε = 0.25 ×5; slope 1.0000 |
| tilted-q1 | c0² + c1⁴ + c0c1 | c0c1 − c1³ + c0² | 1 | c1³ + c1⁴ | flat | 0 | Δ/ε → 0.25 | 0.2633, 0.2543, 0.2514, 0.2504, 0.2501 |
| super-critical | c0² + c1² | c0² + c0³ | 1 | c1² − c0³ | super-critical | 0.1246 > 0 | threshold below s*, set by the box | Δ/ε grows like 1/ε (Δ is already positive at s*) |

Every row behaves as Theorem T says. Two closed forms were checked by hand: sub-critical,
Δ(1 + ε) = 4ε³/(27(1 + ε)²) exactly (c1 = 0, maximize over c0); interior-sup,
Δ(1 + ε) = (2ε + ε²)²/4 exactly (put c1 = c0 + δ, maximize over δ, then over c0²).

**The pyramid-apex preset (proved, exact).** P = {0 ≤ x0, x1 ≤ 1, 0 ≤ x2 ≤ min(x0, x1, 1−x0, 1−x1)},
F = x2, G = x0, apex v = (1/2, 1/2, 1/2), four active facets. D = 1/2 − x2 and R = x0 − 1/2 are
linear, sR − D is linear, and its maximum over P is at a vertex: 0 at the apex, (s − 1)/2 at
(1, 0, 0) and (1, 1, 0), −(s + 1)/2 at the other two. So **Δ(s) = max(0, (s − 1)/2) for every
s ≥ 0**: q = 1, B = 1 (the ratio R/D = 1 on the facet through the two winning base corners),
s* = 1, and D* = 1 − x0 − x2 vanishes on that whole facet, so the onset is the flat type of
Theorem T(3), linear and set by the size of P. Per piece, every cover of §1 reads q_all = 1, B = 1
on the pieces containing that facet. The calculator refuses this preset ("outside the law").

Direct check of the preset ([`outputs/pyramid_apex_preset.txt`](../experiments/propk_extensions_numeric/outputs/pyramid_apex_preset.txt)): Δ = 0 at s = 0.5 and 0.999, and
Δ = 0.0005, 0.005, 0.05, 0.5 at s = 1.001, 1.01, 1.1, 2, equal to (s − 1)/2 to 15 digits; the maximizer
is the base corner. All four covers read q = 1, B = 1, with B = 1 on 2, 2, 3 and 4 pieces.

---

## 3. Absorption (Lemma A)

[Lemma A](FORMAL_LOSS_ABSORPTION.md): D has nonnegative coefficients and every positive
monomial of R is divisible by a positive monomial of D; then Δ = 0 for s ≤ s0 = min_β d_β/T_β.

**Proposition A1 (proved).** Under Lemma A's conditions, every qualifying weight has r(w) ≥ 1, so
q_all ≥ 1. Equality r(w) = 1 at a qualifying weight forces a monomial c^α that lies in both R (with a
positive coefficient) and D_w.

*Proof.* R_w > 0 somewhere needs a positive monomial c^α in R_w, so ord_w R = ⟨w, α⟩. Some D
monomial c^β divides it, so ⟨w, α⟩ ≥ ⟨w, β⟩ ≥ ord_w D, with equality in the first step only if
α = β (w is positive) and in the second only if c^β is in D_w. ∎

**Proposition A2 (proved): strict absorption.** If no positive monomial of R is a monomial of D,
then q_all > 1. Under (N1) and (N2'), ρ ~ B t^{q_all} by Prop K1, and the local threshold is
infinite: 1/sup_U(R/D) → ∞ as U shrinks. The next order is a ρ law of Prop K's shape with an
exponent above 1; it never appears in Δ at small s.

**Proposition A3 (proved): shared absorption.** If q_all = 1, then

- B ≤ max over shared monomials α of r_α/d_α (R_w's positive part is a sum of shared monomials of
  D_w, and D_w has nonnegative coefficients), with equality when α is a vertex of N(D) whose normal
  cone contains a weight at which no negative monomial of R lies at or below α's level;
- s* = 1/B ≥ s0, because Lemma A gives R ≤ D/s0 near v, so ρ(t) ≤ t/s0. Strict inequality happens
  (A2 and two random cases below);
- the next order is Theorem T: the response turns on at s* with the law of the renormalised pair
  (D − s*R, R), or linearly, or at a box-dependent threshold, by the four cases.

**The loss-absorption preset, exactly.** F = −(x0⁴ + x1⁴ + x0x1), G = x0x1 on [0, 1]²:
sR − D = (s − 1)x0x1 − x0⁴ − x1⁴. For s ≤ 1 this is ≤ 0. For s > 1, x0⁴ + x1⁴ ≥ 2(x0x1)², with
equality at x0 = x1, so the maximum is max_u ((s − 1)u − 2u²) = (s − 1)²/8 at u = x0x1 = (s − 1)/4,
inside the square while s ≤ 5. So **Δ(s) = max(0, s − 1)²/8 for 0 < s ≤ 5** (proved), and Prop K on
(D*, R) = (x0⁴ + x1⁴, x0x1) gives the same C′ = 1/8, γ′ = 2.

### 3.1 Checks ([`part3_absorption.py`](../experiments/propk_extensions_numeric/part3_absorption.py), [`outputs/part3.txt`](../experiments/propk_extensions_numeric/outputs/part3.txt))

Each case: Lemma A's best s0 (over every assignment of positive R monomials to dividing D
monomials), q_all, B and s* = 1/B from Prop K1, the box threshold 1/sup R/D on [0, L]² found by
direct search for L = 0.5, 0.1, 0.01, and either the onset ratio Δ(s* + ε)/(C′ε^{γ′}) with ε = 1e-2 …
1e-6 on [0, 0.1]^n, or the ρ ratio at t = 1e-4 … 1e-10.

| Case | D | R | s0 | q_all | s* | Box threshold (L = .5, .1, .01) | Next order |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| A1 loss-absorption preset | c0⁴ + c1⁴ + c0c1 | c0c1 | 1 | 1 | 1 | 1, 1, 1 | γ′ = 2, C′ = 1/8: 1.000000 ×5 |
| A2 | same | c0c1 + c0²c1 | 1/2 | 1 | 1 | 0.888, 0.925, 0.990 | super-critical: threshold set by the box, rising to s* |
| A3 | same | c0c1 − c0²c1 | 1 | 1 | 1 | 1, 1, 1 | γ′ = 8/3, C′ = 3·2^{2/3}/64 = 0.0744094: 0.985, 0.9986, 0.99986, 0.999986, 0.999999 |
| A4 (3D) | c0⁴ + c1⁴ + c2⁴ + c0c1c2 | c0c1c2 | 1 | 1 | 1 | 1, 1, 1 | γ′ = 4, C′ = 1/256: 1.000000 ×5 |
| A5 strict | c0⁴ + c1⁴ + c0c1 | c0²c1 | 1 | 5/4 | ∞ | 2.88, 10.2, 100.0 | ρ ~ 4·5^{−5/4} t^{5/4}: 1.0000000 ×4 |
| A6 strict, signed | same | c0c1² + c0²c1³ − c0³ | 1/2 | 5/4 | ∞ | 3.47, 10.9, 100.4 | ρ law: 0.99976, 0.9999976, 1.0000000, 1.0000000 |
| A7 | c0⁴ + c1⁴ + 2c0c1 | c0c1 − c1³ | 2 | 1 | 2 | 2, 2, 2 | γ′ = 12/5, C′ = 0.0432545: 0.9935, 0.99919, 0.99990, 0.999986, 0.999998 |
| A8 two shared | c0⁶ + c1⁶ + c0²c1 + c0c1³ | c0²c1 + 2c0c1³ − c0³c1² | 1/2 | 1 | 1/2 | 0.5, 0.5, 0.5 | γ′ = 12, C′ = 4.28669: 1.129, 1.012, 1.0012, 1.00012, 1.000012 |
| 12 random (seed 31) | | | | 11 at 1, 1 at 4/3 | | | 9 sub-critical onset laws, all → 1 (γ′ = 2, 3, 4, 6 ×3, 12, 12/7); 2 super-critical; 1 strict ρ law |

Summary over the 20 cases:

- **q_all ≥ 1 in 20 of 20** (Prop A1). Strict absorption (3 cases) always gave q_all > 1 and a box
  threshold growing like 1/L (2.9, 10, 100), so no local edge.
- **Shared absorption (17 cases): q_all = 1 in 17 of 17**, and s* ≥ s0 every time. s0 = s* in 13
  cases. s0 < s* in 4: A2 (1/2 vs 1), rndA-31-01 (2 vs 4), rndA-31-02 (1/3 vs 1), rndA-31-04 (1/6 vs
  1/4). In the first three the case is super-critical (the box threshold sits between s0 and s* and
  climbs to s* as the box shrinks); in rndA-31-04 the box threshold is exactly s* = 1/4, so Lemma A
  is off by a factor 2/3 there.
- **Onset law: 14 of 14 sub-critical cases** follow Prop K on (D − s*R, R), with γ′ from 2 to 12.
  The slowest approaches (rndA-31-04: 1.096, 1.041, 1.019, 1.0086, 1.0040; rndA-31-11: 0.636 at
  ε = 1e-2 and 0.9990 at 1e-6) move monotonically toward 1.

---

## 4. What this says about the larger picture

- **The recursion is real at q = 1.** Theorem T makes the same move as the recursive law of PR 69:
  when the face law stops, change the pair and apply the law again. Here the new pair is D − s*R.
  The `interior-sup` case needs two moves in a row (renormalise, then restrict to a zero set). PR 69
  shows that restriction alone can be wrong where (N2) fails, so that second move stays a conjecture
  here even though it is exact in this case.
- **A finite list of onset types.** At the edge of the zero-response layer the response turns on in
  one of four ways (power law with Prop K's constant, linear and box-set, box-set threshold, or a
  zero-set law), and Newton data of D* tell the first three apart in every case run here.
- **Lemma A is conservative.** Its s0 equals the local threshold s* in 13 of the 17 shared cases
  run here and is strictly smaller in 4 (1/2 vs 1, 2 vs 4, 1/3 vs 1, 1/6 vs 1/4).
- **Covers matter for decidability, not for the answer.** `diag02` decides E3 and N1, the star
  decides E1–E4, N3 and every random square case, only `star8` decides N2, and only `axis8` decides
  the six kite cases. Whenever two covers decided, they gave the same q and B. The rule of thumb in
  §1.2 (a ray on every zero direction of D's lowest part, a wall through every channel of R) chose a
  deciding cover in 21 of 21 cases.

## 5. Open

- A finite procedure that picks a deciding cover in 3D (or proves none exists). Partly answered in [Choosing a cover](RESEARCH_COVER_RULE.md): necessary conditions, refinement, and pairs where none exists.
- The zero-set step for the renormalised pair (one exact case, plus X1).
- Exact 3D constants in general: `exact3d.py` gives them for the five face pairs of §6; a general
  procedure for larger face parts is not written.
- Whether the sign of ρ(t) − Bt near 0 (sub- or super-critical) can be read from Newton data
  without solving the renormalised pair. PR 49's second-order term is the natural tool.
- Independent review of every proof here.

## 6. What the calculator confirms, and what only the added tests check

Two CI jobs check this note, and each fails the run on any disagreement.

- [`tests/test_propk_extensions.py`](../tests/test_propk_extensions.py): 61 tests, standard library
  only, about three minutes, in the existing `suite` job.
- [`tests_numeric/test_propk_extensions_numeric.py`](../tests_numeric/test_propk_extensions_numeric.py):
  49 tests in the new `numeric` job ([`numeric.yml`](../.github/workflows/numeric.yml)), which
  installs pinned numpy, scipy, sympy and mpmath. About 3½ minutes on four cores; the 3D cover
  cases take most of it.

| Result | The calculator's own code confirms | Only the added code checks (standard library) | Numeric job |
| :--- | :--- | :--- | :--- |
| Prop K-D (§1) | Theorem 3 and Proposition K on every piece of every cover, after the exact chart expansion in [`propk_extensions.py`](../experiments/propk_extensions.py); E1–E4, N1–N3 and K1 come out at the exact constants to 1e-9 | The rule q = min, B = max over pieces (the calculator refuses a non-simple vertex); that a sum would be wrong | **The cover rule**: under the rule's cover (`star8` on the square, `axis8` on the kite), the note's numeric Newton code decides every piece of K2 and of the 12 seeded random cones, and Prop K-D's constant matches direct maximization over the pyramid at s = 1e-8 to 1e-4 (zero responses: Δ = 0 at 1e-6 and 1e-8) |
| Prop K0 (arc formula) | — | — | proof only |
| Prop K1 (§2.1) | q_all from Theorem 3 ("zero" with its exact q_all ≥ 1); B from propk's own sup routines at r(w) = q_all, exact where it is rational | ρ against a small theory-free search, 7 cases, to 1e-3 at t = 1e-6 and 1e-8; PR 48 (S5) exactly | **The 15 seeded random cases** (2D and 3D): direct ρ at t = 1e-10 to 2e-3, and the calculator's q_all and B wherever its exact Theorem 3 decides the pair |
| Theorem T (§2.2) | s* = 1/B exactly; Proposition K on (D − s*R, R): 1/8, 4/27, C′³ = 27/65536 exact, A7 and A8 to 1e-9, 3D absorbed 1/256 to 1e-9; the calculator abstains ("base") on interior-sup; it decides boundary-sup-3d since the 3D sign test settles mixed-sign segment parts ([Choosing a cover](RESEARCH_COVER_RULE.md) §3) | Δ(s*(1 − 10⁻³)) = 0 and Δ(s* + 10⁻³) against the predicted law to 2%, by direct search; the exact identities for sub-critical and interior-sup | **Flat onsets** (critical-layer, tilted-q1): Δ = 0 below s*, and Δ(s* + 10⁻⁶)/10⁻⁶ = L² to 1e-3. **Super-critical**: the box threshold is 1/(1 + L) to 1e-9 for L = 0.5, 0.1, 0.01, and Δ(s*(1 − 10⁻³)) > 0 |
| Absorption (§3) | q_all ≥ 1 by Theorem 3 in all 8 named cases, q_all > 1 for strict absorption, s* exact | Lemma A's best s0 and s0 ≤ s* | **The 12 seeded random cases and A2**: each is classified from D*'s Newton data alone (a face part of D* negative somewhere means super-critical), then checked: sub-critical cases have box threshold s* and the onset law to 1e-2 at ε = 1e-6; super-critical ones have s0 ≤ threshold(0.1) ≤ threshold(0.01) < s*; strict ones follow the ρ law and their threshold at least doubles from L = 0.1 to 0.01 |
| Exact 3D constants | The calculator's numeric 3D sup equals the exact value to 1e-9 on all five | — | **Exact by sympy** (Gröbner eliminants, exact root isolation, monomial directions to the boundary; [`exact3d.py`](../experiments/propk_extensions_numeric/exact3d.py)): the 3D signed channel B³ = 1/256, C = 1/1728; absorbed-3d's D*, B⁴ = 1/27, C′ = 1/256; boundary-sup-3d's D*, B = 1, C′ = 4/27; at q = 3/2, B² = 1/27; and the new constant **B⁴ = 16/9375** at q = 5/4 (D = c0⁴ + c1⁴ + c2⁴, R = c0²c1²c2 − c2⁵), each to 50 digits |
| Pyramid-apex preset | The calculator refuses it (asserted) | Δ(s) = max(0, (s − 1)/2) exactly, from the five vertices of P | — |
| Loss-absorption preset | The calculator proves Δ = 0 for small s and gives no exponent (asserted) | Δ(s) = max(0, s − 1)²/8 exactly, by the certificate (s−1)²/8 − (sR − D) = (x0² − x1²)² + 2(x0x1 − (s−1)/4)² | — |

**Still outside CI.** The diagonal and PR 47 star covers on the random cones (each cover adds
about a minute a case; the job checks only the cover the rule picks), the cases already exact in
the standard-library tests, and the slow approaches at s below 10⁻¹⁰. The direct searches are
floating point: they are deterministic for the pinned versions and fixed seeds, but their
comparisons carry the tolerances above, so a change of numpy or scipy version could move a last
digit. None of the checks rests on a random draw at run time.

## Files

- [`experiments/propk_extensions.py`](../experiments/propk_extensions.py): exact charts of cover
  pieces, B at any q_all through propk, D*, Lemma A's s0, the closed forms with their
  certificates, and a small theory-free maximizer. Standard library only.
  `python experiments/propk_extensions.py` prints a summary.
- [`tests/test_propk_extensions.py`](../tests/test_propk_extensions.py): the CI checks of §6.
- [`experiments/propk_extensions_numeric/`](../experiments/propk_extensions_numeric/): the
  numerical runs behind §1.2, §2.3 and §3.1 (`newtonk.py`, `direct.py`, `part1_nonsimple.py`,
  `part2_qge1.py`, `part3_absorption.py`, and `exact3d.py` for the exact 3D sups) and their
  outputs. Needs numpy, scipy, sympy, mpmath; run in CI by
  [`tests_numeric/test_propk_extensions_numeric.py`](../tests_numeric/test_propk_extensions_numeric.py).
