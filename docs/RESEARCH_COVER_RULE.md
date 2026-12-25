# Choosing a cover at a non-simple vertex in 3D, and the kite case K2

25 December 2026. Written on top of [Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md)
(PR 70, head `d23a329`). The calculator changes are in
[`feasible_germ_check.py`](../experiments/feasible_germ_check.py), its browser port and
[`propk_extensions.py`](../experiments/propk_extensions.py); the exact checks are in
[`experiments/cover_rule_numeric/`](../experiments/cover_rule_numeric/) and
[`tests_numeric/test_cover_rule_numeric.py`](../tests_numeric/test_cover_rule_numeric.py).
**Nobody else has reviewed the proofs here** (Lemma R, Lemma F, Theorem S, Proposition K2, the two
counterexamples, and §6's Theorem S_R and Theorem E).

Labels: **proved** (proof here, not yet read by anyone else), **checked** (exact computation or direct
maximization in code that does not use the claim), **refuted**, **open**.

## 0. The answer in one screen

| Question | Answer | Status |
| :--- | :--- | :--- |
| PR 70's rule as written ("a ray on every direction where D's lowest part vanishes, a wall through every curved channel of R") | **Not sufficient.** E4 under `diag02` meets both clauses and still fails: R's channel has its tangent (the axis) inside a wall instead of on a ray. Also not always satisfiable: two pairs below have **no** deciding straight cover at all. | **refuted** (E4/diag02 checked exactly; CE1, CE2 proved) |
| What every deciding cover must do | Lemma F: on every piece and every wall, D's lowest form has no zero inside, and R's lowest form has none when its ratio is below min(q, 1). Applied on walls this gives the corrected rule: rays on isolated zero directions of D's lowest form, walls on its planar zero sets, then inside those walls rays on the zeros of the next form of D, and rays on the tangents of R's channels. | **proved** (necessity) |
| Is that enough? | Not in general (CE2 passes it and fails). On the 21 cases it is exact: of 384 pieces, it never rejects a decided piece and it explains all 105 failing pieces. | **checked** (384 of 384) |
| A cover that is guaranteed to work for D | If D is a sum of positive multiples of powers of linear forms (every D in the 21 cases is), (N1) holds in a piece iff a linear-algebra test passes (Theorem S), and it always holds when every sign-changing form keeps one sign on the piece. So the cover that refines D's hyperplane arrangement always satisfies (N1). | **proved**; test = exact (N1) on 384 of 384 pieces |
| Refining a deciding cover | (N1) passes to every simplicial subcone, and so does the whole decision when the subcone keeps the same q. | **proved** |
| K2 | **Decided exactly: q = 2/3, B = 1/4, C = 1/432.** Cover-free: R ≤ (1/4 + x3²) D^{2/3} everywhere, so s³/432 − s⁴/20736 ≤ Δ(s) ≤ s³/(432(1 − s)²). With exact signs, `axis8` decides it too, in the exact checks and in the calculator. | **proved**; direct maximum inside the bounds at 6 values of s |
| The calculator's 3D sign test | Patched (Python and browser engine): exact on face parts that lie on a lattice segment, whatever their signs, and on parts that split into positive segments plus positive monomials. It now decides K2 (`axis8`) and boundary-sup-3d (review fix 11). | **checked**: 897 tests pass, browser = Python on 162 pieces |
| R-side version of Theorem S (§6.1) | **Theorem S_R:** with R a sum of products of linear forms, a fan that refines all the forms gives every piece (N1), and a piece fails only at a weight where R's lowest products tie with both signs below the cut. | **proved**; 11 cases checked |
| Finite test for straight covers (§6.2) | **Theorem E:** when D's lowest form vanishes on finitely many rays, a finite valley test at each ray says whether any straight cover has (N1); if none is obstructed, exactly the covers with those rays as rays do. The R side and planar zero sets stay open. | **proved** for (N1); 10 cones checked |
| Polygon face parts in the stdlib test (§6.3) | Decided exactly by a cylindrical decomposition with integer subresultants, in Python and in the browser. | **checked**: 0 wrong of 540 against sympy; browser = Python on 765 |
| A bug found on the way | A piece with no qualifying weight was called "silent" without checking (N2′). PR 70's `piecewise()` does this too. It changes no answer in the PR's cases, but in random case rnd2412-01 it made the `star` cover look decided. | **fixed** here, with a test |

---

## 1. Setting and what a cover rule must guarantee

Setting of PR 70 (Prop K-D): v a vertex of a 3D polytope, C = T_vP its tangent cone, D ≥ 0 and R
analytic near v, v the only zero of D on P near v. A *simplicial cover* is a finite set of simplicial
cones σ = cone(u0, u1, u2) ⊂ C whose union is C. The chart of σ is φ_σ(c) = Σ c_i u_i, c ≥ 0, and
(D_σ, R_σ) = (D∘φ_σ, R∘φ_σ).

A piece is **decided** if it is silent (no qualifying weight, and (N2′)) or satisfies (N1) and (N2) in
its chart. A cover **decides** if all its pieces do. Prop K-D then gives q = min q_k and B = max of
the B_k at that q.

So a cover rule must guarantee, for every piece: (N1) for D_σ, and (N2) (or (N2′)) for R_σ.

Notation: for a face τ of σ with index set I, D|τ is D_σ with the other coordinates set to 0.
For a polynomial f, "the lowest form" is its lowest-degree homogeneous part. Since D ≥ 0 on σ, (N1)
in σ says exactly that every face part D_w (w > 0) is > 0 on the open orthant. Call such a
polynomial **Newton-positive**.

## 2. Results

### 2.1 Refinement (proved)

**Lemma R.** Let σ' ⊂ σ be simplicial cones in C.

1. If (N1) holds in σ, it holds in σ'.
2. If σ is decided with q = q_σ, then q_{σ'} ≥ q_σ (or σ' is silent). If moreover q_{σ'} = q_σ, or
   q_σ ≥ 1, then σ' is decided.
3. Always ρ_{σ'} ≤ ρ_σ.

*Proof.* Write u'_j = Σ_i M_ij u_i with M ≥ 0 invertible, so D_{σ'} = D_σ∘M. Fix w' > 0 and ξ' > 0.
Put w_i = min{w'_j : M_ij > 0} and ξ_i = Σ{M_ij ξ'_j : M_ij > 0, w'_j = w_i} > 0. Then
M(ξ'τ^{w'}) = ξτ^w + (higher powers of τ in each coordinate), so
D_{σ'}(ξ'τ^{w'}) = D_{σ,w}(ξ) τ^o + o(τ^o) with o = ord_w D_σ, and D_{σ,w}(ξ) > 0 by (N1) in σ.
The left side is Σ_k P_k(ξ')τ^k with P_{o'} = D_{σ',w'}, o' = ord_{w'} D_{σ'}. If o' < o, then
P_{o'}(ξ') = 0 for every ξ' > 0, so P_{o'} ≡ 0, impossible. So o' = o and
D_{σ',w'} = D_{σ,w}∘ξ > 0 on the open orthant. This is (1).

For (2), the same expansion for R. If R_{σ,w}∘ξ ≢ 0, then R_{σ',w'} = R_{σ,w}∘ξ and r'(w') = r(w)
(case A). If R_{σ,w}∘ξ ≡ 0, then R_{σ,w} vanishes on the image of ξ, which lies in the open orthant,
so by (N2) in σ, r(w) ≥ cut_σ = min(q_σ, 1); and r'(w') > r(w) (case B). A qualifying w' in case A has
a qualifying w, so r' ≥ q_σ; in case B, r' > cut_σ. So q_{σ'} ≥ q_σ when q_σ ≤ 1, and ≥ 1 otherwise.
(N2) in σ': a weight w' with r'(w') < cut_{σ'} = cut_σ is in case A with r(w) < cut_σ, and
R_{σ,w}∘ξ has no zero because R_{σ,w} has none. (3) is P_{σ'} ⊂ P_σ. ∎

So a deciding cover stays deciding (for (N1) always, for the whole decision on the pieces that carry
the answer) under any refinement. If σ' has a larger q than σ, it may fail (N2) even though σ is
decided; it does not matter for the answer, because ρ_{σ'} ≤ ρ_σ.

### 2.2 Faces: what every deciding cover must do (proved)

**Lemma F.** Let σ be decided, not silent, with q = q_σ and cut = min(q, 1). For every face τ of σ of
dimension 2 or 3, with index set I:

1. (D|τ, R|τ) satisfies (N1) in τ's chart;
2. every face part of R|τ at a weight w_I whose ratio (computed with D|τ) is below cut has no zero
   in the open orthant of c_I.

In particular: (1′) the lowest form of D|τ has no zero in the relative interior of τ; (2′) if R|τ ≢ 0
and its lowest degree e and D|τ's lowest degree d satisfy e/d < cut, the lowest form of R|τ has no
zero there. For a silent piece, (2′) holds with cut = ∞ ((N2′)).

*Proof.* Take w = w_I on I and K on the other coordinates, with K larger than both weighted orders of
D|τ and R|τ at w_I. Every monomial that contains another coordinate has weight ≥ K, so
D_w = (D|τ)_{w_I}, R_w = (R|τ)_{w_I} and r(w) = r_τ(w_I). Now apply (N1) and (N2) at w. ∎

**What this says about rays and walls.** Let Z be the zero set in C of D's lowest form.

- (1′) on 3-cones: Z meets no open piece. On 2-cones: Z meets no open wall unless the wall lies in Z.
  So Z must be a union of rays and walls of the cover. A round piece of Z (CE1) can never be.
- (1′) on a wall W ⊂ Z: D|W has a higher lowest form, and its zero directions inside W must be rays.
  This is K2: Z = the plane x2 = 0, and inside it D = x1⁴ + x3⁶ vanishes to lowest order on the axis,
  so the axis must be a ray. Only `axis8` has it.
- (2′) on a wall W: R's channel (a direction where R's lowest form on W vanishes, at a ratio below
  cut) must be a ray. This is E4: the channel x1 = x2, y = x3²/2 has tangent the axis o; in `diag02`
  the axis lies inside the wall a–c, where D|W = x3⁶ and R|W's lowest form −y² vanishes on o at ratio
  2/6 = 1/3, below the cut (that piece alone has q_all = 2, so its cut is 1). The exact test reports exactly that face (weight (1, 3, 1), r = 1/3).

So the corrected rule is: **make the zero set of D's lowest form a union of rays and walls; inside each
such wall put rays on the zeros of D's next form; and put a ray on the tangent of every channel of R
whose ratio is below min(q, 1)** (on a silent piece, every channel). "A wall through every channel"
is neither needed nor enough by itself.

### 2.3 A guaranteed cover for D (proved)

**Theorem S.** Let D = Σ_j a_j ℓ_j(x)^{k_j} with a_j > 0, ℓ_j linear, and for each j either k_j even
or ℓ_j ≥ 0 on C. In a piece σ put L_j = ℓ_j∘φ_σ and, for a weight w, m_j(w) = min{w_i : L_j has c_i},
(L_j)_w = the part of L_j in the coordinates where w_i = m_j(w), and J(w) = the j minimizing k_j m_j(w).

1. D_{σ,w} = Σ_{j∈J(w)} a_j ((L_j)_w)^{k_j}, and D_{σ,w}(ξ) = 0 at ξ > 0 iff (L_j)_w(ξ) = 0 for every
   j ∈ J(w). So (N1) in σ is a finite linear-algebra test.
2. If every ℓ_j with even k_j keeps one sign on σ, then D_σ has nonnegative coefficients and (N1)
   holds. So **any cover that refines the arrangement {ℓ_j = 0} satisfies (N1) in every piece.**

*Proof.* (1) Each term a_j L_j^{k_j} has w-order k_j m_j(w) and leading part a_j((L_j)_w)^{k_j}. The
leading parts of the terms in J(w) are each ≥ 0 on the open orthant (even power, or a form with
nonnegative coefficients), so their sum is not identically 0 and is the face part of D_σ; it vanishes
exactly where every summand does. (2) ±L_j then has nonnegative coefficients. ∎

A positive definite binary block works the same way: Q(π(x)) with Q positive definite and π a
projection with kernel line K is Newton-positive in σ when K ∩ C is a ray of σ, or when K ∩ σ = {0}
(a form positive on σ ∖ 0 is Newton-positive). This is why the axis ray alone suffices for
x1² + x2² + x3⁴ (E1, E2, K1) without walls on x1 = 0 and x2 = 0.

Every D in the 21 cases has this form (the random ones after completing the square with rational
coefficients). Checked: the test in (1) equals the exact (N1) verdict on all 384 pieces; the 214
pieces that refine the arrangement all satisfy (N1) (212 are decided; the other 2 fail (N2)).

### 2.4 Counterexamples: no straight cover decides (proved)

Both on PR 47's square pyramid, with R = x3. In both, D ≥ x3⁶ with equality along a curve through v
inside the cone, so ρ(t) = t^{1/6} exactly, q = 1/6, B = 1, and
**Δ(s) = max_h (s h − h⁶) = (5/6)(s/6)^{1/5} s** while (s/6)^{1/5} ≤ 1, i.e. γ = 6/5 and
C = (5/6)·6^{−1/5} = 0.594556. Prop K0 (the arc formula) gives the same B.

- **CE1, round zero cone:** D = (x1² + x2² − x3²/4)² + x3⁶. Z is the cone x1² + x2² = x3²/4. Any
  cover has finitely many rays; take a ray of Z that is none of them. In the piece containing it, it
  lies in an open wall or open 3-cone, and D's lowest form restricted there is not identically 0 (no
  plane lies in a round cone). So (1′) fails. *No cover decides.*
- **CE2, curved valley:** D = (x1 − x3²)² + x2² + x3⁶. Z is the axis, so a deciding cover needs it as a
  ray. The valley (h², 0, h) lies in some piece σ with u0 = e3; write e1 = Σ a_i u_i, so its chart
  coordinates are (h + a0h², a1h², a2h²) with a1, a2 ≥ 0, not both 0. If both are positive, the
  monomial arc (τ, a1τ², a2τ²) is x = (τ − a0τ²)e3 + τ²e1, along which D = O(τ⁶), while
  D_σ at w = (1, 2, 2) has order 4 with face part (L1 − c0²)² + L2². So that face part vanishes at
  (1, a1, a2): (N1) fails. If a2 = 0, the same happens on the wall (Lemma F). *No cover decides.*

Checked: CE1 under diag02, diag13, star, star8, a 16-piece star
around the axis and a 48-piece fan: every cover has failing pieces ("base", (N1) fails). Direct
maximum over the pyramid against the exact Δ at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰: ratio 1.0 at all
five. CE2 : in each of the same six covers, the piece that holds the
valley either has the axis inside a wall or face (diag02, diag13: Lemma F (1′) fails), or has the axis
as a ray and the valley's leading coefficients make D's face part vanish exactly (star at w = (2, 2, 1)
inside the piece; star8, star16 and the 48-piece fan on a wall, where the wall's face part vanishes at
an interior point of the wall). Direct maximum : ratio to the exact Δ is 1.0 at
s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰, with the maximizer on the valley x1 = x3². (My sympy test was too
slow to run every CE2 piece in full (the run had not finished after about 40 minutes), so I
stopped that run and kept the targeted check above, which is the step the proof uses.)

So the cover question is a question about **straight resolution**: the zero sets and valleys of D,
and the channels of R, must be straight (unions of rays and planes) for any linear cover to decide.
When they are curved, only a curved chart (or Prop K0 directly) helps.

### 2.5 K2, decided exactly (proved)

K2: kite cone over (2,0), (0,1), (−1,0), (0,−1); D = x1⁴ + x2² + x3⁶, R = −x1² + x1x3² + x2x3³.

**Proposition K2.** R ≤ (1/4 + x3²) D^{2/3} on all of R³. Hence ρ(t) ≤ t^{2/3}/4 + t, and

  s³/432 − s⁴/20736 ≤ Δ(s) ≤ s³ / (432 (1 − s)²)    for small s > 0,

so q = 2/3, B = 1/4, γ = 3, **C = 1/432**, the same as PR 70's numeric answer.

*Proof.* x1x3² − x1² = x3⁴/4 − (x1 − x3²/2)² ≤ x3⁴/4, so R ≤ x3⁴/4 + x2x3³. If x3 = 0, R = −x1² ≤ 0.
Otherwise put λ = x2/x3³: R ≤ x3⁴(1/4 + λx3²) and D ≥ x2² + x3⁶ = x3⁶(1 + λ²), so
D^{2/3} ≥ x3⁴(1 + λ²)^{2/3}. It remains that 1/4 + λy ≤ (1/4 + y)(1 + λ²)^{2/3} for y = x3² ≥ 0:
for λ ≤ 1 the left side is ≤ 1/4 + y; for λ > 1, (1 + λ²)^{2/3} ≥ λ^{4/3} ≥ λ. Then x3² ≤ D^{1/3}
gives R ≤ D^{2/3}/4 + D, so ρ(t) ≤ t^{2/3}/4 + t and
Δ(s) ≤ sup_t (s t^{2/3}/4 − (1 − s)t) = 4(s/4)³/(27(1 − s)²) = s³/(432(1 − s)²).
Lower bound: the arc (h²/2, 0, h) lies in the kite cone for small h (h²/2 ≤ 2h), with R = h⁴/4 and
D = h⁶ + h⁸/16; at h² = s/6, sR − D = s³/432 − s⁴/20736. ∎

The best arc is x1 = x3²/2, x2 = 0: it runs inside the plane x2 = 0 with tangent the axis, which is
why the axis must be a ray and the plane a wall (Lemma F), and why only `axis8` decides.

Checked: each identity by sympy; the inequality on 200,000 random points
(largest R/bound = 0.99999992); the direct maximum over the kite pyramid lies inside the two bounds
at s = 10⁻², 10⁻³, 10⁻⁴, 10⁻⁶, 10⁻⁸, 10⁻¹⁰ (ratios to s³/432: 0.99984, 0.99998, 0.999998,
0.99999998, 1.0, 1.0). With exact signs, `axis8` decides K2 on all 8 pieces (q = 2/3 on 2 pieces,
B = 1/4 each, numeric sup), and the other four covers fail exactly where Lemma F says.

## 3. The exact 3D sign test and the calculator change

**Exact test ([`exactsign.py`](../experiments/cover_rule_numeric/exactsign.py), sympy).** A face part of a 3-variable polynomial at a positive
weight is a monomial, a segment or a polygon. Write its exponents as m0 + k1v1 + k2v2 in a lattice
basis (Hermite normal form); the monomial map sends the open orthant onto (0, ∞)^k, so the signs are
those of a polynomial in 1 or 2 variables on the open quadrant. One variable: exact real roots. Two
variables: a cylindrical decomposition over x (discriminants and resultants of the irreducible
factors), exact rational sample points, exact sign evaluation, plus singular points of each factor for
isolated zeros. Always answers.

**Calculator change (standard library only).**

- `face_signs_3d` decides exactly any part whose exponents lie on one lattice segment (the same
  Sturm computation as in two variables), and any part that splits into segment blocks that are
  positive (or all negative) plus monomials of that sign. Other polygon parts behave as before (§6.3 now decides them).
- The browser engine (`engine.js`) gets the same two steps, so Python and browser stay equal.
- `piecewise()` calls a piece silent only under (N2′).
- Tests: K2 now expects `axis8` to decide; boundary-sup-3d now expects Theorem T(2) with
  C′ = 4/27 instead of "undecided"; new tests for the segment and block cases and for the silent
  fix.

Checked: the full suite passes (897 passed, 1 skipped); the browser engine's `decideTheorem3`
equals Python's `decide` on 162 pieces (all named covers plus the 3D onsets); on the 9 named
cases the calculator's cover verdicts equal the exact test's on all 41 covers (the 43 pieces
it still leaves undecided all fail exactly anyway: 37 (N1), 1 (N2), and 5 silent pieces in covers
that fail elsewhere).

## 4. Checks, all cases

| Run | Result |
| :--- | :--- |
| 21 cases × every cover, exact signs  | Verdicts equal PR 70's numeric ones on 90 of 90 covers (one difference before the silent fix: rnd2412-01 under `star`). Where both decide, same q and B. |
| Theorem S test vs exact (N1), 384 pieces  | 384 of 384 equal |
| Arrangement rule ⇒ (N1) | 214 of 214 pieces |
| Lemma F (lowest forms on piece and walls) | Never violated by a decided piece (279); explains all 105 failing pieces |
| K2 bounds vs direct maximum | inside at 6 of 6 values of s |
| CE1, 6 covers | none decides; direct = exact Δ at 5 of 5 values of s |
| CE2, 6 covers | the valley's piece fails (N1) in every cover, at the face the proof names; direct = exact Δ at 5 of 5 values of s |

## 5. What stays open

§6 takes up the first three items of the first version of this list. What is left:

- **The R side of the finite test.** Theorem E (§6.2) settles (N1) when D's lowest form vanishes on
  finitely many rays. It does not settle (N2): the cut min(q, 1) is computed per piece, so (N2) is not
  monotone under refinement, and a finite list of rays for R is not yet proved enough.
- **Planar zero sets of D's lowest form.** When Z(D_d) contains a planar wedge, the wedge must be a
  wall (Lemma F), and the analysis inside the wall needs a second level (the next form of D along the
  wall). Theorem E does not cover it.
- **Curved valleys and channels** (CE1, CE2): the law is exact here by a one-line bound, but a general
  procedure needs curved charts (the recursive law of PR 69 is the natural tool).
- **Three-variable parts that the calculator still leaves open**: the polygon test of §6.3 abstains
  where a vertical line through a critical point meets three or more roots of g_y counted together
  (k ≥ 3 in §6.3). It never happened on 700 random parts.
- Independent review of Lemma R, Lemma F, Theorem S, Proposition K2, Theorem S_R and Theorem E.

## 6. Three open items, 25 December

Asked: an R-side version of Theorem S, a finite test for whether any straight cover decides, and
polygon-shaped face parts in the standard-library sign test. Nobody else has read the two proofs
below.

### 6.1 Theorem S_R: the R side of Theorem S (proved)

**Theorem S_R.** Let D = Σ_j a_j ℓ_j^{k_j} be as in Theorem S, and R = Σ_i β_i T_i with
T_i = Π_k m_ik^{e_ik}, β_i ≠ 0, m_ik linear. Let σ refine the arrangement of all the ℓ_j and m_ik
(each form keeps one sign on σ). In the chart put M_ik = m_ik∘φ_σ, o_i(w) = Σ_k e_ik·m_ik(w) (with
m(w) as in Theorem S) and s_i = sign(β_i)·Π_k sign(M_ik)^{e_ik}. Call w a **mixed tie** when the i
with o_i(w) minimal (call it o(w)) have both signs s_i.

1. If w is not a mixed tie, R_{σ,w} = Σ_{o_i(w) = o(w)} β_i Π_k ((M_ik)_w)^{e_ik} and it has no zero on
   the open orthant.
2. Hence (N2) can fail in σ only at a mixed tie with o(w)/ord_w D_σ < min(q, 1), and (N2′) only at a
   mixed tie. With Theorem S (2): **on a fan that refines the arrangement of all the forms, every piece
   has (N1), and a piece is decided unless it has a mixed tie below its cut** (any mixed tie, for a
   piece with no qualifying weight).

*Proof.* On σ each ±M_ik has nonnegative coefficients, so s_i T_i∘φ_σ has nonnegative coefficients,
w-order o_i(w) and w-leading part s_i Π_k ±((M_ik)_w)^{e_ik}, again with nonnegative coefficients and
not 0. If all minimizing i have one sign s, the sum of their leading parts is s times a nonzero
polynomial with nonnegative coefficients: it is not cancelled, so it is the face part R_{σ,w}, and it
is > 0 (times s) on the open orthant. For (2): ord_w R_σ ≥ o(w) always, so a weight with ratio
r(w) < cut has o(w)/ord_w D_σ < cut; if it is not a mixed tie, (1) gives no zero. ∎

The result depends on how R is written. R = −(x1 − x2)² + x3³ written in coordinate monomials
(−x1² + 2x1x2 − x2² + x3³) has a coordinate arrangement that does not refine x1 = x2, and its fan
leaves two pieces open; written factored, its arrangement adds the wall x1 = x2 and every piece
decides with q = 1/2.

**Checked** ([`open_items.py`](../experiments/cover_rule_numeric/open_items.py), exact decision on
every piece; the tie test samples w in {1, …, 7}³, so it can only report a tie it found):

| Case | Cone | Pieces | Decides | q | Pieces with a tie found | Undecided without a tie |
| :--- | :--- | ---: | :---: | :---: | ---: | ---: |
| E1 | square | 8 | yes | 1/4 | 0 | 0 |
| E2 | square | 8 | yes | 1/2 | 0 | 0 |
| E3 | square | 2 | yes | 1/2 | 0 | 0 |
| E4 | square | 4 | yes | 2/3 | 0 | 0 |
| N1-tie-edges | square | 8 | yes | 1/2 | 0 | 0 |
| N2-channel-x2 | square | 8 | yes | 2/3 | 0 | 0 |
| N3-unequal | square | 8 | yes | 1/2 | 0 | 0 |
| K1 | kite | 4 | yes | 1/2 | 0 | 0 |
| K2 | kite | 4 | yes | 2/3 | 0 | 0 |
| T-monomials | square | 8 | no: 2 open | 1/2 | 4 | 0 |
| T-factored | square | 8 | yes | 1/2 | 0 | 0 |

Every piece refines every form and has (N1). In T-monomials the two open pieces are exactly the two
that x1 = x2 cuts, and both have a tie; two more pieces have a tie and still decide (a tie is
necessary for a failure, not sufficient). E4's arrangement fan decides, where PR 70's `diag02` did not.

### 6.2 Theorem E: a finite test for (N1) when D's zeros are rays (proved)

Let D_d be D's lowest form and suppose Z(D_d) ∩ C ∖ 0 is finitely many rays θ_1, …, θ_m. For a ray θ,
pick a plane E transverse to it and put F(a, y) = D(aθ + y), y ∈ E. For ρ > 0, F_ρ is the initial
form of F for the weight 1 on a and ρ on y. A direction y ∈ E ∖ 0 **points into C** if aθ + εy ∈ C
for small ε > 0. Say θ has a **valley obstruction** if for some ρ > 1, F_ρ(1, y*) = 0 for some
y* ≠ 0 pointing into C.

**Theorem E.**

1. If some θ_i has a valley obstruction, no simplicial cover has (N1) in every piece.
2. Otherwise a simplicial cover has (N1) in every piece if and only if every θ_i is a ray of every
   piece that contains it.
3. The test is finite: F_ρ changes only at the slopes of the Newton polygon of F in
   (degree in a, degree in y), so it is a finite list of sign tests in two variables (one per edge
   with slope ρ > 1, one per vertex in between).

*Proof.* Let h = D_d∘φ_σ, of degree d, and let I be the set of indices i where w_i is smallest.
Every monomial of D_σ has w-order ≥ (its degree)·min w ≥ d·min w, with equality only for degree-d
monomials supported in I.

(i) If I contains an index i with u_i ∉ Z, then h(u_i) > 0 gives the monomial c_i^d, so the face part
is h restricted to the face cone(u_I), and it is > 0 on its open orthant unless that open face meets
Z. If every θ_i is a ray of every piece containing it, no open face of dimension ≥ 1 meets Z, so this
face part has no zero. If some θ_i lies in an open wall or open piece, Lemma F (1′) already fails.

(ii) The only other case is I = {0} with u0 = θ a zero ray: w0 < w1, w2. Write u_i = α_iθ + v_i with
v_i ∈ E. Then φ_σ(c) = (c0 + α1c1 + α2c2)θ + c1v1 + c2v2, and the substitution c0 ↦ c0 + α1c1 + α2c2
only adds terms of higher w-weight to c0, so D_σ has the same w-face part as
G(b) = F(b0, b1v1 + b2v2). Suppose that face part f vanishes at b > 0. Put q = min(w1, w2),
ρ = q/w0 > 1 and y0 = Σ_{w_i = q} b_i v_i ≠ 0, which points into C. Along b(t) = (b_i t^{w_i}),
G(b(t)) = o(t^N) with N = ord_w G, while F(b0t^{w0}, y(t)) = t^M (F_ρ(b0, y0) + o(1)) with
M = the (w0, q)-order of F ≤ N. If F_ρ(b0, y0) ≠ 0 the order of G(b(t)) would be M ≤ N, a
contradiction; so F_ρ(b0, y0) = 0, and by quasi-homogeneity F_ρ(1, y0/b0^ρ) = 0: a valley
obstruction. Conversely, given an obstruction (ρ = q/p, y*), the ray of directions of y* lies in the
closed sector of some piece around θ; if y* = b1v1 + b2v2 with b1, b2 > 0, the weight (p, q, q) gives
face part F_ρ(b0, b1v1 + b2v2), which vanishes at (1, b1, b2); if y* lies on the edge through v1, the
weight (p, q, Q) with Q large gives the wall's face part, which vanishes at (1, b1, any b2). Either
way (N1) fails. Parts (1) and (2) follow, and (3) because F_ρ is constant in ρ between the Newton
polygon's slopes. ∎

So for D with isolated zero rays, "which rays to put in the cover" is now complete: the rays of Z,
and nothing else is needed for (N1), unless a valley obstruction makes every straight cover fail.

**Checked** ([`open_items.py`](../experiments/cover_rule_numeric/open_items.py) and
[`propv.py`](../experiments/cover_rule_numeric/propv.py); θ = e3; each random fan has two lines
through the axis and up to three other lines; exact (N1) per piece):

| Case | D | Valley test | Random fans with θ a ray: (N1) | Diagonal fan (θ on a wall) |
| :--- | :--- | :--- | :--- | :--- |
| E1 | x1² + x2² + x3⁴ | none | all pieces, 4 of 4 fans | fails |
| K1 (kite) | x1² + x2² + x3⁴ | none | all pieces, 4 of 4 fans | fails |
| rnd-05 (kite) | 2x1² + x1x2/2 + x2² + x3⁶ | none | all pieces, 4 of 4 fans | fails |
| V5 | (x1 − x3²)² + x2² + x3⁴ | none | all pieces, 4 of 4 fans | fails |
| V7 | (x1 − x3³)² + x2² + x3⁶ | none | all pieces, 4 of 4 fans | fails |
| V3 (half cone x1 ≤ 0) | (x1 − x3²)² + x2² + x3⁶ | none: the valley points out of C | all pieces, 4 of 4 fans | fails |
| CE2 | (x1 − x3²)² + x2² + x3⁶ | ρ = 2, y* = (1, 0) | a failing piece in 6 of 6 fans | fails |
| V2 | (x1 + x3²)² + x2² + x3⁶ | ρ = 2, y* = (−1, 0) | a failing piece in 6 of 6 fans | fails |
| V4 | (x1 − x3²)² + (x2 − x3²)² + x3⁸ | ρ = 2, y* = (1, 1) | a failing piece in 4 of 4 fans | fails |
| V6 | (x1 − x3³)² + x2² + x3⁸ | ρ = 3, y* = (1, 0) | a failing piece in 4 of 4 fans | fails |

The prediction matches on every fan. V3 is the same D as CE2 on half the square: the valley
x1 = x3² leaves the cone, and every fan with the axis as a ray satisfies (N1).

### 6.3 Polygon face parts in the standard-library sign test (checked)

`face_signs_3d` (Python) and `faceSigns3` (browser) now decide face parts whose exponents span a
polygon, with standard-library integer arithmetic only:

1. A lattice basis of the exponent differences (Hermite normal form, then Lagrange–Gauss reduction,
   which keeps the degrees small), so that the part is m0·g(x, y) with g a polynomial on the open
   quadrant.
2. A cylindrical decomposition over x: critical values are the positive roots of
   lc_y(g)·g(x, 0)·psc_k(x), where psc_k is the first nonzero principal subresultant coefficient of
   (g, g_y), computed by evaluation at integers (Bareiss determinants) and interpolation. Between
   critical values, an exact rational sample and Sturm counts on the vertical line give the signs
   and zeros.
3. At a critical value, a multiple root of g on the line comes from the subresultant of order 1 (a
   sign test) or of order 2 (a discriminant); anything else abstains (returns None). A g that is not
   squarefree is replaced by its primitive pseudo-quotient by S_k; content in x gives zero lines.
   If the test abstains, it tries again with x and y exchanged.

Sturm chains use primitive integer pseudo-remainders, and signs at n/d are signs of d^deg·p(n/d), so
no fraction is ever reduced inside a chain.

**Checked:**

| Run | Result |
| :--- | :--- |
| Unit tests: a² + b² = abc, 3(ab + bc + ca) − a² − b² − c², (a − c)² + (b − c)² and its square and negative, a positive definite case and its negative, (a − b)² + a²c² | all exact (`test_face_signs_in_three_variables_are_exact_on_polygons`) |
| Browser vs Python, 5 fixed + 60 random parts (seed 7) | equal on 65 of 65, 0 undecided (`test_browser_face_signs_match_python_on_polygon_parts`; fails on PR 75, which has no polygon step and no `faceSigns3` export) |
| Browser vs Python, 400 random parts (seed 5) | equal on 400 of 400, about 1.5 s each side |
| Python and browser vs sympy's exact test, 300 random parts (seed 21, exponents up to degree 14) | 300 of 300 equal, 0 wrong, 0 undecided |
| Python vs sympy in `tests_numeric`, 120 parts at seeds 3 and 11 | 240 of 240 equal, 0 undecided |

The integer arithmetic made the Python test about 100 times faster on the seed-5 set (188 s to 1.6 s)
and the browser about the same.

## Files

- [`experiments/cover_rule_numeric/exactsign.py`](../experiments/cover_rule_numeric/exactsign.py): exact signs of face parts (segments and polygons).
- [`experiments/cover_rule_numeric/exactdecide.py`](../experiments/cover_rule_numeric/exactdecide.py): Theorem 3 with exact signs, same weights as the calculator, (N2′) for silent pieces.
- [`experiments/cover_rule_numeric/criteria.py`](../experiments/cover_rule_numeric/criteria.py): Theorem S's test, the arrangement rule, Lemma F per piece.
- [`experiments/cover_rule_numeric/open_items.py`](../experiments/cover_rule_numeric/open_items.py), [`arrfan.py`](../experiments/cover_rule_numeric/arrfan.py), [`propv.py`](../experiments/cover_rule_numeric/propv.py): §6's arrangement fans, tie test, valley test and random fans.
- [`tests_numeric/test_cover_rule_open_items_numeric.py`](../tests_numeric/test_cover_rule_open_items_numeric.py): §6's checks that run in CI (polygon test vs sympy, Theorem S_R on the 11 cases, Theorem E on E1, V5, V3, CE2, V2).
- [`tests_numeric/test_cover_rule_numeric.py`](../tests_numeric/test_cover_rule_numeric.py): the checks of §§2–4 that run in CI (six cases cover by cover, E4 under diag02, K2's certificate and bounds, CE1, CE2). The full 21-case, 384-piece run and its raw outputs were made with the same code outside the repository; the table in §4 reports them.
