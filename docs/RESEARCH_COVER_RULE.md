# Choosing a cover at a non-simple vertex in 3D, and the kite case K2

25 December 2026. Written on top of [Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md)
(PR 70, head `d23a329`). The calculator changes are in
[`feasible_germ_check.py`](../experiments/feasible_germ_check.py), its browser port and
[`propk_extensions.py`](../experiments/propk_extensions.py); the exact checks are in
[`experiments/cover_rule_numeric/`](../experiments/cover_rule_numeric/) and
[`tests_numeric/test_cover_rule_numeric.py`](../tests_numeric/test_cover_rule_numeric.py).
**Nobody else has reviewed the proofs here** (Lemma R, Lemma F, Theorem S, Proposition K2, the two
counterexamples, §6's Theorem S_R and Theorem E, and §7's results).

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
| Per-piece (N2) under refinement (§7.1–7.2) | **Not monotone** (M1), but one cut min(q̂, 1) for the whole cover (Proposition G) gives the same exponent and constant, is implied by every per-piece decision, and passes to every refinement (Lemma R_G). | **refuted** / **proved**; calculator `global_cut` |
| R side of the finite test (§7.3) | **Theorem E_R:** at the special rays, the R initial forms H_ρ below the cut decide (G); a curved R valley (RV0) blocks every straight cover though Δ ~ (5⁵/6⁶)s⁶. | **proved** (nondegenerate case); 3 cases checked |
| Theorem E part 1 (§7.4) | **Wrong** for degenerate valleys (DG1); corrected as Theorem E′ (degenerate directions must be walls, plus a canonical test). | **refuted** / **proved** |
| Planar zero sets (§7.5) | **Theorem P:** a transverse edge-polynomial test on each wall face plus Theorem E′ at the rays. CE3 (plane zero set, tangent valley) has no (N1) cover. | **proved**; K2, P2, CE3 checked |
| Degenerate R valleys (§8.1) | **Theorem E′_R:** each degenerate R-valley direction must be a wall, then an R canonical test decides (DR1). | **proved**; DR1 checked |
| Several zero wedges (§8.2) | Theorem P holds as stated; crossing lines are forced rays (SW1). | **proved**; SW1 checked |
| Planar zero set of R's lowest form (§8.3) | **Theorem P_R:** an R edge-polynomial test on the walls; PR2 (tangent R valley) has an arc, so no straight cover works. | **proved**; PR1, PR2 checked |
| Curved charts (§8.4) | **Proposition CC:** a shear plus a sandwich of cones decides CE2, CE3, RV0 and PR2; refuted for curved zero cones (CE1) for every diffeomorphic chart. | **proved** / **refuted** |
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
2. Let σ be decided with q = q_σ. If q_σ ≤ 1, then q_{σ'} ≥ q_σ (or σ' has no qualifying weight),
   and σ' is decided when q_{σ'} = q_σ. If q_σ > 1, then q_{σ'} > 1 (or no weight qualifies), and σ'
   has (N1) and no zero of R below 1, which is all Proposition G (§7.2) needs; σ' need not be decided
   piece by piece. *(Corrected 26 December after review: the first version claimed q_{σ'} ≥ q_σ and
   "σ' is decided" also for q_σ ≥ 1. Counterexamples LR1 and LR2 in
   [the review](REVIEW_COVER_RULE.md).)*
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
a qualifying w, so r' ≥ q_σ; in case B, r' > cut_σ. So q_{σ'} ≥ q_σ when q_σ ≤ 1, and q_{σ'} > 1 otherwise
(not ≥ q_σ: in LR1 it drops from 2 to 5/4).
No zero below the cut in σ': a weight w' with r'(w') < cut_σ is in case A with r(w) < cut_σ, and
R_{σ,w}∘ξ has no zero because R_{σ,w} has none. When q_{σ'} = q_σ ≤ 1, or both exceed 1, cut_{σ'} = cut_σ and
this is (N2) in σ'. A σ' with no qualifying weight would need (N2′), which this does not give (LR2).
(3) is P_{σ'} ⊂ P_σ. ∎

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
C = (5/6)·6^{−1/5} = 0.582356 *(corrected after review; first written 0.594556)*. Prop K0 (the arc formula) gives the same B.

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

§6–§8 take up the items of earlier versions of this list. What is left:

- **Singular charts.** Proposition CC (§8.4) handles valleys that a shear tangent to the identity
  straightens, but no diffeomorphic chart straightens a curved zero cone of D's lowest form (CE1).
- **Second-level degeneracy.** Theorems E′, E′_R, P and P_R each test one level below a wall; a
  canonical form that is itself degenerate on a further line is not treated.
- **Three-variable parts that the calculator still leaves open**: the polygon test of §6.3 abstains
  where a vertical line through a critical point meets three or more roots of g_y counted together
  (k ≥ 3 in §6.3). It never happened on 700 random parts.
- Independent review of §8 (Theorems E′_R and P_R, the several-wedge case of Theorem P, and
  Proposition CC). §1–§7 were reviewed in [REVIEW_COVER_RULE.md](REVIEW_COVER_RULE.md).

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

**Theorem E.** *(Part 1 as first stated here is wrong when the zero y\* is degenerate; §7.4 gives
the corrected Theorem E′ and the counterexample DG1. Part 2 stands.)*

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
The same holds when |I| ≥ 2 and every u_i with i ∈ I is a zero ray: the open face cone(u_I) then contains
no zero ray, so h restricted to that face is not identically 0, is the face part, and is > 0 on its open
orthant. *(This case was missing from the first version; added after review.)*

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

## 7. The R side and planar zero sets, 26 December

Asked next: the (N2) side of Theorem E, where each piece sets its own cut, and Theorem E when D's
lowest form vanishes on more than finitely many rays. Nobody else has read the proofs below.
Notation as in §6.2; for a cover Σ, q̂(Σ) is the least qualifying ratio over all its pieces (∞ if none).

### 7.1 The per-piece cut does not survive refinement (checked)

**M1.** D = x1⁴ + x2⁴ + x3⁴ and R = x1x3 − (x2 − x3/2)²x3 on the square pyramid. In `diag02` both pieces
decide with q = 1/2: x1 changes sign on each piece, so the part x1x3 sets every face, at ratios ≥ 1/2.
Split the square along x1 = 0. The half x1 ≤ 0 has R ≤ 0 and no qualifying weight, and on its wall
x1 = 0 the part −(x2 − x3/2)²x3 vanishes at (0, 1/2, 1) at ratio 3/4 < 1, so that piece is
"unresolved". A refinement of a deciding cover need not decide piece by piece, and Lemma R (2) only
promises it when q is the same.

### 7.2 Proposition G: one cut for the whole cover (proved)

**Proposition G.** Let every piece of Σ satisfy (N1), except pieces where R has no qualifying weight and
no face part with a zero (there R ≤ 0 near v, by Prop K1's argument for q_all = ∞, which does not use
(N1), so they add nothing and are left out below), put ĉ = min(q̂(Σ), 1), and suppose **(G)**: no
face part of R in any piece has a zero on the open orthant at a ratio below ĉ. Then q = q̂(Σ) when
q̂(Σ) < 1, with B the largest B_k over the pieces with q_all(σ_k) = q̂(Σ), and Δ(s) = 0 for small s
when q̂(Σ) ≥ 1. Every cover that decides piece by piece satisfies (G), because each piece's own cut
min(q_all(σ_k), 1) is at least ĉ, and it meets the (N1) hypothesis because its silent pieces are
exactly the exempt ones. *(The exemption was added after review: without it a cover can decide piece
by piece and fail the hypothesis, GC1 in [the review](REVIEW_COVER_RULE.md); `global_cut` now
exempts those pieces too.)*

*Proof.* The lower bound is Theorem 3's, in the piece that attains q̂(Σ). Upper bound: if case 2 held
with q < ĉ, the points attaining ρ(t) satisfy R ≥ (B/2)D^q, and infinitely many lie in one closed
piece σ_k. Curve selection in its chart gives an arc and a weight w with D_w(ξ) > 0 by (N1) and
r(w) ≤ q < ĉ ≤ q_all(σ_k), so R_w ≤ 0, and (G) gives R_w(ξ) < 0, which contradicts R > 0 on the arc.
So q ≥ ĉ. For the constant: if a piece with q_all(σ_k) > q̂ had ρ_k(t) ≥ (B/2)t^{q̂} along a sequence,
the same arc would have r(w) ≤ q̂; r(w) < q̂ is excluded as before, and r(w) = q̂ forces
R_w(ξ) ≥ (B/2)D_w(ξ)^{q̂} > 0, a qualifying weight below q_all(σ_k). So those pieces add nothing to B,
and the pieces with q_all = q̂ have their own cut equal to ĉ, so Proposition K gives their B_k. ∎

**Lemma R_G.** If Σ satisfies (G), so does every refinement Σ′. When q̂(Σ) < 1, q̂(Σ′) = q̂(Σ); when
q̂(Σ) ≥ 1, only q̂(Σ′) ≥ 1, so Δ = 0 for both. *(Corrected after review: the first version claimed
q̂(Σ′) = q̂(Σ) always; LR1 in [the review](REVIEW_COVER_RULE.md) has q̂ = 2 and q̂(Σ′) = 5/4.)*

*Proof.* Use Lemma R's expansion. For a weight w′ of a piece σ′ ⊂ σ, either R_{σ′,w′} = R_{σ,w}∘ξ with
r′ = r (case A), or R_{σ,w}∘ξ ≡ 0 (case B), so R_{σ,w} has a zero, hence r ≥ ĉ by (G), and r′ > r.
A zero of R_{σ′,w′} below ĉ is impossible in case A (R_{σ,w} would have one below ĉ) and in case B
(r′ > ĉ). A qualifying w′ has r′ ≥ q̂ in case A and r′ > ĉ in case B, so q̂(Σ′) ≥ ĉ, and ĉ′ = ĉ = 1 when
q̂ ≥ 1 (here q̂(Σ′) can be smaller than q̂, LR1). When q̂ < 1, take the qualifying arc t^wξ that attains q̂ in σ; it ends in one closed piece σ′.
In σ′'s chart its D-order is the same (by (N1) in σ′) and its R-order can only drop; a drop would be a
zero of R_{σ′,w′} below q̂ = ĉ, excluded above, so w′ qualifies at q̂ and q̂(Σ′) = q̂. ∎

So the cover question for R should be asked for (G), not piece by piece: once one cover satisfies (G),
every common refinement with it does too. On PR 70's 9 cases and their 38 standard covers, the
calculator's new `global_cut` (in [`propk_extensions.py`](../experiments/propk_extensions.py)) gives the
same verdicts, q and B as the per-piece rule (checked); on M1 it decides `diag02`, its split along
x1 = 0 and the quadrant fan, all with q = 1/2, where the per-piece rule leaves the last two open.

A piece with no qualifying weight therefore needs no zero below ĉ only, not (N2′) at every weight:
(N2′), which PR 75 added to `piecewise()`, is safe but stronger than needed.

### 7.3 Theorem E_R: the R side at the special rays (proved)

Assume D's lowest form vanishes on finitely many rays Θ with no valley (Theorem E′), so every cover
with Θ as rays has (N1). Let R_e be R's lowest form, of degree e, and c ∈ (0, 1] a cut. Assume e/d ≥ c,
or Z(R_e) ∩ C ∖ 0 is finitely many rays H; put H = ∅ when e/d ≥ c, and Ψ = Θ ∪ H (Θ stays in Ψ even
then, because at a zero ray of D the ratio can drop below e/d) *(H = ∅ made explicit after review)*. For ψ ∈ Ψ put F(a, y) = D(aψ + y) and
H(a, y) = R(aψ + y), and for ρ > 1 let M_D, M_R be their (1, ρ)-orders, F_ρ, H_ρ their initial forms
and r_ψ(ρ) = M_R/M_D. Say ψ has an **R-valley below c** if for some ρ > 1, r_ψ(ρ) < c and
H_ρ(1, y\*) = 0 for some y\* ≠ 0 pointing into C; nondegenerate if H_ρ(1, ·) is not identically 0 on
the ray of y\*.

**Theorem E_R.**

1. If some ψ has a nondegenerate R-valley below c, no cover has (N1) and no zero of R below c.
2. If no ψ has an R-valley below c, every cover with Ψ as rays has (N1) and no zero of R below c.
3. The test is finite: H_ρ and F_ρ change only at the slopes of the two Newton polygons.

*Proof.* (2) Take a piece and a weight w; let I be where w is smallest. If I has an index with
u_i ∉ Ψ, the face part of D is D_d on the face cone(u_I) (order d·min w), and that of R is either of
order ≥ e·min w (ratio ≥ e/d ≥ c) or, when e/d < c, R_e on that face, whose relative interior misses
Z(R_e). The same holds when |I| ≥ 2 and every u_i with i ∈ I is in Ψ: the open face cone(u_I) contains
no ray of Ψ, so D_d and R_e restricted to it are not identically 0 and have no zero there *(case added
after review)*. Otherwise I = {i} with u_i = ψ ∈ Ψ, and as in Theorem E's step (ii) the face parts are those of
F and H at b(t). If R's vanished at b > 0 with ratio below c, then H(b(t)) = o(t^{N_R}) while
H = t^{M_R}(H_ρ(b0, y0) + o(1)) with M_R ≤ N_R, so H_ρ(b0, y0) = 0; and N_D = M_D, since D's face
part is positive and there is no D-valley. So r_ψ(ρ) ≤ r(w) < c: an R-valley. (1) If ψ is not a ray,
either ψ ∈ Θ (Lemma F fails) or ψ ∈ H with e/d < c, and R_e vanishes inside a wall or a piece at
ratio e/d. If ψ is a ray, y\* lies in some piece's closed sector, and the weight (p, q, q) or, on an
edge, (p, q, Q) gives a face part H_ρ(b0, ·) that vanishes at ratio r_ψ(ρ) < c. ∎

**Corollary (a finite test for (G)).** Suppose no valley or R-valley at Ψ is degenerate. Let Σ0 be any
cover with Ψ as rays and c0 = min(q̂(Σ0), 1). Some cover satisfies (G) if and only if no ψ has an
R-valley below c0, and then Σ0 and all its refinements do, with q = q̂(Σ0).

*Proof.* "If" is (2) at c0. "Only if": a cover Σ with (G) gives Σ′ = Σ ∧ Σ0 with (G) and
q̂ = q_true (Lemma R_G), and Σ′ has no zero below c\* = min(q_true, 1); by (1) there is no R-valley
below c\*, and by (2) Σ0 has no zero below c\*. The arc that attains q_true in Σ′ ends in a piece of
Σ0 where its R-order can only drop, and a drop would be a zero below c\*; so q̂(Σ0) = q_true and
c0 = c\*. ∎

**Checked.**

- **RH1** (R channel at a ray off Z(D_d)): D = x1⁴ + x2⁴ + x3⁴, R = −(x1 − x3/2)² − x2² + x3³, so
  R_e = −(x1 − x3/2)² − x2² (e/d = 1/2) vanishes on ψ = (1/2, 0, 1). At ψ, H = −y1² − y2² + a³:
  ratio ρ/2 with H_ρ = −|y|² for 1 < ρ < 3/2, then a³ with ratio 3/4; no R-valley below 3/4. The fan cut by
  2x1 = x3 and x2 = 0 satisfies (G) with q = 3/4 (γ = 4); `diag02`, with ψ inside a piece, does not.
- **RV0** (curved R valley): D = x1⁴ + x2⁴ + x3⁶, R = −(x1 − x3²)² − x2² + x3⁵. At the axis
  F = y1⁴ + y2⁴ + a⁶ and H = −(y1 − a²)² − y2² + a⁵; at ρ = 2, H_2 = −(y1 − a²)² − y2² vanishes at
  y\* = (1, 0) (nondegenerate) with ratio 4/6 = 2/3 < 1. No straight cover satisfies (G) (checked on
  the star cover in the calculator and on a random fan exactly). No piece has a qualifying weight, yet
  along x1 = x3², R = x3⁵ and D ≈ x3⁶, and the direct maximum gives **Δ(s) ~ (5⁵/6⁶) s⁶**
  (ratio 0.99965 at s = 10⁻², 1 − 3·10⁻¹² at s = 10⁻⁶): q = 5/6, γ = 6. A rule that calls a piece
  without qualifying weights silent would answer Δ = 0.

### 7.4 Correction: degenerate valleys (Theorem E′, proved; Theorem E part 1 refuted)

Theorem E (§6.2) part 1 says any valley blocks every cover. That is false. **DG1:**
D = x1²x3² + x2⁴ + x3⁶ on the square pyramid. Z(D_d) ∩ C is the axis, and at the axis
F = a²y1² + y2⁴ + a⁶, so F_ρ = a²y1² for 1 < ρ < 2: it vanishes at y\* = (0, ±1), and on the whole line
y1 = 0. Yet the quadrant fan (walls x1 = 0 and x2 = 0) has (N1) on all 8 pieces, and the fan cut by
x1 = 0 and x1 = x2 on all 6 (exact); fans with the axis as a ray but no wall on x1 = 0 fail. The step
that breaks is "on an edge the wall's face part is F_ρ restricted": here that restriction is 0, and
the wall's real face part (x2⁴ + x3⁶ on the wall) is positive.

Call a valley y\* **degenerate** when F_ρ(1, s y\*) = 0 for every s > 0 (F_ρ vanishes on the half-plane
spanned by θ and y\*). For a wall direction ℓ at θ and a side, the **canonical test** asks that no face
part of D(aθ + p e∥ + n e⊥), with e∥ along ℓ and e⊥ toward the side, at a weight with
w_a < w_p < w_n, vanishes with a, p, n > 0.

**Theorem E′.** Let Z(D_d) ∩ C ∖ 0 be finitely many rays.

1. A nondegenerate valley at some θ: no cover has (N1).
2. Otherwise a cover has (N1) if and only if every θ is a ray of the pieces containing it, every
   degenerate valley direction at θ is a wall direction there, and the canonical test passes for each
   such wall and each side of it on which the cover has a piece *("on which the cover has a piece"
   added after review: on a wall in ∂C the outer side does not count)*.

*Proof.* (1) is Theorem E's argument, now valid on an edge because F_ρ restricted to the edge is not 0.
(2) In step (ii) of Theorem E a failure gives F_ρ(b0, y0) = 0 with y0 in the closed sector. A
nondegenerate y0 is excluded, so y0 lies on a degenerate line, which is a wall direction; then only
that wall's coordinate has the least weight after a, and the triangular change b_j ↦ b_j + αb_k shows
the face part is the canonical form's, which has no zero. Conversely a degenerate direction inside a
sector fails at the weight (p, q, q), and a failing canonical test fails at its own weight. ∎

Checked: at DG1's axis the valley test finds only the degenerate line y1 = 0 (at ρ = 5/4, 3/2, 7/4), and
the canonical test D(a e3 + p e2 ± n e1) = n²a² + p⁴ + a⁶ passes on both sides (a sum of monomials). The
four obstructed cones of §6.2 (CE2, V2, V4, V6) have nondegenerate valleys, so their verdicts stand.

### 7.5 Theorem P: planar zero sets (proved), with K2, P2 and a counterexample CE3

Let Z(D_d) ∩ C ∖ 0 be finitely many rays Θ and planar wedges W = C ∩ P, P = {ν = 0}. For a wedge,
fix n0 with ν(n0) = 1 and write D(z + t n0) = Σ_n t^n A_n(z) for z ∈ P, with a_n the lowest degree of
A_n and A_n^low its lowest form. For λ > 1 let E(λ) be the n minimizing nλ + a_n, and the **edge
polynomial** P_{λ,z}(t) = Σ_{n∈E(λ)} t^n A_n^low(z). The **transverse zero set** S_±(W) is the set of
directions z ∈ W where some P_{λ,z} has a zero t with ±t > 0.

**Theorem P.** A cover has (N1) in every piece if and only if

1. every wedge is a union of walls and every θ ∈ Θ and every edge of every wedge is a ray (Lemma F),
   and no piece meets a wedge in its interior or in an open wall not contained in the wedge (automatic
   for a fan; needed when pieces overlap, *added after review*);
2. for every wall face τ ⊂ W and every side ± with a piece of the cover on it, the relative interior of
   τ misses S_±(W);
3. at every ray of the cover that lies in Z, the conditions of Theorem E′ hold (for a ray in W the line
   P ∩ E is one of its wall directions).

*Proof.* Take a piece, a weight w and I as before. If the face cone(u_I) is not inside Z, D_d does not
vanish on it identically and gives a positive face part, as in Theorem E (i). If cone(u_I) is a wall
face τ ⊂ W (w_i = w_j = m < w_k = Q), write the chart point as π(x) + ν(x)n0 with ν(x) = ν(u_k)b_k.
The b_k-part of π(x) has higher weight, so the n-th term contributes (ν(u_k)b_k)^n A_n^low(b_iu_i + b_ju_j)
at order nQ + a_n m, and the face part is the edge polynomial at λ = Q/m: it has a zero for some b > 0
exactly when relint τ meets S_± on u_k's side. If I is a single ray in Z, Theorem E′'s analysis applies.
Each step reverses, giving the "only if". ∎

**Corollary P.** If S_±(W) contains an arc of directions on a side where C extends past W, no cover has
(N1). Otherwise S_± is finite, its directions must be rays, and an (N1) cover exists if and only if
Theorem E′'s conditions hold at the forced rays (Θ, the wedges' edges and S_±); then every cover with
exactly those rays in W, and every refinement (Lemma R), has (N1).

**Checked** (transverse test in [`open_items2.py`](../experiments/cover_rule_numeric/open_items2.py),
exact (N1) on every piece):

| Case | D | Edges of (n, a_n) | S_+ / S_− | Covers |
| :--- | :--- | :--- | :--- | :--- |
| K2 (kite) | x1⁴ + x2² + x3⁶ | (2, 0)–(0, 4) at λ = 2: t² + z1⁴ | the axis / the axis | wall x2 = 0 with the axis: 4 of 4 pieces; wall split elsewhere: 2 of 6 fail |
| P2 | x2² + x1²(x1 − x3/2)² + x3⁶ | (2, 0)–(0, 4): t² + z1²(z1 − z3/2)² | the axis and (1/2, 0, 1), both sides | both rays: 12 of 12; only the axis or only (1/2, 0, 1): 2 of 8 fail each |
| CE3 | (x2 − x1²)² + x1⁶ + x3⁸ | (2, 0)–(1, 2)–(0, 4) at λ = 2: (t − z1²)² | **an arc** (every z1 ≠ 0) / the axis | quadrant fan: 3 of the 4 pieces with x2 > 0 fail, all 4 with x2 < 0 pass |

**CE3 is a counterexample: its zero set is the plane x2 = 0, and no straight cover has (N1).** The
valley x2 = x1² leaves the plane tangentially, so every wall face on the side x2 > 0 has a zero
(t = z1²), and at every ray of the wedge other than the axis the valley is a nondegenerate valley of
Theorem E′ (direction e2, ρ = 2), which is why the fourth upper piece, touching the wedge only at
(−1, 0, 1), fails too. Its law is still exact: with R = x3, D ≥ x3⁸ with equality on the axis, so
Δ(s) = max_h (sh − h⁸) = (7/8)(s/8)^{1/7} s, γ = 8/7.

### 7.6 Checks

| Run | Result |
| :--- | :--- |
| `global_cut` vs `piecewise`, PR 70's 9 cases × 38 covers | same verdict on 38 of 38; same q and B on the 17 that decide |
| M1: per piece vs (G) | `diag02` decides both ways; split along x1 = 0 and quadrants: per piece "unresolved", (G) law q = 1/2 |
| RH1 | (G) law q = 3/4 with (1/2, 0, 1) a ray; `diag02` open; no R-valley below 3/4 |
| RV0 | R-valley at the axis, ρ = 2, ratio 2/3; star cover and a random fan open; direct Δ/((5⁵/6⁶)s⁶) → 1 |
| DG1 | only degenerate valleys (line x1 = 0); canonical test passes; walled fans pass, others fail |
| K2, P2, CE3 | transverse test as in the table; exact (N1) on 2 + 3 + 3 covers agrees with Theorem P |

## 8. Degenerate R valleys, several wedges, R's planar zero sets and curved charts, 26 December

Asked next: the four research items left in §5. The review in [REVIEW_COVER_RULE.md](REVIEW_COVER_RULE.md)
covers §1–§7; nobody else has read the proofs of this section yet. Notation as in §7.

### 8.1 Degenerate R valleys (Theorem E′_R, proved)

In the setting of Theorem E_R, call an R-valley (ψ, ρ, y\*) **degenerate** when H_ρ(1, s y\*) = 0 for
every s > 0, and for a wall direction ℓ at ψ and a side, the **R canonical test** asks that no face
part of R(aψ + p e∥ + n e⊥) at a weight with w_a < w_p < w_n vanishes on the open orthant while its
order is below c times the order of D(aψ + p e∥ + n e⊥) at that weight.

**Theorem E′_R.** With no D-valley at Ψ and a cut c:

1. a nondegenerate R-valley below c: no cover has (N1) and no zero of R below c;
2. otherwise a cover with Ψ as rays has none if and only if every degenerate R-valley direction below
   c is a wall direction there and the R canonical test passes for each such wall and each side on
   which the cover has a piece.

*Proof.* As Theorem E′ with H in place of F: a failure at I = {ψ} gives H_ρ(b0, y0) = 0 at a ratio
r_ψ(ρ) ≤ r(w) < c with y0 in the closed sector; y0 is degenerate, so on a wall line, only that wall's
coordinate has the least weight after a, and the face parts of R and D are the canonical forms' (the
change b_j ↦ b_j + αb_k only adds higher weight), so the canonical test fails. Conversely a degenerate
direction inside a sector fails at (p, q, q), and a failing canonical test fails at its weight. ∎

The Corollary of §7.3 holds without its nondegeneracy assumption if Σ0 also has a wall on every
degenerate direction (of D, and of R below 1): walls are refinements, which (G) survives.

**DR1:** D = x1⁴ + x2⁴ + x3⁸, R = −x1²x3² − x2⁴ + x3⁷. At the axis H = −a²y1² − y2⁴ + a⁷ and
F = y1⁴ + y2⁴ + a⁸. The R-valleys below 7/8 lie at ρ from 11/8 to 9/4 (sampled), with H_ρ = −a²y1² and
ratios 3/4 to 19/22, all degenerate along y1 = 0 (the plane x1 = 0); the R canonical test passes on both sides. The
quadrant fan satisfies (G) with q = 7/8; the fan cut by x1 = ±x2 (the axis a ray, no wall x1 = 0) does
not. The law is exact: R ≤ x3⁷ and D ≥ x3⁸ with equality on the axis, so Δ(s) = 7⁷s⁸/8⁸.

### 8.2 Several zero wedges (Theorem P, unchanged; proved)

Theorem P's proof treats one wall face at a time, so it holds as stated for any finite number of
wedges. The only new point: where two wedges' planes cross inside C, the line of crossing is a union of
edges of the walls of both, so it is a forced ray, and at it both plane lines are wall directions for
Theorem E′. **SW1:** D = x1²x2² + x1⁶ + x2⁶ + x3⁸, Z(D_d) = the planes x1 = 0 and x2 = 0, crossing on
the axis. On each wedge the transverse test leaves only the axis (edge t²z2² + z2⁶ at λ = 2); at the
axis all valleys are degenerate along both walls and the canonical test (n²p² + n⁶ + p⁶ + a⁸, all
positive monomials) passes. The quadrant fan has (N1) on all 8 pieces; the fan with the wall x2 = 0
and the line x1 = x2 (no wall x1 = 0) fails on 3 of 6.

### 8.3 A planar zero set of R's lowest form (Theorem P_R, proved)

Let W_R = C ∩ P_R be a wedge of Z(R_e) with e/d < c on which D_d does not vanish. Expand
R(z + t n0) = Σ t^n B_n(z), with b_n and B_n^low as for D, and call the **R edge polynomial** at λ > 1
Σ_{n∈E_R(λ)} t^n B_n^low(z), with ratio (nλ + b_n)/d. Let S^R_±(W_R; c) be the directions where an R
edge polynomial with ratio below c has a zero t with ±t > 0.

**Theorem P_R.** A cover with (N1) has no zero of R below c in the pieces that touch W_R if and only
if W_R is a union of walls (R_e would vanish inside a piece or wall at ratio e/d < c), the relative
interior of each wall face misses S^R_± on each side with a piece, and Theorem E′_R holds at the rays
in W_R. *Proof.* As Theorem P: on a wall face (w_i = w_j = m < w_k = Q) D's face part is D_d on the face
(order d·m) and R's is the R edge polynomial at λ = Q/m. ∎ If S^R_± contains an arc, no cover works.

**PR1:** D = x1⁴ + x2⁴ + x3⁴, R = −x2² + x3³. R_e = −x2² vanishes on the plane x2 = 0 (e/d = 1/2); the
R edge polynomials are −t² (ratio λ/2, no zero) and then z3³ at ratio 3/4, so S^R below 3/4 is empty.
The quadrant fan satisfies (G) with q = 3/4; `diag02`, with the plane inside its pieces, does not.
Exact: R ≤ x3³ and D ≥ x3⁴ with equality on the axis, Δ(s) = 27s⁴/256.

**PR2 (counterexample):** D = x1⁶ + x2⁶ + x3⁶, R = −(x2 − x1²)² + x3⁵. The R edge polynomial at λ = 2
is −(t − z1²)², ratio 4/6 = 2/3, below q̂ = 5/6, and it vanishes for every z1 ≠ 0 on the side
x2 > 0: an arc, so no straight cover satisfies (G) (the quadrant fan is open, q̂ = 5/6). Exact:
Δ(s) = 5⁵s⁶/6⁶ by the same bound.

### 8.4 Curved charts (Proposition CC proved; refuted for curved zero cones)

**Proposition CC (sandwich).** Let Φ be analytic near 0 with Φ(0) = 0 and DΦ(0) = I, and let C_{±ε}
be polyhedral cones with C_{−ε} ⊂ int C ∪ {0} and C ⊂ int C_{+ε} ∪ {0}, shrinking to C, on which
D∘Φ > 0 away from 0. If for all small ε the pairs (D∘Φ, R∘Φ) on C_{±ε} have laws with the same q (for
example by Proposition G with straight covers) and constants B_{±ε} → B, then (D, R) on C has
Δ(s) ~ C(q, B)s^{1/(1−q)} (and Δ = 0 for small s if q ≥ 1).

*Proof.* Φ^{-1}(x) = x + O(|x|²), so near 0, C_{−ε} ⊂ Φ^{-1}(C) ⊂ C_{+ε}. As s → 0 the maximizers of
sR − D tend to 0, so Δ_C(s) = sup over Φ^{-1}(C) of sR∘Φ − D∘Φ lies between the same problem on C_{−ε}
and on C_{+ε}. Divide by s^γ, let s → 0, then ε → 0. ∎ The shear need not preserve C.

**Checked** (Φ a shear, C_{±ε} the square pyramid with |x1|, |x2| ≤ (1 ± 1/10)x3):

| Case | Φ | Pulled-back pair | Cover on C_{±ε} | Result on both | Known law |
| :--- | :--- | :--- | :--- | :--- | :--- |
| CE2 | (x1 + x3², x2, x3) | x1² + x2² + x3⁶, x3 | star | (G) law, q = 1/6, B = 1 (calculator) | Δ = (5/6)6^{−1/5}s^{6/5} |
| RV0 | (x1 + x3², x2, x3) | (x1 + x3²)⁴ + x2⁴ + x3⁶, −x1² − x2² + x3⁵ | star | (G) law, q = 5/6; B = 1 on the narrowed cone (calculator) | Δ ~ (5⁵/6⁶)s⁶ (direct maximum) |
| CE3 | (x1, x2 + x1², x3) | x2² + x1⁶ + x3⁸, x3 | quadrants | (G) law, q = 1/8 | Δ = (7/8)(s/8)^{1/7}s |
| PR2 | (x1, x2 + x1², x3) | x1⁶ + (x2 + x1²)⁶ + x3⁶, −x2² + x3⁵ | quadrants | (G) law, q = 5/6 | Δ = 5⁵s⁶/6⁶ |

CE2 and CE3 run in CI (tests_numeric). RV0 and PR2 are run by hand with
`curved_sandwich.py [--jobs N]`; on 26 December both gave the law on both cones. RV0 gives q = 5/6
on each of the 4 pieces of each cone, taking 917 and 946 CPU seconds for the narrowed and widened cone
and at most 476 MB per process. Its B = 1 comes from the calculator's global_cut on the narrowed cone
only (2,023 s); that route did not finish the widened cone. PR2 gives q = 5/6 on each of the 8 pieces
of each cone, taking 2,983 CPU seconds per cone and at most 1 GB per process.
Its two pieces beside the shear's axis take about 1,185 s each, nearly all of it in the pair sums of the
calculator's weights (62,053 candidate directions, 2,508,050 weights).

For RV0 the review found a two-line bound as well (R ≤ x3⁵ ≤ D^{5/6} on C, and the arc x1 = x3²), so
Proposition CC confirms a law that is already proved; it is the only route here that goes through
straight covers.

**Where it cannot help (refuted).** A chart with DΦ(0) = A only changes D's lowest form to D_d∘A, so
Z((D∘Φ)_d) = A^{-1}Z(D_d). In CE1, Z(D_d) is the round cone x1² + x2² = x3²/4, and so is every A^{-1} of
it up to a linear change: it is never a union of rays and planes, so by Lemma F no straight cover of
any C_{±ε} has (N1). Diffeomorphic curved charts therefore never decide CE1; a singular chart (a
blow-up along the cone) would be needed, and that is open.

## Files

- [`experiments/cover_rule_numeric/exactsign.py`](../experiments/cover_rule_numeric/exactsign.py): exact signs of face parts (segments and polygons).
- [`experiments/cover_rule_numeric/exactdecide.py`](../experiments/cover_rule_numeric/exactdecide.py): Theorem 3 with exact signs, same weights as the calculator, (N2′) for silent pieces.
- [`experiments/cover_rule_numeric/criteria.py`](../experiments/cover_rule_numeric/criteria.py): Theorem S's test, the arrangement rule, Lemma F per piece.
- [`experiments/cover_rule_numeric/open_items.py`](../experiments/cover_rule_numeric/open_items.py), [`arrfan.py`](../experiments/cover_rule_numeric/arrfan.py), [`propv.py`](../experiments/cover_rule_numeric/propv.py): §6's arrangement fans, tie test, valley test and random fans.
- [`tests_numeric/test_cover_rule_open_items_numeric.py`](../tests_numeric/test_cover_rule_open_items_numeric.py): §6's checks that run in CI (polygon test vs sympy, Theorem S_R on the 11 cases, Theorem E on E1, V5, V3, CE2, V2).
- [`experiments/cover_rule_numeric/open_items2.py`](../experiments/cover_rule_numeric/open_items2.py): §7's tests (Proposition G with exact signs, degenerate valleys and the canonical test, R-valleys, the transverse test).
- [`experiments/cover_rule_numeric/open_items3.py`](../experiments/cover_rule_numeric/open_items3.py): §8's tests (R valleys with their kind, the R canonical and transverse tests, the widened and narrowed square).
- [`tests_numeric/test_cover_rule_section8_numeric.py`](../tests_numeric/test_cover_rule_section8_numeric.py): §8's checks that run in CI.
- [`tests_numeric/test_cover_rule_global_numeric.py`](../tests_numeric/test_cover_rule_global_numeric.py): §7's checks that run in CI.
- [`tests_numeric/test_cover_rule_numeric.py`](../tests_numeric/test_cover_rule_numeric.py): the checks of §§2–4 that run in CI (six cases cover by cover, E4 under diag02, K2's certificate and bounds, CE1, CE2). The full 21-case, 384-piece run and its raw outputs were made with the same code outside the repository; the table in §4 reports them.
