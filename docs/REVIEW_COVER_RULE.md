# Independent review of the 3D cover-rule proofs

26 December 2026. A review of every hand proof in [the cover-rule note](RESEARCH_COVER_RULE.md) as it
stands on `claude/cover-rule-global-cut` (`adea55a`, PR 77, stacked on PRs 76 and 75). The reviewing
session did not write any of it. Each proof was read line by line against the definitions of PR 70
([Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md)) and [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3).
The exact checks are in [`experiments/cover_rule_review/`](../experiments/cover_rule_review/), written
for this review and independent of the note's own checkers (`exactsign.py`, `exactdecide.py`,
`open_items*.py`).

## Verdicts

| Result | Where | Verdict |
| :--- | :--- | :--- |
| Lemma R (refinement) | §2.1, PR 75 | (1) and (3) hold. **(2) is wrong when q_σ ≥ 1** (LR1, LR2 below); holds for q_σ < 1 |
| Lemma F (faces) | §2.2 | holds |
| Theorem S (sums of powers of linear forms) | §2.3 | holds, and so does the remark on positive definite binary blocks |
| CE1, CE2 (no straight cover) | §2.4 | hold; the decimal value of C is a typo (0.582356, not 0.594556) |
| Proposition K2 (q = 2/3, B = 1/4, C = 1/432) | §2.5 | holds |
| Theorem S_R | §6.1, PR 76 | holds |
| Theorem E part 1 | §6.2 | **wrong** (DG1, as §7.4 says; confirmed independently) |
| Theorem E parts 2 and 3 | §6.2 | hold; the case split of step (i) misses one case, which the same argument covers |
| Proposition G (one cut per cover) | §7.2, PR 77 | holds as stated; the sentence "every cover that decides piece by piece satisfies (G)" does not give Prop G's hypotheses (GC1), and the calculator's `global_cut` disagrees with `piecewise()` there |
| Lemma R_G | §7.2 | (G) passes to refinements: holds. "q̂(Σ′) = q̂(Σ)" holds only when q̂ < 1 (LR1) |
| Theorem E_R and its corollary | §7.3 | hold, with the step-(i) case as in Theorem E and H = ∅ when e/d ≥ c |
| RH1, RV0 | §7.3 | hold; RV0's law is exact by a two-line bound, not only numerically |
| Theorem E′ | §7.4 | holds; the canonical test should be asked only on sides of the wall where the cover has a piece |
| Theorem P and Corollary P | §7.5 | hold for fans; for covers whose pieces overlap, condition 1 needs "no piece meets W in its interior or in an open wall not contained in W" |
| K2, P2, CE3, DG1, M1 counts | §7 | all confirmed |

No merged code depends on any of this: `main` (`1db47ad`) contains none of PRs 67 to 77. On the
branches, the only calculator behaviour touched by a finding is `global_cut` (GC1), which abstained
("base") where the right answer is known; it never gave a wrong law.

## Counterexamples and gaps

### Lemma R (2) at q_σ ≥ 1

The proof shows, in case B, r′ > r ≥ cut_σ. When q_σ > 1 the cut is 1, so this gives q_{σ′} > 1, not
q_{σ′} ≥ q_σ. And a sub-piece with no qualifying weight is called silent without checking (N2′).

- **LR1** (q drops). D = x1⁴ + x2⁴ + x3⁴, R = −(x1 − x2)⁴ + x1⁵ + x3⁸ on the orthant σ. σ decides with
  q_σ = 2 (only x3⁸ qualifies; −(x1 − x2)⁴ has a zero at ratio 1, allowed by the cut 1). Split σ along
  x1 = x2: in each half, x1 − x2 is a coordinate, x1⁵ appears at the weights with w_b ≥ (5/4)w_a, and
  both halves decide with **q = 5/4 < 2**. The answer is unaffected (Δ = 0 either way).
- **LR2** (not silent). D = x1² + x2² + x3², R = −(x1 − x2)² + x3⁴ − x3²(x1 + x2)². σ decides with
  q_σ = 2. In σ′ = cone(e1, e2, (1, 1, 1)), R′ ≤ −(a − b)² − 3c⁴ ≤ 0, so no weight qualifies, but
  −(a − b)² at the weight (1, 1, 1) has a zero at ratio 1. So σ′ fails (N2′) and is neither silent nor
  decided under §1's definition.

Fix: state (2) as "if q_σ ≤ 1 then q_{σ′} ≥ q_σ, and σ′ is decided when q_{σ′} = q_σ; if q_σ > 1 then
q_{σ′} > 1, and σ′ has (N1) and no zero of R below 1", which is what Proposition G needs.

### Lemma R_G at q̂ ≥ 1

LR1 with Σ = {σ} and Σ′ its split along x1 = x2: Σ satisfies (G) with q̂ = 2, Σ′ satisfies (G) with
q̂ = 5/4. Fix: "with q̂(Σ′) = q̂(Σ) when q̂(Σ) < 1, and q̂(Σ′) ≥ 1 otherwise". The proof's last step is
already written for q̂ < 1 only.

### Proposition G and `global_cut` (GC1)

Prop G assumes (N1) in every piece. A piece that decides as silent (no qualifying weight, (N2′))
needs no (N1). So a cover can decide piece by piece and still miss Prop G's hypotheses.

- **GC1.** D = (x1 − x3²)² + x2² + x3⁶ (CE2's base), R = −x1, square pyramid, cover `star8`. The four
  pieces with x1 ≥ 0 fail (N1) on CE2's valley but have R ≤ 0; `piecewise()` calls them silent and
  decides with q = 1/2, B = 1, which is right (R ≤ D^{1/2} on x1 ≤ 0, and x1 = −h, x3 = h^{3/4} gives
  the ratio → 1). On the branch, `global_cut` answers "base".

Fix: in Prop G, exempt pieces where R has no qualifying weight and no face part with a zero. There
R ≤ 0 near v (Prop K1's q_all = ∞ argument uses only (N2′), not (N1)), so no arc in the proof can run in
them and they add nothing to ρ. The fix to `global_cut` is on this branch, with a test.

### Theorem E step (i), and the same step in Theorem E_R

"The only other case is I = {0}" leaves out |I| ≥ 2 with every u_i in Z (two or three zero rays of
equal least weight; for E_R, all in Ψ). The same argument covers it: the open face cone(u_I) contains
no zero ray, so D_d (and R_e) restricted to it is not identically 0 and has no zero on its open
orthant.

### Smaller points

- **CE1/CE2:** C = (5/6)·6^{−1/5} = **0.582356**, not 0.594556 (the exact form is right).
- **Theorem E_R:** H is defined only when e/d < c; read H = ∅ otherwise (Θ must stay in Ψ, since at a
  zero ray of D the ratio can drop below e/d).
- **Theorem E′ (2):** the canonical test should be asked for each side of the wall on which the cover
  has a piece; on a wall in ∂C the outer side does not matter, and failing it there must not reject
  the cover. Theorem P already says this.
- **Theorem P:** written for fans. If pieces may overlap (Prop K-D allows it), "every wedge is a union
  of walls" does not stop another piece from containing part of W in its interior.
- **RV0:** R ≤ x3⁵ ≤ D^{5/6} on C and the arc x1 = x3², x2 = 0 give q = 5/6, B = 1 exactly, so
  Δ(s) ~ (5⁵/6⁶)s⁶ is proved, not only measured. With the R-valley at ratio 2/3 this also proves that
  no cover satisfies (G): a cover with ĉ > 2/3 fails by Theorem E_R (1), and one with ĉ ≤ 2/3 would
  have a qualifying weight at ratio ≤ 2/3 < 5/6, which the lower bound of Theorem 3 rules out.

## Errata: applied to the note

Each correction above is now applied in [the cover-rule note](RESEARCH_COVER_RULE.md), in the passage
named, and marked there as added or corrected after review. Nothing else in the note was changed.

| Erratum | Where in the note | Status |
| :--- | :--- | :--- |
| Lemma R (2) restated (q_σ ≤ 1 vs q_σ > 1), and the matching sentences of its proof | §2.1 | applied |
| C = 0.582356 for CE1/CE2 | §2.4 | applied |
| Theorem E step (i): the case \|I\| ≥ 2 with every u_i a zero ray | §6.2 | applied |
| Proposition G: pieces with no qualifying weight and no zero need no (N1) | §7.2 | applied |
| Lemma R_G: q̂(Σ′) = q̂(Σ) only when q̂ < 1, and the matching sentence of its proof | §7.2 | applied |
| Theorem E_R: H = ∅ when e/d ≥ c, and the missed case in step (2) of its proof | §7.3 | applied |
| Theorem E′ (2): the canonical test only on sides with a piece | §7.4 | applied |
| Theorem P condition 1 for covers whose pieces overlap | §7.5 | applied |

## What was checked, and how

All exact (sympy rationals); scripts in [`experiments/cover_rule_review/`](../experiments/cover_rule_review/).

| Check | Script | Result |
| :--- | :--- | :--- |
| Own (N1) checker: every face part of D_σ from the arrangement of the lines ⟨w, α − β⟩ = 0 on the weight simplex; zero test by setting c0 = 1, sweeping vertical lines between the critical values of the discriminant, plus the singular points | `n1check.py` | sanity: E1 passes on `star`, CE2 fails on exactly the piece holding its valley |
| DG1 | `fans.py` | 8 of 8 (walls x1 = 0, x2 = 0), 6 of 6 (x1 = 0, x1 = x2), 4 of 6 (x2 = 0, x1 = x2), 2 of 4 (x1 = ±x2): Theorem E part 1 is refuted |
| K2 | `fans.py` | wall x2 = 0 with the axis: 4 of 4; wall split at (1/2, 0, 1): 2 of 6 fail |
| P2 | `fans.py` | both rays: 12 of 12; axis only: 2 of 8 fail; (1/2, 0, 1) only: 2 of 8 fail |
| CE3 | `fans.py` | quadrant fan: 3 of the 4 pieces with x2 > 0 fail, all 4 with x2 < 0 pass |
| Own R-side checker (q_all, least ratio of a zero of R over each cell of the joint arrangement; positivity of a part by exact evaluation at sample points) | `rcheck.py` | used below |
| M1 | `rside.py` | `diag02` decides per piece (q = 1/2); split along x1 = 0 and quadrants leave a piece open per piece (zero at 3/4) and satisfy (G) with q̂ = 1/2 |
| RH1 | `rside.py` | `diag02` fails (G); the fan cut by 2x1 = x3 and x2 = 0 satisfies (G) with q̂ = 3/4 |
| LR1, LR2 | `lemmaR.py` | as above |
| K2 constants | `consts.py` | both identities; R³ ≤ (1/4 + x3²)³D² on 11,987 exact rational points with R > 0 (many on the best arc; largest ratio 0.999993); the upper bound s³/(432(1 − s)²) at s = 1/10, 1/1000, 3/7; the lower bound s³/432 − s⁴/20736; C = 1/432 |
| CE1, CE2, CE3, RV0 laws | `consts.py` | max_h(sh − h⁶) = (5/6)(s/6)^{1/5}s, max_h(sh − h⁸) = (7/8)(s/8)^{1/7}s, RV0's two bounds |
| GC1 in the calculator | `tests/test_propk_extensions.py` | on PR 77's head: `piecewise` decides (q = 1/2, B = 1), `global_cut` says "base"; with this branch's fix both agree |

**PR 70's 38 covers, rerun on 26 December.** All 9 cases × 38 covers through the old `global_cut`
(PR 77, `adea55a`), the fixed one and `piecewise()`: the same verdict on 38 of 38 for all three, and the
same q and B on the 17 that decide (E1, E2 under `star` and `star8`; E3 under `diag02`, `star`, `star8`;
E4 under `star`, `star8`; N1-tie-edges under `diag02`, `star`, `star8`; N2-channel-x2 under `star8`;
N3-unequal under `star`, `star8` with B = √5/2; K1 and K2 under `axis8`). Nothing changes: in these cases
every piece without a qualifying weight already had (N1). The results are fixed in
[`tests_numeric/test_cover_rule_review_numeric.py`](../tests_numeric/test_cover_rule_review_numeric.py),
with LR1 and LR2.

One limit of the R-side checker: it decides that a face part of R is positive somewhere by exact
evaluation at 400 random rational points, so it could miss a very small positive region. Where a claim
rests on "no weight qualifies" (LR2), that is proved by hand above.
