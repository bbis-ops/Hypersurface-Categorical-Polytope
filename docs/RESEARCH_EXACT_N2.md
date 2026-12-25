# An exact test for (N1) and (N2) in four and more variables

Draft, 25 Dec 2026. Not reviewed. Code: [`experiments/exact_theorem3.py`](../experiments/exact_theorem3.py).
Tests: [`tests/test_exact_theorem3.py`](../tests/test_exact_theorem3.py), run by the `exact-theorem3` job
(it needs sympy). It decides [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3) in any number of
variables.

## The answer

**(N2) can be decided exactly in four variables, and in any number.** So can (N1) and q_all, so
Theorem 3's whole verdict (law, zero, unresolved, base) is exact. The test runs on rational
numbers and sympy's exact algebra over QQ only. It never samples or rounds.

- **Checked against every sampled 4D and 5D result we have.** It agrees with all 20 germs of the
  Prop K review (§8.3) and all 6 four-variable checks of PR 69 (P4a, P4b and their charts).
- **It also makes three variables exact.** The calculator's 3D sign test (`face_signs_3d` on
  main) gives up when a face mixes signs with no positive vertex. The new test decides all 17
  cases it gives up on.
- **Every disagreement traces to the numeric method.** There are 11 among 85 fresh random 4D/5D
  pairs and 14 hand-built ones. In 7, the numeric weight grid was too small to reach the weight
  that sets q_all. In 4, the numeric code skips (N2) when no weight qualifies. In one of those 4,
  Δ > 0 is proved by an explicit curve, although the numeric code says "zero".
- **Cost:** almost every case takes under a second. The slow cases prove that a face with
  three free variables has no zero, which takes 5 to 70 s. Two of 40 dense random 3-variable
  stress polynomials took over 2 minutes.

## Method

The input is a pair (D, R) in n variables. Four steps, each exact.

1. **Weights.** In the open orthant, every ray of the common refinement of the two normal fans
   is orthogonal to n−1 independent exponent differences, all of D or all of R. All such
   (n−1)-subsets are crossed with the generalized cross product. The strictly positive results
   form a finite superset of those rays. Extra weights do no harm, because each one is a real
   weight. Up to 409 candidates were needed here.
2. **q_all** is the least r(u) over candidates u whose part R_u is positive somewhere (Lemma 4).
3. **(N1).** Every compact face of N(D) is a face of some D_u. Each face part is tested for a
   zero in the open orthant, smallest face first, stopping at the first zero.
4. **(N2).** For each candidate u with r(u) < min(q_all, 1), every face of R_u is tested for a
   zero, smallest first. This is exact. A face of R_u is R_w for w near u, where r(w) < cut still
   holds. Conversely, a bad weight w has such a ray u in the closure of its cone, by the argument
   of Lemma 4, and R_w is a face of R_u. Faces come from facets (hyperplanes through k points, in
   injective affine coordinates) and all their intersections.

**The sign questions.** Take one face part f, with Newton polytope of dimension k.

- **Reduce it.** f is quasi-homogeneous for every weight in an (n−k)-dimensional space H. Choose
  n−k coordinates J on which H projects bijectively. The torus of H then moves any point of the
  open orthant to one with c_J = 1, and multiplies f by a positive number. So g = f(c_J = 1) is a
  polynomial in k variables with the same signs and zeros. J is chosen to keep the degree low.
  This choice mattered: a generic lattice basis gave degree 8 where c_J = 1 gives 4.
- **POS: is g positive somewhere on (0,∞)^k?** An open cylindrical decomposition decides it:
  - project by leading coefficients, discriminants, pairwise resultants and the value at x = 0
    (the boundary);
  - lift by isolating positive roots exactly, with a rational point in each gap.

  The positivity set is open. If it is nonempty, it meets an open cell, and g has that cell's
  sign at the cell's rational sample. So a positive sample is an exact witness, and finding none
  is a proof. No algebraic numbers are needed.
- **ZERO, for one-signed g whose proper faces have no zero.** Factor g over QQ.
  - A factor that takes both signs vanishes, by connectedness. Two rational samples witness it.
  - A one-signed factor h ≤ 0 needs the ε-shift. Let S be the sum of h's monomials. Then h/S
    extends continuously to the compact toric closure of the orthant, with boundary values
    h_F/S_F < 0, because the faces have no zero. So h vanishes inside if and only if h + εS > 0
    somewhere for every ε > 0, and has no zero if and only if h + εS ≤ 0 for all small ε.
  - Put ε in as the first variable of the same decomposition. Whether h + εS is positive somewhere
    does not change for ε in (0, e₁), where e₁ is the least positive root of the ε-level
    projection. So one rational ε in that gap decides it.

The proper-face condition always holds inside Theorem 3, because faces are tested smallest first
and the first zero ends the test. Run on its own, `classify` reports "zero: None" when a proper
face vanishes, rather than guess.

**Shortcuts and a cross-check.** Four shortcuts run before the full method:
- a positive coefficient at a vertex;
- a fixed grid of rational points;
- an exact rational zero;
- a Pólya certificate: f·(1+Σy)^N with no positive coefficient.

Each is exact, but none is a full decision. With `--slow` they are switched off, and every answer
comes from the full method alone. On nd, charts4 and hard, the fast and slow runs give identical
verdicts.

## Results, case by case

Each group compares the exact verdict (status, q_all, (N1), (N2)) with a reference.

| Group | Cases | Reference | Agree | Differ | Reference can't decide (exact decides) |
| :--- | ---: | :--- | ---: | ---: | ---: |
| Prop K review §8.3 (4D ×15, 5D ×5) | 20 | `nd.py` numeric | **20** | 0 | 0 |
| PR 69: P4a, P4b originals + 4 charts | 6 | `newton4d.py` numeric | **6** | 0 | 0 |
| PR 69 three-variable cases + charts | 60 | `fgc.decide` (exact where it decides) | 44 | 0 | **16** |
| Prop K review 3D cases | 20 | `fgc.decide` | 20 | 0 | 0 |
| Random 3D (the experiments' generator, seed 20261225) | 150 | `fgc.decide` | 149 | 0 | **1** |
| Two variables (review 2D + random 2D) | 189 | `fgc.decide` (exact, Sturm) | 189 | 0 | 0 |
| Random 4D (new generator, seed 44) | 60 | `newton4d.py`, weights [1..8]⁴ | 59 | 1 | 0 |
| Random 5D (seed 55) | 25 | `newton4d.py`, weights [1..5]⁵ | 19 | 6 | 0 |
| Hand-built 4D/5D, zeros on 2- and 3-dimensional faces | 14 | `newton4d.py` | 10 | 4 | 0 |

**4D and 5D agreement in detail.**
- **Review §8.3:** all 20 verdicts match, with q from 1/8 to 3/4 and H5's q_all = 1 (zero).
  (N1) and (N2) hold in every one.
- **PR 69:** the P4a and P4b originals fail (N2) at −(c0 − c1)². The charts give q = 3/4 and 3/4
  for P4a (so γ = 4) and q = 2/3 and 3/4 for P4b (so γ = 3), with (N1) and (N2) holding. These
  are exactly the chart law's exponents.

**The 17 three-variable cases the current 3D test can't decide.**
- **16 PR 69 originals:** Z1, Z1b, Z5, Z8, Z9, G1, Q2, S1, H0, K1, T1, T2, Q1, N1, G2 and H1 all
  come out "unresolved". (N2) fails at the square face, for example −(c0 − c1)², −(c0 − 2c1)² or
  −(c0 − c2²)². This is what PR 69 says of them.
- **rand3-059:** it comes out "zero" (no weight qualifies). Checked by hand: the only positive term,
  3c0c1²c2², lies on the edge from −3c0²c1c2 to −c1³c2³. That face part is
  −c1c2(3c0² − 3c0c1c2 + c1²c2²), which is strictly negative because its discriminant is 9 − 12 < 0.

**The 7 random disagreements: the numeric weight grid was too small.** In each, the exact q_all
sits at a weight outside the numeric grid, and R_u is positive there (exact witness):

| Case | Exact q_all | Weight | R_u | Numeric (grid) | Numeric with the grid enlarged |
| :--- | :--- | :--- | :--- | :--- | :--- |
| rand4-033 | 5/6 | (3,9,4,6) | positive vertex of c0²c2²c3 − 2c0c1c2² − ½c2²c3² | 7/8 (M = 8) | 5/6 (M = 9) |
| rand5-005 | 7/24 | (6,4,3,4,3) | c1c2 | 5/16 (M = 5) | 7/24 (M = 6) |
| rand5-009 | 11/12 | (3,3,3,6,2) | positive vertex of −c0²c2c4 + ½c0c1c2c4 | **zero** (q = 1) | 11/12 (M = 6) |
| rand5-006 | 5/12 | (12,4,4,4,3) | c1c4² | 1/2 | not rerun (12⁵ grid) |
| rand5-011 | 5/12 | (6,3,4,12,6) | 2c2c4 | 1/2 | not rerun |
| rand5-016 | 5/6 | (3,6,2,11,11) | c0²c2² | **zero** (q = 1) | not rerun |
| rand5-018 | 5/12 | (3,4,6,12,4) | ½c2c4 | 1/2 | not rerun |

In rand5-009 and rand5-016 the numeric method reports "zero response", but Theorem 3 gives a power
law (γ = 12 and 6). The exact r(u) at an explicit weight, with R_u positive, already proves the
numeric q too large.

**The 4 hand-built disagreements: (N2) not checked when nothing qualifies.** `newton4d.newton`
returns as soon as no weight qualifies, so it calls the response zero without checking (N1) or
(N2). With q_all = ∞, Theorem 3 still needs (N2) below r = 1. The four cases:
- "N2 irrational touch": face −(c0² − 2c1c2)².
- "N2 curved touch": face −(c0c2 − c1²)².
- "N2 AM-GM 1/7": the 3-dimensional top face −(c0⁴ + c1⁴ + c2⁴ + 2401c3⁴ − 28c0c1c2c3), which
  vanishes at c3 = c/7.
- "N2 irrational line": a 3-dimensional top face that vanishes on c0 = c2 = c3 = √2·c1.

In all four, (N2) fails, so Theorem 3 abstains. The numeric "zero" is then unsupported. In the
first it is false. Take R = −(c0² − 2c1c2)² − c3⁴ + c0c1c2c3² and D = Σcᵢ⁸, along c1 = c2 = t,
c0 = √2·t, c3² = t³/√2. Then R = t⁶/2 and D = 18t⁸ + t¹²/4, so sR − D > 0 for small t, and Δ(s) > 0.

**Hand-built cases that exercise the hard paths:**
- **(N1) fails** on a 3-dimensional top face of D at a rational zero (N1-fail 4D), and on an
  irrational line (N1 irrational line, via the ε-shift, 5 s).
- **(N1) holds** although the top face has mixed signs (N1-hold 4D, N1 strict quartic, 31 s).
- **(N2) holds with strictly negative faces.** Three cases need a proof of "no zero" by the
  ε-shift: N2 3-face strict (25 s), N2 strict quartic (0.3 s) and N2 5D strict (1.5 s, five
  variables).
- **(N2) fails** through a 3-dimensional top face, found by the ε-shift (AM-GM 1/7, 70 s;
  irrational line, 6 s).

**Stress test of the zero test (`stress.py`).** h = −(p1² + p2² [+ p3²]) has a known zero (a
rational point, x² = 2c, or a curve). h − εS, with ε from 1/7 to 1/1000, has none. 160 checks in
2 and 3 variables:

| | Right | Abstain (a proper face vanishes) | Over 120 s | Wrong |
| :--- | ---: | ---: | ---: | ---: |
| 2 variables, with zero | 39 | 1 | 0 | 0 |
| 2 variables, no zero | 40 | 0 | 0 | 0 |
| 3 variables, with zero | 10 | 30 | 0 | 0 |
| 3 variables, no zero | 38 | 0 | 2 | 0 |

The abstentions are by design. Theorem 3 never needs the zero status of a face whose own face
vanishes, because that smaller face already decides (N1) or (N2).

## What is proved, what is not

- **Exact, by construction:** every number, comparison and root count. A "yes" answer (a positive
  point, a zero, a sign change) comes with a rational witness that can be checked by hand.
- **Correct by an argument, not reviewed:** a "no" answer rests on three arguments, all by hand:
  - the open-cell invariance (no root crosses, collides or escapes over a cell where the leading
    coefficient, discriminant, resultants and boundary values do not vanish);
  - the toric compactness argument behind the ε-shift;
  - the completeness of the candidate weights.

  The building blocks are sympy's `factor_list`, `resultant`, `discriminant` and `Poly.intervals`
  over QQ, which are exact.
- **Cost limits.** Open cylindrical decomposition is doubly exponential in the number of free
  variables. The ε-shift adds one more. Face parts of germs are small: the 4D cases here have at
  most 3 free variables after reduction, and 4 with ε. A dense degree-4 face in 3 free variables
  can take minutes: 2 of 40 such stress polynomials took over 120 s. The 5D cases here were sparse.
  A dense 4-dimensional face in 5D (5 variables with ε) is likely out of reach without a better
  projection.
- **Not built:** an exact B in 4D. Prop K's sup is still numeric there. The review's 3D Gröbner
  route (critical points on D_w = 1) extends directly, but it is not done here.

## What this changes

- **Calculator and germ tape.** Theorem 3 can be decided exactly in 3D whenever the current test
  abstains, and in 4D and 5D where only sampling ran before. That covers P4a, P4b and the review's
  15 four- and 5 five-variable cases.
- **PR 69's numeric job.** `newton4d.py`'s (N1), (N2) and q_all could be replaced by this exact
  test. Its two gaps (the weight grid, and no (N2) check when nothing qualifies) do not affect P4a
  or P4b, but they mis-call 6 of 85 random pairs.
- **Still open:** an exact B in 4D; a faster projection for dense 3- and 4-dimensional faces;
  an independent review of the open-cell and ε-shift arguments.

## Files

- [`experiments/exact_theorem3.py`](../experiments/exact_theorem3.py): the test. `theorem3(D, R)`
  returns q_all, (N1), (N2), the status and the deciding face; `classify(f)` gives the sign class of
  one face part; `FAST = False` switches off the shortcuts.
- [`tests/test_exact_theorem3.py`](../tests/test_exact_theorem3.py): the review's 20 four- and
  five-variable germs, PR 69's charts and originals, the 17 three-variable cases the old test
  leaves undecided, the hand-built cases, agreement with `fgc.decide` in two and three variables,
  and the zero test with and without shortcuts. About 16 s.
- The comparison runner against PR 69's numeric code and the stress test are kept outside the
  repository with their outputs; the tables above are their results.
