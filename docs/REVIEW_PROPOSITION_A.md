# Proposition A: one page for reviewers

For [discussion 37](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/discussions/37).
The statement is [Proposition A](RESEARCH_FEASIBLE_GERM_LAW.md#proposition-a) of
the feasible-germ note. The two steps that reviews flagged are written out in
[the companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md). Neither document has
been independently reviewed.

**In short.** At a simple vertex, let $q_\Gamma$ be the least ratio
$`\mathrm{ord}\,R/\mathrm{ord}\,D`$ over real arcs of the cornered polar set
$\Gamma$ along which $R\gt0$. Then the response $\Delta(s)$ has exponent
$1/(1-q_\Gamma)$ when $q_\Gamma\lt1$, and is zero for small $s$ otherwise. No
sign conditions on Newton data are needed.

## Hypotheses

- **Global.** $P\subset\mathbb R^n$ is a bounded polyhedron, $F,G$ are
  continuous on $P$, and $v$ is the unique maximizer of $F$ on $P$. In the local
  form, $v$ is a strict local maximizer, and $\Delta$ and $\rho$ are taken over
  $P\cap\bar B(v,r)$.
- **Local.** $P$ is full-dimensional, $v$ is a simple vertex, and $F,G$ are
  real analytic near $v$. $D=F(v)-F$ and $R=G-G(v)$ are written in the inward
  edge chart, and $R\not\equiv0$.
- **Part 3.** $n=2$ and $`J=\partial_0R\,\partial_1D-\partial_1R\,\partial_0D\not\equiv0`$.
- **The procedure** ([Lemma T](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#lemma-t)).
  $D,R$ are polynomials over a real field with exact arithmetic, such as
  $\mathbb Q$. Also $R(0)=0$, $J\not\equiv0$, and $D\gt0$ on the closed
  quadrant near $0$ except at $0$.
- **Not assumed:** (N1), (N2), nondegeneracy, or an isolated critical point.

## Claim 1 · parts 1 and 2, any $n$

$\rho(t)$ is attained on $\Gamma\cup\lbrace0\rbrace$. If $q_\Gamma\lt1$, then
$\gamma=1/(1-q_\Gamma)$; if $q_\Gamma\ge1$, then $\Delta(s)=0$ for small $s$.
Please check:

1. Part 1: maximizers of $R$ on $\lbrace D\le t\rbrace$ lie in
   $\Gamma\cup\lbrace0\rbrace$, by the first-order condition on the open face of
   the maximizer. With one constraint this is the Lagrange rule, proved in the
   note without an outside reference.
2. The upper bound, steps U0–U10 of the companion: the set $A$, cut to a ball;
   its global subanalyticity; and the curve selection lemma in the version used,
   Lemma 2.2.3 of [Valette](https://arxiv.org/abs/2507.23622), which the
   companion restates: it gives a real-analytic arc for a globally subanalytic
   set and any point of its closure.
3. The lower bound, and the use of Theorem 2's dichotomy, which needs the
   finite-order hypothesis from Łojasiewicz's inequality.

## Claim 2 · part 3 and the procedure, $n=2$

The Newton–Puiseux procedure terminates and returns each real half-branch of
$\Gamma\cap\lbrace R\gt0\rbrace$ once, with the leading terms of $R$ and $D$
along it. Hence $q_\Gamma=\min_\beta\alpha_\beta/\delta_\beta$, with
$q_\Gamma=\infty$ and $\Delta(s)=0$ for small $s$ when there is no branch, and,
when $q_\Gamma\lt1$,
$B=\max\lbrace a_\beta b_\beta^{-q_\Gamma}:\alpha_\beta/\delta_\beta=q_\Gamma\rbrace$,
the maximum over the branches that attain $q_\Gamma$. When $q_\Gamma\ge1$ there
is no power-law response and no $B$. Please check, in Lemma T:

1. Step 1: the nodes of the tree are clusters of Puiseux roots, and $N_\nu$ is
   the least common denominator of the exponents found so far.
2. (F3) and Step 2: contact orders are at most
   $`\frac12\mathrm{ord}_{c_0}\mathrm{Disc}_{c_1}(f)`$, which bounds the depth.
3. Step 3: after separation the chain is unramified, and the leaf test passes
   once $`e_\nu\ge\max(\mathrm{ord}\,R,\mathrm{ord}\,D)`$ along the branch.
4. Steps 5–7: every branch is found, none twice, and the result is the germ of
   $\Gamma\cap\lbrace R\gt0\rbrace$.

## Scripts

From the repository root:

```bash
python experiments/feasible_side_polar_check.py            # exact, standard library: the six table rows
python -m pytest -q tests/test_feasible_germ_check.py     # includes the table rows
python -m pip install sympy==1.14.0 mpmath==1.3.0
python experiments/feasible_side_polar_branches.py --quick  # exact segment counts against the procedure, about 2 minutes
python experiments/feasible_side_polar_numeric.py --quick   # the rule against direct maximization, about 8 minutes
```

The last two also run in CI, in the optional workflow
[`feasible-germ-numeric`](../.github/workflows/feasible-germ-numeric.yml),
apart from the main suite. Their agreement is evidence, not proof.

## Not claimed

- A finite procedure for $n\ge3$.
- The procedure for analytic data that are not polynomials. The note's remark
  reaches the exponent and $B$ through Theorem 2 instead.
- Priority. The related-work search was short, and the Jongen–Jonker–Twilt
  paper was read only in its abstract.

**Most useful replies:** a gap in Step 1 or Step 3 of Lemma T, a problem with
the version of curve selection, or prior work that states Proposition A or
Theorem 3.
