# From Fisher-controlled factorization to the germ law

**Research note** · 26 December 2026 · written against `main` at `1db47ad` · not independently reviewed

This note connects the repository's two halves. The older half is the work cited as

> Koch, B. (2026). *Extremal Selection as an Operational Substitute for Coexponentials: Fisher-Controlled Factorization* (Version 0.1.0) [Computer software]. https://github.com/bbis-ops/Hypersurface-Categorical-Polytope

and the newer half is the face-selection and feasible-germ law ([FORMAL_FACE_SELECTION.md](FORMAL_FACE_SELECTION.md), [RESEARCH_FEASIBLE_GERM_LAW.md](RESEARCH_FEASIBLE_GERM_LAW.md)) with its calculator.
Labels: **proved** (proof here or in the cited note), **checked** (exact or independent numerical computation, scripts in [`experiments/fisher_germ_bridge/`](../experiments/fisher_germ_bridge/)), **refuted**, **open**, **analogy** (a motivating comparison, not a theorem).

## 0. The answer

| Question | Answer | Status |
| :--- | :--- | :--- |
| Is the Fisher factorization gap a germ response $\Delta(s)$? | Yes. With the factorized (blockwise) optimum as the base point and the coupling as the perturbation, the gap of the independent block solve **equals** $\Delta(s)$ for every admissible $s$, not only asymptotically. | proved (§2) |
| Its exponent and constant | $\Delta(s)=\tfrac12s^2\,g^\top(D+sE)^{-1}g$ with $g=Ev$; law $q=\tfrac12$, $\gamma=2$, $C=\tfrac12g^\top D^{-1}g$. | proved, checked |
| The legacy one-pass gap | $\Delta(s)-\Delta_{\text{slice}}(s)$, a difference of two germ responses (two blocks, diagonal inside each block). Not a germ response when a block has internal coupling. | proved, checked |
| Does face selection occur in the legacy model? | No. Its factorized optimum is interior, the most degenerate case of the law (Morse, $q=\tfrac12$). Face selection starts when the blockwise optimum sits on the boundary of a Cartesian box, which is the legacy V.1–V.14 example; fractional exponents start when a block is flat. | proved, checked (§3) |
| Old $\Phi(\varepsilon)$ | Right exponent ($\varepsilon^2\propto s^2$), wrong constant: $\Phi/\text{gap}\to0.7071$ and $1.1400$ on the legacy examples, and $\Phi$ changes when the coordinates move while the gap does not. | checked (§4, §5) |
| Coexponential obstruction | Has **no** counterpart on the germ side. What does carry over exactly is the distributive structure: union of cones acts on $\Delta$ by max, a product of blocks with separable data by addition. The missing left adjoint exists in every ordered shadow the law uses. | proved (elementary) + analogy (§6) |
| README caveat "different objects" | Keep it. Add one exact sentence about the gap, one about max/plus (§6.4). | proposal |
| Toy sheaf | Replace by closed cones of directions with laws as sections: restriction lowers the law, gluing is an exact max, products of blocks multiply laws. | proved (structure), prototype (§7) |

## 1. The legacy quantities, precisely

From `categorical_polytope/fisher_factorization.py`, `formal_bounds.py`, `sheaf_certificate.py`, `presheaf_site.py` at `1db47ad`:

- **Objective.** $Q(\theta)=c^\top\theta-\tfrac12\theta^\top F\theta$ with $F=D+E$, $D$ the block-diagonal part of the Fisher matrix and $E$ the off-diagonal blocks (`QuadraticJointObjective`). `build_block_fisher` puts $D=d\,I$ and the same coupling $\varepsilon$ in every cross entry.
- **Factorization gap.** `factorization_analysis` returns $Q(\theta^\star)-Q(z)$, where $\theta^\star=F^{-1}c$ and $z$ is **one coordinate pass from zero** (`separable_block_optimization`, Gauss–Seidel). FORMAL_THEOREMS.md Corollary 2.1 also uses the **independent block solve** $z_0=D^{-1}c$.
- **$\varepsilon$** = $\lVert E\rVert_F/\lVert D\rVert_F$ (`normalized_leakage`, whole off-diagonal matrix).
- **$\Phi(\varepsilon)$** = $\tfrac12(\varepsilon^2/\lambda_{\min}(D))\,\lVert\theta^\star\rVert^2\,\lVert D\rVert_F$ (`leakage_gap_bound`, `TheoremConstants.Phi`). **$\delta(\varepsilon)$** is defined as $\Phi(\varepsilon)$. **$\varepsilon_0$** = $\min(0.25,\lambda_{\min}(D)/(\text{slope\_sum}+\text{curvature}))$ with user-supplied constants. `certify_suboptimality` compares a supplied gap with $\Phi$; the repository already records that $\Phi$ is not an upper bound (ORIGINAL_NOTE_REVIEW.md §2).
- **Toy sheaf.** Stalks are integer sizes; each object's section is $(\varepsilon,\Phi,\delta)$ of a fixed 4×4 model with coupling divided by the stalk size; restriction maps copy sections; `gluing_ok` accepts a 35 % relative difference in $\varepsilon$; the global $\varepsilon$ is the max over objects. At coupling 0.1 both default sites report `gluing_ok = False` (V's $\varepsilon$ differs from UV's by 100 %).

## 2. The Fisher gap is a germ response

Germ-law notation: $P$ feasible set, $v$ the unique maximizer of $F$ on $P$, $D(x)=F(v)-F(v+x)$, $R(x)=G(v+x)-G(v)$, $\Delta(s)=\max(sR-D)$.

**Theorem B1 (proved).** Let $D\succ0$ be block diagonal, $E=E^\top$ with zero diagonal blocks, and $D+sE\succ0$. Put

$$
F(\theta)=c^\top\theta-\tfrac12\theta^\top D\theta,\qquad G(\theta)=-\tfrac12\theta^\top E\theta,\qquad v=D^{-1}c,\qquad g=Ev.
$$

Then $F+sG$ is the joint objective at coupling $s$, $v$ is the independent block solve, and

$$
\boxed{\max(F+sG)-(F+sG)(v)=\Delta(s)=\tfrac12\,s^2\,g^\top(D+sE)^{-1}g .}
$$

*Proof.* $D(x)=\tfrac12x^\top Dx$ and $R(x)=-g^\top x-\tfrac12x^\top Ex$, so $sR-D=-s\,g^\top x-\tfrac12x^\top(D+sE)x$, a concave quadratic whose maximum is the displayed value. $\square$

Consequences (proved):
- The germ law at $v$ is $q=\tfrac12$, $B=\sqrt{2g^\top D^{-1}g}$, $\gamma=2$, $C=(1-q)q^{q/(1-q)}B^{1/(1-q)}=\tfrac12g^\top D^{-1}g$. $C=0$ exactly when $Ev=0$; then $\Delta\equiv0$ (the blockwise optimum is already joint-optimal).
- The quadratic part $-\tfrac12x^\top Ex$ of the coupling never enters $C$. This is PR 48's Theorem A (branch `claude/taylor-truncation-bound`, not merged): here $L=2$, so $D$ is needed to degree $\lfloor L\rfloor=2$ and $R$ to degree $\lfloor qL\rfloor=1$.
- **Against Corollary 2.1.** With $K=D^{-1/2}ED^{-1/2}$ and $w=D^{1/2}v$, $C=\tfrac12\lVert Kw\rVert^2\le\tfrac12\lVert K\rVert^2\,c^\top D^{-1}c$, which is Corollary 2.1's leading term. Equality iff $w$ is a top singular vector of $K$. Counterexample: $C=1/4$, bound $1/4$ (sharp). Legacy demo: $C=109/4=27.25$, bound $28.5$.

**Theorem B2 (proved).** With two blocks $A,B$ and $D$ diagonal inside each block (the `build_block_fisher` layout), one coordinate pass from zero gives $z=(v_A,\ \arg\max_{\theta_B}(F+sG)(v_A,\theta_B))$, and

$$
Q(\theta^\star)-Q(z)=\Delta(s)-\Delta_{\text{slice}}(s),\qquad \Delta_{\text{slice}}(s)=\max_{x_A=0}(sR-D)=\tfrac12s^2g_B^\top D_B^{-1}g_B,
$$

with leading constant $C_{\text{pass}}=\tfrac12g_A^\top D_A^{-1}g_A$. *Proof.* The first block's coordinates see the others at 0 and decouple, so they land on $v_A$; the second block then maximizes exactly on the slice through $v_A$; $E_{BB}=0$. $\square$

**Where it stops being a germ response (checked).** With coupling inside a block, the coordinate pass does not reach $v_A$, and its gap does not vanish as $s\to0$ (the "general blocks" example: pass gap $/(C_{\text{pass}}s^2)$ = 884, 9.4·10⁴, 9.4·10⁶ at $s$/10, /100, /1000). The independent block solve still obeys B1 there. If the coupling had separable parts, the blockwise optimum would move with $s$, and the gap would be a response for an $s$-dependent base; the legacy model avoids this because $E$ has zero diagonal blocks.

## 3. Constraints: where face selection begins

Put the blocks in a box $H=H_A\times H_B$ and maximize the separable base blockwise. The blockwise optimum $v$ is now possibly a vertex or a face point, and the full law applies.

- **Strictly active vertex** (every inward slope of the base negative): $D$ has a positive linear part on every edge, so $R=O(\lvert x\rvert)=O(D)$ for any $C^1$ coupling and $\Delta(s)=0$ for small $s$ (Theorem 2, case 1, of the germ note; PR 48 needs $R$ to degree $\lceil L\rceil-1=0$). **The factorized answer is exactly optimal under small coupling.** Example $c=(4,4)$, $D=4I$, $H=[0,\tfrac12]^2$, $G=-\theta_0\theta_1$: KKT gives exactness for all $s\le4$. Proved; calculator "Δ(s) = 0"; direct maximization 0 at $s=0.1,\dots,0.001$.
- **Degenerate vertex** (zero inward slopes): $q=\tfrac12$, $C=\tfrac12\sup_y (g^\top y)_+^2/(y^\top Dy)$ over the cone of zero-slope directions. Example $c=(2,2)$: $\Delta(s)=s^2/(4(4+s))$, $C=1/16$. Mixed, $c=(4,2)$: $\Delta(s)=s^2/32$ exactly.
- **The legacy V.7 `face_bowl` example is this case.** The base $b+k+[1-(1-\lambda)^2]+[1-\sigma^2]$ is separable, the interaction couples $\lambda,\sigma$, and the corner has zero slopes. In the edge chart $D=c_0^2+c_1^2$, $R$ has linear part $\tfrac34(c_0+c_1)$, so $B=\tfrac34\sqrt2$ and $C=B^2/4=9/32$: the repository's Theorem 7.1 is Proposition K at $q=\tfrac12$. Checked: calculator $\Theta(s^2)$, direct ratio 0.99975 at $s=10^{-3}$.
- **Flat blocks give other exponents.** Base $-\theta_A^4-\theta_B^2$, coupling $\theta_A\theta_B$: at $v=(0,0)$, $\Delta\sim s^4/64$ (smaller than the $\varepsilon^2$ intuition); at $v=(0,1)$ the coupling has a linear term in the flat block and $\Delta\sim\tfrac{3}{4^{4/3}}s^{4/3}$ (larger). Checked: calculator exponents $4$ and $4/3$, direct ratios 0.99993 and 1.000003.

So for factorization problems the exponent spectrum is the germ law's: quadratic Fisher models give only $\gamma=2$ or no response; flat blocks give the rest.

## 4. Checks

Every example was run three ways: the closed form (Fractions), the gitcalculator on each orthant piece of the tangent cone (glued by max, §7), and direct maximization independent of both (numpy solve for interior quadratics; log-grid plus zoom on the original box otherwise).

| Example | Exact gap | Law | Calculator (glued) | Direct, smallest $s$ |
| :--- | :--- | :--- | :--- | :--- |
| Counterexample $F=\begin{psmallmatrix}4&1\\1&4\end{psmallmatrix}$, $c=(4,4)$, independent solve | $1/5$ = B1 | $\gamma=2$, $C=1/4$ | pieces: 0, 2, 2, 2 → 2 | 0.99971 ($s=10^{-3}$) |
| same, one pass | $3/40=1/5-1/8$ = B2 | $C_{\text{pass}}=1/8$ | — | legacy code 0.0749999…; ratio 0.99950 at $s/1000$ |
| Legacy demo, $\varepsilon=1/20,3/20,7/20$, independent | $103/1584$, $9/16$, $3283/816$ = B1 | $C=109/4$ | — | numpy equal to 1e-15 |
| same, one pass | $9409/158400$, $819/1600$, $305809/81600$ = B2 | $C_{\text{pass}}=25$ | — | legacy code equal to 1e-15 |
| Box, strictly active | 0 for $s\le4$ | none | 0 | 0 |
| Box, degenerate / mixed | $s^2/(4(4+s))$ / $s^2/32$ | $C=1/16$ / $1/32$ | 2 / 2 | 0.99975 / 0.999999 |
| V.7 face_bowl | — | $C=9/32$ | 2 | 0.99975 |
| Flat block, $v_B=0$ / $v_B=1$ | $s^4/64$ / — | $C=1/64$ / $3/4^{4/3}$ | 4 / 4/3 | 0.99993 / 1.000003 |

$\Phi$ against the gap as $s\to0$ along each legacy example (`exact_quadratic.py`): $\Phi/\text{pass gap}\to0.70711$ (counterexample: below the gap, so $\Phi$ fails even asymptotically) and $1.13995$ (demo). The ratio is a constant, so the exponent is right and the constant is not.

## 5. Germ criteria

### 5.1 Which quantities are germ quantities

| Quantity | Determined by the germ at $v$? | Invariant when the coordinates change? | Scales with $(F,G)\to(aF,aG)$? |
| :--- | :--- | :--- | :--- |
| $\Delta(s)$ for small $s$ | yes, by localization; finitely many jet terms (Theorem 2; PR 48) | yes, exactly: pulling back along a map of the cone germ leaves $\rho$ unchanged | yes, $\Delta\to a\Delta$ |
| $q$, zero response | yes | yes | unchanged |
| $B$, $C$ | yes | yes | $C\to aC$ |
| legacy gap (independent solve) | yes (it is $\Delta$) | yes | yes |
| $\varepsilon$ | 2-jet only | **no**: $\theta_A\to2\theta_A$ moves $\varepsilon$ from 0.25 to 0.1715 with the same gap 1/5 | unchanged |
| $\lVert K\rVert$, $K=D^{-1/2}ED^{-1/2}$ | 2-jet | under block-linear changes, yes | unchanged |
| $\Phi=\delta$ | **no**: reads $\lVert\theta^\star\rVert$, the distance to an arbitrary origin | **no**: rescaling 0.0566 → 0.0485; moving the origin to $(1,0)$: 0.0566 → 0.0301 | **no** (unchanged while the gap scales) |
| toy sheaf stalks | no germ input at all (integer sizes) | — | — |

All checked by `exact_quadratic.py`; the germ-side invariances are proved (Theorem 1 of the germ note, "coordinates do not enter").

### 5.2 How the law behaves under germ operations

Checked by `algebra_checks.py` against the calculator and direct maximization; each rule proved by comparing sublevel sets as in Theorem 2.

| Operation | Effect on the law | Example (checked) |
| :--- | :--- | :--- |
| $D\to uD$, $u$ a positive unit | $q$ kept, $B\to u(v)^{-q}B$, $C\to u(v)^{-q/(1-q)}C$ | $u=2+c_1$: $C_1/C_0=0.7937005260=2^{-1/3}$ |
| $R\to uR$, $u$ a positive unit | $q$ kept, $B\to u(v)B$ | $u=3+c_0$: $C\to3^{4/3}C$; direct 1.019 at $s=10^{-4}$, slowly toward 1 |
| $D\to D+h$, $h=o(D)$ | law kept | $h=c_0^5$ |
| $D\to D+h$, $h=O(D)$ only | $q$ kept, $B$ may change | $h=c_0^2c_1$, $R=c_0c_1$: $B$ 0.6204 → 0.4676 |
| $R\to R_1+R_2$ | $q\ge\min(q_1,q_2)$ always (subadditivity of $\rho$); law of $R_1$ kept exactly if $q_1<q(\lvert R_2\rvert)$ | $c_0+c_0c_1$, $c_0+c_1^2$: law of $c_0$ |
| cancellation | $q$ can exceed the min | $(c_0-c_1)+(c_1-c_0)$: each $q=\tfrac12$, sum none |
| negative summand | $q$ can exceed the min | signed channel: $c_0c_1^2$ has $q=\tfrac12$, $-c_0^2$ none, sum $q=\tfrac23$, $C=1/432$ |
| equal $q$, no cancellation | only $B\le B_1+B_2$ | $c_0+c_1$ on $c_0^2+c_1^2$: $B=\sqrt2<2$ |
| $R_1R_2$, both $\ge0$ | $q\ge q_1+q_2$; equality for monomials over a sum of pure powers; **strict** in general | $D=c_0^6+c_0^2c_1^2+c_1^6$: $q(c_0)=q(c_1)=\tfrac16$, $q(c_0c_1)=\tfrac12>\tfrac13$ |
| $D\to D^2$ | $q\to q/2$, $B$ kept ($\rho(t)\to\rho(\sqrt t)$) | $\gamma$ 4/3 → 8/7 |

Under the sign conditions (N1), (N2) of the germ note's Theorem 3, $q=\min_w \mathrm{ord}_w R/\mathrm{ord}_w D$, and $\mathrm{ord}_w$ is a valuation: it turns products into sums and sums into minima. The law is therefore a **tropicalization** of the germ ring, exact on monomials and only an inequality once cancellation, negative parts or different Newton faces are involved. The ring operations do not pass to laws; the cone operations do (§5.3).

### 5.3 Gluing and products: the structure the laws form

- **Union of cones** (any data): $\Delta_{\sigma\cup\tau}(s)=\max(\Delta_\sigma(s),\Delta_\tau(s))$ for every $s$, because $\Delta$ is a maximum over the set. Proved; checked on the counterexample's four quadrants ($s^2/(4+s)$ on $(-,-)$, $s^2/8$ on two others, 0 on $(+,+)$).
- **Product of cones with separable data** $D=D_A+D_B$, $R=R_A+R_B$: $\Delta_{A\times B}=\Delta_A+\Delta_B$ for every $s$, since $sR-D$ separates; the profiles combine by sup-convolution. Proved; checked to relative error $3\cdot10^{-16}$.
- **Distributivity**: $\Delta_A+\max(\Delta_B,\Delta_{B'})=\max(\Delta_A+\Delta_B,\Delta_A+\Delta_{B'})$, the image of $A\times(B\cup B')=(A\times B)\cup(A\times B')$.

So response functions form $(\{\Delta\ge0\},\ +,\ \max)$, the positive cone of a lattice-ordered group of functions (max-plus structure with 0 as the unit of both). Leading laws $\ell\in\{0\}\cup\{(\gamma,C)\}$, ordered by response size ($\gamma$ smaller, or equal $\gamma$ and $C$ larger), inherit it: **join** = the larger law (gluing: $q=\min$, $B=\max$ among pieces at the min), **product** = the smaller $\gamma$, adding $C$ on a tie. The leading-law map preserves both. Max is not a ring operation, and it does not act on germs; it acts on cones.

## 6. The coexponential

### 6.1 What does not carry over (proved)

The obstruction (FORMAL_THEOREMS.md §0) is that for nonempty $A$ the functor $A\sqcup-$ on **Set** has no left adjoint: $\mathrm{Hom}(L,1)$ has one element and $\mathrm{Hom}(Y,A\sqcup1)$ at least two. It uses that Hom-sets have several elements. In every **thin** shadow the left adjoint exists:

- **Subobjects / closed cones.** For closed $Z$: $Y\subseteq A\cup Z\iff\overline{Y\setminus A}\subseteq Z$. Closed sets form a co-Heyting algebra; the coexponential is the closed difference.
- **Values / laws.** In a complete chain, $y\le a\vee z\iff(y\ \text{if}\ y>a,\ \text{else}\ \bot)\le z$.

The germ law lives only in these shadows (cones of directions, ordered values). So the obstruction has **no** germ-side counterpart, and Proposition H.1 (localization does not depend on whether a coexponential exists) is consistent with this.

### 6.2 What carries over exactly

The categorical vocabulary that does survive is the distributive one:

| Set (motivation) | Germ side (exact) |
| :--- | :--- |
| product $A\times B$ of parameter blocks | product of cones; separable data give $\Delta_A+\Delta_B$ |
| coproduct $A\sqcup B$ | union of cones; $\Delta=\max$ |
| distributivity | $a+\max(b,c)=\max(a+b,a+c)$ |
| exponential $(-)^A$ | residuation of $+$ (on $[-\infty,\infty]$) |
| missing coexponential | closed difference of cones; only an inequality on $\Delta$: $\Delta_{\overline{Y\setminus A}}=\Delta_Y$ whenever $\Delta_Y>\Delta_A$ |

The last row is the precise sense in which **extremal selection substitutes for the coexponential**: when one piece of a cover carries the larger response, the response of the whole equals that piece's response, and the rest can be dropped. Face selection is this rule applied to the faces of the tangent cone. This reading is an analogy built on proved facts; it is not an adjunction on Set.

### 6.3 Fisher control, restated

Fisher off-diagonal leakage controls factorization exactly through B1: the gap is $\tfrac12s^2g^\top(D+sE)^{-1}g$, and the intrinsic size is $\lVert Kw\rVert$, not $\varepsilon$. On a box the control can be total (strictly active vertex: zero gap below a positive threshold) or absent at first order (degenerate vertex: threshold zero, as in V.1–V.14).

### 6.4 Proposed README wording (not applied)

In "Earlier categorical and optimization theory (encoded)", after the sentence ending "remain different mathematical objects", add:

> One link is exact. If a separable objective is coupled with strength $s$, the loss of the blockwise optimum is the germ response $\Delta(s)$ at that optimum; for the Fisher quadratic it equals $\tfrac12s^2(Ev)^\top(D+sE)^{-1}(Ev)$, so the face-selection law gives the factorization gap's exponent and constant ([bridge note](docs/RESEARCH_FISHER_GERM_BRIDGE.md)). Unions of cones of directions act on $\Delta$ by max and products of blocks by addition, as coproducts and products do in the motivation. The coexponential has no counterpart: it is missing for sets, while the cones and values the law uses do have the matching difference operation.

A matching sentence for the cited work's abstract (CITATION.cff is not edited): "Extremal selection is made exact by the face-selection law: the factorization gap is the germ response at the blockwise optimum."

## 7. An exact site to replace the toy

Sketch only; the legacy files are unchanged. Prototype: [`experiments/fisher_germ_bridge/cone_site.py`](../experiments/fisher_germ_bridge/cone_site.py).

- **Site.** Closed polyhedral subcones $\sigma\subseteq T_vP$; covers are finite families with union $\sigma$.
- **Sections.** The law $\ell(\sigma)$ of $(D,R)$ on $\sigma$, computed by the calculator on each simple-vertex piece.
- **Restriction.** $\sigma'\subseteq\sigma$ gives $\ell(\sigma')\le\ell(\sigma)$ (a monotone map, not a copy).
- **Gluing.** $\ell(\bigcup\sigma_i)=\bigvee\ell(\sigma_i)$, exactly. Equivalently, the presheaf of certificates $\mathcal C(\sigma)=\{U:\ \ell(\sigma)\le U\}$ is a sheaf for finite covers: $\mathcal C(\bigcup\sigma_i)=\bigcap\mathcal C(\sigma_i)$. This replaces the 35 % tolerance with equality and makes the toy's "global $\varepsilon$ = max" a theorem.
- **Products.** Separable data on $\sigma_A\times\sigma_B$: $\ell=\ell_A\otimes\ell_B$.
- **Interior points.** An interior optimum (the legacy Fisher case) is handled by covering $\mathbb R^n$ with orthants, which is how §4 ran the calculator on it.

Prototype output: quadrant laws $0,(2,\tfrac18),(2,\tfrac18),(2,\tfrac14)$ glue to $(2,\tfrac14)$, the exact law; distributivity holds on $c_0^4+x_1^2$, $R=c_0+x_1$; the tie $(2,\tfrac14)\otimes(2,\tfrac14)=(2,\tfrac12)$ matches direct maximization.

## 8. Status of every claim

| Claim | Status |
| :--- | :--- |
| B1: independent-solve gap $=\Delta(s)$, closed form, law | proved; checked (7 legacy instances, Fractions = numpy to 1e-15) |
| B2: one pass $=\Delta-\Delta_{\text{slice}}$ (two blocks, diagonal inside blocks) | proved; checked; fails with in-block coupling (checked) |
| Corollary 2.1 leading term is sharp iff $w$ is a top singular vector of $K$ | proved |
| Strictly active box vertex: zero gap for small $s$ | proved; checked |
| V.7's $9/32$ is Prop K at $q=\tfrac12$ | proved; checked |
| $\Phi$: right exponent, non-intrinsic constant, not an asymptotic upper bound | checked |
| Unit, higher-order, sum and product rules of §5.2 | proved (comparison of sublevel sets); checked |
| Strict superadditivity of $q$ under products | checked (one example; calculator and direct) |
| Max gluing, additive products, distributivity | proved; checked |
| Thin shadows have the left adjoint of join | proved (elementary) |
| Extremal selection as the coexponential's substitute | analogy built on §6.1–6.2 |
| Proposition K itself | proved in project notes, not merged, not independently reviewed |
| Theorem 3 of the germ note, PR 48 | proved there, not independently reviewed; PR 48 not merged |
| Germ laws for $n\ge3$ factorization problems beyond the examples | open |

## 9. Reproduce

From the repository root:

```bash
python experiments/fisher_germ_bridge/exact_quadratic.py   # §2, §4, §5.1
python experiments/fisher_germ_bridge/calc_examples.py     # §3, §4
python experiments/fisher_germ_bridge/algebra_checks.py    # §5.2, §5.3
python experiments/fisher_germ_bridge/cone_site.py         # §7
```

Standard library plus numpy; the calculator is invoked as `python -m gitcalculator calc --json --budget quick`.
