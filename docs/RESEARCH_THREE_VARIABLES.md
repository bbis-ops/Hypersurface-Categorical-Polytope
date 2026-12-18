# The polar quotient in three variables

**Research note** · 13–14 December 2026 · not independently reviewed. Builds on [Proposition A](RESEARCH_FEASIBLE_GERM_LAW.md#proposition-a) (PR 42) and [Lemma T](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#lemma-t) (PR 46), and uses Theorem A of the truncation note (`docs/RESEARCH_FEASIBLE_GERM_TRUNCATION.md`, added by [PR 48](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/48) on a separate branch, so the file is not on this branch). Scripts and output are in [`experiments/three_variables/`](../experiments/three_variables/).

## 1. The answer

**Yes, there is a finite procedure, and it does not need corner-preserving charts.** The map $\Phi=(D,R)$ sends the cornered polar set $\Gamma$ onto a *plane curve germ* in the quadrant $t\gt 0,\ r\gt 0$, in any number of variables (Proposition C). So

$$
q_\Gamma=\min_\beta q_\beta,\qquad B=\max\lbrace a_\beta:\ q_\beta=q_\Gamma\rbrace\quad(q_\Gamma\lt 1),
$$

where $\beta$ runs over the half-branches $r=a_\beta t^{q_\beta}(1+o(1))$ of that image curve. For polynomial data the image curve lies on an explicit plane curve $P(t,r)=0$, obtained by elimination, whose Newton polygon lists finitely many candidate leading terms $(q,a)$ exactly. The only step that is not a two-variable Newton polygon computation is deciding which candidates are *realized* by real points of the open faces (the lifting step, §4.3).

| Claim | Status |
| :--- | :--- |
| A finite procedure exists for polynomial data, any $n$ | Proved, but only in the trivial sense: $\rho$ is semialgebraic, so quantifier elimination gives its leading term (§2). Not practical. |
| Proposition C: $\Phi(\Gamma)$ is a plane curve germ; $q_\Gamma$ and $B$ are its smallest slope and largest leading coefficient | Proved here (short proof, §3), given Proposition A part 1 (proved in full in the note's proof and in §4 of the degenerate-corners note, [PR 47](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/47); not independently reviewed) |
| Elimination gives $P_I\not\equiv0$, and every realized leading term is among the Newton-polygon candidates of $P_I$ | Proved here (§4.1–4.2) |
| Lemma S: a surface of polar points can be replaced by a curve for the lifting step | Proved here (§4.4) |
| Exact lifting step (§4.3): birational plane model plus Lemma T | Sketched, not implemented |
| `polar3.py` selects the realized candidate numerically (exact fibers at $t_0=10^{-6},\dots,10^{-12}$, ball-arithmetic roots) | Implemented; evidence, not proof |
| Agreement with theory-free maximization of $sR-D$ on 12 constructed examples and 10 seeded random pairs | All 22 agree: the 12 exact answers, and the 10 numerical answers of the rewritten fallback (§4.3, §5), three of them checked against hand-derived values. The first version of the fallback got 3 of those 10 wrong |
| The Collins–Greenleaf–Pramanik horn charts as cornered charts | They are not corner-preserving as stated: the theorem starts with an orthogonal change of coordinates, and the last coordinate is translated. When no rotation is needed they can be made so, but they give no better procedure and no direct handle on $B$ (§6) |

In two variables Proposition C reproduces the note's formula $B=\max a_\beta b_\beta^{-q_\Gamma}$ (the image of a polar half-branch with $R\sim a\tau^\alpha$, $D\sim b\tau^\delta$ is $r\sim ab^{-q}t^{q}$), and it removes the hypothesis $J\not\equiv0$ of Proposition A part 3.

## 2. Setting, and why "finite" alone is cheap

As in the note (§1 and §4 there): $P$ is a polyhedron with simple vertex $v$, in the edge chart the feasible germ is the orthant $O=\mathbb R^n_{\ge0}$, $D\ge0$ vanishes on $O$ near $0$ only at $0$, $R(0)=0$, and $\rho(t)=\max\lbrace R(c):c\in O\cap\bar B_\delta,\ D(c)\le t\rbrace$. For an open face $S_I$, $\Gamma_I$ is the set of $c\in S_I$ where $`d(R|_{S_I})`$ and $`d(D|_{S_I})`$ are linearly dependent, and $\Gamma=\bigcup_I\Gamma_I$. Proposition A part 1 (proved in full in the note) says every point attaining $\rho(t)$ lies in $\Gamma\cup\lbrace0\rbrace$.

For polynomial $D,R$ with real algebraic coefficients, $\rho$ is a semialgebraic function of $t$ (Tarski–Seidenberg, Theorem 1.5 of [Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0)), so its Puiseux leading term, and with it the case of Theorem 2, $q$ and $B$, can be computed by cylindrical algebraic decomposition. That settles existence of *some* finite procedure in every dimension, without polar sets. It is doubly exponential in $n+1$ variables and gives no structure, so the real question is a procedure of Lemma T's kind: elimination plus Newton–Puiseux in two variables. That is what the rest of this note gives.

## 3. The image of the polar set is a plane curve

<a id="prop-c"></a>

**Proposition C.** Let $D,R$ be polynomials (or Nash functions) near $0$, in the setting above, any $n$. Then:

1. $C:=\Phi(\Gamma\cap\bar B_\delta)$ is a semialgebraic subset of $\mathbb R^2$ of dimension at most $1$.
2. Near $(0,0)$, $C\cap\lbrace r\gt 0\rbrace$ is a finite union of half-branches $\beta$ with $t\gt 0$, each of the form $r=a_\beta t^{q_\beta}(1+o(1))$ with $q_\beta\in\mathbb Q_{\gt 0}$ and $a_\beta\gt 0$, real algebraic when $D$ and $R$ have real algebraic coefficients. (Otherwise it need not be: with $D=c_0^2+c_1$ and $R=\pi c_0$, the half-axis $c_1=0$ gives $r=\pi t^{1/2}$.)
3. $\rho(t)=\max\bigl(\lbrace0\rbrace\cup\lbrace r:(t',r)\in C,\ t'\le t\rbrace\bigr)$ for small $t$. Hence, if there is no half-branch, $\Delta\equiv0$ for small $s$; otherwise $q:=\min_\beta q_\beta$ equals $q_\Gamma$, Theorem 2 case 2 holds iff $q\lt 1$, and then $\rho(t)\sim Bt^q$ with $B=\max\lbrace a_\beta:q_\beta=q\rbrace$.

*Proof.* (1) By the $C^1$ cell decomposition theorem (van den Dries–Miller 4.2, in the o-minimal structure of semialgebraic sets), each $\Gamma_I\cap\bar B_\delta$ is a finite union of $C^1$ cells $M$. Each is a connected semialgebraic $C^1$ submanifold of $S_I$, and a coordinate projection $\pi$ maps it $C^1$-diffeomorphically onto an open cell $U$ (their note after the definition of cells). For $c\in M$, $T_cM\subset T_cS_I$, so $`d(\Phi\vert_M)_c`$ is the restriction of $`d(\Phi\vert_{S_I})_c`$, whose rank is at most $1$ because $c\in\Gamma_I$. So every value of the semialgebraic $C^1$ map $\Phi\circ(\pi\vert_M)^{-1}:U\to\mathbb R^2$ is critical, and by the definable Sard theorem (Ioffe, Theorem 1) its image $\Phi(M)$ has dimension at most $1$. A finite union keeps this.

(2) $D\gt 0$ on $\Gamma\setminus\lbrace0\rbrace$ near $0$, so $C$ meets $\lbrace t=0\rbrace$ near the origin only at $(0,0)$. A one-dimensional semialgebraic germ at $(0,0)$ is a finite union of half-branches $\gamma((0,\tau_0))$, each with $\gamma=(t,r)$ real-analytic and $\gamma(0)=(0,0)$. Semialgebraic sets are semianalytic, so this is Lemma 6.3(1) of [Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0), as they use it in the proof of their Theorem 6.1(1). On one with $r\gt 0$ both coordinates are positive with leading terms $b\tau^{\delta}$, $a\tau^{\alpha}$, so $r=ab^{-\alpha/\delta}t^{\alpha/\delta}(1+o(1))$. Points of $\Gamma$ with $|c|\ge\delta'$ have $D$ bounded below, so they do not reach the germ.

(3) The first formula is Proposition A part 1 rewritten through $\Phi$: $c$ with $D(c)\le t$ maps to $(t',r)$ with $t'\le t$. On a half-branch, $r$ is increasing in $t$ near $0$ (its leading term is $a t^q$ with $a,q\gt 0$), so the largest $r$ over $t'\le t$ on $\beta$ is $a_\beta t^{q_\beta}(1+o(1))$, and $\rho$ is the largest of finitely many such terms. If $q\ge1$, $\rho=O(t)$, which is case 1 of Theorem 2; if $q\lt 1$, $\rho/t\to\infty$, which is case 2 with this $q$ and $B$. Finally $q=q_\Gamma$: an arc in $\Gamma$ with $R\gt 0$ and order ratio $\alpha/\delta$ maps into a half-branch with exponent $\alpha/\delta$, so $q_\Gamma\ge q$; conversely, for a half-branch $\beta$ with $q_\beta=q$, $0$ is in the closure of the semialgebraic set $\Gamma\cap\Phi^{-1}(\beta)$, and the curve selection lemma gives a real-analytic arc in it with ratio $q$ (Lemma 2.2.3 of [Valette's survey](https://arxiv.org/abs/2507.23622); semialgebraic sets are globally subanalytic by his Examples 1.1.4 and 1.1.7). So Proposition A part 2 is not needed here. $\square$

Two remarks.

- **No dimension hypothesis.** $\Gamma$ may have components of dimension $\ge2$ (example E3 below: a whole surface of polar points). Their image is still a curve. This is why the hypothesis $J\not\equiv0$ of Proposition A part 3 is not needed: when $J\equiv0$ on a two-dimensional face, the face maps onto a curve.
- **Relation to known invariants.** For complex plane curves, the inclinations of Teissier's *jacobian Newton polygon* of $f$ relative to a line $\ell$ are the *polar quotients* (polar invariants) of $f$. When $\ell=X$ and $f$ is a $Y$-distinguished polynomial without multiple factors, that polygon is the Newton polygon, in the coordinates $(X,T)$, of the discriminant $`\mathrm{disc}_Y(f(X,Y)-T)`$ of the map $(X,f)$: Proposition 2.15 of Gwoździewicz–Lenarcik–Płoski, *Polar invariants of plane curve singularities: intersection theoretical approach*, [arXiv:0901.1552](https://arxiv.org/abs/0901.1552) (Demonstratio Math. 43, 2010), which cites Teissier (Invent. Math. 40, 1977; Paris VII 1980). For a pair of complex germs the same construction gives the jacobian Newton diagram of the pair, whose inclinations are its jacobian quotients, the ratios of the intersection multiplicities of the two functions with the branches of the jacobian curve: Maugendre, Ann. Fac. Sci. Toulouse (6) 7 (1998), 497–525, [§1.1 and Théorème 1.1](https://afst.centre-mersenne.org/item/AFST_1998_6_7_3_497_0.pdf), and Gwoździewicz, [arXiv:1103.3723](https://arxiv.org/abs/1103.3723), Theorem 2.1, both read in part. $P_I$ below is the real, cornered analogue for the pair $(D,R)$, restricted to the branches that are realized by real points of the open faces. I did not find this cornered version in the literature (searched only briefly).

## 4. Procedure P3 (polynomial data, rational coefficients)

### 4.1 Candidate curves and the eliminant

For each nonempty $I\subset\lbrace0,1,2\rbrace$, work on the face $c_j=0$ ($j\notin I$) in the variables $c_I$. Skip faces where $R\equiv0$.

- $|I|=1$: the half-axis is $\Gamma_I$; read the leading terms of $R$ and $D$ along it, as in the note.
- $|I|=2$: $\Gamma_I=\lbrace J_I=0\rbrace$ with $J_I$ the $2\times2$ Jacobian of $(R,D)$ in $c_I$, monomial factors removed. If $J_I\equiv0$, the whole face is polar; use Lemma S's curve $\lbrace\det(\nabla D,\nabla N_w)=0\rbrace$ for lifting.
- $|I|=3$: the three $2\times2$ minors $M_{01},M_{02},M_{12}$ of the Jacobian of $(R,D)$. Let $g=\gcd(M_{ij})$ with monomials removed. If $g$ is constant, $\Gamma_{012}=V(M)\cap S_{012}$. Otherwise $V(M)=V(g)\cup V(M/g)$: the residual curve $V(M/g)$, and the surface $V(g)$ of polar points, handled by Lemma S.

For each piece with generators $G$, compute

$$
(P_I)=\bigl(G,\ D-t,\ R-r,\ 1-z\textstyle\prod_{i\in I}c_i\bigr)\cap\mathbb Q[t,r]
$$

(one-dimensional part: the gcd of the generators). **$P_I\not\equiv0$ always.** The complex points of $V(G)$ in the torus are critical points of $\Phi_I:\mathbb C^{|I|}\to\mathbb C^2$ (rank $\le1$), and by Sard in characteristic $0$ (generic smoothness) their image lies in a proper Zariski-closed subset of $\mathbb C^2$; the elimination ideal defines its closure. The real image $\Phi(\Gamma_I)$ lies on $V(P_I)$.

Eliminating every variable except the two values is also how van Rooij, Vermeersch, Deferme and De Moor compute a Pareto front as an explicit algebraic relation in objective space, with the weights of the objectives as extra variables ([arXiv:2604.02806](https://arxiv.org/abs/2604.02806), version 1, April 2026; abstract read). $P_I$ differs in three ways: it is computed face by face, the inequalities $c_i\ge0$ enter as strata rather than as constraints, and only its Newton polygon at $(0,0)$ is used, because the response is local.

### 4.2 Candidates from the Newton polygon

On each compact edge of the Newton polygon of $P_I(t,r)$ with inclination $q\gt 0$ (terms $t^ir^j$ minimizing $i+qj$), take the positive real roots $a$ of the edge polynomial. Every half-branch $r=at^q(1+o(1))$ of $V(P_I)$ in the open quadrant makes its edge polynomial vanish at $a$, so the realized leading terms of Proposition C are among these candidates. This is the first step of Lemma T in the $(t,r)$ plane, with the "positive roots only" rule applying to both coordinates. A simple root of the edge polynomial carries exactly one branch, which is then real; a multiple root needs further Newton–Puiseux slides (Lemma T) to decide whether a real branch carries it.

### 4.3 Lifting: which candidates are realized

$V(P_I)$ can have real branches that Proposition C does not see: images of complex points of $V(G)$, of real points outside the open face, or of points far from $0$. Deciding realization is the one step that is not a plane Newton polygon.

- **Exact version (sketch, not implemented).** Choose a linear form $\ell=\lambda\cdot c$ such that $(t,\ell)$ maps the curve $V(G)$ birationally onto its image (generic $\lambda$ works; this is the usual shape lemma over $`\mathbb Q(t)`$). A lex Gröbner basis gives $Q(t,\ell)=0$ and $c_i=h_i(t,\ell)/h_0(t,\ell)$. Run Lemma T on $Q$, keeping real branches; along each, the leading terms of $c_i$ (sign and order) and of $R$ follow from enough terms of the Puiseux series, and Lemma T's termination argument bounds how many. Keep branches with all $c_i\gt 0$ and $c\to0$. This is finite and exact but I have not written or tested it, and the bookkeeping where $h_0$ vanishes on a branch needs care.
- **What `polar3.py` does.** For every piece (axis, polar curve, Lemma S curve) separately, at exact rational levels $t_0=10^{-6},10^{-8},10^{-10},10^{-12}$, it computes a lex Gröbner basis (Singular) of $(G,D-t_0)$ saturated by $\prod c_i$, encloses the roots with arb balls (python-flint) when the basis is in shape position, keeps real points with all $c_i\gt 0$ and $|c|\lt 0.5$, and records the largest $R$ on that piece. A real root is kept or rejected only when the signs of all its coordinates are certain; otherwise the fiber is recomputed at twice the precision, up to 1000 digits, and a level where a sign is still undecided is marked unreliable rather than read with points missing. If the piece has an eliminant, the candidate $(q,a)$ of that piece whose $at_0^q$ is closest to the fiber value at $t_0=10^{-12}$ is taken as realized when the two agree to 5% in $\log$, with $q$ and $a$ from the exact candidate. Otherwise (no eliminant, or no candidate explains the fibers) the piece is also solved at $t_0=10^{-14},\dots,10^{-24}$, $q$ is extrapolated from the local slopes of $\log\rho$ against $\log t$ (Aitken's $\Delta^2$ on consecutive slopes), and it is rounded only to a fraction whose denominator is at most the number $N$ of complex points of the fiber: the denominator of an edge slope of the Newton polygon of $P_I$ is at most $\deg_rP_I\le N$. Among those fractions within three times the spread of the last two extrapolations, the one with the smallest denominator is taken, and only if the spread is below $2\cdot10^{-3}$ and both extrapolations agree with it; otherwise the piece is reported as undetermined, and so is the example unless that piece clearly loses. $a$ is extrapolated the same way and reported with an error bar. The pieces are then combined: smallest $q$, then largest $a$. This is evidence, not proof: a realized branch that separates only below $10^{-24}$, or a true exponent whose denominator is not the smallest one in the window, would still mislead it.

### 4.4 Surfaces of polar points

<a id="lemma-s"></a>

**Lemma S.** Let $Z\subset S_I$ be a component of $\Gamma_I$ of dimension $2$, $n=3$ (or $Z=S_I$ for a two-dimensional face with $J_I\equiv0$), and $N_w=\sum_iw_ic_i^2$ with $w_i\gt 0$. Let $Z'$ be the set of regular points of $Z$ where $`d(D|_Z)`$ and $`d(N_w|_Z)`$ are dependent. Then:

1. Whenever a maximizer $p^\ast$ of $R$ on $\lbrace D\le t\rbrace$ lies in $Z$, another maximizer $m$ with $N_w(m)\le N_w(p^\ast)$ (so $|m|\le(\max w/\min w)^{1/2}|p^\ast|$) lies in $Z'\cup\mathrm{Sing}Z\cup\partial S_I$, and in the last case in $\Gamma$ of a smaller face.
2. Let $Z$ be irreducible. The weights $w$ for which $Z'$ contains a nonempty open subset of $Z_{\rm reg}$ form a proper linear subspace of $\mathbb R^3$. For all other $w$, $Z'$ has dimension $\le1$. (If $Z$ has several irreducible components, the bad $w$ form a finite union of proper subspaces.)

*Proof.* (1) The critical points of $`D|_{S_I}`$ in $Z$ form a set with empty interior in $Z$ (on an open subset of $Z_{\rm reg}$ where $`d(D|_{S_I})=0`$, $D$ would be locally constant on $Z$, and by analyticity on its irreducible component, which accumulates at $0$, where $D\to0$, while $D\gt 0$ on $Z$). Off that set, $`d(R|_{S_I})=\lambda\,d(D|_{S_I})`$, so the 2-form $`dR|_Z\wedge dD|_Z`$ vanishes on a dense subset of $Z_{\rm reg}$, hence on all of it. So $R$ is locally constant on the level curves of $`D|_Z`$ where $`d(D|_Z)\ne0`$; along a curve of critical points of $`D|_Z`$, writing $`D|_Z=t_\ast+u^ke(u,v)`$ with the curve $\lbrace u=0\rbrace$ and $e(0,v)\ne0$, the vanishing of the 2-form gives $`\partial_vR=0`$ at $u=0$, so $R$ is constant there too; and the remaining points of a level set are isolated. These three cases cover only regular points of $Z$, so the argument stays in $Z_{\rm reg}$. If $p^\ast\in\mathrm{Sing}Z$, take $m=p^\ast$. Otherwise let $`t_\ast=D(p^\ast)`$ and let $K$ be the connected component of $`Z_{\rm reg}\cap\lbrace D=t_\ast\rbrace`$ that contains $p^\ast$. Near each point of $K$, removing the isolated points leaves finitely many arcs, on each of which $R$ is constant, and each removed point is in the closure of the arcs next to it; since $R$ is continuous and $K$ is connected, $R$ is constant on $K$. The closure of $K$ is compact; take a point $m$ of it minimizing $N_w$. Then $`R(m)=R(p^\ast)`$ and $D(m)\le t$, so $m$ is also a maximizer, and $`N_w(m)\le N_w(p^\ast)`$ keeps it within $(\max w/\min w)^{1/2}|p^\ast|$ of $0$, so inside the ball for small $t$. A point of the closure of $K$ that is not in $K$ lies in $\mathrm{Sing}Z$ or outside $S_I$: $Z\cap\lbrace D=t_\ast\rbrace$ is closed in $S_I$, and a regular point of it in the closure of $K$ is in $K$, because semianalytic sets are locally connected. If $m\in\mathrm{Sing}Z$, it is already of the kind claimed. If $m\in Z_{\rm reg}$, then $m\in K$, and either $`d(D|_Z)_m=0`$ (then $m\in Z'$ trivially) or $m$ is a constrained minimum of $N_w$ on the smooth curve $K$, so $`d(N_w|_Z)_m`$ is a multiple of $`d(D|_Z)_m`$, i.e. $m\in Z'$. If $m$ is on the boundary of $S_I$, it is a maximizer in a smaller open face, hence in that face's $\Gamma$ by Proposition A part 1. (2) For irreducible algebraic $Z$, a polynomial condition that holds on a nonempty open subset of $Z_{\rm reg}$ holds on all of $Z$ (the subset is Zariski dense in $Z$), so the condition is $`d(D|_Z)\wedge d(N_w|_Z)\equiv0`$ on $Z_{\rm reg}$, and it is linear in $w$. If it held for $w=e_0,e_1,e_2$, each $`c_i|_Z`$ would be locally a function of $`D|_Z`$ wherever $`d(D|_Z)\ne0`$, so $Z$ would be one-dimensional there; and $`d(D|_Z)\equiv0`$ would make $D$ constant on $Z$, impossible since $Z$ accumulates at $0$ where $D\to0$ and $D\gt 0$ on $Z$. $\square$

So the lifting step only ever solves zero-dimensional fibers. `polar3.py` tries $w=(2,3,5)$ and checks genericity exactly: on a face with $J_I\equiv0$ it requires $\det(\nabla D,\nabla N_w)\not\equiv0$, and on a surface $V(g)$ it requires that no irreducible factor of $g$ over $\mathbb Q$ divides $\det(\nabla g,\nabla D,\nabla N_w)$; otherwise it tries $(3,7,11)$, $(5,11,2)$, $(7,2,13)$. A factor irreducible over $\mathbb Q$ that splits over $\mathbb R$ is checked as one component. For $n\ge4$ the same argument applied repeatedly (minimize $N_{w_1}$, then $N_{w_2}$ on the result, …) should reduce any component to a curve; I have not checked that each step lowers the dimension.

## 5. Checks

`run_examples.py` runs P3 (`polar3.py`) and an independent maximization of $sR-D$ over $[0,0.3]^3$ that uses no theory (`direct3.py`: log grids on all 7 open faces, refined by Nelder–Mead and Powell, float64). For each example it reports the procedure's $q_\Gamma$, $B$, the local slope of $\log\Delta$ against $\log s$ between consecutive $s\in\lbrace10^{-5},\dots,10^{-9}\rbrace$, and $\Delta(s)$ divided by the prediction $(1-q)q^{q/(1-q)}(Bs)^{1/(1-q)}$ of Theorem 2. Full output: `results.txt`.

"Exact" means every eliminant was computed and the pick is a Newton polygon candidate; "numerical" means at least one eliminant did not finish in 150 s, so the answer rests partly on the fiber values. Slope and ratio are at $s=10^{-9}$ (slope between $10^{-8}$ and $10^{-9}$). The table is the run of the rewritten fallback of §4.3 (18 December 2026; a run on 17 December gave the same answers). For a numerical $B$ the error bar is the fallback's own. The first version of the fallback got three of the numerical examples wrong; they are listed after the table.

| example | P3: $q_\Gamma$, $B$ | how | direct: slope, $\Delta$/pred | verdict |
|---|---|---|---|---|
| E1 nondegenerate | $1/4$, $1$ | exact | $4/3$, 1.000000 | agree |
| E2 diagonal valley | $1/4$, $1$ | exact | $4/3$, 1.000000 | agree |
| E3 2-dim polar set | $1/4$, $1$ | exact | $4/3$, 1.000000 | agree |
| E4 branch on a quadrant | $2/3$, $1/4$ | exact | $3$, 1.000000 | agree |
| E5 twisted valley | $1/3$, $2^{-1/3}$ | exact | 1.50003, 1.000029 | agree |
| E6 signed $R$ | $1/3$, $0.2487661213$ (algebraic) | exact | 1.5, 1.000166 | agree |
| E7 no response | none | exact | $\Delta=0$ | agree |
| E8 $J\equiv0$ on a face | $1/2$, $1$ | exact | $2$, 1.000000 | agree |
| E9 | $1/4$, $1$ | exact | $4/3$, 1.000000 | agree |
| E10 | $5/6$, $1\pm10^{-12}$ | numerical | $6$, 1.000001 | agree |
| E11 | $5/6$, $`\sqrt{3/5}\,(2/5)^{1/3}`$ | exact | $6$, 1.000000 | agree |
| E12 ($L$ of E5's $D$) | $1/3$, $1.587401\pm2\cdot10^{-12}$ | numerical | 1.50001, 1.000014 | agree ($2^{2/3}=1.587401$, so $L=6$) |
| random 0 | $1/2$, $1$ | exact | $2$, 1.000000 | agree |
| random 1 | none | exact | $\Delta=0$ | agree |
| random 2, 4, 5 | none | numerical | $\Delta=0$ | agree |
| random 3 | $1/2$, $1/2$ | numerical (one eliminant missing; an exact candidate explained the fibers) | $2$, 1.000000 | agree |
| random 7 | $q=1$ (no $B$) | numerical | $\Delta=0$ | agree |
| random 6 | $1/4$, $2.000003\pm7\cdot10^{-6}$ | numerical | 1.326, 0.963 | agree with the hand value $1/4$, $2$; the direct ratio is still 3.7% low, see below |
| random 8 | $1/4$, $4.0000002\pm6\cdot10^{-7}$ | numerical | 1.334, 1.0013 | agree with the hand value $1/4$, $4$ |
| random 9 | $3/4$, $1\pm10^{-10}$ | numerical | $4$, 1.000000 | agree with the hand value $3/4$, $1$ |

Every answer agrees: the 12 exact ones with direct maximization, and the 10 numerical ones with direct maximization and, for random 6, 8 and 9, with values I worked out by hand (completing squares shows each $D$ is a sum of squares plus $c_0^4$ and a power of $c_2$; details in the appendix of `results.txt`). Those three are the ones the first version of the fallback got wrong:

- **random 6** ($q=1/4$, $B=2$; first version $183/748$, $1.67$): along the branch $R=2t^{1/4}-2t^{3/8}+\dots$, so the relative correction is $t^{1/8}$, still 3% at $t=10^{-12}$. Two levels could not see through that; the rewritten fallback's ten levels and Aitken extrapolation do. The direct ratio against $(1/4,2)$ is 0.923, 0.947, 0.963 at $s=10^{-7},10^{-8},10^{-9}$, approaching 1 like $s^{1/6}$, as the same correction predicts. So `run_examples.py` allows 5% instead of 2% on the ratio for this example only. A separate attempt at the exact octant eliminant did not finish in 3000 s.
- **random 8** ($q=1/4$, $B=4$; first version $544/641$, $3.9\cdot10^6$; direct ratio 1.0013 at $10^{-9}$): the old root filter dropped the real points at $t=10^{-12}$, so the top level read a different piece. The rewritten filter refines the precision instead and keeps them.
- **random 9** ($q=3/4$, $B=1$; first version $397/529$; direct ratio 1.0000005): the estimate $0.7505$ was close, but rounding it with tolerance $10^{-3}$ gave $397/529$. The rewritten fallback rounds only to denominators allowed by the fiber size.

The fallback is still numerical: its answers are evidence, not proof.

An earlier run also turned up a real implementation bug: interrupting Singular with an alarm left its interpreter broken, and later examples in the same process failed with Singular errors. Elimination now runs in a child process that is killed at the time limit; the table above is from that version. The selection now also prefers an exact candidate when one explains the fibers to within 5% (this fixed random 3, where the estimate had beaten the exact $1/2$ by a higher-order term).

The seeded random pairs are weak tests: half of them have no response, because $R$ is mostly negative near $0$ on the octant.

## 6. The Collins–Greenleaf–Pramanik charts

**What I read.** T. C. Collins, A. Greenleaf, M. Pramanik, *A multi-dimensional resolution of singularities with applications to analysis*, arXiv:1007.0519 (Amer. J. Math. 2013). I read the arXiv PDF and the ar5iv HTML only through a fetch tool that summarizes long pages, so I saw Theorem 1.1, Remarks 1–4 and the statement of Theorem 5.1 in paraphrase with short quotes, not line by line; the definitions of the elementary maps $\zeta_U,\eta_W$ in §4.1 and §5 were not visible in what came back. What follows rests on that reading. The statements used below were then checked on 13 December 2026 in the text of arXiv version 2 (5 August 2011): Theorem 1.1 and the remarks after it, the Weierstrass preparation step in §2.3, and the definitions of the Newton distance and exponent in §3. That reading corrects a quotation and adds the point about the rotation; the definitions in §4.1 and §5 were still not read.

**What they prove (as read).** For real-analytic $F$ in $n+1$ variables, after an orthogonal change of coordinates, there are finitely many maps $`\Phi(y,y_{n+1})=(\varphi(y),\,y_{n+1}+r(y))`$, where $\varphi$ is a bijection of the open cube $(0,1)^n$ onto a connected open set $V$ (their Remark 1: $V$ need not contain the origin, and could be shaped like a horn with the origin at its cusp) that avoids the coordinate hyperplanes and has $0$ in its closure, $\varphi$ and $r$ are fractional power series, and the roots of $F\circ\Phi$ in $y_{n+1}$ and their differences are of fractional normal-crossings form. The sets $V$ cover a neighborhood up to a set of lower dimension. The target is the integrability exponent $\mu_0(F)$, which equals the smallest $1/d_0$ over the charts, $d_0$ the Newton distance. The orthogonal change is there to make $F$ regular in the last variable, so that the Weierstrass preparation theorem applies (their Theorem 2.8 and the sentence after it).

**Are they cornered charts?** Partly.

- In the first $n$ coordinates, yes in the sense needed, provided no rotation was needed: $\varphi$ maps the open cube into one open orthant, and because $\rho$ is a supremum over a set whose interior is dense, missing the coordinate hyperplanes and a lower-dimensional set does not change the exponent.
- In the last coordinate, no: $y_{n+1}=x_{n+1}-r(y)$ moves the hyperplane $x_{n+1}=0$ to $y_{n+1}=-r(y)$, so the feasible condition $x_{n+1}\ge0$ is not a coordinate condition in the chart. It becomes one only if $x_{n+1}$ is made a factor of the function being resolved, so that $0$ is one of the roots whose differences are normal crossings.
- They resolve one function. For the polar quotient both $D$ and $R$ must be comparable to monomials at once. Applying the theorem to $F=x_{n+1}DR$ and then splitting each chart's $y_{n+1}$-line at the roots gives sectors on which $D\asymp y^{\alpha}y_{n+1}^{k}$ and $R\asymp\pm y^{\beta}y_{n+1}^{l}$. On each sector, $q$ is a linear-fractional program in the exponents, and $q$ is the minimum over sectors.
- The initial rotation is not corner-preserving unless it permutes the coordinates up to sign: after a genuine rotation the facets of the orthant are not coordinate hyperplanes. It can be skipped only when $F$ is already regular in the last variable, possibly after permuting coordinates. For $F=x_{n+1}DR$ that means $R\not\equiv0$ on the $x_{n+1}$-axis, since $D\gt0$ there away from $0$. If $R$ vanishes on every coordinate axis, no choice of last variable works.

**What that gives, and what it doesn't.** It gives a structural statement (rational $q$, attained as a minimum of finitely many monomial ratios), which Theorem 2 already provides. It does not give $B$: "$`\asymp`$" loses constants, and recovering them needs the maximum of the unit factors over a face of the cube, an $(n-1)$-dimensional optimization. And it is not an algorithm: the construction is inductive on dimension through roots and discriminant-type auxiliary functions expanded as fractional power series, with no termination bound over $\mathbb Q$ that I saw. Proposition C needs no charts at all: the corner enters only through the face decomposition and the signs $c_i\gt 0$ along branches, both intrinsic, and any coordinate change in the lifting step describes the curve, not the feasible set. So corner preservation is not the obstacle, and I did not pursue the horn charts further.

## 7. Analytic data

The truncation note (`docs/RESEARCH_FEASIBLE_GERM_TRUNCATION.md`, in [PR 48](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/48)) proves Theorem A (jets of degree $\lfloor L\rfloor$ for $D$ and $\lfloor qL\rfloor$ or $\lceil L\rceil-1$ for $R$ keep the case, $q$ and $B$) and says in its own remark (iii) that the proof does not use $n=2$. What was missing for $n=3$ was a way to compute $q,B$ and $L$ of the polynomial truncations. P3 supplies both: $L(P)=2/q(P,\lvert c\rvert^2)$, because the profile of the pair $(P,\lvert c\rvert^2)$ is $`\max\lbrace\lvert c\rvert^2:P\le t\rbrace\sim A\,t^{2/L}`$. Example E12 computes $L=6$ this way, though only through the numerical fallback (the octant eliminant timed out). Deciding whether $0$ is an isolated zero of a truncation $P\ge0$ on the octant (needed by the stopping rule) is the same kind of question for the pair $(\lvert c\rvert^2,-P)$; I did not implement or test that.

## 8. Where it breaks, and what is open

- **The lifting step is the gap between "finite" and "implemented exactly".** §4.3's exact version is a sketch. The code's selection is numerical.
- **The numerical fallback is evidence only.** When an eliminant does not finish, the code estimates $(q,a)$ from fiber values. The first version (two levels, $t=10^{-10},10^{-12}$, rounding with tolerance $10^{-3}$, one $\rho$ over all pieces) failed on random 6 (slow $t^{1/8}$ correction), random 8 (real points lost at $t=10^{-12}$, so the top level read a different piece; the old filter silently dropped any root whose coordinate signs were not certain at 60 digits; the rewritten filter gets random 8 right) and random 9 (rounding to $397/529$). The rewritten fallback (§4.3) treats each piece separately, refines the precision instead of dropping points, extrapolates over ten levels, rounds only to fractions allowed by the fiber-size bound on the Newton polygon, and answers "undetermined" when the levels disagree. It is still not a proof; the exact route has no such problem, and the cost of elimination is what pushes the code onto the fallback.
- **Cost.** Elimination is a Gröbner basis computation in $n+3$ variables. In sympy it did not finish on E4 in 10 minutes; Singular (through passagemath) does E1–E9, E11 and two of the random pairs, E6's octant eliminant ($P$ of degree 12 in $t$, 24 in $r$) in about two minutes. It did not finish within 150 s on E10, E12 and eight random pairs, and random 6's octant eliminant did not finish in 3000 s, although that $D$ has degree 8 and $R$ degree 2. Degrees grow fast with the degrees of $D$ and $R$; I did not try a modular or sparse elimination.
- **Proposition A.** Proposition C and Lemma S use only its part 1, which the note proves in full. Part 2's curve selection (step U6 in the PR 46 companion, which now restates Valette's Lemma 2.2.3 from his text) is not needed by Proposition C for $q\lt 1$: the formula for $\rho$ comes straight from part 1 and the half-branch structure. The identification with $q_\Gamma$ as defined by arcs uses curve selection on a semialgebraic set, and the same lemma covers it, since semialgebraic sets are globally subanalytic.
- **$n\ge4$.** Proposition C and §4.1–4.2 hold as written. Lemma S's reduction to curves is only sketched beyond $n=3$, and the face count is $2^n-1$.
- **Not covered by the checks.** Non-shape-position fibers fall back to a slower floating-point back-substitution (its thresholds are now relative to the size of the coefficients and roots, since at $t_0\le10^{-12}$ legitimate coefficients fall below any fixed absolute threshold), exercised only where noted in `results.txt`. Multiple roots of edge polynomials appeared in three examples: random 0 (octant polar curve, $q=1/2$, $a=\sqrt5$, double, and not realized by any real point in the octant; face $\lbrace c_0=0\rbrace$, $a=1$, double, realized) and random 9 (face $\lbrace c_2=0\rbrace$, $q=1$, double). The code counts a double root once and checks realization on the fibers, which handled these; it has no exact treatment of a double root whose two branches differ at the next order.

## 9. Sources

Read: the feasible-germ note with Proposition A and a review of PR 46 (project copies, not this branch's files), the truncation note's Theorem A and remark (iii), its direct-maximization script, and the head of the two-variable polar check script. Read through a summarizing fetch tool: Collins–Greenleaf–Pramanik arXiv:1007.0519 (Theorem 1.1, Remarks, statement of Theorem 5.1; §4.1 and §5 definitions not seen); Gwoździewicz–Lenarcik–Płoski arXiv:0901.1552 (definitions of polar quotients and the Jacobian Newton polygon, Prop. 2.15). Checked in the sources on 13 December 2026, for this revision: Bierstone–Milman, *Semianalytic and subanalytic sets*, Publ. Math. IHÉS 67 (1988), [open on Numdam](https://www.numdam.org/item/PMIHES_1988__67__5_0), Theorem 1.5 (Tarski–Seidenberg) and Lemma 6.3(1) with the proof of Theorem 6.1(1) (one-dimensional germs); Valette, *On subanalytic geometry*, [arXiv:2507.23622](https://arxiv.org/abs/2507.23622) version 1, Lemma 2.2.3 (curve selection) and Examples 1.1.4 and 1.1.7 (semialgebraic sets are globally subanalytic); van den Dries–Miller, *Geometric categories and o-minimal structures*, Duke Math. J. 84 (1996), 4.2 ($C^p$ cell decomposition) and the note after the definition of cells, read in the [revised version of 2001](https://people.math.osu.edu/miller.1987/newg.pdf); A. Ioffe, *A Sard theorem for tame set-valued mappings*, [arXiv:math/0607697](https://arxiv.org/abs/math/0607697), Theorem 1 and the remark after it on $C^1$ maps; Collins–Greenleaf–Pramanik and Gwoździewicz–Lenarcik–Płoski as described in §6 and §3, in the arXiv PDFs. From memory, not re-read: generic smoothness in characteristic 0 (§4.1), cylindrical algebraic decomposition (§2) and the shape lemma (§4.3). Not read: Teissier's papers themselves. I checked the Proposition A and Lemma T anchors on PR 46's branch but did not re-read those documents there.

## 10. Files

All in `experiments/three_variables/`.


- `polar3.py`: procedure P3 (faces, pieces, Singular elimination, Newton polygon candidates, numerical lifting).
- `direct3.py`: theory-free maximization of $sR-D$ on $[0,0.3]^3$.
- `run_examples.py`: the examples of §5; `python3 run_examples.py [--quick] [names]`.
- `results.txt`: full output of the run reported in §5, with an appendix giving the hand-derived values for random 6, 8 and 9.

Requirements: sympy, mpmath, numpy, scipy, python-flint, passagemath-singular (all from pip).
