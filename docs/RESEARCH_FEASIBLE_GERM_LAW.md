# Which local data determine the constrained maximum

**Research note** · derived in this repository on 10 December 2026 · not
independently reviewed · for reviewers, extra material is here:
[discussion 37](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/discussions/37)

This note answers a question behind the
[face-selection law](FORMAL_FACE_SELECTION.md): which local data at a vertex
determine the response $\Delta(s)$, and when can its exponent be read from
Newton polyhedra? It is a mathematical extension developed here, not a claim
of literature priority. No module or backend operation implements it, and the
existing selector's contract is unchanged.

[**Read the answer →**](#1-the-answer) · [Newton data](#4-when-newton-data-give-the-exponent) · [Why each input is needed](#5-why-each-input-is-needed) · [What is intrinsic](#6-what-is-intrinsic) · [Scope](#7-scope) · [Check the examples](#8-verification-and-relation-to-existing-mathematics)

---

## 1. The answer

Let $P$ be a bounded polyhedron, let $F,G$ be continuous on $P$, and let $v$ be
the unique maximizer of $F$ on $P$. Write

$$
\begin{aligned}
D(x)&=F(v)-F(x),\qquad R(x)=G(x)-G(v),\cr
\Delta(s)&=\max_P(F+sG)-F(v)-sG(v)=\max_{x\in P}\bigl(sR(x)-D(x)\bigr).
\end{aligned}
$$

The law belongs to the **pair** $(D,R)$ on $P$ near $v$. It needs no ambient
extension of $F$ or $G$, no isolated ambient critical point, and no Milnor
number.

| What is asked | Data that decide it | Hypotheses |
| :--- | :--- | :--- |
| $\Delta(s)$ for small $s$ | The gain profile $\rho$ of the pair | $F,G$ continuous; $v$ the unique maximizer |
| The leading exponent and constant | The tangent cone, the $N$-jet of $F$, and the $(N-1)$-jet of $G$ | Also $F,G$ of class $C^N$ and $D\ge a\lvert x-v\rvert^N$ on $P$ near $v$ |
| The exponent from Newton data | Lowest-weight parts of $D$ and $R$ in the edge chart | Also analytic data, a simple vertex, and the sign conditions of [Theorem 3](#theorem-3) |

## 2. The exact reduction

Choose a compact neighborhood $U$ of $v$ in $P$. The **gain profile** is

$$
\rho(t)=\max\lbrace R(x):x\in U,\ D(x)\le t\rbrace,\qquad t\ge0.
$$

The sets $\lbrace D\le t\rbrace$ shrink to $v$. So $\rho(0)=0$, $\rho$ is
nondecreasing, $\rho(t)\to0$ as $t\downarrow0$, and two choices of $U$ give the
same $\rho$ for small $t$.

<a id="theorem-1"></a>

**Theorem 1 · exact reduction.** For all sufficiently small $s\gt0$,

$$
\boxed{\Delta(s)=\max_{t\ge0}\bigl(s\rho(t)-t\bigr).}
$$

<details>
<summary><strong>Read the proof</strong> · sort the feasible points by base loss</summary>

By [Lemma 1](FORMAL_FACE_SELECTION.md#2-global-isolation), every maximizer of
$F+sG$ lies in $U$ for small $s$, so $\Delta(s)=\max_U(sR-D)$. If $x\in U$ and
$t=D(x)$, then $sR(x)-D(x)\le s\rho(t)-t$. Conversely, for $t\ge0$ choose
$x_t\in U$ with $D(x_t)\le t$ and $R(x_t)=\rho(t)$. Then

$`\displaystyle s\rho(t)-t\le sR(x_t)-D(x_t)\le\Delta(s).`$

The two suprema agree, and the right side is attained at $t=D(x_s)$ for any
maximizer $x_s$. $\square$

</details>

Four consequences:

- **Only small $t$ matters.** A maximizer has
  $D(x_s)\le sR(x_s)\le s\max_PR$, which tends to zero.
- **Coordinates do not enter.** Pulling $D$ and $R$ back along any continuous
  map from a compact space onto $U$ leaves $\rho$ unchanged.
- **The feasible input is the cone.** Near $v$, a polyhedron coincides with its
  translated tangent cone. A curved feasible set would need its own germ.
- **Nothing finer than a concave envelope is visible.** On a short interval
  $[0,t_1]$, $\rho$ can be replaced by its least concave majorant, because an
  affine function bounds one exactly when it bounds the other.

## 3. A power law exists at finite order

**Finite-order hypothesis.** $F$ and $G$ are $C^N$ near $v$, and some $a\gt0$
satisfies $D(x)\ge a\lvert x-v\rvert^N$ for $x\in P$ near $v$.

If $F$ is real analytic near $v$, some such $N$ always exists, by
Łojasiewicz's inequality: $v$ is the only zero of $D$ on $P$ near $v$, because
it is the unique maximizer, and the inequality applies on the compact
semianalytic set $P\cap\bar B(v,r)$ for small $r$. Under
[Hypothesis 2](FORMAL_FACE_SELECTION.md#4-hypotheses-with-uniform-remainders)
of the face-selection theorem, any integer $N\ge\max_i\beta_i$ works.

<a id="theorem-2"></a>

**Theorem 2 · finite determinacy.** Under the finite-order hypothesis, exactly
one of these cases holds.

1. **No response.** $R\le KD$ on $P$ near $v$ for some $K$. Then $\Delta(s)=0$
   for all small $s\gt0$.
2. **Power law.** There are a rational $q\in(0,1)$ and $B\gt0$ with
   $\rho(t)\sim Bt^q$ as $t\downarrow0$, and

```math
\boxed{\Delta(s)\sim(1-q)\,q^{q/(1-q)}\,(Bs)^{1/(1-q)}.}
```

The case, $q$, and $B$ depend only on $T_vP$, the $N$-jet of $F$ at $v$, and the
$(N-1)$-jet of $G$ at $v$.

In case 2, $q$ is the largest exponent for which $R_+\le KD^q$ holds near $v$
with some finite $K$.

<details>
<summary><strong>Read the proof</strong> · truncate, then use one-variable semialgebraic asymptotics</summary>

Let $D_1$ and $R_1$ be the polynomials obtained by replacing $F$ with its
$N$-jet and $G$ with its $(N-1)$-jet. Taylor's theorem gives
$D-D_1=o(\lvert x-v\rvert^N)$ and $R-R_1=O(\lvert x-v\rvert^N)$. By the growth
bound, for each $\varepsilon\in(0,1)$ there is a small neighborhood on which

$`\displaystyle (1-\varepsilon)D\le D_1\le(1+\varepsilon)D,\qquad \lvert R-R_1\rvert\le K_1D,`$

with $K_1$ independent of $\varepsilon$. Let $\rho_1$ be the profile of
$(D_1,R_1)$. Comparing sublevel sets gives, for small $t$,

$`\displaystyle \rho(t)\le\rho_1\bigl((1+\varepsilon)t\bigr)+K_1t,\qquad \rho_1(t)\le\rho\Bigl(\frac{t}{1-\varepsilon}\Bigr) +\frac{K_1t}{1-\varepsilon}.`$

Take $U$ to be the intersection of $P$ with a small closed ball. Then $\rho_1$
is a semialgebraic function of one variable, by Tarski–Seidenberg (Theorem 1.5
of [Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0)), with limit zero at zero. Either
it vanishes near zero, or $\rho_1(t)\sim Bt^q$ with $B\gt0$ and $q\gt0$
rational: semialgebraic functions are globally subanalytic, and a globally
subanalytic function of one variable is a convergent Puiseux series near zero
(the Puiseux lemma, Proposition 1.8.4 of [Valette's survey](https://arxiv.org/abs/2507.23622)).

If $\rho_1$ vanishes or $q\ge1$, then $\rho(t)\le Kt$ for small $t$, which says
$R\le KD$ near $v$. For $sK\lt1$ this gives $sR-D\le0$ near $v$, and
localization gives $\Delta(s)=0$.

If $q\lt1$, the comparison gives $\rho(t)\sim Bt^q$, letting
$\varepsilon\downarrow0$. Since $\rho(t)/t\to\infty$, the first case fails. For
$b\gt0$,

$`\displaystyle \max_{t\ge0}(sbt^q-t)=(1-q)\,q^{q/(1-q)}\,(bs)^{1/(1-q)},`$

attained at $t=(qbs)^{1/(1-q)}$, which tends to zero. The maximizers in
Theorem 1 also tend to zero, so bounding $\rho$ between $(1\pm\delta)Bt^q$ and
letting $\delta\downarrow0$ proves the formula. Only the two jets and the cone
entered $\rho_1$. $\square$

</details>

**The jet orders are sharp.** For $N\ge2$, take $F=-x^N$ and $G=x^{N-1}$ on
$[0,1]$. Then $q=(N-1)/N$, and dropping the top term of either jet loses the
law.

**Smooth data suffice; a flat base does not.** Adding to $F$ or $G$ a smooth
function that is flat at $v$ changes no jet. As long as $v$ remains the unique
maximizer, the leading law is unchanged. If the base itself is flat, the
hypothesis fails. For $F=-e^{-1/x^2}$ and $G=x$ on $[0,1]$, the
profile is $\rho(t)=(\log(1/t))^{-1/2}$ and
$`\Delta(s)\sim s\,(\log(1/s))^{-1/2}`$, which is not a power law.

The formula reproduces the sharp constants already proved in this repository:

| Loss $D$ | Perturbation $R$ | Profile $\rho(t)$ | Constant |
| :--- | :--- | :--- | :--- |
| $c_0^4+c_1^2$ | $c_0$ | $t^{1/4}$ | $3/4^{4/3}$ |
| $x^6+y^6$ | $-x^2+xy^2$ | $\sim t^{2/3}/4$ | $1/432$ |
| $x^6+y^6$ | $-(x-y^2/2)^2+y^5$ | $\sim t^{5/6}$ | $3125/46656$ |

## 4. When Newton data give the exponent

From here on, $P$ is full-dimensional, $v$ is a **simple** vertex, $F$ and $G$
are real analytic near $v$, and $D(c)$, $R(c)$ are written in the
[inward edge chart](FORMAL_FACE_SELECTION.md#1-setup). Assume $R\not\equiv0$.

For a weight $w\in(0,\infty)^n$ and a nonzero power series
$f=\sum_\alpha f_\alpha c^\alpha$, set

$$
\mathrm{ord}_w(f)=\min\lbrace\langle w,\alpha\rangle:f_\alpha\ne0\rbrace,
\qquad
f_w(c)=\sum_{\langle w,\alpha\rangle=\mathrm{ord}_w(f)}f_\alpha c^\alpha.
$$

The **face parts** $f_w$ are the restrictions of $f$ to the compact faces of its
Newton polyhedron $\mathcal N(f)$, the convex hull of
$\mathrm{supp}(f)+[0,\infty)^n$. There are finitely many of them.

Two facts about the base are automatic. Since $D\ge0$, every $D_w$ is
nonnegative on the open orthant. Since $v$ is a strict maximizer, $D$ contains
a pure power of each coordinate, so $\mathcal N(D)$ is always convenient.

Define the ratio and the selected degree

$$
r(w)=\frac{\mathrm{ord}_w(R)}{\mathrm{ord}_w(D)},\qquad
q_{\mathrm{all}}=\min\lbrace r(w):R_w(\xi)\gt0
\text{ for some }\xi\in(0,\infty)^n\rbrace,
$$

with $q_{\mathrm{all}}=\infty$ when no weight qualifies. Lemma 4 shows that the
minimum is attained.

<a id="theorem-3"></a>

**Theorem 3 · selection over all weights.** Assume:

- **(N1)** no $D_w$ has a zero in the open orthant;
- **(N2)** no $R_w$ with $r(w)\lt\min(q_{\mathrm{all}},1)$ has a zero in the
  open orthant.

If $q_{\mathrm{all}}\lt1$, then case 2 of Theorem 2 holds with
$q=q_{\mathrm{all}}$, so for some $C\gt0$

$$
\boxed{\Delta(s)\sim Cs^{\gamma},\qquad
\gamma=\frac1{1-q_{\mathrm{all}}}.}
$$

If $q_{\mathrm{all}}\ge1$, then $\Delta(s)=0$ for all small $s\gt0$.

**Without (N1) and (N2)**, $q_{\mathrm{all}}\lt1$ still forces case 2 with
$q\le q_{\mathrm{all}}$. The response is then at least of order
$s^{1/(1-q_{\mathrm{all}})}$, but it can be larger.

<details>
<summary><strong>Read the proof</strong> · a witness curve below, curve selection above</summary>

For $\xi\in(0,\infty)^n$ write $t^w\xi=(t^{w_i}\xi_i)_i$. Then

$`\displaystyle f(t^w\xi)=t^{\mathrm{ord}_w(f)}\bigl(f_w(\xi)+o(1)\bigr) \qquad(t\downarrow0).`$

Applied to $D\ge0$, this gives $D_w\ge0$ on the open orthant.

**Lower bound.** Let $r(w)=q_{\mathrm{all}}\lt1$ and $R_w(\xi)\gt0$. The curve
$c=t^w\xi$ is feasible for small $t$. Along it, $`R\ge k_1t^{\mathrm{ord}_w(R)}`$
and $`D\le k_2t^{\mathrm{ord}_w(D)}`$ with positive constants. Hence
$`\rho(\tau)\ge k\tau^{q_{\mathrm{all}}}`$ for small $`\tau`$ and some $`k\gt0`$. This
excludes case 1 of Theorem 2 and forces $`q\le q_{\mathrm{all}}`$. Neither (N1)
nor (N2) was used.

**Upper bound.** Suppose case 2 holds with
$q=a/b\lt\min(q_{\mathrm{all}},1)$, where $a,b$ are positive integers. Points
attaining $\rho(t)$ satisfy $R\ge\frac B2t^q\ge\frac B2D^q$ for small $t$.
The origin is therefore in the closure of the semianalytic set

$`\displaystyle A=\lbrace c\in[0,\delta)^n:R(c)\gt0,\ R(c)^b\ge(B/2)^bD(c)^a\rbrace.`$

By the curve selection lemma there is a real-analytic arc $c(\tau)$ with
$c(0)=0$ and $c(\tau)\in A$ for small $\tau\gt0$. Let $S$ be the set of indices
with $c_i\not\equiv0$. For $i\in S$,

$`\displaystyle c_i(\tau)=\xi_i\tau^{w_i}(1+O(\tau)),\qquad \xi_i\gt0,\quad w_i\text{ a positive integer}.`$

For $i\notin S$ put $\xi_i=1$ and $w_i=\Lambda$, a large integer. Both $D$ and
$R$ are positive on the arc for $\tau\gt0$, so for $\Lambda$ large enough no
monomial involving a coordinate outside $S$ enters $D_w$ or $R_w$, and

$`\displaystyle \begin{aligned} D(c(\tau))&=\tau^{\mathrm{ord}_w(D)}\bigl(D_w(\xi)+O(\tau)\bigr),\cr R(c(\tau))&=\tau^{\mathrm{ord}_w(R)}\bigl(R_w(\xi)+O(\tau)\bigr). \end{aligned}`$

By (N1), $D_w(\xi)\gt0$. The inequality defining $A$ then forces
$`b\,\mathrm{ord}_w(R)\le a\,\mathrm{ord}_w(D)`$, that is,
$`r(w)\le q\lt\min(q_{\mathrm{all}},1)`$. By the definition of
$`q_{\mathrm{all}}`$, $R_w\le0$ on the open orthant, so (N2) gives
$R_w(\xi)\lt0$. Then $R(c(\tau))\lt0$ for small $\tau$, contradicting
$R\gt0$ on $A$.

So case 2 requires $q\ge\min(q_{\mathrm{all}},1)$. If
$q_{\mathrm{all}}\lt1$, the lower bound gives $q=q_{\mathrm{all}}$. If
$q_{\mathrm{all}}\ge1$, case 2 is impossible and case 1 holds. $\square$

</details>

### A finite check

**Lemma 4.** When $q_{\mathrm{all}}\lt\infty$, it is attained on a ray, lying in
the open orthant, of the common refinement of the normal fans of
$\mathcal N(D)$ and $\mathcal N(R)$. It is therefore a minimum over finitely many
rational weights, and it is rational.

<details>
<summary><strong>Read the proof</strong> · a ratio of linear functions on each cone</summary>

Let $\sigma$ be a relatively open cone of the common refinement contained in the
open orthant. On $\sigma$ the parts $D_w$ and $R_w$ do not change, while
$\mathrm{ord}_w(D)$ and $\mathrm{ord}_w(R)$ are linear and extend continuously to
the closure. Suppose $R_w$ is positive somewhere for $w\in\sigma$. Write
$w=\sum_j\lambda_ju_j$ with $\lambda_j\gt0$ and $u_j$ spanning rays of the
closure.

If $u_j$ has a zero entry, then $\mathrm{ord}_{u_j}(D)=0$, because $D$ contains
a pure power of that coordinate. Since $\mathrm{ord}_w(D)\gt0$, some $u_j$ lies
in the open orthant, and

$`\displaystyle r(w)=\frac{\sum_j\lambda_j\,\mathrm{ord}_{u_j}(R)} {\sum_j\lambda_j\,\mathrm{ord}_{u_j}(D)} \ge\min_{u_j\in(0,\infty)^n}r(u_j).`$

For such a $u_j$, the lowest $w$-part of $R_{u_j}$ is $R_w$. If
$R_w(\xi)\gt0$, then $R_{u_j}(t^w\xi)\gt0$ for small $t$, so $u_j$ also
qualifies. $\square$

</details>

### What the conditions mean

**Nondegeneracy is enough.** Call $f$ nondegenerate on the open orthant when no
$f_w$ has a zero there at which its gradient also vanishes. If $D$ and $R$ are
both nondegenerate in this sense, (N1) and (N2) hold. Indeed $D_w\ge0$, and
$R_w\le0$ for every weight with a ratio below $q_{\mathrm{all}}$, so a zero in
the open orthant would be an interior extremum. Kouchnirenko's condition asks
for the same on the whole complex torus, which is stronger: the part $(a+b)^2$
fails it, yet has no zero in the open quadrant.

**Nonnegative coefficients need no second condition.** If every coefficient of
$R$ is nonnegative, every weight qualifies, (N2) is vacuous, and

```math
q_{\mathrm{all}}=\max\lbrace\lambda\gt0:
\mathcal N(R)\subseteq\lambda\,\mathcal N(D)\rbrace.
```

For a diagonal base this is the least degree $\min_\alpha\sum_i\alpha_i/\beta_i$
over the monomials of $R$, as in
[V.16](FORMAL_NEWTON_TROPICAL.md#theorem-v16).

### Relation to the face-selection theorem

Suppose $D$ has the diagonal principal part of Hypothesis 2. Any other monomial
$c^\alpha$ of $D$ has $\sum_i\alpha_i/\beta_i\gt1$, so
$\langle w,\alpha\rangle\gt\min_iw_i\beta_i$ for every positive $w$. Every $D_w$ is
then a sum of terms $A_ic_i^{\beta_i}$, and (N1) holds automatically. A qualified
coordinate face $S$ corresponds to the weight with entries $1/\beta_i$ for
$i\in S$ and one large common entry elsewhere; its ratio is $q_S$. Whenever a
qualified face exists, therefore,

$$
\boxed{q\le q_{\mathrm{all}}\le q_\ast,}
$$

and [Hypothesis 5](FORMAL_FACE_SELECTION.md#6-upper-control-on-unqualified-faces)
holds exactly when $q=q_\ast$. That hypothesis is the statement that the
face-computed degree is the true one.

The selector examines only those weights. The
[audit's example](MATHEMATICAL_AUDIT.md#1-an-exact-counterexample-with-a-sharp-constant),
$D=x^6+y^6$ with $R=-x^2+xy^2$, is decided by a different weight:

| Weight | $\mathrm{ord}_w(D)$ | $\mathrm{ord}_w(R)$ | $R_w$ | Reading |
| :--- | :--- | :--- | :--- | :--- |
| $(1,1)$ | $6$ | $2$ | $-x^2$ | Negative; ratio $1/3$ does not qualify |
| $(2,1)$ | $6$ | $4$ | $-x^2+xy^2$ | Positive where $x\lt y^2$; ratio $2/3$ |

Both conditions hold, so $q=2/3$ and $\gamma=3$, matching the exact constant
$1/432$. The curved channel is visible to Newton data, at a weight that no
coordinate face supplies.

### When the sign conditions fail: the cornered polar set

Theorem 3 abstains when a face part of $D$ or $R$ has a zero inside the open
orthant. Two examples of section 5 do this. For the
[base condition](#5-why-each-input-is-needed), the maximizers of $sR-D$ run
along the diagonal $c_0=c_1$. For the coefficient example at $\kappa=1/4$, they
run along a curve $c_0\approx c_1^2/2$. No weight sees either curve. The
proposition below finds such curves in general.

> **Status.** Proposition A is derived here, and its proof is a sketch. It
> has not been independently reviewed. Treat it as a proposition with a proof
> sketch, not as a checked theorem. The numerical checks below support it, but
> they do not prove it. A [companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md)
> writes out the two steps reviewers asked about, the termination of the
> two-variable procedure and the curve selection step. It has not been
> independently reviewed either. A [reviewer checklist](REVIEW_PROPOSITION_A.md)
> lists what to check.

For a nonempty set $I$ of coordinates, let
$S_I=\lbrace c:c_i\gt0\ (i\in I),\ c_i=0\ (i\notin I)\rbrace$ be an open face
of the orthant. Its **polar set** and the **cornered polar set** are

$$
\Gamma_I=\lbrace c\in S_I:d(R|_{S_I})\text{ and }d(D|_{S_I})
\text{ are linearly dependent at }c\rbrace,\qquad
\Gamma=\bigcup_I\Gamma_I.
$$

So $c\in\Gamma$ when some nonzero combination $\mu_0R-\mu_1D$ is stationary
at $c$ along its own face. On a one-dimensional face, $\Gamma_I=S_I$. For $n=2$
the open quadrant contributes the zero set of

```math
J=\partial_0R\,\partial_1D-\partial_1R\,\partial_0D.
```

No sign condition enters. Define

$$
q_\Gamma=\inf\frac{\mathrm{ord}_\tau R(c(\tau))}{\mathrm{ord}_\tau D(c(\tau))}
$$

over real-analytic arcs $c(\tau)$ with $c(0)=0$ such that $c(\tau)\in\Gamma$
and $R(c(\tau))\gt0$ for small $\tau\gt0$. The arc meets $\Gamma$ only for
$\tau\gt0$, since $0\notin\Gamma$. Put $q_\Gamma=\infty$ when there are no
such arcs.

<a id="proposition-a"></a>

**Proposition A · the cornered polar set (proof sketch).** Assume the
setting of section 1, so $P$ is bounded, $F$ and $G$ are continuous on $P$, and
$v$ is the unique maximizer. Assume also the setting of this section. Then:

1. For small $t\gt0$,
   $\rho(t)=\max\lbrace R(c):c\in\Gamma\cup\lbrace0\rbrace,\ D(c)\le t\rbrace$.
2. If $q_\Gamma\lt1$, case 2 of Theorem 2 holds with $q=q_\Gamma$, so
   $\gamma=1/(1-q_\Gamma)$. If $q_\Gamma\ge1$, then $\Delta(s)=0$ for all small
   $s\gt0$.
3. Let $n=2$ and $J\not\equiv0$. Near $0$, $\Gamma\cap\lbrace R\gt0\rbrace$ is
   a finite union of real half-branches $\beta$, possibly empty. If it is
   empty, $q_\Gamma=\infty$ and $\Delta(s)=0$ for all small $s\gt0$.
   Otherwise, along each branch, read from its real Puiseux expansion,
   $R\sim a_\beta\tau^{\alpha_\beta}$ and $D\sim b_\beta\tau^{\delta_\beta}$
   with $a_\beta,b_\beta\gt0$, and $q_\Gamma=\min_\beta\alpha_\beta/\delta_\beta$
   is rational. When $q_\Gamma\lt1$, the constant of Theorem 2 is

```math
B=\max\lbrace a_\beta\,b_\beta^{-q_\Gamma}:
\alpha_\beta/\delta_\beta=q_\Gamma\rbrace.
```

   When $q_\Gamma\ge1$, there is no power-law response, by part 2, and $B$ is
   not defined.

Boundedness and continuity are used, not decorative. They make $\Delta(s)$
and $\rho(t)$ attained, and they force every maximizer to $v$ as $s,t\to0$.
Without them neither need hold. The proposition also holds locally: if $v$
is only a strict local maximizer of $F$ on $P$, take $\Delta$ and $\rho$ over
the compact set $P\cap\bar B(v,r)$ for small $r$. That set is not a polyhedron,
but the proof uses only its compactness and its germ at $v$, which is the
germ of $P$.

**Relation to Theorem 3.** Let $m=\min(q_{\mathrm{all}},1)$. Under (N1) and
(N2), $\min(q_\Gamma,1)=m$. The two inequalities have different sources.

- *$`\min(q_\Gamma,1)\le m`$, with no sign conditions.* If $m=1$ there is nothing
  to prove. If $q_{\mathrm{all}}\lt1$, the lower bound in the proof of
  Theorem 3 uses neither (N1) nor (N2). It gives case 2 of Theorem 2 with
  $q\le q_{\mathrm{all}}$. By part 2, case 2 holds only when $q_\Gamma\lt1$,
  and then $q=q_\Gamma$. So $q_\Gamma\le q_{\mathrm{all}}$.
- *$`q_\Gamma\ge m`$, under (N1) and (N2).* It is enough that no arc with
  $R\gt0$ has ratio below $m$. The orders along an arc need not be the Newton
  orders, and (N2) does not give that for every weight. Take an arc with
  $R\gt0$, leading weight $w$ and leading coefficients
  $\xi\in(0,\infty)^n$, as in the proof of Theorem 3. By (N1), the order of
  $D$ along it is $`\mathrm{ord}_w(D)`$. The order of $`R`$ is at least
  $`\mathrm{ord}_w(R)`$, so the ratio is at least $`r(w)`$. If the ratio were below
  $`m`$, then $`r(w)\lt m`$, so $`w`$ does not qualify and $`R_w\le0`$ on the open
  orthant. Then (N2) gives $`R_w(\xi)\lt0`$, so $`R\lt0`$ along the arc, which is a
  contradiction. Only these potentially minimizing arcs need (N2). The arcs
  that define $`q_\Gamma`$ are among them, so $`q_\Gamma\ge m`$.

Together the two give $\min(q_\Gamma,1)=m$. The equality is between minima
with $1$. When $q_{\mathrm{all}}\ge1$, $q_\Gamma$ and $q_{\mathrm{all}}$ can
differ, but both then say that $\Delta=0$.

<details>
<summary><strong>Read the proof sketch</strong> · a first-order condition on each face, then curve selection inside $\Gamma$</summary>

**Part 1.** $P$ is compact, $D$ is continuous, and $v$ is its only zero on
$P$. So the set $\lbrace D\le t\rbrace$ lies in any fixed neighborhood of $0$
once $t$ is small.
So $\rho(t)$ is attained at some point $c_t$ near $0$. If $c_t\ne0$, let $S_I$
be the open face that contains it. If $D(c_t)\lt t$, then $c_t$ is a local
maximum of $R$ on $S_I$, so $d(R\vert_{S_I})=0$. If $D(c_t)=t$, then $c_t$
maximizes $R\vert_{S_I}$ subject to $D\vert_{S_I}\le t$. If
$d(D\vert_{S_I})=0$ at
$c_t$, the two differentials are dependent. Otherwise
$\lbrace D=t\rbrace\cap S_I$ is a smooth hypersurface near $c_t$, $R$ has a
local maximum on it at $c_t$, and the Lagrange multiplier rule gives
$d(R\vert_{S_I})=\mu\ d(D\vert_{S_I})$ at $c_t$. In every case $c_t\in\Gamma_I$, and
$c_t\in U$ once $t$ is small. This is the one-constraint case of the Fritz John
conditions, proved directly, so no constraint qualification is needed.

**Part 2.** Compactness makes the global $\Delta$ and $\rho$ attained.
Analyticity gives the finite-order hypothesis, by the Łojasiewicz remark of
section 3, so Theorem 2 applies to them. Each $\Gamma_I$ is semianalytic: it is cut out of an open face by
the $2\times2$ minors of the two differentials. $D$ is positive on every arc
with $\tau\gt0$, because $0$ is its only zero in the orthant near $0$.

*Lower bound.* An arc in $\Gamma$ with $R\gt0$ and ratio $r\lt1$ gives
$\rho(t)\ge kt^r$ for small $t$ and some $k\gt0$. This excludes case 1 of
Theorem 2 and gives $q\le r$. Hence $q\le q_\Gamma$ when $q_\Gamma\lt1$.

*Upper bound.* Suppose case 2 holds with $q=a/b$, where $a,b$ are positive
integers. Fix $r\gt0$ so that $D$ and $R$ are analytic near the closed ball
$\bar B(0,r)$. By part 1, the points attaining $\rho(t)$ lie in $\Gamma$, tend
to $0$, and satisfy $R\ge\frac B2t^q\ge\frac B2D^q$ for small $t$. So $0$ is in
the closure of

$`\displaystyle A=\lbrace c\in\Gamma\cap B(0,r):R(c)\gt0,\ R(c)^b\ge(B/2)^bD(c)^a\rbrace.`$

$A$ is semianalytic and bounded, and its closure lies where $D$ and $R$ are
analytic, so it is globally subanalytic. The curve selection lemma for such
sets, [Valette's Lemma 2.2.3](https://arxiv.org/abs/2507.23622), gives a
real-analytic arc $c(\tau)$ with $c(0)=0$ and $c(\tau)\in A$ for small
$\tau\gt0$. Along it,
$`b\,\mathrm{ord}_\tau R\le a\,\mathrm{ord}_\tau D`$, so its ratio is at most $q$,
and $q_\Gamma\le q$. The
[companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#2-the-upper-bound-of-part-2-line-by-line)
writes this step out line by line and restates the lemma.

So case 2 forces $q=q_\Gamma$, and $q_\Gamma\lt1$ excludes case 1. If
$q_\Gamma\ge1$, case 2 is impossible, because it has $q\lt1$, so case 1 holds.

**Part 3.** For $n=2$ with $J\not\equiv0$, $\Gamma$ near $0$ is the union of
the two half-axes and the real zero set of $J$ in the open quadrant. So
$\Gamma\cup\lbrace0\rbrace$ is a semianalytic germ of dimension one. Near $0$
it is $\lbrace0\rbrace$ together with finitely many sets
$\gamma((0,\varepsilon))$, each with $\gamma$ real-analytic and $\gamma(0)=0$,
by Lemma 6.3(1) of [Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0),
as they use it in the proof of their Theorem 6.1(1). These are the real
half-branches. On one in the open quadrant, a change of parameter that makes
$c_0=\tau^k$, as in the proof of their Theorem 6.4, gives its real Puiseux
expansion. Discard those with $R\le0$. Along each remaining branch, $D$
and $R$ increase near $0$, so the part with $D\le t$ is an initial segment,
and the largest $R$ on it is

$`\displaystyle a_\beta\,b_\beta^{-\alpha_\beta/\delta_\beta}\, t^{\alpha_\beta/\delta_\beta}\bigl(1+o(1)\bigr).`$

By part 1, $\rho(t)$ is the largest of these, which gives $q_\Gamma$, and,
when $q_\Gamma\lt1$, case 2 of Theorem 2 with this $B$. When $q_\Gamma\ge1$,
part 2 gives $\Delta(s)=0$ for small $s$, so there is no constant to read. If
no branch is left, $q_\Gamma=\infty$, and part 1 gives $\rho(t)\le0$, hence
$\rho(t)=0$ and $\Delta(s)=0$ for small $s$, as part 2 also says. $\square$

</details>

**How to compute it for $n=2$.** Factor $J$ over a field $K\subset\mathbb R$
that contains the coefficients of $D$ and $R$, such as $\mathbb Q$ for rational
data. Remove the factors $c_0$ and $c_1$, and keep one copy of each irreducible
factor. Skip any factor that divides $R$, since $R=0$ on its branches. For each
remaining factor, run Newton–Puiseux.

- **First step.** Each edge of the factor's Newton polygon has an edge
  polynomial. Keep only its **positive** real roots $\xi$, since the branch
  $c_1\sim\xi c_0^{p/q}$ must enter the open quadrant.
- **Later steps.** After the slide $c_0=T^q$, $c_1=T^p(\xi+u)$, keep real
  roots of either sign.
- **Stopping.** Write $R$ and $D$ in $T$ and $u$. Stop when the root is simple
  and each passes this test: among **all** its monomials, the lowest power of
  $T$ has a coefficient, a polynomial in $u$, that is nonzero at $u=0$. Since
  $u\to0$ along the branch, the values there give $a_\beta\tau^{\alpha_\beta}$
  and $b_\beta\tau^{\delta_\beta}$. The lowest power in $R(T,0)$ alone is not
  enough: if $R=Tu+T^5$ and $u\sim T$, the order along the branch is $2$, not
  $5$.
- **Exact branches.** If $u$ divides the polynomial at a step, the branch is
  $u=0$ exactly, and $R$ and $D$ are read there. When the root had multiplicity
  two or more, the quotient by $u$ carries the other branches through that step,
  so continue with it.

The two half-axes count only where $R\gt0$ on them. They contribute the lowest
terms of $R(c_0,0)$ and $D(c_0,0)$, and of $R(0,c_1)$ and $D(0,c_1)$.

This procedure is a separate claim from Proposition A, with its own input class.
[Lemma T](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#lemma-t) in the companion
proves that it terminates and returns each real half-branch of
$\Gamma\cap\lbrace R\gt0\rbrace$ once, with its leading terms. That proof has
not been independently reviewed. The bullets below summarize it.

- **Input class.** $D$ and $R$ are polynomials whose real coefficients allow
  exact arithmetic and certified root isolation, such as rational or real
  algebraic ones. $R(0)=0$, $R\not\equiv0$, $J\not\equiv0$, and $0$ is the only
  zero of $D\ge0$ on the closed quadrant near $0$. The claim is for this exact
  polynomial input. Polynomial $F$ and $G$ give such $D$ and $R$, because the
  edge chart is linear. For analytic data, see the remark after this list.
- **Finitely many factors, finite orders.** A factor $f$ that does not divide
  $R$ shares no real branch with $R$. A common branch would give a common
  factor over $\mathbb C$, hence over $K$, and $f$ is irreducible over $K$. So
  $R$ has finite order on each branch of $f$, and so does $D$, which is
  positive there.
- **Branches separate.** Each $f$ is squarefree, so Newton–Puiseux separates
  its branches after finitely many slides. Two distinct roots $y\ne y'$ of $f$
  in $c_1$, as Puiseux series in $c_0$, have
  $`\mathrm{ord}_{c_0}(y-y')\le\frac12\,\mathrm{ord}_{c_0}\mathrm{Disc}_{c_1}(f)`$,
  and this bounds the depth at which they separate. Keeping only real roots
  prunes the tree but does not lengthen it.
- **Leading terms settle.** After a root becomes simple, every later slide has
  ramification $1$. So the exponent at which the unknown tail enters rises by
  at least $1$ per slide, and terms of $R$ and $D$ that involve the tail have
  at least that order. They stop affecting the leading terms once the exponent
  passes the two finite orders.

**Remark · analytic data.** This remark is not part of the claim above. For
analytic $F$ and $G$ that are not polynomials, the procedure is not claimed to
apply as stated. Truncating $F$ and $G$ can move or remove polar branches, and
their jets can have transcendental coefficients. One route goes through
Theorem 2 instead of the branches.

1. Find an $N$ with $D\ge a\lvert x-v\rvert^N$ on $P$ near $v$. Łojasiewicz's
   inequality shows that such an $N$ exists but does not give its value, so $N$
   is an input. Under Hypothesis 2, any $N\ge\max_i\beta_i$ works.
2. Let $F_1$ be the $N$-jet of $F$ and $G_1$ the $(N-1)$-jet of $G$, with
   $D_1$ and $R_1$ the matching polynomials. The proof of Theorem 2 gives
   $(1-\varepsilon)D\le D_1$ near $v$, so $v$ is a strict local maximizer of
   $F_1$ on $P$, and $F_1$ satisfies the finite-order hypothesis with the same
   $N$.
3. The two pairs have the same tangent cone and the same jets, so Theorem 2,
   whose proof is local, gives them the same case, $q$ and $B$.
4. Proposition A, in its local form, applies to $(F_1,G_1)$. If the truncated
   $J$ is not identically zero and the jet coefficients allow exact or
   certified arithmetic, the procedure computes $q_\Gamma$ and $B$ for
   $(D_1,R_1)$. By step 3 these are the case, $q$ and $B$ of the
   original pair.

This transfers the exponent and the constant only. It says nothing about the
polar branches of $(D,R)$ themselves, which can differ from those of
$(D_1,R_1)$.

A [truncation note](RESEARCH_FEASIBLE_GERM_TRUNCATION.md) computes the $N$ of
step 1 for $n=2$ instead of taking it as an input: the Łojasiewicz exponent
$L$ of $D$ on the quadrant is read from jets by a stopping rule, $D$ is needed
to degree $\lfloor L\rfloor$ and $R$ to degree $\lfloor q_\Gamma L\rfloor$
(or $\lceil L\rceil-1$ when there is no response), and no bound from a fixed
jet or from Newton data exists. Those degrees decide $q_\Gamma$ and $B$ when
$q_\Gamma\lt 1$; when $q_\Gamma\ge1$ they decide only $\Delta\equiv0$, not the
exact $q_\Gamma$. It has not been independently reviewed.

**The examples.** Each row uses the edge chart at its example's vertex. The
audit row is the audit's example from section 4, and the other rows come from
section 5. The last column says whether Theorem 3 decides the case.

| Example | Branches of $\Gamma$ with $R\gt0$ | $q_\Gamma$ | $B$ | Response | Theorem 3 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Simplex: $c_0^4+c_1^2$, $R=c_0$ | Axis $c_1=0$, ratio $1/4$ | $1/4$ | $1$ | $3(s/4)^{4/3}$ | Decides |
| Box: $(c_0+c_1)^2+c_0^4$, $R=c_0$ | Axis $c_1=0$, ratio $1/2$ | $1/2$ | $1$ | $s^2/4$ | Decides |
| Base condition: $(c_0-c_1)^2+c_0^4$, $R=c_0$ | Diagonal, ratio $1/4$; axis, ratio $1/2$ | $1/4$ | $1$ | $3(s/4)^{4/3}$ | Abstains: (N1) fails |
| Coefficients, $\kappa=1/4$ | $c_0\approx c_1^2/2$, ratio $5/6$ | $5/6$ | $1$ | $\frac{3125}{46656}s^6$ | Abstains: (N2) fails |
| Audit: $c_0^6+c_1^6$, $R=-c_0^2+c_0c_1^2$ | $c_0\approx c_1^2/2$, ratio $2/3$ | $2/3$ | $1/4$ | $s^3/432$ | Decides |
| $c_0^2+c_1^6$, $R=-c_0^2+c_0c_1^2$ | $`c_0\approx\sqrt{3/2}\,c_1^3`$, ratio $5/6$ | $5/6$ | $(108/3125)^{1/6}\approx0.5707$ | $s^6/432$ | Decides |

The same loss $(c_0-c_1)^2+c_0^4$ is what the cone example's $F$ gives on the
unit square $[0,1]^2$ at $v=(0,1)$. There the diagonal is the valley
$x_0+x_1=1$ of $F$, and it enters the feasible set. For the box it stays
outside, and the box row applies. The ambient germ of $F$ is the same in both.
So are the Newton polyhedra and $q_{\mathrm{all}}=1/2$, and only the sign of the
cross term differs. Newton data flag the diagonal, because (N1) fails there,
but they cannot give the order of $D$ along it. The value at $\kappa=1/4$ agrees with
[V.22](FORMAL_CURVED_REDUCTION.md), which reaches it by elimination.

The table is checked exactly by
[a script](../experiments/feasible_side_polar_check.py) that uses only the
standard library and runs in the test suite. For each row it recomputes $J$,
follows the Newton–Puiseux steps above over $\mathbb Q$ or $\mathbb Q(\sqrt d)$,
and compares the branches, $q_\Gamma$, $B$ and the response constant with the
table. It handles only the shapes these rows need. It checks the table and the
procedure on these inputs, not the proposition.

```
python experiments/feasible_side_polar_check.py
```

A [second script](../experiments/feasible_side_polar_numeric.py) compares the
procedure with a direct maximization of $sR-D$ that uses no theory. It needs
sympy and mpmath, which this project does not depend on, so it is not part of
the test suite. It is numerical evidence only, because it uses floating-point
roots after the first slide. The maximization solves the inner problem over
$c_0$ exactly and searches over $c_1$. At $s=10^{-6},10^{-8},10^{-10}$, every
row above matched both $\gamma$ and the constant to seven digits. The script
also runs 30 seeded random pairs, 10 of them with a base for which (N1) fails.
The procedure predicted 24 power laws and 6 zero responses, and the
maximization found no disagreement. The worst exponent error was $0.0006$, and
the worst error in the constant was $`0.08\%`$.

```
python experiments/feasible_side_polar_numeric.py --quick
```

A [third script](../experiments/feasible_side_polar_branches.py) compares the
procedure's branch counts with exact counts that use no Puiseux series: the
real zeros of each factor, and of $J$ split by the sign of $R$, on the segment
$c_0+c_1=\varepsilon$ for three small $\varepsilon$. It also needs sympy and
mpmath. Its cases and results are in the
[companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#checked-by-computation).
Both scripts run with `--quick` in an
[optional workflow](../.github/workflows/feasible-germ-numeric.yml) that is
separate from the test suite.

```
python experiments/feasible_side_polar_branches.py --quick
```

**What is open.** For $n\ge3$, parts 1 and 2 still hold, but $\Gamma$ can have
dimension greater than one. A finite procedure for $q_\Gamma$ there is not
given here.

**Related work.** The unconstrained analogue, the order of a strict local
minimum read from its tangency variety, is due to Phạm
([arXiv:1901.01698](https://arxiv.org/abs/1901.01698), whose arXiv record lists
SIAM J. Optim. 2020). He defers the constrained case to future research. The
nearest machinery for constraints is the tangency variety of a function
restricted to a closed semialgebraic set, used by
[Phạm](https://link.springer.com/article/10.1007/s10107-022-01869-6)
(Math. Program. 199, 2023) and by
[Lee, Lee and Phạm](https://arxiv.org/abs/2308.05349), but for global
questions such as boundedness, coercivity and existence of minimizers, not for
the order of a constrained maximum. The generalized critical points of
[Jongen, Jonker and Twilt](https://link.springer.com/article/10.1007/BF01582234)
(Math. Programming 34, 1986) are usually restated as the feasible points where
the gradients of the objective and of the active constraints are linearly
dependent. With that restatement, near $0$, the union over $t\gt0$ of the
generalized critical points of maximizing $R$ on
$\lbrace c\ge0,\ D\le t\rbrace$ is $\Gamma\cup\lbrace0\rbrace$, as the
[companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#3-the-jongenjonkertwilt-sentence)
explains. Their abstract says these points include all Fritz John points. Only
the abstract was read here, so the restatement has not been checked against
their definition. A short search did not
find Proposition A. That search is not a priority assessment, and the note has
not been compared with that literature in detail.

## 5. Why each input is needed

**The cone.** Take $F=-((x_0+x_1-1)^2+x_0^4)$, $G=x_0$, and $v=(0,1)$. Both
feasible sets below have $v$ as a simple vertex and as the unique maximizer.

| Feasible set | Edge-chart loss | $q$ | Response |
| :--- | :--- | :--- | :--- |
| Simplex $x_0,x_1\ge0$, $x_0+x_1\le1$ | $c_0^4+c_1^2$ | $1/4$ | $\Delta(s)=3(s/4)^{4/3}$ for $0\lt s\le4$ |
| Box $0\le x_0\le1\le x_1\le2$ | $(c_0+c_1)^2+c_0^4$ | $1/2$ | $\Delta(s)\sim s^2/4$ |

In both cases $R=c_0$. The ambient germs of $F$ and $G$ at $v$ are identical, so
**no invariant of the ambient germs can determine the law**. The ambient-axis
exponent $2$ is the correct answer for the box. The box base has a cross term in
its lowest layer, which Hypothesis 2 excludes and Theorem 3 allows.

**The coefficients.** On $[0,1]^2$ take $F=-x^6-y^6$ and, for $\kappa\gt0$,

$$
G=-x^2+xy^2-\kappa y^4+y^5
=\Bigl(\frac14-\kappa\Bigr)y^4+y^5-\Bigl(x-\frac{y^2}{2}\Bigr)^2.
$$

| Coefficient | Theorem 3 | Response |
| :--- | :--- | :--- |
| $\kappa\lt1/4$ | $q_{\mathrm{all}}=2/3$ at weight $(2,1)$ | $\Delta(s)\sim\frac4{27}(\frac14-\kappa)^3s^3$ |
| $\kappa=1/4$ | (N2) fails: $R_{(2,1)}=-(x-y^2/2)^2$ vanishes inside | $\Delta(s)\sim\frac{3125}{46656}s^6$, by [V.22](FORMAL_CURVED_REDUCTION.md) |
| $\kappa\gt1/4$ | Every face part of $R$ is negative | $\Delta(s)=0$ for small $s$ |

The monomials and their signs never change. No rule based on supports and signs
alone can separate these cases.

**The base condition.** On $[0,1]^2$ take $F=-(x-y)^2-x^4$ and $G=x$. The face
part $(x-y)^2$ vanishes on the diagonal, so (N1) fails, and
$q_{\mathrm{all}}=1/2$ gives only a lower bound of order $s^2$. Since
$D\ge x^4$, with equality on $x=y$, the true response is
$\Delta(s)=3(s/4)^{4/3}$ for $0\lt s\le4$.

**What is not needed.** A nonzero ambient gradient is allowed: $F=-x-y^2$ and
$G=y$ on $[0,1]^2$ give $\Delta(s)=s^2/4$ for $0\lt s\le2$. The order condition
of V.22 is not needed for the exponent either. For $F=-x^2-y^6$ and
$G=-x^2+xy^2$ on $[0,1]^2$, which V.22 refuses, Theorem 3 gives $q=5/6$ at weight
$(3,1)$. Eliminating $x$ and then maximizing over $y^2$ gives the exact response

$$
\Delta(s)=\frac{s^6}{432(1+s)^3},\qquad 0\lt s\le6.
$$

## 6. What is intrinsic

### The Newton polyhedron of the cornered germ

The Newton polyhedron is not an invariant of an ambient germ. It is an invariant
of the germ **together with its feasible corner**.

**Proposition 5.** Let $\Psi$ be an analytic change of coordinates near $0$ that
maps the orthant $[0,\infty)^n$ onto itself near $0$. After a permutation
$\pi$ of the coordinates,

```math
\Psi_i(c)=c_{\pi(i)}\,u_i(c),\qquad u_i(0)\gt0.
```

For every nonzero $f$, the polyhedra $\mathcal N(f\circ\Psi)$ and $\mathcal N(f)$
agree up to relabelling the axes, and corresponding face parts differ only by a
positive rescaling of the coordinates. Hence the ratios $r(w)$, the degree
$q_{\mathrm{all}}$, and conditions (N1) and (N2) are the same in both charts.

<details>
<summary><strong>Read the proof</strong> · a corner-preserving map permutes the facets</summary>

$\Psi$ maps the boundary of the orthant to itself. The orthant has a smooth
boundary exactly at relative interior points of its facets, so $\Psi$ permutes
the facets. Thus each $\Psi_i$ vanishes on one facet $c_{\pi(i)}=0$ of the
orthant, hence on that coordinate hyperplane by analyticity, and is divisible by
$c_{\pi(i)}$. The quotient $u_i$ is nonzero at $0$ because the Jacobian is
invertible, and positive because $\Psi_i\ge0$ on the orthant.

Substituting $\Psi$ into $c^\alpha$ gives

$`\displaystyle \prod_i\bigl(c_{\pi(i)}u_i(c)\bigr)^{\alpha_i} =\prod_iu_i(0)^{\alpha_i}\cdot\prod_ic_{\pi(i)}^{\alpha_i} +\text{strictly higher monomials}.`$

For positive weights, the additional monomials have strictly larger order.
Distinct $\alpha$ have distinct leading monomials, so nothing cancels in the
lowest part. $\square$

</details>

At a simple vertex, every analytic chart that carries the orthant to $P$ near
$v$ therefore gives the same Newton data. The edge chart is canonical for this
purpose, not one presentation among many. Ambient axes are generally not such a
chart, which is why they can mispredict the exponent.

### The ambient germ and its Milnor number

If $P$ is full-dimensional, an analytic extension of $F$ near $v$ is determined
by the values of $F$ on $P$, by the identity theorem. The ambient germ then adds
no information to those values. What it omits is the cone. For a
lower-dimensional $P$, or merely smooth data, the extension is not unique, and
Theorem 1 shows that the law does not depend on it.

Under Hypothesis 2 with analytic $F$, the $\beta_i$ are integers at least $2$.
Then $\nabla F(v)=0$, and $v$ is an isolated critical point of the complexified
germ with Milnor number $\prod_i(\beta_i-1)$, by Kouchnirenko's theorem. An
isolated critical point is automatic there. It is not a hypothesis of
Theorems 1–3.

The Milnor number does not select the law. Every invertible chart preserves it,
including a wrong one, and it sees neither $G$ nor the cone. Both feasible sets
in section 5 give the value $3$. It can expose an expansion error, but not a
wrong edge chart.

<details>
<summary><strong>A count that respects the faces</strong> · a stronger transport check, still not a selection rule</summary>

For $S\subseteq\lbrace1,\ldots,n\rbrace$, let $\mu_S$ be the Milnor number at
$0$ of $D$ restricted to the coordinate subspace of $S$. Set it to $0$ when that
restriction is not critical at $0$, and to $1$ when $S=\varnothing$. If the
ideal $(c_1\partial_1D,\ldots,c_n\partial_nD)$ has finite colength $m$ in the
ring of convergent power series, then

$`\displaystyle m=\sum_S\mu_S.`$

Indeed colength is additive over a product in any one generator. Expanding all
$n$ products leaves the ideals generated by $c_i$ for $i\notin S$ and
$\partial_iD$ for $i\in S$, whose colengths are the numbers $\mu_S$.

Under Hypothesis 2 the total is $\prod_i\beta_i$. The restrictions live on the
affine hulls of the faces of $P$ through $v$, so the sum can be computed from
the active constraints without using the edge chart. In section 5 it equals
$3+3+1+1=8=4\cdot2$ for the simplex and $3+1+1+1=6$ for the box. Keeping a
single facet gives the ideal $(c_1\partial_1D,\partial_2D,\ldots,\partial_nD)$,
whose colength $\mu_{\lbrace1,\ldots,n\rbrace}+\mu_{\lbrace2,\ldots,n\rbrace}$
is Arnold's Milnor number of a boundary singularity.

The number $m$ itself is a known object. With $D$ taken over $\mathbb C$ and $m$
finite, it is the Bruce–Roberts number of $D$ relative to the normal-crossing
divisor $\lbrace c_1\cdots c_n=0\rbrace$, whose tangent vector fields are
generated by $c_1\partial_1,\ldots,c_n\partial_n$; see
[Bivià-Ausina and Ruas](https://arxiv.org/abs/1810.10570), Example 2.4 and
Theorem 2.3, after Bruce and Roberts, *Topology* 27 (1988). The sum formula is
proved here by additivity of colength. No published statement of it was found,
so it is not attributed to that literature.

The count ignores $G$ and which side of each facet is feasible, and different
cones can share a value. Agreement is evidence about transport, not a license
for an exponent.

</details>

## 7. Scope

- **The rule can abstain.** If (N1) or (N2) fails, Theorem 3 does not determine
  $q$. An interior zero needs a change of variables that moves the corner, or an
  elimination such as [V.22](FORMAL_CURVED_REDUCTION.md). For $n=2$ with
  $J\not\equiv0$, [Proposition A](#proposition-a) decides these cases from the
  cornered polar set, but its proof is only a sketch. A
  [companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md) writes out the
  procedure's termination and the curve selection step, and it has not been
  reviewed either. The procedure is claimed for exact polynomial input.
  Analytic data go through the remark after it, which needs a known $N$ and a
  truncated $J\not\equiv0$.
  At a vertex with two edges and exact polynomial data,
  [Criterion N](CRITERION_N.md) can also decide the exponent, with a
  certificate checked by hand (weighted AM-GM and one monomial curve), and it
  proves $\gamma$ in all six examples under Proposition A, including the two
  where Theorem 3 abstains. It gives no constant, so $B$ still needs
  Proposition A.
- **It gives the exponent, not the constant.** The constant requires $B$, which
  V.16 and V.22 supply in their settings. Proposition A also gives $B$ for
  $n=2$ when $J\not\equiv0$.
- **The conditions are not free to check.** For $n=2$ each face part reduces to a
  polynomial in one variable. For larger $n$ they ask for signs of polynomials on
  an open orthant. This note supplies no general procedure.
- **Other vertices reduce to pieces.** If $v$ is not simple, subdivide $T_vP$
  into simplicial cones. For small $s$ the response is the largest of their
  responses, so the smallest $q$ wins. Each piece needs its own chart and checks.
- **One maximizer.** Ties among base maximizers need a separate comparison.
- **No finite-scale claim.** These are limits as $s\downarrow0$. Accuracy at a
  supplied $s$ needs its own [bounds](CURVED_FINITE_SCALE.md).
- **Maxima only.** Laplace and oscillatory integrals over the same germ depend on
  volumes rather than on $\rho$. Their exponents and logarithms do not follow
  from this note.

## 8. Verification and relation to existing mathematics

The proofs above carry the results. This block checks, in exact rational
arithmetic, the weights of section 4 and the identities behind section 5. It
uses only the standard library:

```python
from fractions import Fraction as Q


def part(f, w):
    """Order and lowest-weight part of f = {(i, j): coefficient}."""
    order = min(i * w[0] + j * w[1] for i, j in f)
    return order, {m: a for m, a in f.items()
                   if m[0] * w[0] + m[1] * w[1] == order}


def ratio(D, R, w):
    return Q(part(R, w)[0], part(D, w)[0])


# Section 4: weight (2, 1) decides the audit's example; (1, 1) does not qualify.
D, R = {(6, 0): 1, (0, 6): 1}, {(2, 0): -1, (1, 2): 1}
assert (ratio(D, R, (1, 1)), part(R, (1, 1))[1]) == (Q(1, 3), {(2, 0): -1})
assert (ratio(D, R, (2, 1)), part(R, (2, 1))[1]) == (Q(2, 3), R)

# Section 5: the base x^2 + y^6 is decided at weight (3, 1).
E = {(2, 0): 1, (0, 6): 1}
assert (ratio(E, R, (3, 1)), part(R, (3, 1))[1]) == (Q(5, 6), {(1, 2): 1})

points = [(Q(i, 7), Q(j, 5)) for i in range(8) for j in range(6)]
for s in (Q(1, 2), Q(1, 10), Q(1, 1000)):
    a, top = s**2 / (4 * (1 + s)), s**6 / (432 * (1 + s)**3)
    for x, y in points:
        # Box corner: the deficit from s^2/4 is a sum of nonnegative terms.
        gain = s * x - (x + y)**2 - x**4
        assert s**2 / 4 - gain == (x - s / 2)**2 + 2 * x * y + y**2 + x**4
        # Base x^2 + y^6: the deficit from the closed form is nonnegative and
        # vanishes at y^2 = 2a/3, x = s*y^2 / (2*(1 + s)).
        gain = s * (x * y**2 - x**2) - x**2 - y**6
        rest = (1 + s) * (x - s * y**2 / (2 * (1 + s)))**2
        rest += (y**2 - 2 * a / 3)**2 * (y**2 + a / 3)
        assert top - gain == rest >= 0
        # The coefficient family: one identity behind all three responses.
        for k in (Q(1, 5), Q(1, 4), Q(3, 10)):
            assert (-x**2 + x * y**2 - k * y**4 + y**5
                    == (Q(1, 4) - k) * y**4 + y**5 - (x - y**2 / 2)**2)
print("all exact checks passed")
```

The existing reproduction cases cover the V.20 and V.22 examples:

```bash
python experiments/reproduce_principle.py --only transport selector-limit curved curved-cancellation
```

The random comparisons have their own
[seeded script](../experiments/feasible_germ_check.py), which also uses only the
standard library:

```bash
python experiments/feasible_germ_check.py
```

It prints `All feasible-germ comparisons passed.` after about a minute;
`--quick` runs a smaller seeded set in seconds. Newton data, the sign
conditions, the linear programs, the chart substitutions and the intersection
numbers are computed exactly. The direct maximization is the only
floating-point step, and it uses no weights. A disagreement would be a
measured exponent more than $0.05$ from the prediction, or a gain found where
none is predicted. The script first decides each example of sections 4 and 5
and checks its response, numerically or exactly. It then reports:

| Claim | Independent comparison | Outcome |
| :--- | :--- | :--- |
| Theorem 3, two variables | Direct maximization at $s=e^{-30}$ and $e^{-60}$; 100 power laws and 25 zero responses | No disagreement; worst exponent error $0.0033$ |
| Theorem 3, three variables | Direct maximization at $s=e^{-40}$ and $e^{-80}$; 40 power laws and 10 zero responses | No disagreement; worst exponent error $0.0026$ |
| Theorem 3 against V.22 | Exact certificates for 600 random members of its family | 586 agree; 14 abstain, all on the cancelled square |
| Lemma 4 | Exact linear programs for the containment formula; 1,500 random pairs in three variables, all coefficients positive | Equal every time |
| Proposition 5 | Exact substitution; 10,000 lowest-weight parts of 400 random germs | No mismatch |
| Milnor formulas | Fulton's intersection algorithm; 60 random bases in two variables | Both products confirmed |

The comparisons have limits. The random two-variable family met no failure of
(N2), so abstention is exercised only by the V.22 family and the worked
examples. In three variables a face part counts as decided only when its
coefficients share a sign or a positive coefficient sits at a certified vertex.
A case with any other face part would be skipped, and none was. The worst
errors are floating-point measurements, so their last digit can differ on
another platform. Agreement on seeded cases is evidence about the statements
and the script, not a proof.

**Standard tools.** Łojasiewicz's inequality is Theorem 6.4 of
[Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0), and
Tarski–Seidenberg is their Theorem 1.5. The curve selection lemma is
Lemma 2.2.3 of [Valette's survey](https://arxiv.org/abs/2507.23622), which for a
globally subanalytic set and a point of its closure gives a real-analytic arc,
and the one-variable Puiseux lemma is his Proposition 1.8.4. These four were
checked in the sources on 13 December 2026, Valette's in arXiv version 1. The
boundary Milnor number
and its decomposition are stated in section 2.1 of
[Kourliouros](https://arxiv.org/abs/1503.08021), following Arnold. The Milnor
number formula is from Kouchnirenko, *Polyèdres de Newton et nombres de Milnor*,
Invent. Math. 32 (1976).

**Related results.** In these terms $q$ is a Łojasiewicz exponent of $R_+$
relative to $D$ on a cone. Such exponents have been studied through Newton
polyhedra, for example by
[Bivià-Ausina](https://doi.org/10.2969/jmsj/1191418995) for ideals of analytic
germs. The closest precedent found is
[Đinh, Guo, Nguyễn and Phạm](https://arxiv.org/abs/2405.06302), who compute the
exponent in $\lvert f\rvert\ge C\lvert g\rvert^\alpha$ for two real analytic
germs in two variables, through Newton polygons relative to arcs. Their setting
is ambient, with no cone and no signed maximum, and only their abstract was
read here. That an exponent can depend on the domain, not only on the germ, is
known for integrals: [Lin](https://arxiv.org/abs/1003.5338) gives a real log
canonical threshold that changes with the domain (Example 2.8) and shows that
enlarging the domain can only lower it (Proposition 3.3). When every weight
qualifies, the containment value of section 4 resembles the coefficient of
inscription that [Cho, Kamimoto and Nose](https://arxiv.org/abs/1203.0808)
relate to their pair Newton distance; this is an analogy, not a derivation. A
short search found no statement of Theorem 3 for signed perturbations on an
orthant. That search is not a priority assessment, and the note has not
been compared with that literature in detail.

---

[The face-selection theorem →](FORMAL_FACE_SELECTION.md) · [The audit's example](MATHEMATICAL_AUDIT.md) · [V.22 elimination](FORMAL_CURVED_REDUCTION.md) · [Project overview](../README.md)
