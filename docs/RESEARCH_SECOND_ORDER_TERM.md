# The second term of $\Delta(s)$ in two variables

**Research note** · derived in this repository on 13 December 2026 · not
independently reviewed · companion script:
[`experiments/second_order_term.py`](../experiments/second_order_term.py), outputs
[`second_order_term_output.txt`](../experiments/second_order_term_output.txt) and
[`second_order_term_random_output.txt`](../experiments/second_order_term_random_output.txt).
No module or backend operation implements it.

This note extends [Theorem 2](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-2)
and [Proposition A](RESEARCH_FEASIBLE_GERM_LAW.md#proposition-a)
of the [feasible-germ note](RESEARCH_FEASIBLE_GERM_LAW.md) from the leading term
$\Delta(s)\sim(1-q)q^{q/(1-q)}(Bs)^{1/(1-q)}$ to the next term. Notation is the
one of that note: $D=F(v)-F$, $R=G-G(v)$, the gain profile
$\rho(t)=\max\lbrace R:D\le t\rbrace$, $\Delta(s)=\max_{t\ge0}(s\rho(t)-t)$
(Theorem 1), and the cornered polar set $\Gamma$.

**Status in one paragraph.** The step from $\rho$ to $\Delta$ (Lemma 3) is
proved in full, for any $n$. The description of $\rho$ by one branch (Lemmas 1
and 2) is proved *given* parts 1 and 3 of Proposition A, whose own proof is
still a sketch. The no-logarithm statement for analytic data is proved for
$n=2$ from the same input. For every $n$ it rests on a standard fact about
one-variable subanalytic germs, which section 3 derives from results of
Bierstone–Milman and van den Dries–Miller, checked in the sources (section 8). The computation of $c$ and $\varepsilon$
from Newton–Puiseux is numerical after the first slide. Everything was checked
against a theory-free maximization on 16 constructed or tabled examples and on
the 30 seeded random pairs of `experiments/feasible_side_polar_numeric.py`, with
no disagreement.

---

## 1. The answer

Assume the setting of Proposition A with $n=2$, $J\not\equiv0$, analytic
$F,G$, and $q=q_\Gamma\lt1$. Let $\beta^\ast$ be the **winning half-branch** of
$\Gamma\cap\lbrace R\gt0\rbrace$ (defined in section 3; when the constant $B$ is
attained on a single branch, it is that branch). Along $\beta^\ast$ put

```math
\Phi=\frac{R}{D^{\,q}},\qquad
\Phi=B\bigl(1+c\,D^{\varepsilon}+o(D^{\varepsilon})\bigr)\quad(D\downarrow0),
```

so $\varepsilon\gt0$ is the first exponent at which $R/D^q$, written as a series
in $D$ along the branch, stops being constant, and $c\ne0$ is its coefficient.
Then

```math
\boxed{\;
\Delta(s)=\Delta_0(s)\Bigl[\,1+\frac{c}{1-q}\,(qBs)^{\varepsilon/(1-q)}
+O\bigl(s^{(\varepsilon+1/L)/(1-q)}\bigr)\Bigr],\qquad
\Delta_0(s)=(1-q)\,q^{q/(1-q)}\,(Bs)^{1/(1-q)},\;}
```

where $`L=\mathrm{ord}_\tau D`$ in a uniformizing parameter $`\tau`$ of the branch,
so $`\varepsilon\in\frac1L\mathbb Z_{\gt0}`$. In words: **the second term has
relative size $s^{\theta}$ with $\theta=\varepsilon/(1-q)$, and its coefficient
is $c/(1-q)$ times $(qB)^{\theta}$.** If $\Phi$ is constant on $\beta^\ast$ there
is no second term at all: $\Delta(s)=\Delta_0(s)$ exactly for small $s$.

Three further facts.

- **No logarithms.** For analytic data $\Delta(s)$ is a convergent Puiseux
  series in $s$ (for $n=2$ given Proposition A; for $n\ge3$ by the
  one-variable fact of section 3); the full expansion is
  $`\Delta(s)=\frac{1}{q}(qBs)^{1/(1-q)}\,g\bigl((qBs)^{1/(L(1-q))}\bigr)`$ with
  $g$ analytic at $0$ and $g(0)=1-q$.
- **The next order, explicitly.** If $\rho(t)=Bt^q\bigl(1+\sum_{k\ge\kappa}r_kt^{k/L}\bigr)$
  with $r_\kappa=c$, $\varepsilon=\kappa/L$, and $\eta_k=(qBs)^{k/(L(1-q))}$, then

```math
\frac{\Delta(s)}{\Delta_0(s)}=1+\sum_{\kappa\le k\lt2\kappa}\frac{r_k}{1-q}\,\eta_k
+\Bigl[\frac{r_{2\kappa}}{1-q}+\frac{c^2(q+\varepsilon)^2}{2q(1-q)^2}\Bigr]\eta_{2\kappa}
+O(\eta_{2\kappa+1}).
```

  Every term of $\rho$ below twice the first correction passes to $\Delta$
  linearly, with the factor $1/(1-q)$; the first nonlinear effect is the
  $c^2$ term.
- **Jets needed.** If $D\ge a\lvert c\rvert^N$ near $0$, the two-term expansion
  depends only on the $M_F$-jet of $F$ and the $M_G$-jet of $G$ as soon as
  $M_F+1\gt N(1+\varepsilon)$ and $M_G+1\gt N(q+\varepsilon)$. For
  $\varepsilon\to0$ this is the jet count of Theorem 2.

## 2. Why: the profile is exactly one branch

The proof has three steps. Only the first uses $n=2$.

<a id="lemma-1"></a>

**Lemma 1 · the profile along one branch.** Let $\beta$ be a half-branch of
$\Gamma\cap\lbrace R\gt0\rbrace$, parametrized by a real-analytic arc
$c(\tau)$, $\tau\in[0,\tau_1)$, with $R\sim a\tau^\alpha$, $D\sim b\tau^\delta$,
$a,b\gt0$, and put $q_\beta=\alpha/\delta$. For small $t$ let
$\rho_\beta(t)=\max\lbrace R(c):c\in\beta,\ D(c)\le t\rbrace$. Then, exactly,

```math
\rho_\beta(t)=t^{q_\beta}\,\Phi_\beta\bigl(\tau_\beta(t)\bigr),\qquad
\Phi_\beta=R/D^{q_\beta}\text{ along }\beta,
```

where $\tau_\beta(t)$ is the inverse of $\tau\mapsto D(c(\tau))$. Consequently
$\rho_\beta(t)=t^{q_\beta}\psi_\beta(t^{1/\delta})$ with $\psi_\beta$ a
convergent power series, $`\psi_\beta(0)=a\,b^{-q_\beta}`$.

*Proof.* $D\circ c$ and $R\circ c$ are analytic in $\tau$, positive for small
$\tau\gt0$ and increasing there, so $\lbrace D\le t\rbrace\cap\beta$ is the
initial segment $[0,\tau_\beta(t)]$ and the largest $R$ on it is at the
endpoint. At the endpoint $D=t$, so $`R=\Phi_\beta\,D^{q_\beta}=\Phi_\beta\,t^{q_\beta}`$.
$`\Phi_\beta(\tau)=ab^{-q_\beta}\,(R/a\tau^\alpha)(D/b\tau^\delta)^{-q_\beta}`$ is
analytic in $\tau$. And $`w=(D/b)^{1/\delta}=\tau\,h(\tau)`$ with $h$ analytic,
$h(0)=1$, so $`\tau=w\,k(w)`$ with $k$ analytic, and $w=(t/b)^{1/\delta}$. $\square$

<a id="lemma-2"></a>

**Lemma 2 · one branch wins.** Assume parts 1 and 3 of Proposition A. Then
there are $t_1\gt0$ and a half-branch $\beta^\ast$ with
$\rho(t)=\rho_{\beta^\ast}(t)$ for $0\lt t\lt t_1$. A branch wins exactly when
its series $t^{q_\beta}\psi_\beta(t^{1/\delta_\beta})$ is the largest among all
branches in the order of germs at $0^+$: smallest $q_\beta$ first, then largest
$B_\beta=a_\beta b_\beta^{-q_\beta}$, then the first coefficient where the
normalized series differ.

*Proof.* By part 1, $\rho(t)=\max\bigl(0,\max_\beta\rho_\beta(t)\bigr)$ over the
finitely many half-branches of part 3, since branches with $R\le0$ and the
point $0$ contribute at most $0$. Two convergent Puiseux series either agree
near $0$ or their difference has a nonzero leading term, which fixes its sign on
some $(0,t_1)$. Finitely many comparisons give one $t_1$. $\square$

So, unlike the leading term, the second term is **not** a maximum over
branches of their second terms. It is the second term of one branch, the
lexicographic winner. There is no interaction between branches and no kink in
$\rho$ near $0$.

<a id="lemma-3"></a>

**Lemma 3 · the Legendre step (any $n$).** Let $0\lt q\lt1$, $B\gt0$, and
suppose $\rho(t)=Bt^q\psi(t^{1/L})$ for $0\lt t\lt t_1$ with $\psi$ analytic
at $0$, $\psi(0)=1$. Put $t_0=(qBs)^{1/(1-q)}$ and $\sigma=t_0^{1/L}$. Then for
small $s$

```math
\Delta(s)=t_0\,G(\sigma),\qquad
G(\sigma)=\max_{u}\Bigl(\frac{u^q\psi(\sigma u^{1/L})}{q}-u\Bigr),
```

$G$ is analytic at $0$, $G(0)=(1-q)/q$, and the expansion of section 1 holds.

*Proof.* Substitute $t=t_0u$. Since $sBt_0^q=t_0/q$, one gets
$s\rho(t)-t=t_0f(u,\sigma)$ with $f(u,\sigma)=u^q\psi(\sigma u^{1/L})/q-u$,
which is analytic near $(1,0)$, with $f_u(1,0)=0$ and $f_{uu}(1,0)=q-1\lt0$.
By the implicit function theorem the critical point $u^\ast(\sigma)$ is
analytic with $u^\ast(0)=1$, so $G(\sigma)=f(u^\ast(\sigma),\sigma)$ is
analytic. It is the global maximum for small $s$: choose $\delta\gt0$ and
$t_1$ so that $\lvert\psi-1\rvert\le\delta$ on $(0,t_1)$. For
$t\le t_1$ the bracket is at most $(1+\delta)u^q/q-u$, which for $u\notin[\frac12,2]$
is below $(1-q)/q$ by a fixed margin once $\delta$ is small, while $u=1$ gives
at least $(1-\delta)/q-1$. For $t\gt t_1$, $s\rho(t)-t\le s\max R-t_1\lt0$ for
small $s$. Inside $[\frac12,2]$ the unique critical point is $u^\ast$.

For the coefficients write $\psi(z)=1+\sum_{k\ge\kappa}r_kz^k$. Then
$f=u^q/q-u+\sum_kr_k\sigma^ku^{q+k/L}/q$. The first-order (envelope) term at
$u=1$ is $\sum_kr_k\sigma^k/q$. The shift $u^\ast-1=O(\sigma^\kappa)$ enters
the value only at second order, as
$-\tfrac12f_{u\sigma^\kappa}^2/f_{uu}\cdot\sigma^{2\kappa}$ with
$f_{u\sigma^\kappa}=r_\kappa(q+\varepsilon)/q$. Dividing by
$\Delta_0=t_0(1-q)/q$ gives the displayed expansion, with $\eta_k=\sigma^k$.
$\square$

**Exactness.** If $\psi\equiv1$ then $G$ is constant and $\Delta=\Delta_0$ for
small $s$. Conversely, $\rho$ is concave near $0$ (its second derivative is
$`Bq(q-1)t^{q-2}(1+o(1))`$), and the Legendre transform determines a concave
function, so $\Delta=\Delta_0$ near $0$ forces $\rho=Bt^q$ near $0$.

**Proof of section 1.** Lemmas 1 and 2 give $\rho=\rho_{\beta^\ast}$, of the
form in Lemma 3 with $L=\delta_{\beta^\ast}$, and
$\psi(t^{1/L})=\Phi_{\beta^\ast}(\tau(t))/B$. Since $\tau(t)\sim(t/b)^{1/L}$,
the first correction of $\psi$ is the first correction of $\Phi$ written in
powers of $D$, which is $cD^\varepsilon$. Lemma 3 does the rest; its remainder
$O(\eta_{\kappa+1})$ is the $O(s^{(\varepsilon+1/L)/(1-q)})$ of the box.
$\square$

## 3. Ties, logarithms, and jets

**Ties among branches.** Lemma 2 settles them. When several branches share
$q$ and $B$, the second term comes from the branch that is largest further
down the series:

- if some tied branch has a positive first correction, the winner is a branch
  with positive $c$ and the **smallest** $\varepsilon$ (then the largest $c$);
- if all tied branches have negative corrections, the winner has the
  **largest** $\varepsilon$ (then the smallest $\lvert c\rvert$), and a tied
  branch with $\Phi$ exactly constant beats them all;
- if the tied series agree through order $\varepsilon$, both give the same
  second term and the comparison continues to later terms.

So the coefficient of the second term is a continuous but non-smooth function
of the data at a tie. The constructed example of section 5 shows this: with
$D=(c_1-c_0)^2(c_1-2c_0)^2+c_0^4$ and $R=c_0+\mu c_1^2$, the two valleys
$c_1\approx c_0$ and $c_1\approx2c_0$ tie at $(q,B)=(1/4,1)$, their
corrections are $\mu$ and $4\mu$ at $\varepsilon=1/4$, and

```math
\Delta(s)=3(s/4)^{4/3}\Bigl[1+\tfrac43\max(\mu,4\mu)\,(s/4)^{1/3}+\dots\Bigr].
```

**Logarithms.** None occur for analytic data. For $n=2$ this is Lemmas 1–3:
$\rho$ is a Puiseux series, and $\Delta=t_0G(\sigma)$ with $G$ analytic. For
general $n$, $\rho$ is definable in $\mathbb R_{\mathrm{an}}$ (it is built from
$D$, $R$ restricted to a compact semialgebraic set), that is, globally
subanalytic ([DM, §2, example (4)]). The fact we use is that a globally
subanalytic function of one variable is given on some $(0,t_1)$ by a
convergent Puiseux series $\sum_{k\ge k_0}a_kt^{k/p}$ with one fixed
denominator $p$. That convergence and the fixed $p$ are what Lemma 3 needs.
Valette states the fact as his Puiseux lemma ([V, Proposition 1.8.4]).
The growth dichotomy for polynomially bounded structures ([DM, 4.12–4.13],
credited there to Miller) gives only $\rho\sim at^r$, and repeating it gives
terms one at a time; it says nothing about convergence or a common
denominator, so it is not the reason. The fact also follows from other results
checked in their sources (section 8). Since $\mathbb R_{\mathrm{an}}$ is o-minimal
([DM, §2]), the monotonicity theorem ([DM, 4.1]) makes $\rho$ continuous on
some $(0,\delta)$, and $\rho(t)\to0$. So its graph $A$ over $(0,\delta)$ is a
1-dimensional subanalytic subset of $\mathbb R^2$, locally connected at
$(0,0)$, which is in its closure. Such a set is semianalytic ([BM, Theorem
6.1], credited there to Łojasiewicz's *Ensembles semi-analytiques*, IHES
1964), and so is $A\cup\lbrace(0,0)\rbrace$. By [BM, Lemma 6.3(1)], applied
to that set at $(0,0)$, there is a real-analytic $\gamma=(u,h)$ with
$\gamma(0)=(0,0)$ and $\gamma((0,\varepsilon))$ a neighbourhood of $(0,0)$ in
$A$, and after the change of parameter $u(s)=s^p$ used in the proof of [BM,
Theorem 6.4], $\rho(t)=h(t^{1/p})$ with $h$ analytic. That is the fact. Two
sources often given for it were not used: the Denef–van den Dries quantifier
elimination for $\mathbb R_{\mathrm{an}}$ (*p-adic and real subanalytic sets*,
Ann. of Math. 128, 1988), which was not read; and [DM], which on checking does
not state it for $\mathbb R_{\mathrm{an}}$: its only Puiseux statement, 5.2,
is the analog for $\mathbb R_{\mathrm{an}}$ with real powers, credited to
Miller (Ann. Pure Appl. Logic 68, 1994). The $n=2$ statement does not use the
fact. With the fact, Lemma 3 gives
the two-term formula in every dimension, in terms of the $(q,B,\varepsilon,c)$ of $\rho$. What is missing for
$n\ge3$ is only a procedure for $\varepsilon$ and $c$, which is the same gap as
for $q$. Logarithms do appear outside the analytic class: the flat-base example
of the feasible-germ note already has $\Delta(s)\sim s(\log 1/s)^{-1/2}$.

**Jets (proved).** Let $(D',R')$ differ from $(D,R)$ by $O(\lvert c\rvert^{M_F+1})$
and $O(\lvert c\rvert^{M_G+1})$, with $D\ge a\lvert c\rvert^N$. Put
$\theta_D=(M_F+1)/N-1$ and $\theta_R=(M_G+1)/N-q$. On $\lbrace D\le t\rbrace$,
$D'=D(1+O(t^{\theta_D}))$ and $\lvert R-R'\rvert=O(t^{q+\theta_R})$, so
comparing sublevel sets as in the proof of Theorem 2,

$$
\rho\bigl(t(1-Kt^{\theta_D})\bigr)-Kt^{q+\theta_R}\le\rho'(t)\le
\rho\bigl(t(1+Kt^{\theta_D})\bigr)+Kt^{q+\theta_R},
$$

hence $`\rho'=\rho\,(1+O(t^{\min(\theta_D,\theta_R)}))`$. When both exceed
$\varepsilon$, $\rho$ and $\rho'$ share $B$, $\varepsilon$ and $c$, and so do
the two $\Delta$'s. The argument is symmetric, so the test can be run on the
truncated data: if the truncation's $\varepsilon'$ is below
$\min(\theta_D,\theta_R)$, it is the true $\varepsilon$.

## 4. How to compute $c$ and $\varepsilon$

Run the procedure of Proposition A, but keep the whole substitution. Once a
root becomes simple after the slides
$c_0=T^{Q}$, $c_1=\sum_k\xi_kT^{p_k}+T^{p}u$, the remaining unknown $u(T)$ is
a power series in $T$ with $u(0)=0$, by the implicit function theorem, and its
coefficients follow one per step from $P(T,u(T))=0$. Substituting gives $D$
and $R$ as power series in $T$. Then form $\Phi=R/D^q$, invert
$w=(D/b)^{1/\delta}=T(1+\dots)$, and read $\Phi=B(1+\lambda w^\kappa+\dots)$.
So $\varepsilon=\kappa/\delta$ and $`c=\lambda\,b^{-\kappa/\delta}`$. On an axis
the parameter is the coordinate itself. On an exact component $u=0$ the series
is the restriction. `experiments/second_order_term.py` does exactly this, in 120-digit
floating point after the first slide, so like `feasible_side_polar_numeric.py` it tests the
procedure rather than certifying it. For the general technique of Newton
polygons taken relative to an arc, with a sliding step, see Kuo and
Parusiński in section 8 (not read here).

Hand checks:

| Example | Winner | $\Phi$ along it | $q,\ \varepsilon,\ c$ | Second term of $\Delta/\Delta_0$ |
| :--- | :--- | :--- | :--- | :--- |
| Box: $(c_0+c_1)^2+c_0^4$, $R=c_0$ | axis $c_1=0$ | $(1+c_0^2)^{-1/2}=1-\tfrac12D+\dots$ | $\tfrac12,\ 1,\ -\tfrac12$ | $-\tfrac14s^2$ |
| $c_0^4+c_1^2$, $R=c_0+c_0^2$ | axis | $1+c_0=1+D^{1/4}$ | $\tfrac14,\ \tfrac14,\ 1$ | $+\tfrac43(s/4)^{1/3}$ |
| $c_0^4+c_0^5+c_1^2$, $R=c_0$ | axis | $(1+c_0)^{-1/4}$ | $\tfrac14,\ \tfrac14,\ -\tfrac14$ | $-\tfrac13(s/4)^{1/3}$ |
| $c_0^2+c_1^6$, $R=-c_0^2+c_0c_1^2$ | branch $`c_0\approx\sqrt{3/2}\,c_1^{3}`$ | numerical | $\tfrac56,\ \tfrac16,\ -1.0513$ | $-3s$ |

The last row agrees with the closed form $\Delta=s^6/\bigl(432(1+s)^3\bigr)$
recorded in the feasible-germ note's section 5 and in
`feasible_side_polar_numeric.py`, whose second term is $-3s$. The simplex
(${c_0^4+c_1^2}$, $R=c_0$) and the base-condition example have $\Phi\equiv1$ on
the winner, so $\Delta=\Delta_0$ exactly; the direct maximization agrees to
$10^{-40}$.

## 5. Numerical comparison

The script predicts $K$ and $\theta$ in $\Delta/\Delta_0=1+Ks^\theta+\dots$,
$K=\frac{c}{1-q}(qB)^\theta$, and measures $(\Delta/\Delta_0-1)/s^\theta$ with a
theory-free maximization of $sR-D$ (exact inner maximum over $c_0$, search over
$c_1$). It also evaluates the Legendre transform of the truncated $\rho$ series
(30 terms), which predicts $\Delta$ itself.

| Example | $q$ | $\varepsilon$ | $\theta$ | $K$ predicted | measured at $s=10^{-6}$ | $10^{-10}$ | $10^{-12}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| box | 1/2 | 1 | 2 | −0.25 | −0.25 | −0.25 | −0.25 |
| audit | 2/3 | 1 | 3 | −1/6912 | −1/6912 | −1/6912 (to $10^{-5}$) | precision floor |
| $\kappa=1/4$ | 5/6 | 1 | 6 | −0.0261639 | −0.0261639 at $s=10^{-4}$; floor below | | |
| fastest $t=1$ | 3/4 | 1/12 | 1/3 | 6.868285 | 7.0909 | 6.87843 | 6.87047 |
| $c_0^2+c_1^6$ | 5/6 | 1/6 | 1 | −3 | −2.999994 | −3.000000 | −3.0 |
| $R=c_0+c_0^2$ | 1/4 | 1/4 | 1/3 | 0.839947 | 0.84348 | 0.84011 | 0.83998 |
| $D+c_0^5$ | 1/4 | 1/4 | 1/3 | −0.209987 | −0.20862 | −0.20992 | −0.20997 |
| random 00 | 1/3 | 1/3 | 1/2 | −2.886751 | −2.84975 | −2.88638 | −2.88671 |
| random 07 | 1/2 | 1/4 | 1/2 | −1.088662 | −1.08681 | −1.08864 | |
| random 11 | 1/4 | 1/4 | 1/3 | 1.679895 | 1.69401 | 1.68055 | 1.68004 |
| tie, $\mu=0$ | 1/4 | none | – | 0 | $\lt10^{-40}$ | $\lt10^{-40}$ | $\lt10^{-40}$ |
| tie, $\mu=+\frac12$ | 1/4 | 1/4 | 1/3 | 1.679895 | 1.71448 | 1.68153 | 1.68025 |
| tie, $\mu=-\frac12$ | 1/4 | 1/4 | 1/3 | −0.419974 | −0.41399 | −0.41969 | −0.41991 |
| tie, later $\varepsilon$ | 1/4 | none | – | 0 | $\lt10^{-40}$ | $\lt10^{-40}$ | $\lt10^{-40}$ |

The measured column approaches $K$ at the rate of the next term, as it should.
The three-term formula is checked the same way: for $R=c_0+c_0^2$ one has
$\rho=t^{1/4}+t^{1/2}$ exactly, so with $\eta=(s/4)^{1/3}$ it predicts
$\Delta/\Delta_0=1+\tfrac43\eta+\tfrac89\eta^2+O(\eta^3)$. At $s=10^{-6}$ that is
$1+0.0084347$, and the direct maximization gives $1+0.0084348$.
The series prediction of $\Delta$ itself agrees with the direct maximization to
a relative $10^{-37}$ or better at every $s\le10^{-8}$ in every row, which is the
precision of the maximization. At larger $s$ the 30-term truncation of $\rho$
limits it in some rows, most in the tie rows, whose branch series converge
slowly (for example $2\cdot10^{-24}$ at $s=10^{-6}$ for $\mu=+\frac12$). "Precision floor" means
$Ks^\theta$ is below the $\sim10^{-39}$ relative accuracy of the direct
maximization, so only the larger $s$ test it.

On the 30 seeded random pairs of `feasible_side_polar_numeric.py` (same
generator and seed),
the 24 power laws all agree: the measured ratio at $s=10^{-10}$ matches $K$ to
the expected next-order error (worst $`0.12\%`$, random 22, $\theta=2/3$, and
shrinking by about $4.6\times$ per factor $100$ in $s$), and the series
prediction of $\Delta$ matches to $10^{-39}$. Two of the 24 have
$\Phi\equiv B$ on the winner and show $\Delta=\Delta_0$ to $10^{-90}$. The six
zero responses were not re-run. Full table: `experiments/second_order_term_random_output.txt`.

**This explains the small misfits in `feasible_side_polar_numeric.py`.** Its
run reports $\Delta/\text{pred}=1.00319$ and a measured exponent $4.0025$ for
"fastest $t=1$" at $s=10^{-10}$, and $\Delta/\text{pred}=1.00078$ for random 11. Those are the second
terms: $6.868\cdot10^{-10/3}=0.00319$ and $1.680\cdot10^{-10/3}=0.00078$. In the
fastest example the correction is still $`7\%`$ at $s=10^{-6}$, because
$\varepsilon=1/12$ is small; that is why its exponent converges slowly.

**A caution about `feasible_side_polar_numeric.direct_delta`.** It refines only the best point
of its $c_1$ grid. With two nearly tied narrow valleys ("tie, later
$\varepsilon$") it settled on the wrong valley at $s=10^{-10}$ and $10^{-12}$
and reported a $4\cdot10^{-4}$ relative shortfall. `second_order_term.py` has its own
maximizer that refines every local maximum of the grid, and it finds
$\Delta=\Delta_0$ to $10^{-40}$ there. None of the rows checked in the
feasible-germ note is affected; `feasible_side_polar_numeric.py` is not changed
here.

## 6. What is proved and what is not

| Statement | Status |
| :--- | :--- |
| Lemma 3: two-term and three-term expansion of $\Delta$ from those of $\rho$, any $n$ | Proved |
| Exactness: $\Delta=\Delta_0$ near $0$ iff $\rho=Bt^q$ near $0$ | Proved |
| Lemma 1: $`\rho_\beta=t^{q}\,\Phi_\beta(\tau_\beta(t))`$ on a branch | Proved |
| Lemma 2 and the box of section 1 ($n=2$): the second term comes from one branch, the lexicographic winner | Proved given Proposition A parts 1 and 3, which are themselves a proof sketch |
| No logarithms, $n=2$ | Proved given Proposition A parts 1 and 3 |
| No logarithms and the two-term formula in terms of $\rho$, any $n$ | Proved; the one-variable fact it uses (convergent Puiseux series with one denominator) is derived in section 3 from [BM] and [DM], checked in the sources |
| Jet orders $M_F+1\gt N(1+\varepsilon)$, $M_G+1\gt N(q+\varepsilon)$ | Proved (sufficient, not shown sharp) |
| The Newton–Puiseux procedure for $c$, $\varepsilon$ terminates and is exact | Sketched only; implemented in floating point |
| A finite procedure for $c$, $\varepsilon$ when $n\ge3$ | Open |
| Non-analytic ($C^N$) data: whether a second term exists and what it depends on | Open; logarithms can occur |

## 7. Reproduce

From the repository root, with sympy and mpmath installed (they are not
dependencies of this project):

```
python experiments/second_order_term.py           # the examples above, s = 1e-3 ... 1e-12 (~25 min)
python experiments/second_order_term.py --random  # the 30 seeded pairs (~12 min)
python experiments/second_order_term.py "box"     # one example by name
python -m pytest -q tests/test_second_order_term.py   # quick checks, skipped without sympy
```

The script reuses the Newton–Puiseux helpers of
`experiments/feasible_side_polar_numeric.py` and does not change them.

## 8. Sources

Checked in the source itself: [BM] Theorem 6.1, Lemma 6.3 and the proof of
Theorem 6.4; [DM] §2 (o-minimality of $\mathbb R_{\mathrm{an}}$, and globally
subanalytic = definable in $\mathbb R_{\mathrm{an}}$), 4.1, 4.12, 4.13 and 5.2;
[V] Proposition 1.8.4.

- [BM] E. Bierstone and P. D. Milman, *Semianalytic and subanalytic sets*,
  Publ. Math. IHÉS 67 (1988), 5–42,
  [open access on Numdam](https://www.numdam.org/item/PMIHES_1988__67__5_0/).
- [DM] L. van den Dries and C. Miller, *Geometric categories and o-minimal
  structures*, Duke Math. J. 84 (1996), 497–540, read in the
  [revised version of 20 February 2001](https://people.math.osu.edu/miller.1987/newg.pdf),
  whose item numbers are used here.
- [V] G. Valette, *On subanalytic geometry*, [arXiv:2507.23622](https://arxiv.org/abs/2507.23622),
  version 1 (2025), to appear in *Panoramas et Synthèses*.

Not read: T.-C. Kuo and A. Parusiński, *Newton polygon relative to an arc*,
Real and Complex Singularities (São Carlos, 1998), Chapman & Hall/CRC Res.
Notes Math. 412 (2000), 76–93, cited as printed in the references of
[arXiv:2405.06302](https://arxiv.org/abs/2405.06302); and J. Denef and
L. van den Dries, *p-adic and real subanalytic sets*, Ann. of Math. 128 (1988),
79–138.
