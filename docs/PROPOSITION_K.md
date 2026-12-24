# Proposition K: the constant of the feasible-germ law

**Status.** Proved here as a corollary of
[Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3) of the feasible-germ note.
The proof was read step by step by one reviewing session, which suggested the
wording below and the three additions marked in the proof. It has not been
independently reviewed, and the note it rests on has not been either. The
calculator therefore prints the constant **beside** its answer and never in it,
as it does for Theorem 3 ([`propk.py`](../gitcalculator/propk.py),
[the germ layer](GITCALCULATOR.md#the-germ-layer)).

Theorem 3 says "for some $C\gt0$" and gives the exponent only. The constant is
in the same Newton data.

## Statement

Notation is that of [section 4 of the note](RESEARCH_FEASIBLE_GERM_LAW.md#4-when-newton-data-give-the-exponent):
$D$ and $R$ in the inward edge chart at a simple vertex, face parts $D_w$, $R_w$,
the ratio $r(w)$ and the selected degree $q_{\mathrm{all}}$. Theorem 2 of the
note writes $\rho(t)=\max\lbrace R(c):D(c)\le t\rbrace$.

**Proposition K.** Under the hypotheses of Theorem 3, with
$q=q_{\mathrm{all}}\lt1$, let

$$
B=\max\Bigl\lbrace\ \sup_{\xi\in(0,\infty)^n}\frac{R_w(\xi)}{D_w(\xi)^{q}}
\ :\ w\in(0,\infty)^n,\ r(w)=q\Bigr\rbrace .
$$

Only finitely many pairs $(D_w,R_w)$ occur, so this is a maximum of finitely
many numbers; $0\lt B\lt\infty$; it is attained at a ray of the common
refinement of the normal fans of $\mathcal N(D)$ and $\mathcal N(R)$ lying in
the open orthant; the inner supremum need not be attained. Then
$\rho(t)\sim Bt^q$ and

$$
\boxed{\Delta(s)\sim Cs^{\gamma},\qquad \gamma=\frac1{1-q},\qquad
C=(1-q)q^{q/(1-q)}B^{1/(1-q)}.}
$$

With $q=a/b$ in lowest terms the constant satisfies

$$
C^{b-a}=\Bigl(\frac{b-a}{b}\Bigr)^{b-a}\Bigl(\frac ab\Bigr)^{a}B^{b},
$$

so $C$ is an exact root of a rational number whenever $B^b$ is rational.

<details>
<summary><strong>Read the proof</strong> · a witness curve below, the arc of Theorem 3 above</summary>

**$B$ is positive.** Lemma 4 gives a weight with $r(w)=q$ and $R_w(\xi)\gt0$
somewhere, and (N1) gives $D_w(\xi)\gt0$, so that ratio is positive.

**Lower bound.** Take $w$ with $r(w)=q$ and $\xi$ in the open orthant. Along
$c=\tau^w\xi$,

$`\displaystyle D(\tau^w\xi)=\tau^{\mathrm{ord}_w D}\bigl(D_w(\xi)+o(1)\bigr),\qquad R(\tau^w\xi)=\tau^{\mathrm{ord}_w R}\bigl(R_w(\xi)+o(1)\bigr).`$

*(Addition 1.)* By (N1) the function $t(\tau)=D(\tau^w\xi)$ is continuous,
positive for small $\tau\gt0$ and tends to $0$, so every small $t$ equals
$t(\tau)$ for some $\tau$, with $\tau\to0$ as $t\to0$. Then
$\rho(t)\ge R(\tau^w\xi)$, and dividing by $t^q$ gives
$`\liminf_{t\to0}\rho(t)/t^q\ge R_w(\xi)/D_w(\xi)^q`$.

**Finiteness.** Theorem 3 gives $\rho(t)\sim B't^q$ with $B'$ finite, and the
lower bound gives every ratio at most $B'$, so $B\le B'\lt\infty$.

**Upper bound.** Suppose $\rho(t_k)\ge(B+\varepsilon)t_k^q$ along $t_k\to0$.
Points attaining $\rho(t_k)$ tend to $0$ and lie in the semianalytic set

$`\displaystyle A=\lbrace c:R(c)\gt0,\ R(c)^b\ge(B+\varepsilon)^bD(c)^a\rbrace.`$

Curve selection gives an analytic arc in $A$. Write it as in the proof of
Theorem 3, with weights $w$, coefficients $\xi$ and the device $w_i=\Lambda$ for
coordinates that vanish identically. If the arc is analytic only in a root
$\tau^{1/m}$, substitute $\tau=\sigma^m$; nothing below changes. By (N1),
$D_w(\xi)\gt0$, and along the arc:

- if $r(w)\gt q$, then $R/D^q$ behaves like $\tau^{\mathrm{ord}_wR-q\mathrm{ord}_wD}\to0$;
- if $r(w)=q$, then $R/D^q\to R_w(\xi)/D_w(\xi)^q\le B$;
- if $r(w)\lt q$, then $w$ does not qualify, so $R_w\le0$ on the open orthant,
  and $R\gt0$ on the arc forces $R_w(\xi)=0$, which (N2) forbids.

Each case contradicts $R/D^q\ge B+\varepsilon$. So $\rho(t)\sim Bt^q$, and the
last paragraph of the proof of Theorem 2 gives
$\Delta(s)\sim(1-q)q^{q/(1-q)}(Bs)^{1/(1-q)}$.

**The maximum is at a ray.** *(Addition 2.)* Only weights with a positive
supremum matter, since $B\gt0$. Let $w$ be one, in a relatively open cone
$\sigma$ of the common refinement. $R_w$ is constant on $\sigma$ and positive
somewhere, so every weight of $\sigma$ qualifies and $r\ge q$ on $\sigma$. The
numerator $\mathrm{ord}_wR-q\mathrm{ord}_wD$ is linear on $\sigma$, is
$\ge0$ there and vanishes at an interior point, so it vanishes on the closure of
$\sigma$. By the argument of Lemma 4 the closure has a ray $u$ in the open
orthant, with $r(u)=q$. Since $R_w$ and $D_w$ are the lowest $w$-parts of $R_u$
and $D_u$,
$`R_u(\lambda^w\xi)/D_u(\lambda^w\xi)^q\to R_w(\xi)/D_w(\xi)^q`$ as
$\lambda\to0$, so the supremum at $u$ is at least the supremum at $w$.
*(Addition 3.)* Sums of rays, which the note's script samples in three
variables, are therefore not needed for $B$. $\square$

</details>

## How the calculator computes it

[`gitcalculator/propk.py`](../gitcalculator/propk.py) and its copy in
[`web/engine.js`](../gitcalculator/web/engine.js) take the rays with
$r(w)=q$ from the note's own `candidate_rays`, a superset of the refinement's
rays, and compute each inner supremum.

- **Two variables, exact.** $R_w/D_w^q$ is constant along
  $\xi\mapsto\lambda^w\xi$, so the supremum is a one-variable problem on
  $\xi=(z,1)$, written in $y=z^g$ for the largest $g$ the exponents allow. Its
  candidates are the two ends and the positive roots of the derivative's
  numerator, isolated by Sturm bisection in exact rationals. A rational root is
  found exactly (the rational root theorem bounds its denominator). At a root
  with $y^p$ rational the value is a rational times a rational power, also
  exactly. Then $C^N$ is a rational number for an $N$ the receipt prints. Only
  a maximizer of any other kind gives a numeric value.
- **Three variables, numeric.** A deterministic search on $\xi=(x,y,1)$ in log
  coordinates on $[-40,40]^2$: a $25\times25$ grid, then Nelder–Mead from its six
  best points. The value is a lower estimate of the supremum, typically good to
  about twelve significant digits, and not certified. The browser engine runs
  the same steps in the same order, and the two give the same digits.

## Checks

| Case | $D$ | $R$ | $\gamma$ | $C$ |
| :--- | :--- | :--- | :--- | :--- |
| tilted simplex | $c_0^4+c_1^2$ | $c_0$ | $4/3$ | $C^3=27/256$, as on the tape |
| tied faces | $c_0^4+c_1^4$ | $c_0+c_1$ | $4/3$ | $C^3=27/32$, as on the tape |
| signed channel | $c_0^6+c_1^6$ | $-c_0^2+c_0c_1^2$ | $3$ | $1/432$, as V.22 |
| three-variable signed channel | $c_0^6+c_1^6+c_2^6$ | $-c_0^2+c_0c_1c_2$ | $3$ | $0.000578703703704$, which is $1/1728$ by hand at $w=(2,1,1)$ |
| tie with a mixed term | $c_0^6+kc_0^2c_1^2+c_1^6$ | $c_0+c_1$ | $6/5$ | $C^5=3125/1458$ at $k=0$, and $C^5=3125/46656$, half of it, for every $k\gt0$ |

The last row is why a tie's constant is not continuous in the loss: at $k=0$ both
channels sit at the one weight $(1,1)$ and add; for $k\gt0$ they sit at the
different weights $(1,2)$ and $(2,1)$ and do not. At finite $s$ the switch comes
near $s\approx k^{5/2}$, so a measured coefficient can be off by up to a factor
of two above that scale.

Against two earlier computations of Proposition K made outside this repository
with code that shares nothing with the calculator (one with a computer algebra
system, one by brute force over weights), on 127 distinct germs where Theorem 3
gives a law, 83 in two variables and 44 in three: all agree with the values
computed here to $10^{-10}$ relative or better, and all 83 two-variable
constants come out exact. Direct maximization of $sR-D$ on the same germs
approaches $Cs^\gamma$ in every case, slowly in a few (the tie above, and
$\gamma=12/7$). On the presets where the backend reports a measured coefficient
(tilted simplex, tied faces, cross term) it agrees with Proposition K to
$10^{-11}$.

## What is open

- Exact constants in three variables need a two-variable critical-point solve
  (resultants), which is not implemented.
- When (N1) fails the formula fails: $D=(c_0-c_1)^2+c_0^4+c_1^4$, $R=c_0+c_1$
  has $q_{\mathrm{all}}=1/2$, but direct maximization gives the exponent $4/3$.
- When (N2) fails, a conjecture (restrict to the zero set of the negative
  square and apply Theorem 3 and Proposition K there) decides the five cases
  tried, but it is not proved and the calculator does not use it.
