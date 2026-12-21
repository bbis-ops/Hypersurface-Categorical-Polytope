# The quadratic-form law without Theorem 3

Draft, 21 Dec 2026. Local only. Not reviewed. Checked by
`check_quadratic_form_elementary.py` (exact identities with sympy, plus
floating-point evidence that is labelled as evidence).

## Setting

$P=[0,1]^2$, $v=0$, $F=-(x_0^4+x_1^4)$, $G=tx_0^2+ux_0x_1-x_1^2$, and
$\Delta(s)=\max_P(F+sG)-F(v)-sG(v)=\max_P(F+sG)$, since $F(v)=G(v)=0$.

The law (`conjectures/quadratic-form-law.json`): $\Delta(s)=\Theta(s^2)$ when
$t\gt0$, or $u\gt0$ and $u^2\gt-4t$; otherwise $\Delta\equiv0$.

## Why the certificate refuses nine grid cells

On the grid, the certificate leaves the top face $\lbrace c_0,c_1\rbrace$
**unresolved**: it cannot decide whether $G$ is positive somewhere on the open
quadrant (`positivity_unresolved`, Hypothesis 5 and §5 unresolved). The
monomial tests do not see that $G$ as a whole is $\le0$: the positive monomial
$ux_0x_1$ has weighted degree $1/2\lt1$, and no negative monomial of $G$ divides
it. So the gap is a decision gap on one binary form, not a gap in the theory.

## Proposition Q (elementary)

Let $g(z)=tz^2+uz-1$, so $G=x_1^2\,g(x_0/x_1)$, and $G(x_0,0)=tx_0^2$.

1. **Zero cells.** If $G\le0$ on the closed quadrant, then $F+sG\le F\le0$ on
   $P$, so $\Delta(s)=0$ for **every** $s\ge0$. This needs nothing but $G\le0$.
2. **Positive cells.** If $G(c)\gt0$ for some $c$ in the closed quadrant, then
   for $0\lt s\le1/M$ with $M=\lvert t\rvert+\lvert u\rvert/2+1$,

$$
\Delta(s)=\kappa s^2,\qquad
\kappa=\sup_{c\ge0,\ c\ne0}\frac{G_+(c)^2}{4\,(c_0^4+c_1^4)}\in\left(0,\tfrac{M^2}{2}\right].
$$

*Proof of 2.* Both $F$ and $G$ are homogeneous, of degrees 4 and 2. Along the
ray $\lambda c$, $F+sG=-\lambda^4N(c)+s\lambda^2G(c)$ with $N=c_0^4+c_1^4$; its
maximum over $\lambda^2\ge0$ is $s^2G(c)^2/(4N(c))$ at
$\lambda^2=sG(c)/(2N(c))$. With $\lvert c\rvert=1$, $G(c)\le M$ (from
$\lvert u\rvert x_0x_1\le\lvert u\rvert\lvert x\rvert^2/2$) and $N(c)\ge1/2$
(from $x_0^4+x_1^4-\lvert x\rvert^4/2=(x_0^2-x_1^2)^2/2$), so the optimal
$\lambda\le\sqrt{sM}\le1$ and the point stays in $P$. Taking the sup over
directions gives $\Delta(s)=\kappa s^2$ exactly. $\square$

## The 13 sign cells and the curve, checked exactly

Which case holds depends only on the signs of $t$, $u$, $u^2+4t$. Each cell gets
one symbolic certificate valid on the whole cell, not a sample point:

| Cells | Law | Certificate |
| :--- | :--- | :--- |
| $t\le0$, $u\le0$ (5 cells) | zero | every coefficient of $G$ is $\le0$ |
| $t\lt0\lt u$, $u^2+4t\lt0$ | zero | $G=t\left(x_0+\tfrac{u}{2t}x_1\right)^2-\tfrac{u^2+4t}{4t}x_1^2$, both terms $\le0$ |
| $t\lt0\lt u$, $u^2+4t=0$ (the curve) | zero | same identity; it reads $G=-(x_1-ux_0/2)^2$ |
| $t\lt0\lt u$, $u^2+4t\gt0$ | $s^2$ | $G\left(-\tfrac{u}{2t},1\right)=-\tfrac{u^2+4t}{4t}\gt0$ |
| $t=0\lt u$ | $s^2$ | $G(2/u,1)=1$ |
| $t\gt0$ (3 cells) | $s^2$ | $G(1,0)=t$ |

So the law holds on the whole $(t,u)$ plane, curve and axes included, with
$\gamma=2$ and the exact constant $\kappa$ wherever the response is positive.
The script checks every identity and that the cells number 13.

Evidence (floating point, not proof): direct maximization of $F+sG$ on the
square at $s=10^{-4}$, on the 36 grid points, finds $\Delta=0$ at all 17 zero
points and $\Delta/(\kappa s^2)$ within $3.4\times10^{-7}$ of 1 at the 19 others,
including $t=-1/6$, $u=5/6$, where $\kappa\approx1.1704\times10^{-5}$ is small
because the positive region of $g$ is narrow ($g(5/2)=1/24$).

## Relation to the theorems the calculator already uses

- **Zero cells and Lemma 2.** Lemma 2 of the face-selection document already
  lists "faces on which $R\le0$" as safe exclusions, and here $R=G$ exactly,
  with no remainder, so the audit's warning about curved channels does not
  apply. What is missing is an exact test of $R\le0$ on the face. Part 1 above
  does not even need Lemma 2.
- **Positive cells and the face-selection theorem.** Where $g$ is positive
  somewhere on $z\gt0$, the top face qualifies with a rational witness (the
  table gives one in closed form), and every monomial of $G$ has weighted degree
  exactly $q=1/2$ at the diagonal weight, so the face law gives
  $\gamma=1/(1-1/2)=2$. At $t=-1/6$, $u=5/6$ the certificate missed the witness
  $(5/2,1)$.
- **Theorem 3.** This family is homogeneous at a single weight, so it is the
  easiest case of Theorem 3, and Proposition Q decides it without the note,
  including the curve, which Theorem 3 leaves aside. It therefore says nothing
  for or against Theorem 3 in the cases where Theorem 3 does new work.

## What would move the nine cells from consistent to established

One exact decision: for a face whose restricted form is a binary form,
dehomogenize to $g(z)$ and decide by its roots on $z\gt0$ (for a quadratic,
the signs of the coefficients and of the discriminant; in general, Sturm's
theorem) whether it is positive somewhere. Then:

- "nowhere positive" licenses zero response by Lemma 2, or by Part 1 directly;
- "positive at a rational $z$" gives the face its witness, and the
  face-selection theorem licenses $\gamma=2$.

Both rest on theorems the calculator already treats as established, or on the
one-line argument above. None of it uses Theorem 3. The change to the
calculator's verdicts is not made; it waits for the user's word.

## The curved sextic of row seven, also without Theorem 3

$F=-(x_0^6+x_1^6)$, $G=-x_0^3+x_0x_1^3+tx_1^5$ on the square, any real $t$.

- **Lower bound** (already in the guide, rechecked exactly): at
  $x=(s/16,s^{2/3}/4)$, $F+sG=s^4/2048-s^6/16^6+ts^{13/3}/1024$, so
  $\Delta(s)\ge s^4/4096$ for $0\lt s\le1$ when $t\ge0$, and for small $s$ when
  $t\lt0$.
- **Upper bound.** For $x_0\ge0$, with $a=\sqrt{x_1^3/3}$,
  $2a^3+x_0^3-3a^2x_0=(x_0-a)^2(x_0+2a)\ge0$, so
  $-x_0^3+x_0x_1^3\le\tfrac{2}{3\sqrt3}x_1^{9/2}$. Split $-x_1^6$ into
  $-x_1^6/4-3x_1^6/4$. Then
  $w^4/4-pw^3/3+p^4/12=(w-p)^2(w^2/4+pw/6+p^2/12)$ with $w=x_1^{3/2}$,
  $p=2s/\sqrt3$ bounds the first part by $\tfrac{4}{27}s^4$, and
  $\tfrac34r^6-\tfrac{9}{10}qr^5+\tfrac{3}{20}q^6=\tfrac{3}{20}(r-q)^2(q^4+2q^3r+3q^2r^2+4qr^3+5r^4)$
  with $q=10ts/9$ bounds the second by $(10/9)^5t^6s^6/6$ when $t\ge0$ (drop the
  term when $t\lt0$). Dropping $-x_0^6\le0$,

$$
\frac{s^4}{4096}\le\Delta(s)\le\frac{4}{27}s^4+\frac{(10/9)^5}{6}t_+^6s^6 .
$$

So $\gamma=4$ for every $t$, elementary. The same scaling gives the leading
constant $\max_{X,Y\ge0}(-Y^6-X^3+XY^3)=1/432$, so
$\Delta(s)\sim s^4/432$. Evidence: direct maximization gives
$\Delta/s^4=0.00240,\,0.00249,\,0.00259$ at $s=10^{-5}$ for $t=1/4,1/2,3/4$,
falling toward $1/432\approx0.00231$, with local slopes $4.02$ to $4.06$ there.
That matches the guide's explanation of its fitted $4.05$ to $4.33$.

This means the rule of row five is **refuted** on the sextic by an elementary
theorem, not only contradicted by finite-scale bounds. Again nothing is
changed in the record yet.

## What stays open

- Theorem 3 itself is not reviewed by any of this. These two families no
  longer depend on it.
- The calculator change (an exact binary-form positivity decision, and an
  elementary homogeneous or Young-inequality bound for cases like the sextic)
  is not written.
- Issues #31 to #33 are about rules on the presets; Proposition Q does not touch
  their verdicts, except that it supports the guide's reading of row five
  through the sextic.
