# Proposition A, written out

**Companion to the [feasible-germ research note](RESEARCH_FEASIBLE_GERM_LAW.md#proposition-a)** ·
written 12 December 2026 · not independently reviewed

Reviews of [PR 42](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/42)
asked for two parts of Proposition A to be checked before it is treated as a
theorem: the termination of the two-variable Newton–Puiseux procedure, and the
use of the curve selection lemma in the upper bound. This document writes out
both. It comes from the same source as the note, so it is a fuller argument for
a specialist to check, not a check. The
[reviewer checklist](REVIEW_PROPOSITION_A.md) is a one-page summary.

| Piece | Status here |
| :--- | :--- |
| [Lemma T](#1-the-two-variable-procedure): the procedure terminates and returns every real half-branch of $\Gamma\cap\lbrace R\gt0\rbrace$ once, with its leading terms | Proved below for the note's exact polynomial input, from the classical Newton–Puiseux theorem |
| [The upper bound of part 2](#2-the-upper-bound-of-part-2-line-by-line) | Written out step by step. No gap found; the three steps that are more than bookkeeping are flagged, and the curve selection lemma is restated from its source |
| Exact branch counts against the procedure | Computed on stress cases and seeded random cases. Evidence only |
| Part 1 and the lower bound of part 2 | As in the note |
| A finite procedure for $n\ge3$ | Still open |
| [The Jongen–Jonker–Twilt sentence](#3-the-jongenjonkertwilt-sentence) | Abstract re-read; full text not reached |

## 1. The two-variable procedure

Throughout this section $n=2$, $Q=[0,\infty)^2$, $Q^\circ=(0,\infty)^2$,
$`J=\partial_0R\,\partial_1D-\partial_1R\,\partial_0D`$, and

$$
\Gamma=A_0\cup A_1\cup\bigl(\lbrace J=0\rbrace\cap Q^\circ\bigr),\qquad
A_0=\lbrace c_1=0\lt c_0\rbrace,\quad A_1=\lbrace c_0=0\lt c_1\rbrace,
$$

as in the note.

### Hypotheses

- **(H1)** $D,R\in K[c_0,c_1]$ for a subfield $K\subset\mathbb R$. Running the
  procedure also needs exact arithmetic, factorization over $K$, and real root
  isolation over real algebraic extensions of $K$, which $\mathbb Q$ and real
  number fields allow. The proof uses only $K\subset\mathbb R$.
- **(H2)** $R(0)=0$ and $R\not\equiv0$.
- **(H3)** $J\not\equiv0$.
- **(H4)** $D(0)=0$, and $D(c)\gt0$ for every $c\ne0$ in $Q$ with
  $\lvert c\rvert\le r_0$, for some $r_0\gt0$.

These are the note's input class. Nothing is assumed about the signs of face
parts.

**Half-branches.** A *real half-branch* of a polynomial $f$ in $Q^\circ$ is the
germ at $0$ of a set $\lbrace(c_0,y(c_0)):0\lt c_0\lt\varepsilon\rbrace$, where
$y$ is a convergent Puiseux series with real coefficients and positive leading
coefficient, $f(c_0,y(c_0))\equiv0$, and fractional powers of $c_0\gt0$ are the
positive ones. Its ramification $N_y$ is the least $N$ with
$y\in\mathbb R\lbrace c_0^{1/N}\rbrace$, and $T=c_0^{1/N_y}$ is its
**parameter**. A polynomial $h$ that does not vanish on the branch has
$h=aT^\alpha(1+O(T))$ there, with $a\ne0$. For two such functions, $\alpha/\delta$
and $ab^{-\alpha/\delta}$ do not depend on the parameter: they are the limits of
$\log h/\log k$ and of $h/k^{\alpha/\delta}$ along the branch.

### The procedure, stated exactly

**Polygons.** For $g(T,u)=\sum g_{ij}T^iu^j$ with $g(0,u)\not\equiv0$, the
Newton polygon is the convex hull of $\lbrace(i,j):g_{ij}\ne0\rbrace+[0,\infty)^2$.
Each compact edge $E$ lies on a line $qi+pj=M_E$ with $p,q$ coprime positive
integers: a root $u\sim\xi T^{p/q}$ makes the monomials on $E$ the lowest ones.
Its edge polynomial is $\varphi_E(\xi)=\sum_{(i,j)\in E}g_{ij}\xi^{j-j_E}$, where
$j_E$ is the least $j$ on $E$, so $\varphi_E(0)\ne0$. The **slide** along
$(E,\xi)$ is

```math
T=T'^{\,q},\qquad u=T'^{\,p}(\xi+u'),\qquad
g'(T',u')=T'^{\,-M_E}\,g\bigl(T'^{\,q},T'^{\,p}(\xi+u')\bigr).
```

**Nodes.** A node $\nu$ carries integers $N_\nu\ge1$, $e_\nu\ge0$ and a real
polynomial $\phi_\nu(T)$, meaning $c_0=T^{N_\nu}$ and
$c_1=\phi_\nu(T)+T^{e_\nu}u$. For $h\in\lbrace R,D\rbrace$ put
$h_\nu(T,u)=h\bigl(T^{N_\nu},\phi_\nu(T)+T^{e_\nu}u\bigr)$. The root has $N=1$,
$e=0$ and $\phi=0$. The child made by the slide along $(E,\xi)$ has $N'=qN$,
$e'=qe+p$ and $`\phi'(T')=\phi(T'^{\,q})+\xi T'^{\,e'}`$.

**Leaf test.** For $h(T,u)=\sum h_{ij}T^iu^j\not\equiv0$, let $i_0$ be the least
$i$ with some $h_{ij}\ne0$. The test passes when $h_{i_0,0}\ne0$, and it then
reads $(i_0,h_{i_0,0})$. In words: among **all** monomials of $h$, the lowest
power of $T$ has a coefficient that is nonzero at $u=0$.

**Steps.**

- **(P0) Axes.** On each half-axis where $R\not\equiv0$, read the lowest terms
  $ac^\alpha$ of $R$ and $bc^\delta$ of $D$. Keep the axis when $a\gt0$.
- **(P1) Factors.** Factor $J$ in $K[c_0,c_1]$. Keep one copy of each
  irreducible factor that is not an associate of $c_0$ or $c_1$, vanishes at
  $0$, and does not divide $R$.
- **(P2) Trees.** For each kept factor $f$, expand the root with $g=f(T,u)$. To
  expand a node $\nu$ with polynomial $g$:
  - **(a) Exact branch.** If $\nu$ is not the root and $u$ divides $g$, read the
    lowest terms of $R_\nu(T,0)$ and $D_\nu(T,0)$, keep this branch when the
    coefficient for $R$ is positive, and continue with $g/u$.
  - **(b) Edges.** For each compact edge $E$ of the Newton polygon of $g$ and
    each real root $\xi\ne0$ of $\varphi_E$, of multiplicity $\mu$ (only
    $\xi\gt0$ at the root), make the child $\nu'$. If $\mu=1$ and the leaf test
    passes for both $R_{\nu'}$ and $D_{\nu'}$, then $\nu'$ is a leaf: keep its
    branch, with the data read, when the coefficient for $R$ is positive.
    Otherwise expand $\nu'$.

<a id="lemma-t"></a>

**Lemma T.** Assume (H1)–(H4).

1. **Termination.** Every tree in (P2) is finite. Its depth is at most
   $\lceil m_f\kappa_f\rceil+A_f+1$, where $`m_f=\mathrm{ord}_{c_1}f(0,c_1)`$,
   $`\kappa_f=\frac12\mathrm{ord}_{c_0}\mathrm{Disc}_{c_1}(f)`$ and
   $A_f=\deg f\cdot\max(\deg D,\deg R)$.
2. **Completeness.** The kept axes and branches are pairwise distinct, and
   their union is the germ at $0$ of $\Gamma\cap\lbrace R\gt0\rbrace$.
3. **Leading data.** For each kept branch, the node's $T$ is the branch's
   parameter, and the data read are the leading terms $aT^\alpha$ of $R$ and
   $bT^\delta$ of $D$ along it, with $a,b\gt0$. For a kept axis the same holds
   with the coordinate as parameter.

Consequently $q_\Gamma$ is the minimum of $\alpha/\delta$ over the kept branches
and axes, with $q_\Gamma=\infty$ if there are none, and the minimum is attained.
Any real-analytic arc $c(\tau)$ with $c(0)=0$ that lies in $\Gamma$, with $R\gt0$,
for small $\tau\gt0$ stays in one kept branch or axis. In a small punctured
ball these are finitely many disjoint sets, each closed there, and the arc is
connected. If $c_0(\tau)=k\tau^s(1+O(\tau))$ on
a branch of ramification $N$, then $T=k^{1/N}\tau^{s/N}(1+O(\tau))$. So the
orders along the arc are $s/N$ times those along the branch, the ratio is the
same, and $\lim R/D^{\alpha/\delta}$ is still $ab^{-\alpha/\delta}$. Part 1 of
Proposition A then gives the note's formula for $B$. Lemma T itself does not
use Proposition A.

### Four standard facts

**(F1) Newton–Puiseux.** Let $g\in\mathbb C[T,u]$ with
$m=\mathrm{ord}_ug(0,u)$ finite. Then $g$ has exactly $m$ roots of positive
order in the field of Puiseux series in $T$, counted with multiplicity. They
converge, and near $(0,0)$, $g$ is a unit times their product
$\prod_k(u-u_k)$. A root is either $u\equiv0$, which happens exactly when $u$
divides $g$, or has a leading term $\xi T^{p/q}$ with $\xi$ a root of
$\varphi_E$ for the edge $E$ of slope $p/q$. The multiplicity of $\xi$ in
$\varphi_E$ is the number of roots with that leading term, and the roots of
positive order of the slid polynomial $g'$ are the series
$T'^{-p}u_k(T'^{q})-\xi$ for those roots. See Casas-Alvero, *Singularities
of plane curves* (2000), chapter 1, or Wall, *Singular points of plane curves*
(2004), chapter 2. Neither book was read for this revision.

**(F2) Real points.** Let $f\in\mathbb R[c_0,c_1]$ be squarefree with
$c_0\nmid f$, and let $Y_f$ be its roots of positive order in $c_1$, as Puiseux
series in $c_0$. The Weierstrass polynomial of $f$ in $c_1$ is
$\prod_{y\in Y_f}(c_1-y(c_0))$, so for small $c_0\gt0$ the zeros of $f$ near $0$
are the numbers $y(c_0)$. If $y$ has a non-real coefficient, then
$`\mathrm{Im}\,y(c_0)`$ is a nonzero convergent series in $c_0^{1/N}$, which does
not vanish for small $c_0\gt0$. So the real half-branches of $f$ in $Q^\circ$
are the graphs of the $y\in Y_f$ with real coefficients and positive leading
coefficient. Distinct such $y$ give distinct germs, since their difference has
finite order.

**(F3) Separation.** Let $f\in K[c_0,c_1]$ be squarefree, of degree $d\ge1$ in
$c_1$. By Gauss's lemma it is squarefree, hence separable, over $K(c_0)$. So
$\mathrm{Disc}_{c_1}(f)\not\equiv0$, and its $d$ roots $y_1,\dots,y_d$ in the
Puiseux field are distinct. For any two $y\ne y'$ in $Y_f$,

```math
\mathrm{ord}_{c_0}(y-y')\le\kappa_f=\tfrac12\,\mathrm{ord}_{c_0}\mathrm{Disc}_{c_1}(f).
```

*Proof.* Write $`v=\mathrm{ord}_{c_0}`$, let $`\ell`$ be the leading coefficient of
$`f`$ in $`c_1`$, and put $`w_i=\min(v(y_i),0)`$. Then
$`\mathrm{Disc}_{c_1}(f)=\ell^{2d-2}\prod_{i\lt j}(y_i-y_j)^2`$. If $k$ roots have
negative order, the coefficient of $c_1^{d-k}$ is $\pm\ell$ times an elementary
symmetric function whose unique term of least order is the product of those $k$
roots. That coefficient is a polynomial, so $v(\ell)+\sum_iw_i\ge0$. A pair
that contains a root of negative order has
$v(y_i-y_j)\ge\min(v(y_i),v(y_j))\ge w_i+w_j$, and the sum of $w_i+w_j$ over all
pairs is $(d-1)\sum_iw_i$. Every other pair has $v(y_i-y_j)\ge0$. Hence

$$
v(\mathrm{Disc})\ge(2d-2)\Bigl(v(\ell)+\sum_iw_i\Bigr)
+2\sum_{\lbrace y,y'\rbrace\subset Y_f}v(y-y')
\ge2\sum_{\lbrace y,y'\rbrace\subset Y_f}v(y-y'),
$$

and every term of the last sum is positive. $\square$

**(F4) Intersection numbers.** For a branch $\beta$ of $f$ at $0$ with parameter
$T$, and a polynomial $h$ that does not vanish on it, $`\mathrm{ord}_Th|_\beta`$
is the intersection number of $h$ with $\beta$ at $0$. Summed over the branches
of $f$ it is $I_0(f,h)$, which Bézout's theorem bounds by $\deg f\cdot\deg h$
when $f$ and $h$ are coprime. See Fulton, *Algebraic curves*, chapters 3 and 5,
and Casas-Alvero, chapter 2; neither was read for this revision. Only the
explicit depth bound uses (F4).

### Proof of Lemma T

Fix a kept factor $f$. It is irreducible over $K$, hence squarefree, and
$m_f\ge1$ because $f(0)=0$ and $c_0\nmid f$. Its $m_f$ roots of positive order,
the set $Y_f$, are distinct by (F3).

**Step 1 · Nodes are clusters of roots.** For a node $\nu$, let $C_\nu$ be the
set of $y\in Y_f$ for which $y(T^{N_\nu})-\phi_\nu(T)$ has order greater than
$e_\nu$ in $T$. Induction on depth with (F1) gives four facts.

- The roots of positive order of the node's polynomial $g$ are the series
  $T^{-e_\nu}\bigl(y(T^{N_\nu})-\phi_\nu(T)\bigr)$ for $y\in C_\nu$.
- The child along $(E,\xi)$ has as its cluster the $y\in C_\nu$ whose series
  starts with $\xi T^{p/q}$, and $\mu$ is the size of that cluster, so $\mu\ge1$.
- Two clusters are disjoint unless one node descends from the other.
- The terms of $\phi_\nu$ are the first nonzero terms of every $y\in C_\nu$, and
  $N_\nu$ is the least common denominator of their exponents in $c_0$.

Only the last needs an argument. The $l$-th exponent in $c_0$ is
$\theta_l=e_l/N_l$, and $\theta_l-\theta_{l-1}=p_l/(N_{l-1}q_l)$ with $p_l,q_l$
coprime. Suppose $N_{l-1}$ is the least common denominator of
$\theta_1,\dots,\theta_{l-1}$, and let $L$ be that of $\theta_1,\dots,\theta_l$.
Then $L$ divides $N_{l-1}q_l$. Also $N_{l-1}\mid L$, and
$Lp_l/(N_{l-1}q_l)\in\mathbb Z$ forces $q_l\mid L/N_{l-1}$. So $L=N_l$. Every
$\phi_\nu$ is real, since only real $\xi$ are used.

**Step 2 · Depth before separation.** Let $\nu$ have depth $k\ge1$ and two roots
$y\ne y'$ in $C_\nu$. The $k$ exponents of $\phi_\nu$ are distinct positive
exponents of $y$, so they lie in $\frac1{N_y}\mathbb Z$, and the largest is at
least $k/N_y$. The $N_y$ conjugates of $y$ are distinct elements of $Y_f$, so
$N_y\le m_f$ and the largest exponent is at least $k/m_f$. The order of $y-y'$
exceeds it, so (F3) gives $k\lt m_f\kappa_f$. Thus every node whose cluster has
two or more roots has depth below $m_f\kappa_f$, and a node whose cluster has
one root, while its parent's has more, has depth at most
$\lceil m_f\kappa_f\rceil+1$.

**Step 3 · After separation.** Let $C_\nu=\lbrace y\rbrace$, which holds for
every node made with $\mu=1$. Then $g(0,u)=\lambda u+O(u^2)$ with
$\lambda\ne0$, and $g$ has real coefficients. By the implicit function theorem,
its only root of positive order is a real power series $u_y(T)$ with
$u_y(0)=0$. So
$y(c_0)=\phi_\nu(c_0^{1/N_\nu})+c_0^{e_\nu/N_\nu}u_y(c_0^{1/N_\nu})$ is real,
$N_y\mid N_\nu$, and with Step 1, $N_y=N_\nu$: the node's $T$ is the branch's
parameter.

- If $u\mid g$, then $u_y\equiv0$. Step (a) reads $R$ and $D$ on the branch
  exactly, and $g/u$ is a unit at $0$, so (b) makes no child.
- Otherwise $`s=\mathrm{ord}_Tg(T,0)\ge1`$, and the only compact edge runs from
  $`(0,1)`$ to $`(s,0)`$. So $`q=1`$, $`p=s`$, and $`\varphi_E`$ is linear with one real
  root. The only child again has a one-root cluster, and $`e'=e_\nu+s\ge e_\nu+1`$.

*The leaf test is sound at every node.* Let $u(T)$ be any root of positive order
of a node's polynomial and $h\in\lbrace R,D\rbrace$. Along the corresponding
branch, $h=h_\nu(T,u(T))$. If the test passes with $(i_0,h_{i_0,0})$, then

```math
h_\nu(T,u(T))=T^{i_0}\Bigl(\sum_jh_{i_0,j}\,u(T)^j+O(T)\Bigr)
=T^{i_0}\bigl(h_{i_0,0}+o(1)\bigr),
```

so the data read are the leading term of $h$ along the branch.

*It passes eventually.* $h_\nu(T,u)-h_\nu(T,0)$ is divisible by $T^{e_\nu}u$,
because $h(c_0,c_1+w)-h(c_0,c_1)$ is divisible by $w$. So every monomial of
$h_\nu$ that contains $u$ has $T$-degree at least $e_\nu$, and
$`h_\nu(T,0)=h|_\beta+O(T^{e_\nu+1})`$ since $u_y=O(T)$. Let
$`A_h=\mathrm{ord}_Th|_\beta`$. Once $e_\nu\ge A_h$, $h_\nu(T,0)$ has order $A_h$
and the leading coefficient of $h|_\beta$, every monomial with $u$ has degree at
least $A_h$, and the test passes. Along the chain $e$ rises by at least one per
node, so the chain ends within $\max(A_R,A_D)$ further nodes. Step 4 shows
these orders are finite.

**Step 4 · Finite orders.** Let $y\in Y_f$ be real with positive leading
coefficient, with branch $\beta$ and parameter $T$. By (H4), $D\gt0$ on $\beta$
near $0$, so $`D|_\beta\not\equiv0`$ and its leading coefficient $`b`$ is positive.
Suppose $`R|_\beta\equiv0`$. Then $R$ vanishes on the image of a small complex
disc under $T\mapsto(T^{N_y},y(T^{N_y}))$, an infinite set of common zeros of
$f$ and $R$. Coprime polynomials in two variables have finitely many common
zeros, so $f$ and $R$ have a common factor over $\mathbb C$, hence over $K$,
since a greatest common divisor over $K$ is one over $\mathbb C$. As $f$ is
irreducible over $K$, $f\mid R$, which (P1) excludes. So $A_R$ and $A_D$ are
finite. By (F4), $A_R\le\deg f\cdot\deg R$, and $A_D\le\deg f\cdot\deg D$
because $f\nmid D$.

**Step 5 · Every branch is found.** Let $\beta$ be a real half-branch of $f$ in
$Q^\circ$. By (F2) it is the graph of some $y\in Y_f$, which lies in the root's
cluster. Suppose $y\in C_\nu$ for a node $\nu$ that is expanded. If
$y(T^{N_\nu})=\phi_\nu(T)$ exactly, then $u\mid g$ and (a) reads $\beta$.
Otherwise let $\xi T^{p/q}$ be the leading term of
$T^{-e_\nu}\bigl(y(T^{N_\nu})-\phi_\nu(T)\bigr)$. Then $\xi$ is real, it is
positive at the root because $y\gt0$, and $\varphi_E(\xi)=0$ for the edge $E$ of
slope $p/q$, by (F1). So $y$ lies in the cluster of a child that the procedure
makes. Depth is bounded by Steps 2 and 3, so $y$ ends at a node where it is
read: an exact branch in (a), or a leaf, whose cluster is $\lbrace y\rbrace$.

**Step 6 · No branch is found twice.** Leaves do not descend from one another,
so their clusters are disjoint. A branch read in (a) at $\nu$ is the root equal
to $\phi_\nu$, which lies in no child's cluster. Distinct roots give distinct
germs by (F2). Distinct irreducible factors are coprime, so they share no
half-branch, and the axes lie outside $Q^\circ$.

**Step 7 · The germ of $\Gamma\cap\lbrace R\gt0\rbrace$.** In $Q^\circ$,
$\Gamma$ is the zero set of $J$, the union of the zero sets of its irreducible
factors other than $c_0$ and $c_1$. Factors that do not vanish at $0$ miss a
small ball, and factors that divide $R$ carry $R=0$. By Step 4, every
half-branch of a kept factor has $R=aT^\alpha(1+O(T))$ with $a\ne0$, so near $0$
it lies in $\lbrace R\gt0\rbrace$ when $a\gt0$ and in $\lbrace R\lt0\rbrace$
when $a\lt0$. By (F2) these half-branches make up $\lbrace J=0\rbrace\cap Q^\circ$
near $0$. Together with (P0) for the axes, where (H4) makes $b\gt0$, this
proves parts 2 and 3. Steps 2 to 4 prove part 1. $\square$

### What changes in the note's sketch

The note's sketch is right in substance. Lemma T makes four points precise,
and the note now states them.

1. **Irreducible over which field.** Over a field $K\subset\mathbb R$ that
   contains the coefficients of $D$ and $R$, such as $\mathbb Q$ for rational
   input. This is what makes "$`f\nmid R`$" imply that $R$ has finite order on
   every branch of $f$ (Step 4).
2. **An exact branch does not end the search at its node.** When $u$ divides
   the polynomial at a node whose root has multiplicity two or more, the branch
   $u=0$ is read, and the other roots are followed in $g/u$.
3. **The leaf test looks at every monomial.** The lowest power of $T$ must be
   taken over all monomials of $R_\nu(T,u)$, not over $R_\nu(T,0)$ alone. If
   $R_\nu=Tu+T^5$ and $u\sim T$ along the branch, the order of $R$ there is $2$,
   while $R_\nu(T,0)$ suggests $5$.
4. **The separation bound** is the inequality of (F3), and it gives the depth
   bound of Lemma T.

The route is the classical Newton–Puiseux theorem, with contact orders bounded
through the discriminant. The Ikromov–Müller machinery that was expected to be
needed was not used, and their papers were not consulted for this.

**The two implementations.**
[`feasible_side_polar_numeric.py`](../experiments/feasible_side_polar_numeric.py)
follows (P0)–(P2), with floating-point roots after the first slide. Its leaf
test also requires that no monomial with $u$ shares the lowest power of $T$.
That stricter test reads the same data and costs at most one more slide. It
used to stop with an exception on four-fold edge roots, where mpmath's root
finder stalls short of its tolerance. It now retries those with more precision.
[`feasible_side_polar_check.py`](../experiments/feasible_side_polar_check.py)
implements only the shapes the six table rows need, and it does not factor
$J$. A repeated or shared factor would send it to its depth cap, where it raises
`Unsupported` rather than answer, but it gets there slowly.

### Checked by computation

[`feasible_side_polar_branches.py`](../experiments/feasible_side_polar_branches.py)
tests parts 1 and 2 of Lemma T against counts that use no Puiseux series. For
small $\varepsilon\gt0$, each real half-branch in $Q^\circ$ crosses the segment
$c_0+c_1=\varepsilon$ exactly once. The script counts the real zeros of a factor
there exactly, with Sturm–Tarski sequences over $\mathbb Q$, at
$\varepsilon=2^{-24},2^{-48},2^{-96}$. For a pair $(D,R)$ it splits the zeros of
$J$ by the sign of $R$. It then compares these counts with the branches that the
numeric script's procedure returns.

| Cases | Compared | Outcome |
| :--- | :--- | :--- |
| Stress factors: cusps, tacnodes, real and complex pairs with a common start, contact up to order $9/2$, branches tangent to the $c_1$-axis, four-fold clusters | 16 factors, 23 half-branches | All agree |
| Seeded random factors built to share a trunk and then split into real or complex pairs, some transposed | 200 factors, 205 half-branches | All agree |
| Seeded sparse random factors | 100 factors, 48 half-branches | All agree |
| Seeded pairs $(D,R)$, half from the numeric script's generator and half denser: branches of $J$ with $R\gt0$ and with $R\lt0$ | 200 pairs, 173 half-branches | All agree |

The counts are exact, but "$`\varepsilon`$ small enough" is not certified, which
is why three values must agree. This is evidence about the lemma and the
implementation, not a proof. The full run took 9 minutes on a Windows PC, and
`--quick`, with a fifth of the random cases, took 2.

```bash
python experiments/feasible_side_polar_branches.py --quick
```

## 2. The upper bound of part 2, line by line

**Setting.** As in Proposition A: $P$ is a bounded, full-dimensional
polyhedron, $v$ is a simple vertex and the unique maximizer of $F$ on $P$, and
$F,G$ are continuous on $P$ and real analytic near $v$. The inward edge chart is
affine, so $D$ and $R$ are real analytic on an open ball $W$ around $0$ in
$\mathbb R^n$, not only on the orthant $Q=[0,\infty)^n$. Fix $r_0\gt0$ with
$\bar B(0,r_0)\subset W$ and with the chart mapping
$U=Q\cap\bar B(0,r_0)$ onto a neighborhood of $v$ in $P$. By section 2 of the
note, $\rho$ does not depend on this choice for small $t$.

| Step | Claim | Kind |
| :--- | :--- | :--- |
| U0 | Theorem 2 applies: case 1, or case 2 with $\rho(t)\sim Bt^q$ and $q=a/b$, for positive integers $a\lt b$ | Dependency: Theorem 2, through the Łojasiewicz remark of section 3 |
| U1 | There is $t_0\gt0$ with $\lbrace c\in U:D(c)\le t\rbrace\subset B(0,r_0/2)$ for $t\le t_0$ | Bookkeeping: $D$ is continuous and positive on the compact set $U\setminus B(0,r_0/2)$ |
| U2 | For $0\lt t\le t_0$ there is $c_t\in U$ with $D(c_t)\le t$ and $R(c_t)=\rho(t)$, and $c_t\in\Gamma\cup\lbrace0\rbrace$ | Part 1: compactness, then the first-order condition on the open face that contains $c_t$, which with one constraint is the Lagrange rule (see the third item below) |
| U3 | In case 2 there is $t_1\le t_0$ with $\rho(t)\ge\frac B2t^q$ for $0\lt t\le t_1$. Then $R(c_t)\gt0$, so $c_t\ne0$ and $c_t\in\Gamma$, and $R(c_t)^b\ge(B/2)^bD(c_t)^a$ | Bookkeeping, using $D(c_t)\le t$ and $q=a/b$ |
| U4 | $A=\lbrace c\in\Gamma\cap B(0,r_0):R(c)\gt0,\ R(c)^b-(B/2)^bD(c)^a\ge0\rbrace$ contains $c_t$ for $0\lt t\le t_1$, and $c_t\to0$. So $0$ is in the closure of $A$, and $0\notin A$ | Bookkeeping |
| U5 | $A$ is semianalytic in $W$, and globally subanalytic | Bookkeeping, given analyticity on all of $W$ and integer $a,b$ |
| U6 | There is a real-analytic arc $\gamma:[0,\varepsilon)\to\mathbb R^n$ with $\gamma(0)=0$ and $\gamma(\tau)\in A$ for $0\lt\tau\lt\varepsilon$ | Cited theorem: the curve selection lemma, Lemma 2.2.3 of Valette, which gives a real-analytic arc (see the first item below) |
| U7 | Shrinking $\varepsilon$, $\gamma$ stays in one open face $S_I$, hence in $\Gamma_I$ | Bookkeeping: each $\gamma_i$ is analytic and $\ge0$, so it is $\equiv0$ or positive on $(0,\varepsilon)$ |
| U8 | $R\circ\gamma=a_\gamma\tau^\alpha(1+O(\tau))$ and $D\circ\gamma=b_\gamma\tau^\delta(1+O(\tau))$, with $a_\gamma,b_\gamma\gt0$ and integers $\alpha,\delta\ge1$ | Bookkeeping: both are analytic, positive on $(0,\varepsilon)$ and zero at $0$ |
| U9 | $b\alpha\le a\delta$, so $\alpha/\delta\le q$ | Bookkeeping: if $b\alpha\gt a\delta$, divide $(R\circ\gamma)^b\ge(B/2)^b(D\circ\gamma)^a$ by $\tau^{a\delta}$ and let $\tau\to0$ |
| U10 | $\gamma$ is admissible in the definition of $q_\Gamma$, so $q_\Gamma\le\alpha/\delta\le q$ | Bookkeeping |

In U5, $\Gamma\cap B(0,r_0)$ is the union over nonempty $I$ of

```math
\Gamma_I=\lbrace c\in B(0,r_0):c_i\gt0\ (i\in I),\ c_i=0\ (i\notin I),\
\partial_iR\,\partial_jD-\partial_jR\,\partial_iD=0\ (i,j\in I)\rbrace,
```

since $`d(R|_{S_I})`$ and $`d(D|_{S_I})`$ are dependent exactly when these
$2\times2$ minors vanish. For $\lvert I\rvert=1$ there are no minors. So $A$ is a
finite union of sets cut out by finitely many equations and inequalities between
functions analytic on $W$. That makes it semianalytic in $W$, and, being bounded
with closure in $W$, globally subanalytic. With the lower bound of part 2, U10
gives $q=q_\Gamma$, and $\gamma$ attains $q_\Gamma$.

**The steps that are more than bookkeeping.**

1. **U6, the curve selection lemma.** This is the one deep input. The version
   used must accept a set that is not closed, with the base point in its closure
   but not in the set. The later steps also need the arc to be real-analytic at
   $0$, because U7 and U8 expand $\gamma$, $R\circ\gamma$ and $D\circ\gamma$ in
   powers of $\tau$. The set is globally subanalytic once $A$ is cut down to a
   ball, as in U4. The note's proof sketch includes that cut, because $D$ and $R$
   are analytic only near $0$.

   *The lemma.* G. Valette, *On subanalytic geometry*,
   [arXiv:2507.23622](https://arxiv.org/abs/2507.23622) (version 1, 31 July 2025,
   to appear in *Panoramas et Synthèses*), Lemma 2.2.3, read in the arXiv PDF on
   13 December 2026: if $A\subset\mathbb R^n$ is globally subanalytic and $x_0$
   is in the closure of $A$, there is an analytic arc
   $\gamma:[0,\varepsilon)\to\mathbb R^n$ with $\gamma(0)=x_0$ and
   $\gamma((0,\varepsilon))\subset A$. Globally subanalytic sets are those of
   his Definition 1.1.6. So the base point need only be in the closure, and the
   arc is analytic at $0$, which is what U7 and U8 use. His proof makes a
   definable arc analytic with his Puiseux lemma, Proposition 1.8.4, which is the
   one-variable Puiseux theorem for globally subanalytic functions. An earlier
   revision of this paragraph could not restate the lemma, because the copies
   then available stopped just before it.

   *A second source.* L. van den Dries and C. Miller, *Geometric categories and
   o-minimal structures*, Duke Math. J. 84 (1996), 497–540, item 1.17, read in
   the [revised version of 20 February 2001](https://people.math.osu.edu/miller.1987/newg.pdf):
   for a subanalytic subset $A$ of a real-analytic manifold $M$ and a point $x$
   of $\mathrm{cl}(A)\setminus A$, there is an arc $\gamma:[0,1)\to M$ with
   $\gamma(0)=x$ and $\gamma((0,1))\subset A$ that extends to an analytic map
   from $(-1,1)$ into $M$. With $M=W$ this applies too: $A$ is semianalytic in
   $W$, hence subanalytic there, and $0\notin A$.

   *Polynomial data.* For polynomial $D$ and $R$, $A$ is semialgebraic, and
   Milnor's Lemma 3.1 (*Singular points of complex hypersurfaces*, 1968) is the
   classical curve selection lemma for that case. It was not read for this
   revision, and nothing here depends on it.
2. **U0 and U3, the rationality of $q$.** $A$ is semianalytic only because the
   exponent is rational, which Theorem 2 supplies through the one-variable
   asymptotics of the truncated profile. The dependence can be removed: for any
   rational $a/b$ in $(q,1)$, $\rho(t)\ge\frac B2t^q\ge\frac B2t^{a/b}$ for
   $t\le1$. The same steps then give an arc with ratio at most $a/b$, so
   $q_\Gamma\le q$. Theorem 2 is still needed for the dichotomy itself.
3. **U2, part 1.** This is the step that makes $\Gamma$ the right set. It is
   elementary. By U1, $c_t$ is an interior point of $U$ relative to $Q$, so on
   the open face $S_I$ that contains it the only possible active constraint is
   $D\le t$. If $D(c_t)\lt t$, then $c_t$ is a local maximum of $R$ on $S_I$. If
   $D(c_t)=t$ and $d(D\vert_{S_I})=0$ at $c_t$, the two differentials are
   dependent. Otherwise $\lbrace D=t\rbrace\cap S_I$ is a smooth hypersurface
   near $c_t$, $R$ has a local maximum on it at $c_t$, and the Lagrange
   multiplier rule gives $d(R\vert_{S_I})=\mu\ d(D\vert_{S_I})$. This is the
   one-inequality case of the Fritz John rule, proved directly, so it needs no
   constraint qualification and no outside reference.

Two definitional points are also fixed in the note. The arcs that define
$q_\Gamma$ lie in $\Gamma$ only for $\tau\gt0$, since $\gamma(0)=0\notin\Gamma$.
And the set $A$ in the proof sketch is intersected with a small ball.

**Other uses of the same lemma.** Theorem 3's upper bound applies it to
$\lbrace c\in[0,\delta)^n:R\gt0,\ R^b\ge(B/2)^bD^a\rbrace$, which is already
bounded and semianalytic, so the same remarks apply. Its extra step, the large
weight $\Lambda$, is bookkeeping. $D$ and $R$ restricted to the coordinate
subspace of the arc's support are nonzero, because they are positive along the
arc, so a large enough $\Lambda$ keeps every monomial with a coordinate outside
the support out of $D_w$ and $R_w$. The "relation to Theorem 3" uses arcs from
the definition of $q_\Gamma$ and the same leading-weight bookkeeping, with no
new curve selection. The lower bound of part 2 uses none. Part 3 uses instead
the structure of one-dimensional germs, which (F2) gives for polynomial data. In
general the note's part 3 cites Lemma 6.3(1) of
[Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0), as they
use it in the proof of their Theorem 6.1(1).

## 3. The Jongen–Jonker–Twilt sentence

The note cites
[Jongen, Jonker and Twilt](https://link.springer.com/article/10.1007/BF01582234),
*Critical sets in parametric optimization*, Math. Programming 34 (1986),
333–353.

- **Abstract, re-read on 12 December 2026.** It introduces generalized
  critical points (g.c. points) for one-parameter families with equality and
  inequality constraints. It says that every local minimum, every Kuhn–Tucker
  point and every point of Fritz John type is a g.c. point. The note's
  paraphrase is accurate.
- **Full text: not reached.** Springer's copy is paywalled, and the University
  of Twente repository page sits behind an automated bot check that this work
  did not pass. So the definition of a g.c. point was not read in the 1986
  paper.
- **What follows from the usual definition.** A g.c. point is usually restated
  as a feasible point where the gradients of the objective, of the equality
  constraints and of the active inequality constraints are linearly dependent.
  With that definition, near $0$ the union over $t\gt0$ of the g.c. points of
  maximizing $R$ on $\lbrace c\ge0,\ D\le t\rbrace$ is
  $\Gamma\cup\lbrace0\rbrace$, not $\Gamma$. The origin is a g.c. point for
  every $t$: there the gradient of $R$ and the $n$ gradients of the active
  constraints $c_i\ge0$ are $n+1$ vectors in $\mathbb R^n$. At $c\in S_I$ with
  $D(c)\lt t$, the condition says $`d(R|_{S_I})=0`$, and with $`D(c)=t`$ it says
  that $`d(R|_{S_I})`$ and $d(D|_{S_I})$ are dependent. Either way $c\in\Gamma_I$.
  Conversely, a point of $\Gamma_I$ with $D(c)\gt0$ is a g.c. point for
  $t=D(c)$, and near $0$, $D\gt0$ off the origin.

The note's sentence now says $\Gamma\cup\lbrace0\rbrace$ near $0$, attributes
the definition to that usual restatement, and still says that only the abstract
was read. Checking it against the full text remains open.

---

[The feasible-germ note →](RESEARCH_FEASIBLE_GERM_LAW.md) · [Reviewer checklist](REVIEW_PROPOSITION_A.md) · [Project overview](../README.md)
