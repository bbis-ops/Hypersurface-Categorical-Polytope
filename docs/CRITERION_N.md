# Criterion N: the Newton polygon of the perturbed objective

**Status: new.** A separate Claude session that did not write it reviewed the
criterion, the code and 81 certificates on 21 December 2026. No mathematician outside the
project has refereed it. The review found one gap, now closed by the two
conditions on faces under [The criterion](#the-criterion): a face set aside
could lend its negative terms to another face, which gave false proofs of zero
response. The [edge reduction](#edges-that-can-only-lower-the-response) is newer
than that review and had one of its own. Each instance comes with an
explicit certificate (rational AM-GM weights, exact face signs, and a rational
point on a monomial curve) that can be checked by hand. The certificate is
implemented twice, in [`newton.py`](../gitcalculator/newton.py) and in the
browser engine, and the two agree on every input in the tests.

## Setting

A vertex $v$ of $P$ with two edges, and the edge chart $\Phi$, so that near $v$

$$
P(s,c)=F(\Phi(c))+sG(\Phi(c))-F(v)-sG(v)=-D(c)+sR(c),\qquad \Delta(s)=\max P .
$$

$D$ and $R$ are the exact pullbacks of [V.20](FORMAL_AMBIENT_FACE_TRANSPORT.md#statement).
Hypothesis 0 holds exactly, so for small $s$ every maximizer lies in a small box
$[0,\rho]^2$ of the chart (Lemma 1 of the
[face-selection theorem](FORMAL_FACE_SELECTION.md)). Hypothesis 2 is **not**
assumed: the loss may have mixed terms.

Write each term $\kappa s^hc_0^ic_1^j$ of $P$ ($h=0$ for the loss, $h=1$ for the
gain) as the point $(h,i,j)$. It is negative or positive with $\kappa$. The
negative points are the loss monomials **and the negative gain monomials**.

## The criterion

**Upper bound.** A positive point $p$ is *covered with exponent* $\gamma$ when

$$
p\ \ge\ \sum_k a_kN_k+a_0(\gamma,0,0)\quad\text{coordinate by coordinate},\qquad
a_k,a_0\ge0,\ \sum_k a_k+a_0=1,
$$

with negative points $N_k$. If $a_0=0$ and some coordinate is strict, $p$ is
*absorbed*. If $a_0=0$ and every coordinate is tight, $p$ lies on a *face*
spanned by negative points of one height; the face polynomial $f$ (every term of
that height on the face's line) is weighted-homogeneous with positive weights,
and its sign on the open quadrant is the sign of $f(z,1)$ on $z\gt0$, decided
exactly by Sturm's theorem:

- $f\le0$ with a zero inside: the whole face is set aside, since its sum is
  $\le0$. Faces are set aside first, one at a time, each decided on the terms
  still in play, and nothing set aside is used again: no other face and no
  AM-GM decomposition may use its negative terms;
- $f\lt0$ (decided on the terms left after that): the positive terms of the
  face are covered, and a fixed fraction of its negative terms stays free for
  the others. A face is used this way only if it shares no negative term with
  another face used this way;
- $f\gt0$ somewhere: $p$ needs a finite exponent.

If every positive point is absorbed or covered by its face, $\Delta(s)=0$ for
small $s$. Otherwise $\Delta(s)\le Ks^{\gamma^\ast}$ with $\gamma^\ast$ the least
of the largest exponents with which each remaining positive point is covered.

**Lower bound.** For integers $w_0,w_1,\sigma\gt0$ and a rational point
$(X,Y)$, along $c=(X\lambda^{w_0},Y\lambda^{w_1})$, $s=\lambda^\sigma$, $P$ is a
polynomial in $\lambda$. If its lowest nonzero coefficient, at $\lambda^E$, is
positive, then $\Delta(s)\ge ks^{E/\sigma}$ for small $s$.

**Conclusion.** If the upper bound gives zero, $\Delta(s)=0$ for small $s$. If
the lower exponent $E/\sigma$ equals $\gamma^\ast$, $\Delta(s)=\Theta(s^{\gamma^\ast})$.
Otherwise the criterion abstains.

## Proof

*Covering.* Weighted AM-GM gives, for $u_k,u_0\ge0$,
$\prod_ku_k^{a_k}u_0^{a_0}\le\sum_ka_ku_k+a_0u_0$. Take
$u_k=\varepsilon\lvert N_k\text{-term}\rvert$ and $u_0=K s^\gamma$; the product is
a constant times $s^{\sum a_kh_k+a_0\gamma}c^{\sum a_k(i_k,j_k)}$, which bounds
$\lvert\kappa\rvert s^hc^m$ on the box when $p$ dominates the combination
coordinate by coordinate ($s,c_0,c_1\le1$), once $K$ is large enough for the
chosen $\varepsilon$. So $\lvert\kappa\rvert s^hc^m\le\varepsilon\sum_k\lvert
N_k\text{-term}\rvert+K_\varepsilon s^\gamma$. With $a_0=0$ and a strict
coordinate, the extra factor $s$ or $c_i$ is small, so the same bound holds with
$K=0$ for small $s$ and a small box. Each AM-GM row uses an $\varepsilon$
share of finitely many negative terms; a face with $f\lt0$ uses a share
$1-\delta$ of its own negative terms and no other face uses them; a face set
aside uses all of its terms and nothing else uses them. Taking
$\varepsilon\le\delta/(2n)$, with $n$ the number of AM-GM rows, no negative term is used more
than once in total, and each term not set aside keeps a free share of at least
$\delta/2$.

Without these two conditions the sum fails: two faces can each need almost all
of a shared negative term, and a face set aside can take a term that another
face counts on. For example $F=-(x_0^{12}+x_1^{14})$,
$G=-x_0^6+\tfrac32x_0^4x_1-x_0^2x_1^2+2x_0x_1^3-x_1^4$: the face
$\lbrace sc_0^2c_1^2,sc_0c_1^3,sc_1^4\rbrace$ is $-sc_1^2(c_0-c_1)^2\le0$ and
the face $\lbrace sc_0^6,sc_0^4c_1,sc_0^2c_1^2\rbrace$ is $\lt0$, but they share
$sc_0^2c_1^2$, and along $c_0=c_1=t$ one has
$P=s(\tfrac32t^5-t^6)-t^{12}-t^{14}\gt0$, so $\Delta(s)\gt0$.

*Faces.* $f$ is weighted-homogeneous with positive weights, so every point of
the open quadrant is a weighted rescaling of one with $c_1=1$, and $f$ scales by
a positive factor. If $f(z,1)\lt0$ for all $z\gt0$, its extreme terms are
negative, and on the compact weighted section $f\le-\delta\sum\lvert\text{its
negative terms}\rvert$ for some $\delta\gt0$. If $f\le0$, it can be dropped from
an upper bound.

*Upper bound.* Summing, $P\le-\tfrac12\sum(\text{free negative terms})+Ks^{\gamma^\ast}\le Ks^{\gamma^\ast}$
on the box, and every maximizer lies in the box for small $s$.

*Lower bound.* The curve lies in $\Phi([0,\rho]^2)\subset P$ for small
$\lambda$, and $P=\lambda^E(\text{coefficient}+O(\lambda))$ along it. $\square$

The criterion contains Lemma 2 (faces with $R\le0$), Lemma A (absorption by a
loss monomial, strict in $s$), and the monomial domination of
Hypothesis 5's sufficient test as special cases. It does not use Theorem 3 of
the [feasible-germ note](RESEARCH_FEASIBLE_GERM_LAW.md).

## Edges that can only lower the response

**Status: new.** Written on 22 December 2026. On the same day a separate Claude
session that did not write it reviewed the lemma, the proof and the code, and found
no error. No mathematician outside the project has refereed it.

The criterion needs a vertex with two edges. This lemma lets it reach vertices with
more, by dropping edges that cannot help.

**Lemma (edge reduction).** Let $v$ be a simple vertex of $P$ with $n$ edges and
edge chart $\Phi$, and let Hypothesis 0 hold. Suppose that no positive term of
$-D+sR$ contains $c_k$: every monomial of $D$ that contains $c_k$ has a positive
coefficient, and every monomial of $R$ that contains $c_k$ has a negative one. Let
$P_k$ be the facet of $P$ on which $c_k=0$. Then, for all sufficiently small
$s\gt0$, the response $\Delta(s)$ of $F$ and $G$ on $P$ equals their response on
$P_k$ at $v$.

On $P_k$ the vertex $v$ is simple, its edges are the other $n-1$ edges, its
pullbacks are $D$ and $R$ with $c_k=0$, and Hypothesis 0 still holds. So $P_k$ is
again a vertex problem, with one edge less, and every theorem about vertices
applies to it. For $n=1$ it is the point $v$, and the response is zero.

*Proof.* The coordinate $c_k$ is a positive multiple of the slack of the $k$-th
constraint active at $v$, so $P_k$ is the facet where that constraint stays tight.
It is full-dimensional in the hyperplane of that constraint, because $\Phi$ maps a
small box of $\lbrace c\ge0:c_k=0\rbrace$ into $P$. The other $n-1$ active
constraints remain independent on it, no further constraint is active at $v$, and
the edges of $P_k$ at $v$ are the edges of $P$ along which $c_k$ stays $0$. Since
$v$ is the only maximizer of $F$ on $P$, it is the only one on $P_k\subset P$.

The response on $P_k$ is at most $\Delta(s)$, because $v\in P_k\subset P$. For the
other direction, write $D(c)=\sum_md_mc^m$ and $R(c)=\sum_mr_mc^m$, and let $c'$
be $c$ with $c_k$ replaced by $0$. The terms without $c_k$ agree at $c$ and at
$c'$, and the terms with $c_k$ vanish at $c'$. So for $c\ge0$ and $s\gt0$,

$$
\bigl(-D(c)+sR(c)\bigr)-\bigl(-D(c')+sR(c')\bigr)
=\sum_{m_k\ge1}(-d_m+sr_m)c^m\le0,
$$

because $d_m\ge0\ge r_m$ in every term of the sum. Take $\rho\gt0$ with
$\Phi([0,\rho]^n)\subset P$. By Lemma 1, for small $s$ every maximizer over $P$ is
$\Phi(c)$ with $c\in[0,\rho]^n$. Then $c'$ lies in the same box, so $\Phi(c')$ is a
point of $P$, and of $P_k$, whose value is at least the maximum over $P$. $\square$

The point $\Phi(c')$ need not lie in $P$ when $c$ is far from $0$. This is where
Hypothesis 0 is used, through Lemma 1.

**Several edges.** Leaving out $c_k$ removes only negative terms, so the positive
terms, and with them the edges that qualify, stay the same. All such edges can
therefore be dropped together, in any order. The edges that are kept are exactly
those that occur in a positive term: a monomial of $D$ with a negative coefficient,
or a monomial of $R$ with a positive one. If none is kept, $-D+sR\le0$ and the
response is zero.

One positive term is enough to keep an edge. With $G=x_1^3x_2/100+x_0x_1$ in the
example below, $x_0$ occurs in $x_0x_1$ and stays, and the response has the order
$s^3$, not $s^{12}$. A negative coefficient in $D$ counts as well. For
$D=c_0^2+(c_1-c_2)^2+c_2^8$ and $R=c_1$, the term $-2c_1c_2$ of $D$ keeps $c_2$:
the response has the order $s^{8/7}$, reached along $c_1=c_2$, while on the face
$c_2=0$ it is only $s^2/4$.

**Example.** On the unit cube, $F=-(x_0^2+x_1^6+x_2^6+x_1x_2^2)$ and
$G=x_1^3x_2/100$. The edge $c_0$ occurs only in $-c_0^2$, so it is dropped. For
$D=c_1^6+c_2^6+c_1c_2^2$ and $R=c_1^3c_2/100$ on the two edges left,

$$
sc_1^3c_2=\tfrac5{12}[c_1^6]+\tfrac12[c_1c_2^2]+\tfrac1{12}[s^\gamma],\qquad\gamma=12,
$$

and a monomial curve reaches $s^{12}$, so $\Delta(s)=\Theta(s^{12})$. The face law
fails here because $c_1c_2^2$ lies below the diagonal weights, and its candidate
$\gamma=3$ is wrong.

## Where the calculator uses it

The certificate tries Criterion N on a two-edge vertex when Hypotheses 0 and 3,
the vertex and the transport are exact, the face law and Lemma A leave the
answer open, and V.22 does not apply (V.22 keeps its own receipts). The receipt
shows the AM-GM weights of every positive term, the face signs, and the curve.

If the answer is still open and the same hypotheses are exact, the certificate
drops every edge that the edge reduction allows. The ledger link `reduction` names
the dropped edges and prints $D$ and $R$ on the edges left. On those edges the
certificate tries the face law again (any number of edges), then V.22 and Criterion N
(two edges). Lemma A needs no second try. Its condition involves only the negative
coefficients of $D$, the positive terms of $R$ and the monomials that divide them, and
none of these contains a dropped edge.

Examples, with the AM-GM weights in brackets:

| Input on the square | $\gamma$ | Certificate |
| :--- | :--- | :--- |
| $F=-(x_0^4+x_1^4+x_0x_1)$, $G=x_0x_1+x_1^3$ | 4 | $s c_0c_1$ absorbed by $c_0c_1$; $s c_1^3=\tfrac34[c_1^4]+\tfrac14[s^\gamma]$ |
| $F=-(x_0^4+x_1^6+x_0x_1^2/2)$, $G=2x_0^2x_1$ | 8 | $\tfrac38[c_0^4]+\tfrac12[c_0c_1^2]+\tfrac18[s^\gamma]$ |
| $F=-(x_0^3+x_1^6+3x_0^2x_1)$, $G=x_0^2/100+x_1^4+x_0x_1/100$ | 12/5 | $s c_0c_1=\tfrac1{12}[c_1^6]+\tfrac12[c_0^2c_1]+\tfrac5{12}[s^\gamma]$ |
| $F=-(x_0^6+x_1^6)$, $G=-x_0^3+x_0x_1^3+tx_1^5$ | 4 | $s c_0c_1^3=\tfrac12[c_1^6]+\tfrac13[s c_0^3]+\tfrac16[s^\gamma]$ |
| $F=-(x_0^4+x_1^4)$, $G=-(x_0-x_1)^2+x_0^3$ | 4 | the face $-(c_0-c_1)^2$ is $\le0$ with a zero; $s c_0^3=\tfrac34[c_0^4]+\tfrac14[s^\gamma]$, reached along $c_0=c_1$ |
| $F=-(x_0^4+x_1^4)$, $G=tx_0^2+ux_0x_1-x_1^2$, $t\lt0\lt u$, $u^2\le-4t$ | zero | $s c_0c_1$ lies on the face $\lbrace s c_0^2,s c_1^2\rbrace$, whose polynomial is $\le0$ |
| $F=-(x_0^2+x_0x_1+x_1^2)$, $G=x_0$ (`cross-term`) | 2 | $s c_0=\tfrac12[c_0^2]+\tfrac12[s^\gamma]$ |

## Tested

On 2,583 inputs of the square (1,500 the face law decides, 593 it leaves open,
and 490 failing Hypothesis 2 from an earlier search), Criterion N decided every
input, and none disagreed with the face-selection theorem, Lemma 2, Lemma A,
V.22, Theorem 3 or direct maximization where those decide.

The edge reduction has its own seeded comparison,
[`edge_reduction_check.py`](../experiments/edge_reduction_check.py). Of 4,000 random
three-variable inputs from the generator of the
[feasible-germ note](RESEARCH_FEASIBLE_GERM_LAW.md)'s script, the calculator decides
3,335 without the reduction. The reduction decides 242 of the other 665, 192 by the
face law and 50 by Criterion N on the edges left, and 423 stay open. Of 800 inputs
aimed at the reduction, half of them at a vertex of a tilted simplex, it decides 321:
137 by Criterion N, 100 by the face law and 84 by V.22.

Each of these 563 answers was compared with the maximum of $-D+sR$ over all three
coordinates in $[0,1]^3$, bounded from both sides by branch and bound at
$s=2^{-1000}$ and $s=2^{-2000}$, which fixes the exponent to within $0.01$. The bound
from above matters most: the response on a face is never larger than the response on
$P$, so an edge dropped by mistake could only make the answer too small. The maximum
agrees with all 563 answers, and so does the note's Theorem 3, applied to all three
edges. Neither uses the reduction. The bounds are floating point and the note is not
independently reviewed, so this is evidence for the lemma and the code, not a proof.

The review of the edge reduction searched more widely: 4,140 inputs with up to five
edges, among them negative loss terms and gains that nearly cancel. The calculator
proved 3,943 answers, 1,667 of them through the reduction. The review had two oracles
of its own that keep every edge and share no code with the calculator or with this
script. At least one of them confirmed each answer, and neither contradicted any. Its
scripts are not in the repository.
