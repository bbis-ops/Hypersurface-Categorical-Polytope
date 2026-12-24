# Constant families of Proposition K

**Research note** · derived on 24 December 2026 · not independently reviewed ·
checks: [`tests/test_constant_families.py`](../tests/test_constant_families.py)
(in CI) with [`experiments/constant_families.py`](../experiments/constant_families.py),
and [`experiments/constant_families_numeric/check.py`](../experiments/constant_families_numeric/check.py)
for the exact eliminations and scipy searches, checked in CI's `numeric` job by
[`tests_numeric/test_constant_families_numeric.py`](../tests_numeric/test_constant_families_numeric.py)
(numpy, scipy, sympy and mpmath pinned in
[`tests_numeric/requirements.txt`](../tests_numeric/requirements.txt)); recorded outputs
[`constant_families_output.txt`](../experiments/constant_families_output.txt) and
[`check_output.txt`](../experiments/constant_families_numeric/check_output.txt).

**Status.** Every result here rests on [Proposition K](PROPOSITION_K.md), which
rests on [Theorem 3](RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3). Proposition K was
read step by step by one reviewing session in this project. It has not been
independently reviewed by a person, and neither has the note it rests on.
Theorem S, Proposition X's scaling identity and the closed forms of E1 and E2
are **proved** below. The tail law of section 2 is **derived and checked
numerically**, not proved. No module or backend operation implements any of it;
the calculator's Proposition K checks it where it can, and the table at the end
says which result the calculator itself confirms.

Notation is that of Proposition K: $\Delta(s)$ is the supremum of $sR-D$,
$\rho(t)=\max\lbrace R:D\le t\rbrace$, and
$\Delta(s)\sim Cs^\gamma$ with $\gamma=1/(1-q)$ and
$C=(1-q)q^{q/(1-q)}B^{1/(1-q)}$.

---

## 1. Signed channels in any dimension

**Theorem S.** Let $m\ge2$ and $p_0,p_i,a_i\ge1$ be integers, $i=1,\dots,N$, and

$$
D=c_0^{p_0}+\sum_{i=1}^{N}c_i^{p_i},\qquad R=-c_0^{m}+c_0P,\qquad P=\prod_{i=1}^{N}c_i^{a_i}.
$$

Put $w_i=a_i/p_i$, $W=\sum w_i$, $\pi_i=w_i/W$, $H=-\sum\pi_i\log\pi_i$ (the
entropy of the shares), $q=mW/(m-1)$ and $\kappa_m=(m-1)m^{-m/(m-1)}$. If
$q\lt1$ and $p_0q\gt m$, then

$$
\boxed{B=\kappa_m e^{-qH},}\qquad \Delta(s)\le Cs^{\gamma}\ \text{ for every } s\gt0,
$$

$$
\Delta(s)=Cs^{\gamma}-Ks^{\gamma p_0q/m}+o\bigl(s^{\gamma p_0q/m}\bigr),\qquad
K=m^{-p_0/(m-1)}e^{-p_0qH/m}(qB)^{\gamma p_0q/m}.
$$

<details>
<summary><strong>Read the proof</strong></summary>

For fixed $c_1,\dots,c_N$, $-c_0^m+c_0P$ is largest at $c_0=(P/m)^{1/(m-1)}$,
with value $\kappa_mP^{m/(m-1)}$. With $u_i=c_i^{p_i}$,
$P^{m/(m-1)}=\prod u_i^{q\pi_i}=\bigl(\prod(u_i/\pi_i)^{\pi_i}\bigr)^q\prod\pi_i^{q\pi_i}\le(\sum u_i)^qe^{-qH}$
by weighted AM–GM, with equality iff $u_i\propto\pi_i$. So $R\le BU^q\le BD^q$
on the orthant ($U=\sum u_i\le D$), and $sR-D\le sBD^q-D\le\sup_t(sBt^q-t)=Cs^\gamma$.
For the lower bound take $u_i=\pi_it$ and $c_0$ as above: $R=Bt^q$ and
$D=t+c_0^{p_0}$ with $c_0^{p_0}=m^{-p_0/(m-1)}e^{-p_0qH/m}t^{p_0q/m}$; at
$t=(qBs)^\gamma$ this is $Cs^\gamma-Ks^{\gamma p_0q/m}$. After the scaling
$c_0=s^{\gamma q/m}y$, $U=s^\gamma v$ the problem is a nondegenerate maximum
perturbed by $\varepsilon(s)y^{p_0}$, $\varepsilon=s^{\gamma(p_0q/m-1)}\to0$ (this
is where $p_0q\gt m$ is used), so the first-order change is the value of the
perturbation at the maximizer, $-Ks^{\gamma p_0q/m}$. $\square$

</details>

In the notation of PR 49's second-order note, $\rho(t)=Bt^q(1+ct^\varepsilon+\dots)$
with $\varepsilon=p_0q/m-1$, and $K$ is that note's second term.

**The constant is an entropy.** For fixed $m$ and $q$, $C$ is a function of $q$
times $e^{-(\gamma-1)H}$. Among $N$ shares, $C$ is smallest for equal shares
($H=\log N$). At $m=2$, $q=2/3$ (the signed channels):

$$
C=\frac{e^{-2H}}{432},\qquad C=\frac{1}{432N^2}\ \text{ for $N$ equal shares.}
$$

The two-variable signed channel ($P=c_1^2$, one share) has $1/432$, the
three-variable one ($P=c_1c_2$, two shares) has $1/1728$, and the factor $4$ is
$e^{2\log2}$. The face law cannot see $H$: it depends on how the exponents of $P$
are split among the coordinates.

| Case | $D$ | $R$ | $q$ | $C$, Theorem S | Calculator |
| :--- | :--- | :--- | :--- | :--- | :--- |
| S2 | $c_0^6+c_1^6$ | $-c_0^2+c_0c_1^2$ | $2/3$ | $1/432$ | exact, equal |
| S2b | $c_0^6+c_1^3$ | $-c_0^2+c_0c_1$ | $2/3$ | $1/432$ | exact, equal |
| M2q | $c_0^6+c_1^5$ | $-c_0^2+c_0c_1^2$ | $4/5$ | $1/12500$ | exact, equal |
| S3 | $c_0^6+c_1^6+c_2^6$ | $-c_0^2+c_0c_1c_2$ | $2/3$ | $1/1728$ | numeric, $10^{-9}$ |
| S3b | $c_0^6+c_1^{12}+c_2^{12}$ | $-c_0^2+c_0c_1^2c_2^2$ | $2/3$ | $1/1728$ | numeric, $10^{-9}$ |
| U3 | $c_0^6+c_1^4+c_2^{12}$ | $-c_0^2+c_0c_1c_2$ | $2/3$ | $\sqrt3/2304$ | numeric, $10^{-9}$ |
| M3 | $c_0^8+c_1^6+c_2^6$ | $-c_0^3+c_0c_1c_2$ | $1/2$ | $1/54$ | numeric, $10^{-9}$ |
| S4 | $c_0^6+\sum_{i\le3}c_i^9$ | $-c_0^2+c_0c_1c_2c_3$ | $2/3$ | $1/3888$ | outside (four variables) |
| S5 | $c_0^6+\sum_{i\le4}c_i^{12}$ | $-c_0^2+c_0c_1\cdots c_4$ | $2/3$ | $1/6912$ | outside |
| S6 | $c_0^6+\sum_{i\le5}c_i^{15}$ | $-c_0^2+c_0c_1\cdots c_5$ | $2/3$ | $1/10800$ | outside |
| U4 | $c_0^6+c_1^6+c_2^9+c_3^{18}$ | $-c_0^2+c_0c_1c_2c_3$ | $2/3$ | $2^{2/3}/5184$ | outside |

In every case direct maximization of $sR-D$ (no Newton data) agrees with the
two-term expansion at $s=0.3$ and $s=10^{-3}$ to $10^{-9}$ relative or better
(M3, whose third term is relatively larger, to $3\cdot10^{-6}$ and $10^{-8}$).
At $s=0.3$ the leading term alone is off by up to $6\cdot10^{-4}$, so this
tests the second term too.

**The literal $n$-variable channel is not one family.** With $D=\sum c_i^6$ and
$R=-c_0^2+c_0c_1\cdots c_{n-1}$ every share is $1/6$, so $q=(n-1)/3$:

- $n=2$: $p_0q=2=m$, so Theorem S does not apply. The critical equation is
  $z^6+2z-1=0$, and $C=\tfrac{2}{3\sqrt3}2^{-1/2}z^{3/2}(1-z)=0.0477567722$. The
  calculator gives the same value; Theorem S's formula would give $0.0481125$.
- $n=3$: the three-variable signed channel, $1/1728$.
- $n=4$: $q=1$. AM–GM gives $12R\le c_1^6+c_2^6+c_3^6$ on the orthant, so
  $\Delta(s)=0$ exactly for $s\le12$, and $\Delta(s)\gt0$ for every $s\gt12$.
- $n\ge5$: $q\gt1$. On $[0,1]^n$, $\Delta(s)=0$ for $s\le4(n-1)$, and the corner
  $c_0=1/2$, $c_i=1$ gives $\Delta\gt0$ beyond $4(n-1)+1/16$: a threshold set by
  the box, not the germ.

---

## 2. The crossover law for weak mixed terms

**Proposition X.** Let $D_0$ and $R$ be quasi-homogeneous for a weight $w_0$, of
$w_0$-orders $\delta\gt\rho$, and $m$ a monomial of $w_0$-order $\mu\lt\delta$.
Put $D=D_0+km$ and

$$
\gamma=\frac{\delta}{\delta-\rho},\qquad \beta=\frac{\delta-\mu}{\delta-\rho}=\gamma\Bigl(1-\frac{\mu}{\delta}\Bigr),\qquad
\Psi(\kappa)=\sup_{x\ge0}\bigl[R(x)-D_0(x)-\kappa m(x)\bigr].
$$

Then for every $k\ge0$ and every $s$ small enough that the maximizer is in the box,

$$
\boxed{\Delta_k(s)=s^{\gamma}\Psi\bigl(ks^{-\beta}\bigr)}
$$

exactly. $\Psi$ is convex and non-increasing, $\Psi(0)=C_0$ (Proposition K at
$k=0$) and $\Psi(\infty)=C_1$ (Proposition K for $k\gt0$).

*Proof.* Substitute $c_i=s^{w_{0,i}/(\delta-\rho)}x_i$: then
$sR(c)=s^\gamma R(x)$, $D_0(c)=s^\gamma D_0(x)$ and
$km(c)=s^\gamma(ks^{-\beta})m(x)$. $\Psi$ is a supremum of functions affine in
$\kappa$ with slope $-m(x)\le0$. At $k=1$, $s\to0$ sends $\kappa\to\infty$, so
$\Psi(\infty)=\lim\Delta_1(s)/s^\gamma=C_1$. $\square$

So the crossover scale is $s^\ast(k)=(k/\kappa_{1/2})^{1/\beta}$, with
$\Psi(\kappa_{1/2})=(C_0+C_1)/2$. For the tie with a mixed term of
[Proposition K's checks](PROPOSITION_K.md#checks) (X1 below) this is
$s^\ast=(k/1.87908)^{5/2}$, which puts a prefactor on the estimate
$s\approx k^{5/2}$ there.

**Tail law (derived, checked numerically).** At large $\kappa$ the maximizer sits
next to a separated channel. If its small coordinate $\xi$ enters $R$ as $\xi^r$
and $m$ as $g\xi^b$, the gain from $\xi$ is $\sup_\xi(\xi^r-\kappa g\xi^b)$, so

$$
\Psi(\kappa)=C_1+A\kappa^{-\lambda}+o(\kappa^{-\lambda}),\qquad
\lambda=\frac{r}{b-r},\qquad A=\frac{b-r}{b}\Bigl(\frac{r}{bg}\Bigr)^{r/(b-r)}\quad(b\gt r),
$$

from the channel with the smallest $\lambda$. If $b\le r$ on every winning
channel, $\Psi=C_1$ exactly for $\kappa\ge\kappa_c$: the switch is sharp. The
argument is an envelope argument and is not written as a full proof.

**Link to PR 49.** At fixed $k$, $\Delta_k(s)=C_1s^\gamma+Ak^{-\lambda}s^{\gamma+\lambda\beta}+\dots$,
so PR 49's second term has $\varepsilon=\lambda(\delta-\mu)/\delta$ and a
coefficient $c=(1-q)(A/C_1)(qB)^{-\lambda\beta}k^{-\lambda}$ that diverges as the
mixed term weakens. The crossover $s^\ast$ is where that relative second term
reaches order one, so PR 49's expansion holds only for $s\ll s^\ast$. In the
sharp case $R/D^q$ is constant on the winning branch, PR 49 gives
$\Delta=\Delta_0$ exactly for small $s$, and the crossover law says how small:
$s\le(k/\kappa_c)^{1/\beta}$. For X1, $c=3/(2k)$ and $\varepsilon=1/3$.

| Family | $D_0+km$ | $R$ | $\gamma$ | $\beta$ | $C_0\to C_1$ | $\kappa_{1/2}$ | Tail |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| X1 | $c_0^6+c_1^6+kc_0^2c_1^2$ | $c_0+c_1$ | $6/5$ | $2/5$ | $\tfrac{5\cdot6^{4/5}}{18}\to\tfrac{5\cdot6^{4/5}}{36}$ | $1.87908$ | $\lambda=1$, $A=6^{2/5}/4$ |
| X2 | $c_0^4+c_1^4+kc_0c_1$ | $c_0+c_1$ | $4/3$ | $2/3$ | $\tfrac{3\cdot2^{1/3}}{4}\to\tfrac{3\cdot2^{1/3}}{8}$ | $0.690106$ | sharp, $\kappa_c=1.7315255428569$ |
| X3 | $c_0^6+c_1^6+kc_0^2c_1^3$ | $c_0+c_1$ | $6/5$ | $1/5$ | as X1 | $3.75208$ | $\lambda=1/2$, $A=\tfrac23(6^{2/5}/3)^{1/2}$ |
| X4 | $c_0^6+c_1^{12}+kc_0c_1^6$ | $c_0+c_1^2$ | $6/5$ | $2/5$ | as X1 | $2.43466$ | $\lambda=1/2$, $A=\tfrac23(6^{1/5}/3)^{1/2}$ |
| X5 | $\sum c_i^4+kc_0c_1c_2$ | $\sum c_i$ | $4/3$ | $1/3$ | $\tfrac{9\cdot2^{1/3}}{8}\to\tfrac{3\cdot2^{1/3}}{4}$ | $1.16854$ | sharp, $\kappa_c=3.0953324201356$ |
| X6 | $\sum c_i^6+kc_0c_1c_2^2$ | $\sum c_i$ | $6/5$ | $2/5$ | $\tfrac{5\cdot6^{4/5}}{12}\to\tfrac{5\cdot6^{4/5}}{18}$ | $1.69466$ | $\lambda=1$, $A=6^{2/5}/4$ |

- **Fits.** Over $\kappa$ up to $10^6$ the fitted tail exponents are $1.0000004$,
  $0.50005$, $0.50001$ and $1.0000002$, and $(\Psi-C_1)/(A\kappa^{-\lambda})$
  is within $8\cdot10^{-5}$ of $1$ at $\kappa=10^6$.
- **Sharp thresholds.** At $\kappa_c$ the maximizer jumps from the symmetric
  interior point to the separated channel. The interior branch is
  $x+2x^4$ with $\kappa=(1-4x^3)/x$ (X2) and $2x+x^4$ with $\kappa=(1-4x^3)/x^2$
  (X5). Equating it to $C_1$ gives roots of
  $27K^{12}+4280K^9+217404K^6+3954096K^3-27005076$ and
  $729K^{12}-423232K^9+86101056K^6-6861791232K^3+138245833728$. Bisection on
  $\Psi$ lands on them to $10^{-11}$.
- **The tie's crossover table.** A direct maximization of the X1 family, made
  outside this repository with the computations behind Proposition K's checks,
  measured $\Delta/(C_1s^{6/5})$ at $k=10^{-2}$ and $10^{-4}$. The one curve
  $\Psi(ks^{-2/5})/C_1$ predicts all 16 values to the digits recorded:

| $s$ | $k=10^{-2}$: $\Psi/C_1$ | measured | $k=10^{-4}$: $\Psi/C_1$ | measured |
| ---: | ---: | ---: | ---: | ---: |
| $10^{-2}$ | 1.974599 | 1.975 | 1.999742 | 1.99974 |
| $10^{-4}$ | 1.853179 | 1.853 | 1.998371 | 1.99837 |
| $10^{-6}$ | 1.403732 | 1.404 | 1.989783 | 1.98978 |
| $10^{-8}$ | 1.056583 | 1.057 | 1.937803 | 1.93780 |
| $10^{-10}$ | 1.008817 | 1.009 | 1.680656 | 1.68066 |
| $10^{-12}$ | 1.001394 | 1.0014 | 1.147666 | 1.14767 |
| $10^{-14}$ | 1.000221 | 1.0002 | 1.022249 | 1.02225 |
| $10^{-16}$ | 1.000035 | 1.00003 | 1.003504 | 1.00350 |

---

## 3. Two three-variable families with phase transitions

Here $q=1/4$, $\gamma=4/3$ and $C=3\cdot4^{-4/3}B^{4/3}$.

**E1.** $D=c_0^4+c_1^4+c_2^4+kc_0^2c_1^2$, $R=c_0+c_1+c_2$, $k\gt-2$:

$$
B^{4/3}=1+\Bigl(\frac{16}{2+k}\Bigr)^{1/3}\ (k\le6),\qquad
B^{4/3}=1+\Bigl(\frac{k+2}{k-2}\Bigr)^{1/3}\ (k\ge6).
$$

*Proof.* For fixed $(c_0,c_1)=r(u,1)$, maximizing $ar+z$ subject to
$r^4Q+z^4=1$ gives $(a^{4/3}Q^{-1/3}+1)^{3/4}$ (Hölder), so
$B^{4/3}=1+\max_u\bigl((1+u)^4/(1+u^4+ku^2)\bigr)^{1/3}$. With $\sigma=u+1/u\ge2$
the ratio is $(\sigma+2)^2/(\sigma^2-2+k)$, whose derivative in $\sigma$ has the
sign of $k-2-2\sigma$. For $k\le6$ the maximum is at $\sigma=2$, value
$16/(2+k)$; for $k\ge6$ at $\sigma=(k-2)/2$, value $(k+2)/(k-2)$. The ends
$u\to0,\infty$ give $1$. $\square$

At $k=6$ the maximizer leaves $c_0=c_1$ (symmetry breaking). Both branches have
the ratio $2$ and the slope $-1/4$ there, but second derivatives $1/16$ and
$1/8$: $C$ is $C^1$ in $k$ and not $C^2$. At $k=1$, $C=1.297952205934234$.

**E2.** $D=\sum c_i^4+k(c_0^2c_1^2+c_1^2c_2^2+c_0^2c_2^2)$, $R=\sum c_i$, $k\gt-1$:

$$
B^4=\frac{27}{1+k}\ (k\le14),\qquad
B^4=\frac{(2+u)^3}{u(k+u^2)},\ u=\frac{k-2+\sqrt{k^2-12k-12}}{4}\ (k\ge14).
$$

*Proof.* At an interior critical point with $c_0\ne c_1$ the Lagrange equations
give $4(x^2+xy+y^2)+2k(z^2-xy)=0$; subtracting two of these shows that three
distinct coordinates force $k=2$, where $D=(\sum c_i^2)^2$ and the maximum is
symmetric. So on the slice $(1,1,u)$, $B^4=\max_ug(u)$ with
$g=(2+u)^4/(2+k+2ku^2+u^4)$, and $g'=0$ iff
$(u-1)(2u^2-(k-2)u+(k+2))=0$. The quadratic has real roots only for
$k\ge6+4\sqrt3$, where $g=(2+u)^3/(u(k+u^2))$. Equating this with
$g(1)=27/(1+k)$ and taking the resultant with the quadratic gives
$-432(k-14)(k+1)$: the branches cross at $k=14$ exactly, where $u=4$ and
$B^4=9/5$ at both $(1,1,1)$ and $(1,1,4)$. Edges and vertices give at most
$16/(2+k)$, $(k+2)/(k-2)$ or $1$. $\square$

At $k=14$ the maximizer jumps (a first-order transition): $B$ is continuous with
a corner, $d(B^4)/dk=-3/25$ on the left and $-33/400$ on the right.

In both families the Newton data is the same for every $k$: weight $(1,1,1)$,
the same face pair. So no rule that reads only faces or weights can see these
transitions. Lex Gröbner elimination on every coordinate stratum
([`check.py`](../experiments/constant_families_numeric/check.py), in the `numeric` CI job) gives
minimal polynomials whose roots agree with the closed forms to 40 digits at
$k=-1,1,6,10,14,30$ (E1) and $k=-1/2,1,10,14,20,100$ (E2), for example
$27v^{12}-513v^8-639v^4-6859$ at E1, $k=1$, and $5v^4-9$ at E2, $k=14$.

---

## What checks what

Two CI jobs run the added tests: `suite` runs
[`tests/test_constant_families.py`](../tests/test_constant_families.py) (standard library)
and `numeric` runs
[`tests_numeric/test_constant_families_numeric.py`](../tests_numeric/test_constant_families_numeric.py)
(numpy, scipy, sympy, mpmath, pinned). Either fails the run on any disagreement.

| Result | Calculator (Proposition K) | `suite` tests | `numeric` tests |
| :--- | :--- | :--- | :--- |
| Theorem S, two variables | **Exact** $C$, equal to the closed form (S2, S2b, M2q) | Exact closed forms; direct maximization of the two-term expansion | Symbolic closed form; scipy maximization at $s=1,0.1,0.01$ |
| Theorem S, three variables | **Numeric** $C$ to $10^{-9}$ (S3, S3b, U3, M3) | Same | Same, and Gröbner: exact $B$ of the three face pairs to $10^{-40}$ |
| Theorem S, four to six variables | Outside: Theorem 3's exact tests stop at three variables | Direct maximization, $10^{-11}$ | Symbolic closed form; scipy maximization |
| Literal channel, $n=2$ | Numeric $C$, equal to the $z^6+2z-1$ formula | Yes | — |
| Literal channel, $n\ge4$ | Outside ($q\ge1$ and more than three variables) | AM–GM bound at rational points and exact positive witnesses past the threshold | — |
| Proposition X, ends $C_0$, $C_1$ | **Confirmed** for X1–X6 (exact in two variables) | — | $\Psi(0)=C_0$ |
| Proposition X, scaling identity | Cannot (it is about the whole function $\Psi$) | Exact rational identity on all six families | — |
| $\kappa_{1/2}$, the crossover table | Cannot | $\Psi$ by maximization, to $2\cdot10^{-5}$ | $\kappa_{1/2}$ to $2\cdot10^{-6}$; all 16 table entries to the recorded digits |
| Tail law | Cannot produce a tail exponent | Ratio to $A\kappa^{-\lambda}$ at $\kappa=10^4,10^5$, within $2\cdot10^{-3}$ and closing in | Ratio within $10^{-4}$ at $\kappa=10^6$; fitted exponent within $10^{-4}$ |
| Sharp $\kappa_c$ (X2, X5) | Cannot | Predicted root, polynomial residual, interior point above $C_1$ just below, $\Psi=C_1$ above | The defining polynomials by resultant; bisection on $\Psi$ to $10^{-9}$ |
| E1, E2 at $k\ge0$ | **Numeric** $C$ to $10^{-9}$ at every $k$ tested | Exact rational identities behind both proofs | Gröbner minimal polynomials, closed forms to $10^{-40}$; the resultant $-432(k-14)(k+1)$ |
| E1 at $k=-1$, E2 at $k=-1/2$ | Outside: Hypothesis 0 is not shown with a negative mixed coefficient | Direct maximization, $10^{-9}$ | Gröbner, $10^{-40}$ |

## What is open

- The tail law (exponent, constant, sharpness for $b\le r$) is derived and
  checked, not proved.
- Proposition X needs quasi-homogeneous $D_0$ and $R$; for general germs it
  should hold to leading order (not tested).
- Theorem S covers $D$ made of pure powers only.
- E1 and E2 are symmetric quartics; a general rule for when the maximizer of
  $R_w$ on $D_w=1$ bifurcates as coefficients move was not attempted.
