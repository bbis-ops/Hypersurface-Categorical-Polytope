# How many Taylor terms decide q_Γ and B

**Research note** · 13 December 2026 · not independently reviewed · companion to the [feasible-germ note](RESEARCH_FEASIBLE_GERM_LAW.md#proposition-a) and its [proof companion](RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md#lemma-t), written against the state of PR 46 (`08c8ec0`, which includes PR 42)

Question: for analytic $D,R$ in the edge chart ($n=2$, $J\not\equiv0$), find a computable $N$ such that the degree-$`N`$ Taylor truncations of $D$ and $R$ already determine $q_\Gamma$ and, when $q_\Gamma\lt 1$, the constant $B$ of Proposition A, so that the Newton–Puiseux procedure of Lemma T can be run on analytic data. The answer below decides $q_\Gamma$ and $B$ when $q_\Gamma\lt 1$; when $q_\Gamma\ge1$ it decides only that, the no-response case, and not the exact value of $q_\Gamma$ (§4, (S5)).

## 1. Answer in one paragraph

The number of terms is governed by one invariant of $D$ alone, the **Łojasiewicz exponent of $D$ on the closed quadrant**,

```math
L=\min\lbrace\lambda:\ D(c)\ge a\,|c|^\lambda\ \text{on } Q\cap B(0,r)\text{ for some }a,r\gt 0\rbrace .
```

$D$ is needed to degree $\lfloor L\rfloor$ and $R$ to degree $\lfloor q_\Gamma L\rfloor$ when $q_\Gamma\lt 1$, or $\lceil L\rceil-1$ when there is no response. Both degrees are sharp. $L$ is **not** bounded by any fixed jet, by the Newton polygon of $D$, or by $\mathrm{ord}D$ (counterexample family in §4), so no a priori $N$ of that form exists. But $L$ is computable from jets by a stopping rule that certifies itself: compute $L_k=L(j^kD)$ exactly for $k=1,2,\dots$ and stop at the first $k$ with $L_k\lt k+1$; then $L=L_k$ and $k=\lfloor L\rfloor$. The same Lemma T procedure computes $L_k$ (applied to the pair $`(c_0+c_1,\ j^kD)`$). A second loop over the degree $m$ of $R$ certifies $\min(q_\Gamma,1)$ and the response class: $q_\Gamma$ and $B$ when $q_\Gamma\lt 1$, and $\Delta\equiv0$ when $q_\Gamma\ge1$. In the second case the degrees read do not determine the exact $q_\Gamma$ (§4, (S5)), and Proposition A only uses it through $\Delta\equiv0$. Under (N1) no loop is needed: $L=\max(\mathrm{ord}D(c_0,0),\mathrm{ord}D(0,c_1))$, read from the Newton polygon.

| Statement | Status |
| :--- | :--- |
| Theorem A (degrees $\lfloor L\rfloor$ and $\lfloor qL\rfloor$ / $\lceil L\rceil-1$ suffice) | Proved below, from Theorem 2's comparison argument; holds for any $n$ (orthant chart) |
| Theorem B (the stopping rule for $L$ is sound and stops at $k=\lfloor L\rfloor$) | Proved below |
| Lemma C ($L$ of a two-variable polynomial = max ratio over axes and polar branches of $`(c_0+c_1,P)`$) | Proved below; computed with the repository's numeric procedure, so floating point after the first slide |
| Theorem D (the $R$-degree loop is sound, decides $\min(q_\Gamma,1)$ and the response class, and stops at $\lfloor qL\rfloor$ or $\lceil L\rceil-1$; exact $q_\Gamma$ and $B$ only when $q_\Gamma\lt 1$) | Proved below, assuming Proposition A parts 2–3 and Lemma T for the truncated polynomial pair (both unreviewed) |
| Sharpness (§4) and no a priori bound from a fixed jet or the Newton polygon | Proved by explicit families |
| Corollary E (under (N1), $`L=\max(a,b)`$) | Proved below |
| Agreement on the six table rows and seeded analytic perturbations | Checked numerically (§6) |

## 2. Setting

$Q=[0,\infty)^2$ in the edge chart. $D,R$ are real analytic near $0\in\mathbb R^2$, $R(0)=0$, $D\ge0$ on $Q$ near $0$ with $0$ its only zero there (the note's setting: $v$ is the unique, or a strict local, maximizer). $j^kf$ is the Taylor polynomial of total degree $\le k$. Taylor's theorem: $|f-j^kf|\le C_k|c|^{k+1}$ on a ball. $\rho$ is the gain profile, $(q,B)$ the data of Theorem 2 (case 2) and, by Proposition A, $q=q_\Gamma$ and $B$ as in part 3.

$L$ exists by Łojasiewicz's inequality (note, §3; [BM, Theorem 6.4] with $f=D$ and $g=|c|$ on the compact set $Q\cap\bar B(0,r)$, where both vanish only at $0$; see §8). Since $D=O(|c|)$, $L\ge1$. Since the half-axes are arcs in $Q$, $L\ge\max(a,b)$ with $a=\mathrm{ord}D(c_0,0)$, $b=\mathrm{ord}D(0,c_1)$. On $Q$, $|c|\le c_0+c_1\le\sqrt2|c|$, so $|c|$ can be replaced by $c_0+c_1$ throughout. Write "$`L`$ is attained" when $D\ge a|c|^L$ holds at $\lambda=L$ itself; Theorem B shows it is.

## 3. The results

**Theorem A (truncation degrees).** Let $k\ge\lfloor L\rfloor$ and put $D_k=j^kD$. Let $R_m=j^mR$ and $e=(m+1)/L$. Let $\rho_1$ be the profile of $(D_k,R_m)$.

1. For every $\varepsilon\in(0,1)$, for small $t$:
 $\rho(t)\le\rho_1((1+\varepsilon)t)+Kt^{e}$ and $\rho_1(t)\le\rho(t/(1-\varepsilon))+K(t/(1-\varepsilon))^{e}$.
2. If $q\lt 1$ and $m\ge\lfloor qL\rfloor$, then $(D_k,R_m)$ has the same $q$ and $B$ as $(D,R)$.
3. If $\Delta\equiv0$ (case 1) and $m\ge\lceil L\rceil-1$, then $(D_k,R_m)$ is also in case 1.

*Proof.* Fix $L'\in(L,k+1)$ (possible since $k+1\gt L$; if $L$ is attained take $L'=L$). Then $D\ge a|c|^{L'}$ near $0$, so $|D-D_k|\le C|c|^{k+1}=o(|c|^{L'})=o(D)$, giving $(1-\varepsilon)D\le D_k\le(1+\varepsilon)D$ near $0$. In particular $0$ is a strict local minimum of $D_k$ on $Q$ and $D_k\ge\frac a2|c|^{L'}$. For $R$: $|R-R_m|\le C|c|^{m+1}\le K D^{(m+1)/L'}$. Comparing sublevel sets exactly as in the proof of Theorem 2 gives (1) with exponent $e'=(m+1)/L'$; once Theorem B shows $L$ is attained, $e'=e$. For (2), $m\ge\lfloor qL\rfloor$ means $m+1\gt qL$, so $e\gt q$ (and $e'\gt q$ for $L'$ close to $L$). Then (1) gives $\rho_1(t)\ge\rho(t/(1+\varepsilon))-Kt^{e'}$ and $\rho_1(t)\le\rho(t/(1-\varepsilon))+K't^{e'}$, so $\rho_1(t)/t^q$ has $\liminf\ge B(1+\varepsilon)^{-q}$ and $\limsup\le B(1-\varepsilon)^{-q}$; letting $\varepsilon\to0$, $\rho_1\sim Bt^q$. $(D_k,R_m)$ is a polynomial pair with a strict local minimum, so Theorem 2 applies to it, and $\rho_1/t\to\infty$ puts it in case 2 with the same $q,B$. For (3), case 1 means $R\le K_0D$ near $0$, so $\rho\le K_0t$; $e\ge1$, so $\rho_1(t)\le K_0t/(1-\varepsilon)+K't=O(t)$, and that is case 1 for the truncated pair (for $c$ with $D_k(c)=t$, $`R_m(c)\le\rho_1(t)\le K''D_k(c)`$). $\square$

Remarks. (i) For integer $L$ this is Theorem 2's statement with $N=L$; for non-integer $L$ it saves one degree of $D$ ($\lfloor L\rfloor$ instead of $\lceil L\rceil$), and in case 2 the $R$ degree $\lfloor qL\rfloor$ can be much smaller than $\lceil L\rceil-1$. (ii) $q\ge1/L$ always (along any arc $\mathrm{ord}R\ge\mathrm{ord}|c|$ and $\mathrm{ord}D\le L\mathrm{ord}|c|$), so $\lfloor qL\rfloor\ge1$. (iii) Nothing in the proof uses $n=2$; it holds for a simple vertex in any dimension. Only the *computation* below is two-variable.

**Theorem B (stopping rule for $L$).** Let $L_k=L(j^kD)$, with $L_k=\infty$ when $0$ is not an isolated zero of $j^kD\ge0$ on $Q$. Then:
1. (soundness) if $L_k\lt k+1$ then $L=L_k$, and $L$ is attained;
2. (termination) $L_{\lfloor L\rfloor}\lt \lfloor L\rfloor+1$;
3. hence the first $k$ with $L_k\lt k+1$ is exactly $\lfloor L\rfloor$.

*Proof.* For a polynomial $P$ with an isolated zero on $Q$, $m(r)=\min\lbrace P:c\in Q,\ c_0+c_1=r\rbrace$ is semialgebraic in $r$ (Tarski–Seidenberg, [BM, Theorem 1.5]) and positive, with $m(r)\to0$, so $m(r)=h(r^{1/p})$ for an integer $p\ge1$ and a convergent power series $h$ (§8). Hence $m(r)=Ar^{L(P)}(1+o(1))$ with $A\gt 0$ and $L(P)\in\frac1p\mathbb Z$; so $L(P)$ is rational and attained. (1) $D\ge j^kD-C|c|^{k+1}\ge\frac A2|c|^{L_k}$ since $L_k\lt k+1$; so $L\le L_k$ and $D\ge a|c|^{L_k}$. Then $L\lt k+1$, and for any $L'\in(L,k+1)$, $j^kD\ge D-C|c|^{k+1}\ge\frac a2|c|^{L'}$, so $L_k\le L'$; hence $L_k\le L$. (2) is the first step of the proof of Theorem A with $k=\lfloor L\rfloor$: $L_k\le L'\lt k+1$. (3) If $k\lt \lfloor L\rfloor$ and $L_k\lt k+1$, then (1) gives $L=L_k\lt k+1\le\lfloor L\rfloor$, impossible. $\square$

**Lemma C (computing $`L(P)`$).** Let $P$ be a polynomial with $P(0)=0$. On the segment $\lbrace c\in Q: c_0+c_1=r\rbrace$, a minimum is at an end (an axis) or at an interior point with $P_{c_0}=P_{c_1}$. Hence, if $P_{c_0}-P_{c_1}\not\equiv0$: $0$ is an isolated zero of $P\ge0$ on $Q$ iff $P$ has positive leading coefficient on both half-axes, $P\gt 0$ on every real half-branch of $\lbrace P_{c_0}=P_{c_1}\rbrace$ in $Q^\circ$, and no factor of $P_{c_0}-P_{c_1}$ that divides $P$ has a real half-branch in $Q^\circ$ (a zero curve of $P\ge0$ consists of critical points, so it lies in that set, and an irreducible factor vanishing on a branch divides $P$). Then

$$
L(P)=\max\Bigl\lbrace\mathrm{ord}P(c_0,0),\ \mathrm{ord}P(0,c_1),\ \max_\beta\frac{\mathrm{ord}_\tau P}{\mathrm{ord}_\tau(c_0+c_1)}\Bigr\rbrace
$$

over those half-branches $\beta$. This is exactly the output of Lemma T's procedure for the pair $(D',R')=(c_0+c_1,\ P)$, whose $J$ is $P_{c_0}-P_{c_1}$, taking the **maximum** ratio instead of the minimum; $D'=c_0+c_1$ satisfies (H4). If $P_{c_0}\equiv P_{c_1}$, $P$ is a function of $c_0+c_1$ and $L(P)=\mathrm{ord}P(c_0,0)$. *Proof:* each half-branch meets the segment once for small $r$ ($c_0+c_1$ is monotone on it), so $m(r)$ is the least of finitely many functions $\sim a_\beta r^{\alpha_\beta/\delta_\beta}$, and the least is the one with the largest exponent. $\square$

**Theorem D (degree of $R$).** Fix $k=\lfloor L\rfloor$ from Theorem B. For $m=0,1,2,\dots$, with $e=(m+1)/L$, compute $(q_1,B_1)$ of $(D_k,R_m)$ by Lemma T ($q_1=\infty$ if $R_m\equiv0$ or no branch has $R_m\gt 0$).
- If $q_1\lt \min(1,e)$: then $q_\Gamma=q_1$ and $B=B_1$. Stop.
- If $q_1\ge1$ and $e\ge1$: then $\Delta(s)=0$ for small $s$, so $q_\Gamma\ge1$. Stop. This does **not** give the value of $q_\Gamma$: $q_1$ here is the truncated pair's, and it can differ from $q_\Gamma$ (§4, (S5)).

Both conclusions are sound, and the loop stops at $m=\lfloor qL\rfloor$ in case 2 and at $m=\lceil L\rceil-1$ in case 1, never earlier. If $J(D_k,R_m)\equiv0$, Lemma T does not apply; raise $k$ (Theorem A allows any $k\ge\lfloor L\rfloor$) and, if needed, $m$. Since $J(D_k,R_m)$ agrees with $J$ in all degrees $\lt \min(k,m)$, this ends by $k,m\le\mathrm{ord}J+1$. Example: $D=(c_0^2+c_1^2)^2+c_0^5$, $R=c_0^2+c_1^2+c_0^3$ has $L=4$, $\lfloor qL\rfloor=2$, and $J(D_4,R_2)\equiv0$; $k=5$ fixes it.

*Proof.* Soundness of the first test: by Theorem A(1), $\rho\sim B_1t^{q_1}$ follows exactly as in A(2) with the roles exchanged, because $q_1\lt e$ makes the $Kt^e$ terms negligible; then $\rho/t\to\infty$ excludes case 1, so case 2 holds with $q=q_1$, $B=B_1$, and Proposition A part 2 gives $q_\Gamma=q_1$. Second test: $\rho\le\rho_1((1+\varepsilon)t)+Kt^e=O(t)$, which is case 1. Stopping point: Theorem A(2),(3) show the right test passes at the stated $m$. Earlier, in case 2, $e\le q$, so the first test would claim $q=q_1\lt e\le q$, and the second needs $e\ge1\gt q$; in case 1, the first test would contradict case 1, and the second needs $e\ge1$, i.e. $m\ge\lceil L\rceil-1$. $\square$

**Corollary E (a priori under (N1)).** If every face part $`D_w`$ is nonzero on the open quadrant, then $`L=\max(a,b)`$ with $`a=\mathrm{ord}D(c_0,0)`$, $`b=\mathrm{ord}D(0,c_1)`$. (N1) can be checked on $`j^{\max(a,b)}D`$, since every compact face of the (convenient) Newton polygon lies in degree $`\le\max(a,b)`$. *Proof:* an arc in $`Q^\circ`$ with leading weight $`w`$ and coefficients $`\xi\in(0,\infty)^2`$ has $`\mathrm{ord}D=D_w`$-order $`=\mathrm{ord}_wD\le\min(aw_0,bw_1)`$ by (N1), and $`\mathrm{ord}|c|=\min(w_0,w_1)`$; the ratio is at most $`\max(a,b)`$, and the axes attain $`a`$ and $`b`$. $`\square`$
Under (N1) and (N2), Theorem 3 gives $`q=q_{\rm all}`$ from the same jet, so $`D`$ to degree $`\max(a,b)`$ and $`R`$ to degree $`\lfloor q_{\rm all}\max(a,b)\rfloor`$ (or $`\max(a,b)-1`$) decide everything.

## 4. Sharpness, and why no a priori bound exists

**(S1) The $D$ degree $\lfloor L\rfloor$ cannot be lowered.** For an integer $N\ge2$ let $D_\lambda=(c_0-c_1)^2+\lambda c_0^N$, $R=c_0$. The polar set of $(D_\lambda,R)$ in $Q^\circ$ is the diagonal, where $D_\lambda=\lambda c_0^N$; the axis $c_1=0$ has ratio $1/2$. So $L=N$, $q=1/N$, and $B=\lambda^{-1/N}$ (for $N\ge3$). $D_1$ and $D_2$ have the same $(N-1)$-jet and different $B$. For non-integer $L$: $(c_0^3-c_1^2)^2+\lambda c_0^5c_1$ has $L=13/2$, and $\lambda=1,2$ share their 5-jet but have $B=\lambda^{-2/13}$, with $R=c_0$.

**(S2) The $R$ degree $\lfloor qL\rfloor$ cannot be lowered.** $D=c_0^N+c_1^2$, $R=\lambda c_0^j$ ($1\le j\lt N$): $q=j/N$, $B=\lambda$, and the $(j-1)$-jet of $R$ is $0$ for every $\lambda$.

**(S3) Certifying no response needs $R$ to degree $\lceil L\rceil-1$.** $D=c_0^N+c_1^2$, $R=\pm c_0^{N-1}$: the same $(N-2)$-jet, but $+$ gives $q=(N-1)/N$ and $-$ gives $\Delta\equiv0$.

**(S5) In the no-response case the exact $q_\Gamma$ is not determined.** (Found in review of PR 48.) $D=c_0^2+c_1^2$, $R=c_0^3$ versus $R=c_0^5$: $L=2$, so the rule reads $D$ to degree 2 and $R$ to degree $\lceil L\rceil-1=1$, where both $R$ jets are $0$. Both pairs come back as no response, which is correct ($\Delta\equiv0$ for both). But $J=2c_1R_{c_0}$ vanishes in $Q$ only on the axes, $R\gt 0$ only on $c_1=0$, and there the ratio is $3/2$ for one pair and $5/2$ for the other. So the truncation decides $\min(q_\Gamma,1)$ and the response class, and decides $q_\Gamma$ and $B$ only when $q_\Gamma\lt 1$. We have not looked for a degree that would fix $q_\Gamma\ge1$ exactly; Proposition A does not need it.

**(S4) No bound from a fixed jet or from Newton data.** In (S1), for all $N\ge3$ the Newton polyhedron of $D_\lambda$ is the same, $\mathrm{conv}\lbrace(2,0),(0,2)\rbrace+\mathbb R_{\ge0}^2$, $\mathrm{ord}D=2$, and the 2-jet is $(c_0-c_1)^2$. Yet $N=L$ is needed. So for every $k$ there are pairs with equal $k$-jets of $D$ and $R$ and different $(q,B)$, and no rule $N=f(\text{Newton polygon of }D,R)$, $N=f(\mathrm{ord}D)$, or $N=f(j^kD,j^kR)$ for fixed $k$ can work. What fails is (N1): the face part $(c_0-c_1)^2$ vanishes on the diagonal. Corollary E shows that this is the only obstruction for $D$. (The ambient Milnor number of $D_\lambda$ is $N-1$, so it does not give a counterexample to a Milnor-number bound; that route was not pursued, because $D$ in the edge chart need not have an isolated ambient critical point, e.g. $D=c_0+c_1$.)

So the honest form of "a computable $N$" is the self-certifying rule of Theorems B and D: it reads exactly $\lfloor L\rfloor$ (resp. $\lfloor qL\rfloor$, $\lceil L\rceil-1$) degrees, which is the minimum possible for what it decides ($q_\Gamma$ and $B$ when $q_\Gamma\lt 1$, otherwise only $\Delta\equiv0$), but how many it reads is not known before it runs.

## 5. The routes suggested in the brief

- **Łojasiewicz exponent of $D$:** this is the route taken; $L$ is the exact quantity, not just a bound.
- **Lemma T's discriminant depth bound:** it bounds the Newton–Puiseux depth for a fixed polynomial $J$, in terms of $\mathrm{ord}\mathrm{Disc}(f)$. For analytic data that order is itself only known from a jet, and the polar branches of $(D,R)$ and of its truncation genuinely differ, so it does not give a truncation degree. Theorem A only transfers $\rho$, not the branches, as the note's remark says.
- **Finite determinacy of the polar curve:** not needed and false in the useful sense: truncation moves polar branches (in (S1), truncating below degree $N$ makes the diagonal a zero curve of $D$).
- **Contact orders between half-branches:** $L$ is a contact quantity (how close real arcs in $Q$ get to the complex zero set of $D$), and Lemma C computes it from the polar curve of $(c_0+c_1,D)$; no separate bound from contact orders was needed.

## 6. Checks

Three scripts in `experiments/`. They import [`feasible_side_polar_numeric.py`](../experiments/feasible_side_polar_numeric.py) and need sympy and mpmath (run here with sympy 1.14.0, mpmath 1.3.0, no network), so like that script they are not part of the test suite.

- [`feasible_side_polar_truncation.py`](../experiments/feasible_side_polar_truncation.py): exact Taylor jets (series arithmetic on the expression tree, rational coefficients), $L_k$ by Lemma C, Theorem B's stopping rule, Theorem D's loop.
- [`feasible_side_polar_truncation_direct.py`](../experiments/feasible_side_polar_truncation_direct.py): theory-free maximization of $sR-D$ for the **analytic** pair (no truncation): exact sign changes of $\partial_{c_0}(sR-D)$ on a log grid with bisection, golden search over $c_1$. It matched the repository's polynomial maximizer to 15 digits on three rows.
- [`feasible_side_polar_truncation_check.py`](../experiments/feasible_side_polar_truncation_check.py): all cases below.

```
python experiments/feasible_side_polar_truncation.py
python experiments/feasible_side_polar_truncation_check.py --quick
python experiments/feasible_side_polar_truncation_check.py
```

**Full run** (58 cases, 0 failures; 4 processes, about 40 minutes). The checker passes a case when the measured exponent is within 0.02 of $\gamma=1/(1-q)$ and $\Delta$ is within 2% of the predicted constant at the smallest $s$; for "no response" it needs $\Delta=0$ to 150 digits.

| Group | Cases | Rule's verdict vs truth |
| :--- | :--- | :--- |
| The six table rows | 6 | $q_\Gamma$ and $B$ equal the table; degrees read $(\lfloor L\rfloor,\lfloor qL\rfloor)$: simplex (4,1), box (2,1), base condition (4,1), $\kappa=1/4$ (6,5), audit (6,4), $x^2+y^6$ (6,5) |
| Table rows + analytic terms above the rule's degrees ($e^{c_0-c_1}$, $\cos$, $\sin$, $\log(1+\cdot)$, $1/(1+c_1)$ times monomials) | 12 | Same $q_\Gamma$, $B$ and degrees as the table, as Theorem A says |
| Table rows + analytic terms at the degrees the rule reads | 6 | Answer moves in 5 of 6: $B$ changes for simplex ($2^{-1/4}$) and box (2); $q$ changes for base condition (3/4), $\kappa=1/4$ (2/3) and $x^2+y^6$ (9/10, with $L=5$); audit is unchanged. The direct maximization agrees with the rule in all 6 |
| Named cases: $2-2\cos(c_0-c_1)+c_0^4e^{c_1}$, $(e^{c_0}-e^{c_1})^2+\sin^6c_0$, $L=13/2$, $J\equiv0$ after truncation, two zero responses, family (S1) with $N=4,6,8,10$ | 10 | All agree; $L=13/2$ case reads $D$ to degree 6 only; $J\equiv0$ case needed $k=5$ |
| Seeded random analytic pairs (repository's random polynomial pairs + two random analytic terms in each of $D$, $R$) | 24 | 17 power laws, 7 zero responses, all agree |

Totals: 50 power laws and 8 zero responses. Worst exponent error $0.0020$ and worst constant error $`0.05\%`$. In every case the rule read exactly the degrees $\lfloor L\rfloor$ and $\lfloor qL\rfloor$ (or $\lceil L\rceil-1$) that Theorems B and D predict. One degree lower in $D$, the jet was not even an isolated zero on $Q$ in all 58 cases, so the procedure could not have been run on it. One degree lower in $R$, the truncated pair sometimes still gives the right answer (for polynomial rows that is often because $R$ already has degree $\le\lfloor qL\rfloor$); the rule cannot certify it there, which is what (S2) and (S3) say.

**Sharpness families** with the rule: (S1) $N=3,5$, $\lambda=1,2$: $B=1$ vs $2^{-1/N}$ (0.7937, 0.8706); (S1, $L=13/2$): $B=1$ vs $2^{-2/13}=0.8989$; (S2) $D=c_0^6+c_1^2$, $R=\lambda c_0^2$: $q=1/3$, $B=\lambda$, $R$ read to degree 2; (S3) $D=c_0^5+c_1^2$, $R=\pm c_0^4$: $q=4/5$ vs no response, $R$ read to degree 4; $D=c_0+c_1$, $R=c_0$: $L=1$, no response, $R$ read to degree 0.

**An earlier quick run** (36 cases) had one miss, and it was the checker, not the rule: for family $N=10$, at $s=10^{-10}$ the maximizer has $|c|\approx0.06$, outside the checker's box $[0,0.05]^2$. The script now picks $s$ per case so the maximizer sits near $|c|=10^{-4},10^{-6},10^{-8}$, and that case then agrees.

## 7. What this does not settle

- The $q,B$ values come from the repository's procedure, which is floating point after the first slide; the stdlib exact checker handles only the table's shapes. So the test results are numerical evidence. Theorems A–D are proved here, but D relies on Proposition A parts 2–3 and Lemma T, which are unreviewed.
- Exact arithmetic on the jets needs coefficients in a computable field. Jets of $\exp,\sin,\cos,\log(1+\cdot)$ of rational linear forms are rational; jets with coefficients like $\sin 1$ would need certified numerics, not done here.
- For $n\ge3$, Theorem A and the stopping rule hold (with $L(j^kD)$ computable in principle by quantifier elimination), but computing $q,B$ of the truncated pair is the open part of Proposition A.

## 8. Sources and related work

**Outside results used**, each checked in the source itself.

- Łojasiewicz's inequality, [BM, Theorem 6.4]: if $f,g:K\to\mathbb R$ are subanalytic with compact graphs and $f^{-1}(0)\subset g^{-1}(0)$, then $|f|\ge c|g|^r$ on $K$ for some $c,r\gt0$. Used in §2 for the existence of $L$.
- Tarski–Seidenberg, [BM, Theorem 1.5], and the one-variable step in the proof of Theorem B. A semialgebraic $m:(0,\delta)\to\mathbb R$ with $m(r)\to0$ is continuous on some $(0,\delta')$ by the monotonicity theorem ([DM, 4.1]; semialgebraic sets form an o-minimal structure, [DM, §2]). Its graph $A$ there is locally connected at $(0,0)$, and $A\cup\lbrace(0,0)\rbrace$ is semialgebraic, hence semianalytic, of dimension 1. So [BM, Lemma 6.3(1)], applied to that set at $(0,0)$, gives a real-analytic $\gamma=(u,h)$ with $\gamma(0)=(0,0)$ and $\gamma((0,\varepsilon))$ a neighbourhood of $(0,0)$ in $A$. After the change of parameter $u(s)=s^p$ used in the proof of [BM, Theorem 6.4], $m(r)=h(r^{1/p})$. Valette states the one-variable fact directly, for globally subanalytic functions, as his Puiseux lemma ([V, Proposition 1.8.4]).

**Related work**, for a reviewer. None of it is used in the proofs.

- Dinh, Guo, Nguyen and Pham, *Computation of the Łojasiewicz exponents of real bivariate analytic functions*, [arXiv:2405.06302](https://arxiv.org/abs/2405.06302) (2024), read in its arXiv HTML version. For real analytic $f,g$ on $(\mathbb R^2,0)$ with $\lbrace f=0\rbrace\subset\lbrace g=0\rbrace$, they write the exponent in $|f|\ge C|g|^\alpha$ as a supremum of $\mathrm{ord}f(\varphi)/\mathrm{ord}g(\varphi)$ over arcs, and reduce it to a maximum over finitely many arcs built from Newton–Puiseux roots and their real approximations (Theorems 3.1 and 3.2, algorithm BiLojEx). They work on the whole plane, not a quadrant, and do not use polar branches, so the paper does not cover Lemma C. It is the nearest published statement of the same kind.
- Polar quotients are due to Teissier (*Variétés polaires I*, Invent. Math. 40 (1977), 267–292; not read). Nguyen, Pham and Hoang, *Topological invariants of plane curve singularities: polar quotients and Łojasiewicz gradient exponents*, Int. J. Math. (2019), [arXiv:1708.08295](https://arxiv.org/abs/1708.08295) (read in part), show that in two variables the gradient exponent is attained along the polar curve, and treat real germs in their §4.2. Lemma C uses the polar branches of $(c_0+c_1,P)$ in the same spirit, for the function rather than its gradient. An early two-variable computation is T.-C. Kuo, *Computation of Łojasiewicz exponent of f(x,y)*, Comment. Math. Helv. 49 (1974), 201–213 (not read).
- Sufficiency of jets. By the Kuiper–Kuo theorem and its converse by Bochnak and Łojasiewicz, an $r$-jet $z$ is $C^0$-sufficient in $C^r$ exactly when $\lVert\mathrm{grad}z(x)\rVert\ge C\lVert x\rVert^{r-1}$ near $0$, as stated in Bekka and Koike, [arXiv:1703.07069](https://arxiv.org/abs/1703.07069), §2.3 (read). Theorem A is the analogue for $(q_\Gamma,B)$, with the Łojasiewicz exponent of $D$ in the role of the gradient's. Originals, not read: T.-C. Kuo, *On $`C^0`$-sufficiency of jets of potential functions*, Topology 8 (1969), 167–171; J. Bochnak and S. Łojasiewicz, *A converse of the Kuiper–Kuo theorem*, Proc. Liverpool Singularities Symposium I, Lecture Notes in Math. 192 (1971), 254–261.

References:

- [BM] E. Bierstone and P. D. Milman, *Semianalytic and subanalytic sets*, Publ. Math. IHÉS 67 (1988), 5–42, [open access on Numdam](https://www.numdam.org/item/PMIHES_1988__67__5_0/).
- [DM] L. van den Dries and C. Miller, *Geometric categories and o-minimal structures*, Duke Math. J. 84 (1996), 497–540, read in the [revised version of 20 February 2001](https://people.math.osu.edu/miller.1987/newg.pdf), whose item numbers are used here.
- [V] G. Valette, *On subanalytic geometry*, [arXiv:2507.23622](https://arxiv.org/abs/2507.23622), version 1 (2025), to appear in *Panoramas et Synthèses*, read in the arXiv PDF.
