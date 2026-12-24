# Recorded calculations

The calculator's tape: the fourteen presets and four cases added by hand, each
recorded with its input, receipt id and answer. CI recomputes every one on each push and fails if
an answer drifts.
[← Repository README](../README.md) · [Layout](../README.md#layout) · [gitcalculator guide](../docs/GITCALCULATOR.md#the-tape) · [Conjectures](../conjectures/README.md)

```bash
python -m gitcalculator tape verify
```

A passing run ends with `18/18 recorded calculations unchanged`. To see one
calculation in full, run `python -m gitcalculator calc --preset <name>` or open
it in the [web calculator](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/).

## The eighteen calculations

| Calculation | Recorded answer | Theorem 3 | Proposition K | What it shows |
| :--- | :--- | :--- | :--- | :--- |
| [`tilted-simplex`](tilted-simplex.json) | Proved, $\Delta(s)=\Theta(s^{4/3})$ | $4/3$ | $C^3=\tfrac{27}{256}$ | The decisive example: ambient axes predict $2$, the feasible chart gives $4/3$ ([README](../README.md#the-decisive-example-feasibility-comes-before-degree)) |
| [`sheared-simplex`](sheared-simplex.json) | Proved, $\Theta(s^{4/3})$ | $4/3$ | $C^3=\tfrac{27}{256}$ | Different edge generators, the same transported law ([V.20](../docs/FORMAL_AMBIENT_FACE_TRANSPORT.md#the-two-canonical-counterexamples)) |
| [`cube-3d`](cube-3d.json) | Proved, $\Theta(s^{6/5})$ | $6/5$ | $0.58235593231$, numeric | Weights $1/2$, $1/4$, $1/6$ on a unit cube; the $x_2$ edge wins with $q_\ast=1/6$ |
| [`tied-faces`](tied-faces.json) | Proved, $\Theta(s^{4/3})$ | $4/3$ | $C^3=\tfrac{27}{32}$ | Two axes tie at $q_\ast=1/4$: one exponent, a coefficient from both terms |
| [`active-set`](active-set.json) | Proved, $\Theta(s^{4/3})$ | $4/3$ | $C^3=\tfrac{27}{256}$ | The leading channel is not the optimizer's support ([audit §6](../docs/MATHEMATICAL_AUDIT.md#6-exponent-selection-does-not-fix-the-active-set)) |
| [`cross-term`](cross-term.json) | Proved, $\Theta(s^2)$ | $2$ | $\tfrac{1}{4}$ | The backend licenses $\gamma=2$ from a homogeneity probe, while Hypothesis 2 fails exactly; [Criterion N](../docs/CRITERION_N.md) proves it |
| [`signed-channel`](signed-channel.json) | Proved by V.22, $\Delta(s)\sim s^3/432$ | $3$ | $\tfrac{1}{432}$ | The audit's signed counterexample ([audit §1](../docs/MATHEMATICAL_AUDIT.md#1-an-exact-counterexample-with-a-sharp-constant)) |
| [`signed-sharp`](signed-sharp.json) | Proved by V.22, $\Delta(s)\sim s^3/432$ | $3$ | $\tfrac{1}{432}$ | A face qualifies with $\gamma=6$, but the curved channel still gives order $s^3$ |
| [`curved-cancellation`](curved-cancellation.json) | Proved by V.22, $\Delta(s)\sim 3125s^6/46656$ | no claim, (N2) fails | — | Cancellation in the reduced layer ([V.22](../docs/FORMAL_CURVED_REDUCTION.md#two-exact-resolutions)) |
| [`loss-absorption`](loss-absorption.json) | Proved, $\Delta(s)=0$ for small $s$ | zero | — | The loss absorbs the gain ([Lemma A](../docs/FORMAL_LOSS_ABSORPTION.md)) |
| [`absorption-broken`](absorption-broken.json) | Proved, $\Theta(s^4)$ | $4$ | $\tfrac{27}{256}$ | `loss-absorption` with $x_1^3$ added to $G$: the loss still absorbs $x_0x_1$, so the face candidate $2$ is wrong. [Criterion N](../docs/CRITERION_N.md), Theorem 3 and direct maximization give $4$ |
| [`absorption-shared`](absorption-shared.json) | Proved, $\Delta(s)=0$ for small $s$ | zero | — | Two loss terms together absorb $x_0^3x_1$, which Lemma A's one-term test misses and [Criterion N](../docs/CRITERION_N.md) finds, so the face candidate $12$ is wrong |
| [`absorption-far`](absorption-far.json) | Proved, $\Theta(s^8)$ | $8$ | $\tfrac{27}{16}$ | A mixed loss term outranks $x_1^6$, so the face candidate $3$ is wrong |
| [`absorption-slow`](absorption-slow.json) | Proved, $\Theta(s^{12/5})$ | $12/5$ | $C^5=\tfrac{1}{44580502241280000000000000000000}$ | The face candidate $2$ is wrong; direct maximization reaches slope $12/5$ only near $s=10^{-20}$ |
| [`critical-layer`](critical-layer.json) | Proved, $\Delta(s)=0$ for small $s$ | zero | — | At $q=1$ the calculator proves the response is zero for small $s$ |
| [`interior-zero`](interior-zero.json) | Proved, $\Theta(s^4)$ | no claim, (N2) fails | — | Negative axis forms, yet the diagonal $x=y$ gains; [Criterion N](../docs/CRITERION_N.md) proves it ([audit §2](../docs/MATHEMATICAL_AUDIT.md#2-why-uniform-remainders-did-not-repair-the-proof)) |
| [`tied-maximizers`](tied-maximizers.json) | Not licensed, candidate $\Theta(s^2)$ | outside, Hypothesis 0 | — | $F$ is maximal at $(0,0)$ and $(1,0)$, so global isolation fails |
| [`pyramid-apex`](pyramid-apex.json) | Refused | outside, not simple | — | Four active constraints in dimension three: not a simple vertex |

The Theorem 3 column is the [germ layer](../docs/GITCALCULATOR.md#the-germ-layer):
what Theorem 3 of the [feasible-germ note](../docs/RESEARCH_FEASIBLE_GERM_LAW.md#theorem-3)
answers for the same input, recorded in each file under `germ` and recomputed
by `tape verify`. The note proves it; it has not been independently reviewed.
The Proposition K column is the constant of that law, $\Delta(s)\sim Cs^\gamma$, recorded
under `germ.theorem3.constant` ([Proposition K](../docs/PROPOSITION_K.md), proved as a corollary
of Theorem 3 and not independently reviewed either). It is exact in two variables and numeric on
the cube. The receipt prints it beside the answer wherever the answer has no exact constant.

[How to read a receipt →](../docs/GITCALCULATOR.md#reading-a-receipt) ·
[Record a new calculation →](../docs/GITCALCULATOR.md#the-tape)

---

[← Repository README](../README.md) · [Layout](../README.md#layout)
