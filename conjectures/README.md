# Recorded conjectures

Candidate laws for the response exponent, each tested by the calculator
against every theorem and certified bound it knows, with the verdict recorded.
CI rechecks every verdict on each push.
[← Repository README](../README.md) · [Layout](../README.md#layout) · [gitcalculator guide](../docs/GITCALCULATOR.md#conjectures) · [Recorded calculations](../calculations/README.md)

```bash
python -m gitcalculator conjecture verify
```

A passing run ends with `10/10 recorded conjectures unchanged`.

## The ten conjectures

| Conjecture | Verdict | What happened |
| :--- | :--- | :--- |
| [Ambient axes](ambient-axes.json) | Refuted | Base orders read along coordinate axes instead of edges; the [decisive example](../README.md#the-decisive-example-feasibility-comes-before-degree) refutes it |
| [Least positive monomial](positive-minimum.json) | Refuted | Refuted three times by V.22: signed terms and curved channels matter ([sharpening](../docs/GITCALCULATOR.md#how-a-law-gets-sharpened)) |
| [The fastest channel wins](fastest-channel.json) | Refuted | Fails at two maximizers and where the loss absorbs the gain ([sharpening](../docs/GITCALCULATOR.md#how-a-law-gets-sharpened)) |
| [The fastest channel wins at an isolated maximizer](isolated-fastest-channel.json) | Refuted | [Lemma A](../docs/FORMAL_LOSS_ABSORPTION.md): isolation alone does not stop absorption |
| [The fastest channel wins where the loss cannot absorb it](unabsorbed-fastest-channel.json) | Survives | Survives on the presets, but the curved sextic below shows it false ([sharpening](../docs/GITCALCULATOR.md#how-a-law-gets-sharpened)) |
| [The same, on a curved sextic](unabsorbed-curved-sextic.json) | Contradicted | Certified lower bounds grow faster than the claimed order, with a witness point |
| [Positivity on the orthant decides the quadratic form](quadratic-form-law.json) | Survives | Theorem 3 of the [feasible-germ note](../docs/RESEARCH_FEASIBLE_GERM_LAW.md) proves it except on one curve |
| [The feasible-germ law (Theorem 3)](feasible-germ-law.json) | Survives | Agrees with every theorem that decides a preset; `cross-term` is consistent with certified bounds ([germ layer](../docs/GITCALCULATOR.md#the-germ-layer)) |
| [The feasible-germ law on the quadratic-form family](feasible-germ-law-quadratic-form.json) | Survives | 178 cells agree with theorems; the 47 the certificate cannot decide are consistent with certified bounds |
| [Proposition A: the cornered polar set](proposition-a.json) | Survives (conditional) | 8 presets agree with theorems; `interior-zero` and `cross-term` are consistent with certified bounds. Proposition A's proof is an unreviewed sketch |

"Survives" means no theorem or certified bound the calculator knows
contradicts the law on its recorded inputs. It is not a proof.

[Test a law of your own →](../docs/GITCALCULATOR.md#recording-and-sharing) ·
[Conjecture mode in the browser →](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/#conjecture)

---

[← Repository README](../README.md) · [Layout](../README.md#layout)
