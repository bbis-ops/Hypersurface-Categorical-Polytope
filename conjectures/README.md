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
| [The fastest channel wins where the loss cannot absorb it](unabsorbed-fastest-channel.json) | Theorems only | Every claim on the presets falls on a decided input, but the curved sextic below shows it false ([sharpening](../docs/GITCALCULATOR.md#how-a-law-gets-sharpened)) |
| [The same, on a curved sextic](unabsorbed-curved-sextic.json) | Refuted | [Criterion N](../docs/CRITERION_N.md) proves $\gamma=4$ where the rule claims 6 |
| [Positivity on the orthant decides the quadratic form](quadratic-form-law.json) | Theorems only | The certificate decides every grid point, with the exact sign of the face form; the whole family is proved ([note](../docs/QUADRATIC_FORM_ELEMENTARY.md)) |
| [The feasible-germ law (Theorem 3)](feasible-germ-law.json) | Theorems only | Agrees with a theorem at every preset where it makes a claim, `cross-term` included ([germ layer](../docs/GITCALCULATOR.md#the-germ-layer)) |
| [The feasible-germ law on the quadratic-form family](feasible-germ-law-quadratic-form.json) | Theorems only | Agrees with the theorems at all 225 grid points |
| [Proposition A: the cornered polar set](proposition-a.json) | Theorems only (conditional) | Agrees with a theorem at every preset where it makes a claim, `interior-zero` and `cross-term` included. Proposition A's proof is an unreviewed sketch |

"Survives" means no theorem or certified bound the calculator knows
contradicts the law on its recorded inputs. It is not a proof. "Theorems only"
means every claim falls on an input a theorem decides, and they all agree.

[Test a law of your own →](../docs/GITCALCULATOR.md#recording-and-sharing) ·
[Conjecture mode in the browser →](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/#conjecture)

---

[← Repository README](../README.md) · [Layout](../README.md#layout)
