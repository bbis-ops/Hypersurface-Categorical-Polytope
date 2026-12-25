# Documents

Every note in `docs/`, grouped by what it is for, with its standing.
[← Repository README](../README.md) · [Navigation guide](../README.md#navigate-the-repository) · [Runbook](RUNBOOK.md) · [Experiment reports](../experiments/README.md)

| 01 · The law | 02 · Running it | 03 · Research beyond it | 04 · Origins and applications |
| :--- | :--- | :--- | :--- |
| [Formal results](#the-face-selection-law) | [Backend, calculator, runbook](#running-and-checking-the-law) | [Research notes](#research-notes) | [Categorical note](#the-categorical-origin) · [Evaluation design](#applications-to-evaluation-design) |

**Start with four notes.** The [polyhedral face-selection theorem](FORMAL_FACE_SELECTION.md)
is the central result: localize at a simple vertex that uniquely maximizes the
base, select the least qualified exact weighted degree $q_\ast$ on the cone
faces, and scale by $\gamma=1/(1-q_\ast)$. The
[orthant law](FORMAL_NEWTON_TROPICAL.md) is the case it extends, the
[mathematical audit](MATHEMATICAL_AUDIT.md) is where it stops, and the
[gitcalculator](GITCALCULATOR.md) computes, certifies and attacks it on any input.

## Find what you need

| I want to… | Start with | Then |
| :--- | :--- | :--- |
| Understand the central theorem | [Polyhedral face-selection theorem](FORMAL_FACE_SELECTION.md) | [Worked case: the tilted simplex](FORMAL_FACE_SELECTION.md#9-worked-case-the-tilted-simplex) |
| Check the hypotheses before using a prediction | [Hypotheses, with uniform remainders](FORMAL_FACE_SELECTION.md#4-hypotheses-with-uniform-remainders) | [Scope](FORMAL_FACE_SELECTION.md#10-scope) and the [backend's status meanings](FACE_SELECTION_BACKEND.md#face-selection-status-semantics) |
| See where the theorem stops | [Mathematical audit](MATHEMATICAL_AUDIT.md) | [V.22 curved reduction](FORMAL_CURVED_REDUCTION.md) |
| Find a result by its number, V.1 to V.22 | [The face-selection law](#the-face-selection-law) | Each row links the code that implements it |
| Run or reproduce something | [Runbook](RUNBOOK.md) | [Experiment index](../experiments/README.md) |
| Compute an answer for my own input | [gitcalculator](GITCALCULATOR.md#quick-start) | The [web calculator](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/) |
| Follow the research beyond the theorem | [Research notes](#research-notes) | [The feasible-germ line in review](#the-feasible-germ-line-in-review) |
| Read the project's origin | [Short note](SHORT_NOTE.md) | [The categorical origin](#the-categorical-origin) |
| Know whether a note was corrected | [Audits and revision records](#audits-and-revision-records) | — |

## Reading paths

**First read.** The README's [main theorem](../README.md#main-theorem),
then the theorem's [setup](FORMAL_FACE_SELECTION.md#1-setup) and [worked case](FORMAL_FACE_SELECTION.md#9-worked-case-the-tilted-simplex),
then the [audit's counterexample](MATHEMATICAL_AUDIT.md#1-an-exact-counterexample-with-a-sharp-constant),
and one [calculator run](GITCALCULATOR.md#quick-start).

**Checking the proofs.** The [orthant law](FORMAL_NEWTON_TROPICAL.md), the
polyhedral theorem from [global isolation](FORMAL_FACE_SELECTION.md#2-global-isolation) through
[qualified selection](FORMAL_FACE_SELECTION.md#8-selection-qualified), then the
[audit's corrected theorem](MATHEMATICAL_AUDIT.md#3-a-sufficient-corrected-selection-theorem)
and the [revision record](PRINCIPLE_DOCUMENTATION_REVIEW.md).

**Using the code.** The [runbook](RUNBOOK.md), the [backend contract](FACE_SELECTION_BACKEND.md),
then the [codification](FACE_SELECTION_CODIFICATION.md), which maps each clause to its code.

## How the notes depend on each other

```mermaid
flowchart LR
  accTitle: How the main notes depend on each other
  accDescr: The orthant law V.15 and V.16 leads to the polyhedral face-selection theorem. The theorem feeds the extensions V.17 to V.22 and the backend contract, and the backend feeds the gitcalculator and the runbook. The mathematical audit bounds the theorem and leads to V.22 and to the research notes.
  orthant("Orthant law<br/>V.15–V.16")
  theorem("Polyhedral<br/>face-selection theorem")
  ext("Extensions<br/>V.17–V.22")
  audit("Mathematical audit<br/>signed channels")
  backend("Backend contract<br/>portable-principle.v8")
  calc("gitcalculator<br/>and runbook")
  research("Research notes<br/>feasible germ, contact")
  orthant --> theorem --> ext --> backend --> calc
  theorem --> backend
  audit -.-> theorem
  audit --> ext
  audit --> research
  classDef input fill:#102734,stroke:#8199a4,color:#edf2f4
  classDef work fill:#173b46,stroke:#87b8bd,color:#edf2f4
  classDef result fill:#283b3b,stroke:#d9b77b,stroke-width:2px,color:#fff1d6
  class orthant,audit input
  class ext,backend,research work
  class theorem,calc result
  linkStyle default stroke:#9b875f,stroke-width:2px
```

The dashed arrow marks a bound on the theorem, not a dependency.

## The face-selection law

Formal results, numbered as in the rest of the repository. The polyhedral
theorem states its own hypotheses; each extension states its own scope.

| Note | What it gives | Code |
| :--- | :--- | :--- |
| [Orthant law · V.15–V.16](FORMAL_NEWTON_TROPICAL.md) | Sharp single-axis constant; selection by the lowest positive weighted layer | [`newton_tropical.py`](../categorical_polytope/newton_tropical.py) |
| [Polyhedral face-selection theorem](FORMAL_FACE_SELECTION.md) | Localization, transport to cone faces, qualification, and $\gamma=1/(1-q_\ast)$ | [Codification](FACE_SELECTION_CODIFICATION.md) |
| [Phase fan · V.17](FORMAL_FACE_SELECTION_PHASE_FAN.md) | Exact affine walls where the winning mechanism changes | [`face_selection_phase.py`](../categorical_polytope/face_selection_phase.py) |
| [Qualified stratification · V.18](FORMAL_QUALIFIED_SELECTION_STRATIFICATION.md) | Coefficient walls decided before selection | [`face_selection_phase.py`](../categorical_polytope/face_selection_phase.py) |
| [Positivity witness · V.19](FORMAL_BINOMIAL_POSITIVITY_WITNESS.md) | Relative-interior positivity for distinct-signature binomials | [Saved request](../experiments/face_selection_binomial_v19_request.json) |
| [Ambient transport · V.20](FORMAL_AMBIENT_FACE_TRANSPORT.md) | Exact feasible-chart pullback, provenance and suppression | [`ambient_face_compiler.py`](../categorical_polytope/ambient_face_compiler.py) |
| [Finite discovery · V.21](FORMAL_EXPONENT_DISCOVERY_ENGINE.md) | Exponent spectra and mechanism classes of finite families | [Saved request](../experiments/face_selection_discovery_v21_request.json) |
| [Curved reduction · V.22](FORMAL_CURVED_REDUCTION.md) | Quadratic elimination for a supported signed family | [`curved_reduction.py`](../categorical_polytope/curved_reduction.py) |
| [Vertex threshold · V.1–V.14](FORMAL_VERTEX_THRESHOLD.md) | The earlier box series: displacement, gap exponents, failure regimes | [`vertex_threshold.py`](../categorical_polytope/vertex_threshold.py) |
| [Absorption by the loss · Lemma A](FORMAL_LOSS_ABSORPTION.md) | When a mixed monomial of the loss absorbs the gain, so the response is zero | [`certify.py`](../gitcalculator/certify.py) |

The theorem's typeset source is [`FORMAL_FACE_SELECTION.tex`](FORMAL_FACE_SELECTION.tex);
[Building the note](BUILD_PDF.md) turns it into HTML, Word or PDF.

## Running and checking the law

| Note | Read it for |
| :--- | :--- |
| [Backend contract](FACE_SELECTION_BACKEND.md) | Python and JSON interface, operations, status semantics, version map |
| [Codification](FACE_SELECTION_CODIFICATION.md) | Where each clause of the theorem lives in the code |
| [gitcalculator](GITCALCULATOR.md) | Seven modes, receipts, counter-arguments, history replay, the [live web calculator](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/) |
| [Runbook](RUNBOOK.md) | One-command reproduction, saved requests, expected evidence, rendering checks |
| [Finite-scale certificates](CURVED_FINITE_SCALE.md) | Rational bounds and accuracy decisions at a requested scale |
| [General polyhedra domain](POLYHEDRA.md) | Exponent laws adjudicated on polyhedra other than a box |

### Audits and revision records

| Note | Read it for |
| :--- | :--- |
| [Mathematical audit](MATHEMATICAL_AUDIT.md) | The signed counterexample, why remainders did not repair it, the corrected theorem |
| [Principle documentation review](PRINCIPLE_DOCUMENTATION_REVIEW.md) | Corrections to the face-selection documents and their reasons |
| [Original-note review](ORIGINAL_NOTE_REVIEW.md) | Corrections to the categorical note and their reasons |

## Research notes

Derived in this repository. They are not part of the face-selection theorem
and are not backend operations; each note states its own status.

| Note | Question | Script |
| :--- | :--- | :--- |
| [Feasible-germ law](RESEARCH_FEASIBLE_GERM_LAW.md) | Which local data determine the constrained maximum at all | [`feasible_germ_check.py`](../experiments/feasible_germ_check.py) |
| [Activation contact law](RESEARCH_ACTIVATION_CONTACT_LAW.md) | The signed family beyond the leading crossover | [`activation_contact_check.py`](../experiments/activation_contact_check.py) |
| [Proposition K past its edges](RESEARCH_PROPK_EXTENSIONS.md) | The constant at non-simple vertices, at q ≥ 1 and where Lemma A absorbs the gain: a threshold and an onset law | [`propk_extensions.py`](../experiments/propk_extensions.py) |
| [Choosing a cover at a non-simple vertex](RESEARCH_COVER_RULE.md) | What a deciding cover must do (Lemma F), a cover that always works for D (Theorem S), two pairs no straight cover decides, and the kite case K2 decided exactly | [`cover_rule_numeric/`](../experiments/cover_rule_numeric/) |

### The feasible-germ line, in review

Six open pull requests extend the feasible-germ note. Each row becomes a link
to its note when the pull request merges.

| Pull request | Adds |
| :--- | :--- |
| [#42](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/42) | Proposition A, the cornered polar set, in the feasible-germ note |
| [#46](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/46) | `RESEARCH_FEASIBLE_GERM_POLAR_PROOFS.md` (termination and curve selection) and `REVIEW_PROPOSITION_A.md` |
| [#47](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/47) | `RESEARCH_DEGENERATE_CORNERS.md` (non-simple vertices) |
| [#48](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/48) | `RESEARCH_FEASIBLE_GERM_TRUNCATION.md` (how many Taylor terms decide the answer) |
| [#49](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/49) | `RESEARCH_SECOND_ORDER_TERM.md` (the second-order term in two variables) |
| [#50](https://github.com/bbis-ops/Hypersurface-Categorical-Polytope/pull/50) | `RESEARCH_THREE_VARIABLES.md` (the polar quotient in three variables) |

## The categorical origin

The project's starting point. Read these through the revision record.

| Note | Read it for |
| :--- | :--- |
| [Short note](SHORT_NOTE.md) | The concise corrected presentation |
| [Illustrated overview](../categorical_polytope/Overview.md) | Conceptual narrative and diagrams |
| [Corrected formal theorems](FORMAL_THEOREMS.md) | The obstruction and Theorems 1–3, with hypotheses and proofs |
| [Manuscript draft](PAPER_DRAFT.md) / [outline](PAPER_OUTLINE.md) | The longer development; source [`short_note.tex`](short_note.tex) |

## Applications to evaluation design

Conditional links from the vertex theorems to evaluation design. None reports
measurements of a deployed system.

| Note | Read it for |
| :--- | :--- |
| [Safety capacity](SAFETY_CAPACITY.md) | What the theorems do and do not say |
| [Recommendations](EVAL_DESIGN_RECOMMENDATIONS.md) / [checklist](EVAL_DESIGN_CHECKLIST.md) | Claim types and a runnable release gate |
| [Distributional audit](DISTRIBUTIONAL_COVERAGE_AUDIT.md) | Detection bounds and their assumptions |
| [Candidate coverage certificate](CANDIDATE_COVERAGE_CERTIFICATE.md) | Candidate-space representation and covering radius |
| [Coverage correlation](COVERAGE_CORRELATION.md) / [coverage proof audit](COVERAGE_PROOF_AUDIT.md) | The coverage theorem against model-generated searches |
| [Verification corpus](VERIFICATION_CERTIFICATE.md) | Checkpointed evidence for V.7–V.14 ([text form](VERIFICATION_CERTIFICATE.txt)) |
| [Campaign protocol](CAMPAIGN.md) / [code properties](CODE_PROPERTIES.md) | Multi-domain campaigns and generated-code adjudication |
| [Three-day API plan](THREE_DAY_API_PLAN.md) | The plan for the continuous verification run |

## Generated reports and earlier probes

Kept for reproduction. They carry the evidence level of the run that wrote
them and are not extensions of the current theorem.

| Report | Proofs written for it |
| :--- | :--- |
| [Discoveries](DISCOVERIES.md) | [Formal discoveries](FORMAL_DISCOVERIES.md) |
| [Research discoveries](RESEARCH_DISCOVERIES.md) | [Research proofs H.1–H.6](FORMAL_RESEARCH_PROOFS.md) |
| [Friday–Saturday discoveries](FRIDAY_DISCOVERIES.md) | [Friday proofs H.7–H.10](FORMAL_FRIDAY_PROOFS.md); both sets together in [H.1–H.10](FORMAL_RESEARCH_ALL.md) |
| [Experiment report](EXPERIMENT_REPORT.md) | The May experiments and their figures |
| [Research directions](RESEARCH_DIRECTIONS.md) | Sketches, with their modules |

Earlier LaTeX drafts, [`latexproof.tex`](latexproof.tex) and [`redo.tex`](redo.tex),
are superseded by the theorem's source; [Building the note](BUILD_PDF.md#other-sources-in-docs)
says what each held. The cover images are in [`assets/`](assets/).

---

[← Repository README](../README.md) · [Navigation guide](../README.md#navigate-the-repository) · [Experiment reports](../experiments/README.md)
