# categorical_polytope

The Python package: the face-selection law and its extensions, the public
backend, the original categorical lecture, and the research and campaign
modules around them. Standard library only.
[← Repository README](../README.md) · [Layout](../README.md#layout) · [Core modules](../README.md#core-modules) · [Backend contract](../docs/FACE_SELECTION_BACKEND.md) · [Illustrated overview](Overview.md)

| 01 · The law | 02 · The backend | 03 · The origin | 04 · Research and campaigns |
| :--- | :--- | :--- | :--- |
| [Face-selection modules](#the-face-selection-law) | [`adjudication/`](adjudication/README.md) | [Categorical lecture](#the-categorical-origin) · [diagnostics](#optimization-diagnostics) | [Probes](#discovery-and-research-probes) · [campaigns](#campaigns-and-evaluation-design) |

## Find what you need

| I want to… | Go to |
| :--- | :--- |
| Call the law from Python | `from categorical_polytope import analyze_face_selection`; see the [README example](../README.md#use-the-backend) |
| Call it as a JSON process | [`adjudication/polyhedra/backend.py`](adjudication/polyhedra/backend.py) and the [backend contract](../docs/FACE_SELECTION_BACKEND.md#json-process-interface) |
| Find the code for one clause of the theorem | [Codification](../docs/FACE_SELECTION_CODIFICATION.md#concept-to-type-map) |
| Find the code for a formal result V.1 to V.22 | [The face-selection law](#the-face-selection-law) below |
| Run the original lecture | `python -m categorical_polytope` ([`__main__.py`](__main__.py)); read the [illustrated overview](Overview.md) |
| Find the tests for a module | [Test index](../tests/README.md) |

## The face-selection law

The modules behind the main theorem and its extensions.

| Module | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`newton_tropical.py`](newton_tropical.py) | Newton-tropical master law: sharp constants and winner-take-all selection | [Orthant law · V.15–V.16](../docs/FORMAL_NEWTON_TROPICAL.md) |
| [`face_selection.py`](face_selection.py) | Scope-aware codification of the polyhedral face-selection law | [Polyhedral theorem](../docs/FORMAL_FACE_SELECTION.md), [codification](../docs/FACE_SELECTION_CODIFICATION.md) |
| [`ambient_face_compiler.py`](ambient_face_compiler.py) | Exact ambient-to-face compiler for the face-selection hierarchy | [V.20 ambient transport](../docs/FORMAL_AMBIENT_FACE_TRANSPORT.md) |
| [`face_selection_phase.py`](face_selection_phase.py) | Exact parametric phase diagrams for the face-selection law | [V.17](../docs/FORMAL_FACE_SELECTION_PHASE_FAN.md), [V.18](../docs/FORMAL_QUALIFIED_SELECTION_STRATIFICATION.md) |
| [`curved_reduction.py`](curved_reduction.py) | Certified quadratic elimination of a curved asymptotic channel | [V.22 curved reduction](../docs/FORMAL_CURVED_REDUCTION.md) |
| [`curved_finite_scale.py`](curved_finite_scale.py) | Rational finite-scale bounds for an exactly transported quadratic channel | [Finite-scale certificates](../docs/CURVED_FINITE_SCALE.md) |
| [`vertex_threshold.py`](vertex_threshold.py) | Exact threshold for vertex localization under interaction | [V.1–V.14 vertex threshold](../docs/FORMAL_VERTEX_THRESHOLD.md) |

## The categorical origin

The original lecture: run it with `python -m categorical_polytope`.

| Module | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`cartesian_closed.py`](cartesian_closed.py) | Finite Set as cartesian closed category: product ⊣ exponential (curry) | [Corrected theorems](../docs/FORMAL_THEOREMS.md#0-the-categorical-obstruction-and-the-analogy) |
| [`set_category.py`](set_category.py) | Finite Set: hom sizes and why coexponential ⊣ coproduct does not exist | [Corrected theorems](../docs/FORMAL_THEOREMS.md#0-the-categorical-obstruction-and-the-analogy) |
| [`conceptual_polytope.py`](conceptual_polytope.py) | Conceptual polytope: bounded diagram scores and extremal maximizers | [Short note](../docs/SHORT_NOTE.md) |
| [`hypersurface_box.py`](hypersurface_box.py) | Feasible hypersurface H as a box: separate monotonicity in (b, k), quasiconvex r in (λ, σ) | [Theorem 1](../docs/FORMAL_THEOREMS.md#theorem-1--vertex-localization) |
| [`extremal_substitute.py`](extremal_substitute.py) | Operational substitute when formal coexponential (left adjoint to coproduct) is absent | [Short note](../docs/SHORT_NOTE.md) |
| [`neighboring_vertices.py`](neighboring_vertices.py) | Neighboring vertices when the coexponential corner is empty in Set | [README](../README.md#find-the-encoded-demonstrations) |
| [`firsts.py`](firsts.py) | Four deliverables entry point: theorem, algorithm, experiment, note pointers | [Overview](Overview.md) |

## Optimization diagnostics

Legacy quadratic and Fisher diagnostics; use [Theorem 2](../docs/FORMAL_THEOREMS.md#theorem-2--quadratic-residual-and-separation-bounds) for the corrected bounds.

| Module | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`adversarial_probe.py`](adversarial_probe.py) | Adversarial parameters under bounded cross-information between blocks | [README](../README.md#find-the-encoded-demonstrations) |
| [`vertex_probe.py`](vertex_probe.py) | Constructive near-optimal probe via vertex search only | [README](../README.md#find-the-encoded-demonstrations) |
| [`fisher_pruned_search.py`](fisher_pruned_search.py) | Legacy marginally pruned vertex search and auxiliary quadratic diagnostics | [README](../README.md#find-the-encoded-demonstrations) |
| [`fisher_factorization.py`](fisher_factorization.py) | Fisher off-diagonal leakage and factorization of joint optimization | [README](../README.md#find-the-encoded-demonstrations) |
| [`bridge_fisher_adversarial.py`](bridge_fisher_adversarial.py) | Bridge adversarial cross-information proxy to Fisher off-diagonal leakage | [README](../README.md#find-the-encoded-demonstrations) |
| [`decomposition_stability.py`](decomposition_stability.py) | Robustness of coproduct-like decompositions to small independence violations | [README](../README.md#find-the-encoded-demonstrations) |
| [`formal_bounds.py`](formal_bounds.py) | Legacy categorical-demo diagnostics: epsilon_0 and Phi(epsilon) | [README](../README.md#what-the-corrected-statements-say) |
| [`nonlinear_objective.py`](nonlinear_objective.py) | Non-quadratic objectives beyond the Fisher quadratic proxy | [Experiment report](../docs/EXPERIMENT_REPORT.md) |

## Discovery and research probes

Automated searches and the sketches written for them, at the evidence level each states.

| Module | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`discoveries.py`](discoveries.py) | Automated discovery: thresholds, failure modes, and regime maps | [Discoveries](../docs/DISCOVERIES.md) |
| [`formal_proofs.py`](formal_proofs.py) | Formal statements and proof sketches for automated discoveries | [Formal discoveries](../docs/FORMAL_DISCOVERIES.md) |
| [`discoveries_research.py`](discoveries_research.py) | Weekend research probes: coexponential alternatives, enriched Fisher, learner epsilon | [Research discoveries](../docs/RESEARCH_DISCOVERIES.md) |
| [`formal_proofs_research.py`](formal_proofs_research.py) | Formal proofs for weekend research discoveries (Propositions H.1–H.3) | [Research proofs](../docs/FORMAL_RESEARCH_PROOFS.md) |
| [`discoveries_friday.py`](discoveries_friday.py) | Friday–Saturday immediate probes (batch 2) | [Friday discoveries](../docs/FRIDAY_DISCOVERIES.md) |
| [`formal_proofs_friday.py`](formal_proofs_friday.py) | Formal proofs for Friday–Saturday probes (H.7–H.10) | [Friday proofs](../docs/FORMAL_FRIDAY_PROOFS.md) |
| [`interaction_search.py`](interaction_search.py) | Search over candidate interaction terms for vertex-localization failures | [Interaction search report](../experiments/INTERACTION_SEARCH.md) |
| [`base_search.py`](base_search.py) | Search over BASE objectives, not perturbations | [Base search report](../experiments/BASE_SEARCH.md) |
| [`coexponential_alternatives.py`](coexponential_alternatives.py) | Categories where a coexponential-like functor may exist (toy probes) | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`enriched_coexp.py`](enriched_coexp.py) | Enriched coexponential universal property probes (presheaf / pointed) | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`enriched_fisher.py`](enriched_fisher.py) | V-category enrichment: weighted Fisher as enrichment matrix | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`lawvere_metric.py`](lawvere_metric.py) | Lawvere metric enrichment: distance-weighted Fisher and homs | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`lawvere_face_bowl.py`](lawvere_face_bowl.py) | Lawvere damping overlaid on face_bowl learner — interior onset shift probe | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`presheaf_site.py`](presheaf_site.py) | Finite presheaf site: objects, covers, and pointwise exponentials | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`sheaf_certificate.py`](sheaf_certificate.py) | Sheaf of certification bounds over a finite site | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`learner_diagram.py`](learner_diagram.py) | Live epsilon for a learner's internal diagram polytope | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`category_learning_session.py`](category_learning_session.py) | Human / LLM-scale category-learning session with live epsilon detector | [Category learning report](../experiments/CATEGORY_LEARNING_PHENOMENOLOGY.md) |
| [`category_tutor.py`](category_tutor.py) | Turn-based category-learning tutor with live epsilon after each turn | [Category tutor report](../experiments/CATEGORY_TUTOR_PHENOMENOLOGY.md) |
| [`confusion_scorer.py`](confusion_scorer.py) | Layer-2 confusion scorer: adjudicate learner text against the concept lattice | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`loop_closure.py`](loop_closure.py) | Close the narrative loop: coexp failure -> live polytope probe -> interior search | [Loop closure report](../experiments/LOOP_CLOSURE.md) |

## Campaigns and evaluation design

Model-driven verification campaigns and the evaluation-design applications.

| Module | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`verification_campaign.py`](verification_campaign.py) | Local adjudicators for an adversarial V.7--V.14 verification corpus | [Verification corpus](../docs/VERIFICATION_CERTIFICATE.md) |
| [`candidate_coverage.py`](candidate_coverage.py) | Registered metric candidate spaces for V.7--V.14 coverage claims | [Coverage certificate](../docs/CANDIDATE_COVERAGE_CERTIFICATE.md) |
| [`api_rate_limit.py`](api_rate_limit.py) | Cross-process adaptive pacing for the long-running API campaign | [Three-day plan](../docs/THREE_DAY_API_PLAN.md) |
| [`atomic_write.py`](atomic_write.py) | Replace a file in one step, so a crash or a reader never sees half of it | Used by the campaign checkpoints |
| [`eval_escape.py`](eval_escape.py) | Safety-evaluation escape: the V-theorems as conditional statements about how a | [Safety capacity](../docs/SAFETY_CAPACITY.md) |
| [`eval_checklist.py`](eval_checklist.py) | Executable release gates for the six conditional evaluation warnings | [Eval checklist](../docs/EVAL_DESIGN_CHECKLIST.md) |
| [`eval_design.py`](eval_design.py) | Concrete evaluation-design rules derived from metric coverage | [Recommendations](../docs/EVAL_DESIGN_RECOMMENDATIONS.md) |

## Other files

| File | Responsibility |
| :--- | :--- |
| [`__init__.py`](__init__.py) | The package's public names, including `analyze_face_selection` |
| [`__main__.py`](__main__.py) | The original lecture demo |
| [`Overview.md`](Overview.md) | The illustrated companion to the categorical note |
| [`Overview.sty`](Overview.sty) | An early Markdown draft of the proofs of Theorems 1–3, under a `.sty` name; the [corrected theorems](../docs/FORMAL_THEOREMS.md) hold the current statements |
| [`adjudication/`](adjudication/README.md) | The public backend and the campaign domains |

---

[← Repository README](../README.md) · [Layout](../README.md#layout) · [All documents](../docs/README.md)
