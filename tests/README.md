# Tests

The regression suite, grouped by what each file protects. Run it from the
repository root after `python -m pip install pytest`.
[← Repository README](../README.md) · [Layout](../README.md#layout) · [Run the tests](../README.md#run-the-tests) · [Package index](../categorical_polytope/README.md)

```bash
python -m pytest -q -p no:cacheprovider
```

CI runs every file here on each push ([Continuous checks](../README.md#continuous-checks)).
The runbook gives [focused groups](../docs/RUNBOOK.md#regression-tests) for the
mathematical core.

## The face-selection law

| Test | Protects |
| :--- | :--- |
| [`test_newton_tropical.py`](test_newton_tropical.py) | The [orthant law](../docs/FORMAL_NEWTON_TROPICAL.md) |
| [`test_face_selection.py`](test_face_selection.py) | The [polyhedral theorem](../docs/FORMAL_FACE_SELECTION.md)'s selection code |
| [`test_ambient_face_compiler.py`](test_ambient_face_compiler.py) | [V.20 transport](../docs/FORMAL_AMBIENT_FACE_TRANSPORT.md) |
| [`test_face_selection_phase.py`](test_face_selection_phase.py) | [V.17](../docs/FORMAL_FACE_SELECTION_PHASE_FAN.md) and [V.18](../docs/FORMAL_QUALIFIED_SELECTION_STRATIFICATION.md) |
| [`test_face_selection_discovery.py`](test_face_selection_discovery.py) | [V.21 discovery](../docs/FORMAL_EXPONENT_DISCOVERY_ENGINE.md) |
| [`test_curved_reduction.py`](test_curved_reduction.py) · [`test_curved_reduction_backend.py`](test_curved_reduction_backend.py) | [V.22](../docs/FORMAL_CURVED_REDUCTION.md), directly and through the backend |
| [`test_curved_finite_scale.py`](test_curved_finite_scale.py) | [Finite-scale certificates](../docs/CURVED_FINITE_SCALE.md) |
| [`test_vertex_threshold.py`](test_vertex_threshold.py) | [V.1–V.14](../docs/FORMAL_VERTEX_THRESHOLD.md) |
| [`test_feasible_germ_check.py`](test_feasible_germ_check.py) | The [feasible-germ note](../docs/RESEARCH_FEASIBLE_GERM_LAW.md)'s sign checks |

## The backend and the calculator

| Test | Protects |
| :--- | :--- |
| [`test_face_selection_backend.py`](test_face_selection_backend.py) · [`test_face_selection_portable_asset.py`](test_face_selection_portable_asset.py) · [`test_backend_resolution.py`](test_backend_resolution.py) | The [backend contract](../docs/FACE_SELECTION_BACKEND.md) |
| [`test_scope_verdict_separation.py`](test_scope_verdict_separation.py) | That scope and verdict stay separate fields |
| [`test_polyhedra_domain.py`](test_polyhedra_domain.py) · [`test_polyhedra_predict.py`](test_polyhedra_predict.py) | The [polyhedra domain](../categorical_polytope/adjudication/README.md#the-public-backend-polyhedra) and its predictor |
| [`test_gitcalculator.py`](test_gitcalculator.py) · [`engine_conformance.js`](engine_conformance.js) | The [gitcalculator](../gitcalculator/README.md), Python against the browser engine |
| [`test_criterion_n.py`](test_criterion_n.py) | [Criterion N](../docs/CRITERION_N.md): the false proofs it must not repeat, no exponent beside a proved zero response, the edge reduction in both engines and against a direct maximum, and the search for a curve against a plain one and against the clock |
| [`test_ghmath.py`](test_ghmath.py) · [`ghmath_fixtures/`](ghmath_fixtures/) | The [rendering check](../experiments/ghmath.py) |

## Campaigns, evaluation design and earlier work

| Area | Tests |
| :--- | :--- |
| Adjudication harness | [`test_adjudication_ledger.py`](test_adjudication_ledger.py), [`test_screening.py`](test_screening.py), [`test_campaign_multidomain.py`](test_campaign_multidomain.py), [`test_codeprops_domain.py`](test_codeprops_domain.py), [`test_codeprops_prompts.py`](test_codeprops_prompts.py) |
| Verification corpus | [`test_verification_campaign.py`](test_verification_campaign.py), [`test_72h_verification_dry_run.py`](test_72h_verification_dry_run.py), [`test_candidate_coverage.py`](test_candidate_coverage.py), [`test_migrate_corpus_schema.py`](test_migrate_corpus_schema.py), [`test_api_rate_limit.py`](test_api_rate_limit.py), [`test_atomic_write.py`](test_atomic_write.py) |
| Evaluation design | [`test_eval_escape.py`](test_eval_escape.py), [`test_eval_checklist.py`](test_eval_checklist.py), [`test_eval_design.py`](test_eval_design.py) |
| Discovery and research probes | [`test_discoveries.py`](test_discoveries.py), [`test_formal_proofs.py`](test_formal_proofs.py), [`test_research_probes.py`](test_research_probes.py), [`test_friday_probes.py`](test_friday_probes.py), [`test_friday_extended.py`](test_friday_extended.py), [`test_interaction_search.py`](test_interaction_search.py), [`test_base_search.py`](test_base_search.py) |
| Learner and loop closure | [`test_loop_closure.py`](test_loop_closure.py), [`test_loop_closure_measured.py`](test_loop_closure_measured.py), [`test_confusion_scorer.py`](test_confusion_scorer.py) |
| Categorical lecture and nonlinear examples | [`test_firsts.py`](test_firsts.py), [`test_nonlinear.py`](test_nonlinear.py) |

---

[← Repository README](../README.md) · [Layout](../README.md#layout)
