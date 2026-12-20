# Experiments

Saved requests, reproduction scripts, research checks, campaign runners and
their reports. Run everything from the repository root.
[← Repository README](../README.md) · [All documents](../docs/README.md) · [Runbook](../docs/RUNBOOK.md)

## Reproduce the face-selection results

| File | What it does |
| :--- | :--- |
| [`reproduce_principle.py`](reproduce_principle.py) | Runs the runbook's canonical cases through the public backend and keeps the full evidence under `tmp/` |
| [`face_selection_ambient_v20_request.json`](face_selection_ambient_v20_request.json) | V.20: the two canonical geometries, both $\gamma=4/3$ |
| [`face_selection_phase_v17_request.json`](face_selection_phase_v17_request.json) · [`face_selection_qualified_v18_request.json`](face_selection_qualified_v18_request.json) | V.17 phase walls and V.18 qualification walls |
| [`face_selection_binomial_v19_request.json`](face_selection_binomial_v19_request.json) | V.19 positivity witness |
| [`face_selection_discovery_v21_request.json`](face_selection_discovery_v21_request.json) | V.21 finite-family discovery |
| [`curved_reduction_request.json`](curved_reduction_request.json) · [`curved_reduction_certificate.json`](curved_reduction_certificate.json) | V.22 curved reduction and its certificate |
| [`curved_finite_scale_requests.json`](curved_finite_scale_requests.json) | Finite-scale accuracy requests |
| [`probe_backend.py`](probe_backend.py) | Sends one request and shows exactly what came back |
| [`face_selection_end_to_end.py`](face_selection_end_to_end.py) | The law's predictions against direct maximization, layer by layer: presets, localization, ambient axes, leading channels, term classes, phase walls, seeded polygons and phase maps ([described here](../docs/GITCALCULATOR.md#end-to-end-against-direct-maximization)); needs sympy and mpmath |

The [runbook](../docs/RUNBOOK.md#choose-a-result-to-reproduce) gives the command
and the expected answer for each request.

## Research checks

| Script | Note it checks |
| :--- | :--- |
| [`feasible_germ_check.py`](feasible_germ_check.py) | [Feasible-germ law](../docs/RESEARCH_FEASIBLE_GERM_LAW.md) |
| [`activation_contact_check.py`](activation_contact_check.py) | [Activation contact law](../docs/RESEARCH_ACTIVATION_CONTACT_LAW.md) |
| [`note_publication_check.py`](note_publication_check.py) | [Corrected categorical note](../docs/FORMAL_THEOREMS.md) |
| [`appendix_leading_coefficients.py`](appendix_leading_coefficients.py) | Leading gap coefficients of the vertex-threshold series |

The open feasible-germ pull requests (#42, #46–#50) add their scripts here;
list them in this table when they merge.

## Publication control

[`ghmath.py`](ghmath.py) checks Markdown for the ways GitHub renders
mathematics wrongly. CI runs it on every push; see
[Publication control](../README.md#publication-control).

## Reports

Each report is the record of one run, at the evidence level of that run.

| Report | Run | Data |
| :--- | :--- | :--- |
| [Loop closure](LOOP_CLOSURE.md) | [`run_loop_closure.py`](run_loop_closure.py) | [`loop_closure_session.json`](loop_closure_session.json) |
| [Category learning](CATEGORY_LEARNING_PHENOMENOLOGY.md) | [`run_friday_probes.py`](run_friday_probes.py) | [`category_learning_session.json`](category_learning_session.json) |
| [Category tutor](CATEGORY_TUTOR_PHENOMENOLOGY.md) | [`run_category_tutor.py`](run_category_tutor.py) | [`category_tutor_session.json`](category_tutor_session.json) |
| [Interaction search](INTERACTION_SEARCH.md) | [`run_interaction_search.py`](run_interaction_search.py) | [`interaction_search.json`](interaction_search.json) |
| [Base search · V.12–V.13](BASE_SEARCH.md) | [`run_base_search.py`](run_base_search.py) | [`base_search.json`](base_search.json) |
| [Combined law · V.14](COMBINED_LAW.md) | [`run_combined_law.py`](run_combined_law.py) | [`combined_law.json`](combined_law.json) |
| [Safety-evaluation instances](SAFETY_INSTANCES.md) | [`run_safety_instances.py`](run_safety_instances.py) | — |

Reports written into `docs/` are indexed under
[Generated reports](../docs/README.md#generated-reports-and-earlier-probes).

## Campaigns and earlier experiments

Model-driven campaigns need a configured provider; see the
[campaign protocol](../docs/CAMPAIGN.md). The rest use the standard library
and optional plotting.

| Area | Scripts |
| :--- | :--- |
| Verification corpus V.7–V.14 | [`run_verification_campaign.py`](run_verification_campaign.py), [`run_72h_verification.py`](run_72h_verification.py), [`run_candidate_coverage.py`](run_candidate_coverage.py), [`migrate_corpus_schema.py`](migrate_corpus_schema.py) |
| Multi-domain campaigns | [`run_campaign.py`](run_campaign.py), [`run_code_properties.py`](run_code_properties.py), [`run_polyhedra.py`](run_polyhedra.py), [`run_frontier_search.py`](run_frontier_search.py) |
| Coverage and evaluation design | [`run_coverage_correlation.py`](run_coverage_correlation.py), [`run_coverage_proof_audit.py`](run_coverage_proof_audit.py), [`run_distributional_coverage_audit.py`](run_distributional_coverage_audit.py), [`run_eval_checklist.py`](run_eval_checklist.py), [`run_eval_design_recommendations.py`](run_eval_design_recommendations.py) |
| Discovery sweeps and learner sessions | [`run_discoveries.py`](run_discoveries.py), [`run_research_probes.py`](run_research_probes.py), [`run_friday_probes.py`](run_friday_probes.py), [`log_learner_trajectory.py`](log_learner_trajectory.py) |
| May experiments and figures | [`run_all.py`](run_all.py), [`run_experiments.py`](run_experiments.py), [`nonlinear_experiments.py`](nonlinear_experiments.py), [`generate_report.py`](generate_report.py), [`plot_results.py`](plot_results.py), [`plot_nonlinear.py`](plot_nonlinear.py), [`plot_loop_closure.py`](plot_loop_closure.py), [`figures/`](figures/) |

---

[← Repository README](../README.md) · [All documents](../docs/README.md)
