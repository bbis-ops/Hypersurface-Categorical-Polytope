# Experiments

Saved requests, reproduction scripts, research checks, campaign runners, their
reports and their data. Run every command from the repository root.
[← Repository README](../README.md) · [Quick start](../README.md#quick-start) · [All documents](../docs/README.md) · [Runbook](../docs/RUNBOOK.md)

| 01 · Reproduce | 02 · Check research | 03 · Read a report | 04 · Run a campaign |
| :--- | :--- | :--- | :--- |
| [Face-selection results](#reproduce-the-face-selection-results) | [Research checks](#research-checks) | [Reports](#reports) | [Campaigns and earlier experiments](#campaigns-and-earlier-experiments) |

## Find what you need

| I want to… | Run | Section |
| :--- | :--- | :--- |
| Reproduce every face-selection result | `python experiments/reproduce_principle.py` | [Reproduce](#reproduce-the-face-selection-results) |
| Send one saved request to the backend | `python -m categorical_polytope.adjudication.polyhedra.backend --input experiments/curved_reduction_request.json --pretty` | [Saved requests](#saved-requests) |
| Rerun the checks behind a research note | `python experiments/feasible_germ_check.py` | [Research checks](#research-checks) |
| Check that the Markdown renders on GitHub | `python experiments/ghmath.py README.md docs categorical_polytope experiments` | [Publication control](#publication-control) |
| Read what an earlier run found | — | [Reports](#reports) |
| Find which script wrote a data file | — | [Data files](#data-files) |
| Run a model-driven campaign | — | [Campaigns](#campaigns-and-earlier-experiments) |

The first four rows use the standard library only. Campaigns need a configured
model provider; see the [campaign protocol](../docs/CAMPAIGN.md).

## Reproduce the face-selection results

```bash
python experiments/reproduce_principle.py
```

[`reproduce_principle.py`](reproduce_principle.py) runs 14 cases through the
public backend and prints `14/14 reproductions passed` when every check
matches. It keeps each request, response and check under
`tmp/principle-reproduction/`. Add `--only transport` (or any case name) to run
one; the [case table](../README.md#reproduce-one-result) says what each should show.

### Saved requests

Each request is one formal result's canonical input. The note states the
result; the runbook section gives the direct command and the expected answer.

| Request | Result | Note | Runbook |
| :--- | :--- | :--- | :--- |
| [`face_selection_ambient_v20_request.json`](face_selection_ambient_v20_request.json) | Two tilted geometries, both $\gamma=4/3$ | [V.20 ambient transport](../docs/FORMAL_AMBIENT_FACE_TRANSPORT.md) | [V.20](../docs/RUNBOOK.md#exact-feasible-chart-transport--v20) |
| [`face_selection_binomial_v19_request.json`](face_selection_binomial_v19_request.json) | A signed binomial with a positive witness, $\gamma=2$ | [V.19 positivity witness](../docs/FORMAL_BINOMIAL_POSITIVITY_WITNESS.md) | [V.19](../docs/RUNBOOK.md#constructive-binomial-positivity--v19) |
| [`face_selection_phase_v17_request.json`](face_selection_phase_v17_request.json) | A degree crossing at $\theta=1/4$ | [V.17 phase fan](../docs/FORMAL_FACE_SELECTION_PHASE_FAN.md) | [V.17–V.18](../docs/RUNBOOK.md#exact-phase-and-qualification-walls--v17v18) |
| [`face_selection_qualified_v18_request.json`](face_selection_qualified_v18_request.json) | A coefficient wall at $\theta=1/3$ | [V.18 qualification](../docs/FORMAL_QUALIFIED_SELECTION_STRATIFICATION.md) | [V.17–V.18](../docs/RUNBOOK.md#exact-phase-and-qualification-walls--v17v18) |
| [`face_selection_discovery_v21_request.json`](face_selection_discovery_v21_request.json) | Six candidates in three exponent classes | [V.21 discovery](../docs/FORMAL_EXPONENT_DISCOVERY_ENGINE.md) | [V.21](../docs/RUNBOOK.md#finite-family-exponent-discovery--v21) |
| [`curved_reduction_request.json`](curved_reduction_request.json) | The audit's signed example, $\gamma=3$ | [V.22 curved reduction](../docs/FORMAL_CURVED_REDUCTION.md) | [V.22](../docs/RUNBOOK.md#curved-channel-resolution-and-cancellation--v22) |
| [`curved_reduction_certificate.json`](curved_reduction_certificate.json) | The exact certificate for that example | [V.22 certification](../docs/FORMAL_CURVED_REDUCTION.md#exact-polyhedral-certification) | [V.22](../docs/RUNBOOK.md#curved-channel-resolution-and-cancellation--v22) |
| [`curved_finite_scale_requests.json`](curved_finite_scale_requests.json) | Accuracy near cancellation at two scales | [Finite-scale certificates](../docs/CURVED_FINITE_SCALE.md) | [Finite scale](../docs/RUNBOOK.md#finite-scale-accuracy-is-a-separate-question) |

Send any of them with
`python -m categorical_polytope.adjudication.polyhedra.backend --input <request> --pretty`.
The [backend contract](../docs/FACE_SELECTION_BACKEND.md#request-contract)
describes every field.

## Research checks

Each script reruns the computations behind one note.

| Script | Note it checks | A passing run ends with |
| :--- | :--- | :--- |
| [`feasible_germ_check.py`](feasible_germ_check.py) | [Feasible-germ law](../docs/RESEARCH_FEASIBLE_GERM_LAW.md) | `All feasible-germ comparisons passed.` |
| [`edge_reduction_check.py`](edge_reduction_check.py) | [Edge reduction](../docs/CRITERION_N.md#edges-that-can-only-lower-the-response) | `All edge-reduction comparisons passed.` |
| [`activation_contact_check.py`](activation_contact_check.py) | [Activation contact law](../docs/RESEARCH_ACTIVATION_CONTACT_LAW.md) | The path coefficients through $s^{19}$ |
| [`note_publication_check.py`](note_publication_check.py) | [Corrected categorical note](../docs/FORMAL_THEOREMS.md) | A JSON summary of the rational examples |
| [`appendix_leading_coefficients.py`](appendix_leading_coefficients.py) | [Vertex-threshold series](../docs/FORMAL_VERTEX_THRESHOLD.md) | A table of leading gap coefficients |
| [`recursive_law.py`](recursive_law.py) | [Recursive law](../docs/RESEARCH_RECURSIVE_LAW.md) | `All recursive-law checks passed.` (tests: [`test_recursive_law.py`](../tests/test_recursive_law.py)) |
| [`recursive_law_numeric/`](recursive_law_numeric/) | Same note: direct maximization and a numeric 4-variable Theorem 3 (numpy, scipy, sympy, mpmath; tests: [`test_recursive_law_numeric.py`](../tests_numeric/test_recursive_law_numeric.py), `numeric` job) | Ratios in [`direct_output.txt`](recursive_law_numeric/direct_output.txt) |
| [`ridge_rule.py`](ridge_rule.py) | [Ridge rule](../docs/RESEARCH_RIDGE_RULE.md) | `All ridge-rule checks passed.` (tests: [`test_ridge_rule.py`](../tests/test_ridge_rule.py)) |
| [`ridge_rule_numeric/`](ridge_rule_numeric/) | Same note: Theorem RR's constant on 19 cases and direct maximization (numpy, scipy, sympy, mpmath; tests: [`test_ridge_rule_numeric.py`](../tests_numeric/test_ridge_rule_numeric.py), `numeric` job) | Pass or fail in CI |

The open feasible-germ pull requests (#42, #46–#50) add their scripts here; list
them in this table when they merge.

## Publication control

[`ghmath.py`](ghmath.py) checks Markdown for the ways GitHub renders
mathematics wrongly. CI runs it on every push; see
[Publication control](../README.md#publication-control) and the runbook's
[rendering limits](../docs/RUNBOOK.md#document-rendering).

## Reports

Each report is the record of one run, at the evidence level of that run.

| Report | What it records | Run | Data |
| :--- | :--- | :--- | :--- |
| [Loop closure](LOOP_CLOSURE.md) | A live probe from the coexponential obstruction to interior search | [`run_loop_closure.py`](run_loop_closure.py) | [`loop_closure_session.json`](loop_closure_session.json) |
| [Category learning](CATEGORY_LEARNING_PHENOMENOLOGY.md) | The mode sequence of a scripted learner | [`run_friday_probes.py`](run_friday_probes.py) | [`category_learning_session.json`](category_learning_session.json) |
| [Category tutor](CATEGORY_TUTOR_PHENOMENOLOGY.md) | A turn-based tutor session | [`run_category_tutor.py`](run_category_tutor.py) | [`category_tutor_session.json`](category_tutor_session.json) |
| [Interaction search](INTERACTION_SEARCH.md) | Interaction terms that break vertex localization | [`run_interaction_search.py`](run_interaction_search.py) | [`interaction_search.json`](interaction_search.json) |
| [Base search · V.12–V.13](BASE_SEARCH.md) | Base objectives under the master exponent law | [`run_base_search.py`](run_base_search.py) | [`base_search.json`](base_search.json) |
| [Combined law · V.14](COMBINED_LAW.md) | Measured against predicted gap exponents | [`run_combined_law.py`](run_combined_law.py) | [`combined_law.json`](combined_law.json) |
| [Safety-evaluation instances](SAFETY_INSTANCES.md) | Screened instances of the six failure modes | [`run_safety_instances.py`](run_safety_instances.py) | Not tracked |

Reports written into `docs/` are indexed under
[Generated reports](../docs/README.md#generated-reports-and-earlier-probes).

## Campaigns and earlier experiments

Model-driven campaigns need a configured provider; see the
[campaign protocol](../docs/CAMPAIGN.md). The rest use the standard library
and optional plotting.

| Area | Scripts | Read about it |
| :--- | :--- | :--- |
| Verification corpus V.7–V.14 | [`run_verification_campaign.py`](run_verification_campaign.py), [`run_72h_verification.py`](run_72h_verification.py), [`run_candidate_coverage.py`](run_candidate_coverage.py), [`migrate_corpus_schema.py`](migrate_corpus_schema.py) | [Verification corpus](../docs/VERIFICATION_CERTIFICATE.md), [three-day plan](../docs/THREE_DAY_API_PLAN.md), [coverage certificate](../docs/CANDIDATE_COVERAGE_CERTIFICATE.md) |
| Multi-domain campaigns | [`run_campaign.py`](run_campaign.py), [`run_code_properties.py`](run_code_properties.py), [`run_polyhedra.py`](run_polyhedra.py), [`run_frontier_search.py`](run_frontier_search.py); [`probe_backend.py`](probe_backend.py) sends one request to a model provider when a campaign stalls | [Campaign protocol](../docs/CAMPAIGN.md), [code properties](../docs/CODE_PROPERTIES.md), [polyhedra domain](../docs/POLYHEDRA.md) |
| Coverage and evaluation design | [`run_coverage_correlation.py`](run_coverage_correlation.py), [`run_coverage_proof_audit.py`](run_coverage_proof_audit.py), [`run_distributional_coverage_audit.py`](run_distributional_coverage_audit.py), [`run_eval_checklist.py`](run_eval_checklist.py), [`run_eval_design_recommendations.py`](run_eval_design_recommendations.py) | [Evaluation design notes](../docs/README.md#applications-to-evaluation-design) |
| Discovery sweeps and learner sessions | [`run_discoveries.py`](run_discoveries.py), [`run_research_probes.py`](run_research_probes.py), [`run_friday_probes.py`](run_friday_probes.py), [`log_learner_trajectory.py`](log_learner_trajectory.py) | [Generated reports](../docs/README.md#generated-reports-and-earlier-probes), [research directions](../docs/RESEARCH_DIRECTIONS.md) |
| May experiments and figures | [`run_all.py`](run_all.py), [`run_experiments.py`](run_experiments.py), [`nonlinear_experiments.py`](nonlinear_experiments.py), [`generate_report.py`](generate_report.py), [`plot_results.py`](plot_results.py), [`plot_nonlinear.py`](plot_nonlinear.py), [`plot_loop_closure.py`](plot_loop_closure.py) | [Experiment report](../docs/EXPERIMENT_REPORT.md), [historical route](../docs/RUNBOOK.md#historical-demos-and-paper-materials) |

## Data files

The remaining files are outputs of the runs above. Each row names the script
that writes the file and the note that reads it.

| File | Written by | Read in |
| :--- | :--- | :--- |
| [`results.json`](results.json) | [`run_experiments.py`](run_experiments.py) | [Experiment report](../docs/EXPERIMENT_REPORT.md) |
| [`nonlinear_results.json`](nonlinear_results.json) | [`nonlinear_experiments.py`](nonlinear_experiments.py) | [Experiment report](../docs/EXPERIMENT_REPORT.md) |
| [`figures/gap_vs_epsilon.png`](figures/gap_vs_epsilon.png) · [`figures/nonlinear_face_bowl.png`](figures/nonlinear_face_bowl.png) | [`plot_results.py`](plot_results.py) · [`plot_nonlinear.py`](plot_nonlinear.py) | [Experiment report](../docs/EXPERIMENT_REPORT.md) |
| [`figures/loop_closure_timeline.png`](figures/loop_closure_timeline.png) | [`plot_loop_closure.py`](plot_loop_closure.py) | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`discoveries.json`](discoveries.json) | [`run_discoveries.py`](run_discoveries.py) | [Discoveries](../docs/DISCOVERIES.md), [formal discoveries](../docs/FORMAL_DISCOVERIES.md) |
| [`research_discoveries.json`](research_discoveries.json) | [`run_research_probes.py`](run_research_probes.py) | [Research discoveries](../docs/RESEARCH_DISCOVERIES.md) |
| [`friday_discoveries.json`](friday_discoveries.json) | [`run_friday_probes.py`](run_friday_probes.py) | [Friday–Saturday discoveries](../docs/FRIDAY_DISCOVERIES.md) |
| [`sample_learner_log.json`](sample_learner_log.json) | [`log_learner_trajectory.py`](log_learner_trajectory.py) | [Research directions](../docs/RESEARCH_DIRECTIONS.md) |
| [`frontier_search.json`](frontier_search.json) | [`run_frontier_search.py`](run_frontier_search.py) | [Campaign protocol](../docs/CAMPAIGN.md) |
| [`polyhedra.json`](polyhedra.json) | [`run_polyhedra.py`](run_polyhedra.py) | [Polyhedra domain](../docs/POLYHEDRA.md) |
| [`code_properties.json`](code_properties.json) | [`run_code_properties.py`](run_code_properties.py) | [Code properties](../docs/CODE_PROPERTIES.md) |
| [`verification_campaign.json`](verification_campaign.json) · [`verification_counterexamples.json`](verification_counterexamples.json) · [`verification_guard_failures.json`](verification_guard_failures.json) | [`run_verification_campaign.py`](run_verification_campaign.py) | [Verification corpus](../docs/VERIFICATION_CERTIFICATE.md) |
| [`verification_72h_state.json`](verification_72h_state.json) · [`verification_72h_heartbeat.json`](verification_72h_heartbeat.json) · [`verification_api_rate_state.json`](verification_api_rate_state.json) · [`verification_api_raw.jsonl`](verification_api_raw.jsonl) | [`run_72h_verification.py`](run_72h_verification.py) | [Three-day plan](../docs/THREE_DAY_API_PLAN.md) |
| [`candidate_coverage_certificate.json`](candidate_coverage_certificate.json) | [`run_candidate_coverage.py`](run_candidate_coverage.py) | [Coverage certificate](../docs/CANDIDATE_COVERAGE_CERTIFICATE.md) |
| [`coverage_correlation.json`](coverage_correlation.json) | [`run_coverage_correlation.py`](run_coverage_correlation.py) | [Coverage correlation](../docs/COVERAGE_CORRELATION.md) |
| [`coverage_proof_audit.json`](coverage_proof_audit.json) | [`run_coverage_proof_audit.py`](run_coverage_proof_audit.py) | [Coverage proof audit](../docs/COVERAGE_PROOF_AUDIT.md) |
| [`distributional_coverage_audit.json`](distributional_coverage_audit.json) | [`run_distributional_coverage_audit.py`](run_distributional_coverage_audit.py) | [Distributional audit](../docs/DISTRIBUTIONAL_COVERAGE_AUDIT.md) |
| [`eval_checklist_example.json`](eval_checklist_example.json) · [`eval_checklist_report.json`](eval_checklist_report.json) | Input and output of [`run_eval_checklist.py`](run_eval_checklist.py) | [Eval checklist](../docs/EVAL_DESIGN_CHECKLIST.md) |
| [`eval_design_recommendations.json`](eval_design_recommendations.json) | [`run_eval_design_recommendations.py`](run_eval_design_recommendations.py) | [Recommendations](../docs/EVAL_DESIGN_RECOMMENDATIONS.md) |

The session and search files behind each report are listed with the
[report](#reports).

---

[← Repository README](../README.md) · [Quick start](../README.md#quick-start) · [All documents](../docs/README.md)
