# Numeric checks

Tests that need numpy, scipy, sympy or mpmath. They run in the `numeric` job of
[`.github/workflows/numeric.yml`](../.github/workflows/numeric.yml), with the versions pinned in
[`requirements.txt`](requirements.txt), and fail the run on any disagreement. The
standard-library suite in [`tests/`](../tests/) is unchanged and does not collect this folder.

To add a note's checks: put its scripts in `experiments/<note>_numeric/`, add a
`test_<note>_numeric.py` here that calls `conftest.numeric_dir("<note>_numeric")`, and add any new
dependency, pinned, to `requirements.txt`. The job runs every file here in parallel
(`pytest -n auto`), so each test should be independent.

| File | Note | What it checks |
| :--- | :--- | :--- |
| [`test_propk_extensions_numeric.py`](test_propk_extensions_numeric.py) | [Proposition K past its edges](../docs/RESEARCH_PROPK_EXTENSIONS.md) | The 3D cover rule, the seeded random cases, the flat and super-critical onsets, exact 3D constants |
| [`test_cover_rule_numeric.py`](test_cover_rule_numeric.py) | [Choosing a cover at a non-simple vertex](../docs/RESEARCH_COVER_RULE.md) | The exact 3D sign test, Theorem S and Lemma F on every piece of six cases, E4 under diag02, K2's certificate, the two counterexamples |
| [`test_cover_rule_open_items_numeric.py`](test_cover_rule_open_items_numeric.py) | [Choosing a cover, §6](../docs/RESEARCH_COVER_RULE.md) | The standard-library polygon sign test against sympy, Theorem S_R on 11 arrangement fans, Theorem E's valley test against exact (N1) on five cones |
| [`test_cover_rule_global_numeric.py`](test_cover_rule_global_numeric.py) | [Choosing a cover, §7](../docs/RESEARCH_COVER_RULE.md) | Proposition G on M1, Theorem E_R on RH1 and RV0 (with RV0's direct maximum), degenerate valleys on DG1, Theorem P's transverse test and exact (N1) on K2, P2 and CE3 |
| [`test_cover_rule_review_numeric.py`](test_cover_rule_review_numeric.py) | [Review of the cover-rule proofs](../docs/REVIEW_COVER_RULE.md) | `global_cut` on PR 70's 38 covers (same verdict, q and B as `piecewise()`), and Lemma R's counterexamples LR1 and LR2 |

Run locally with `python -m pip install -r tests_numeric/requirements.txt` and
`python -m pytest -n auto -p no:cacheprovider tests_numeric`.
