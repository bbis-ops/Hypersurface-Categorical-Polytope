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
| [`test_recursive_law_numeric.py`](test_recursive_law_numeric.py) | [Recursive law](../docs/RESEARCH_RECURSIVE_LAW.md) | Direct maximization against the chart law on 22 cases, the numeric 4-variable Theorem 3 and Proposition K on P4a and P4b |
| [`test_ridge_rule_numeric.py`](test_ridge_rule_numeric.py) | [Ridge rule](../docs/RESEARCH_RIDGE_RULE.md) | Theorem RR's constant on 19 cases, direct maximization of C1 to C4 at the theorem's rate |

Run locally with `python -m pip install -r tests_numeric/requirements.txt` and
`python -m pytest -n auto -p no:cacheprovider tests_numeric`.
