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
| [`test_constant_families_numeric.py`](test_constant_families_numeric.py) | [Constant families of Proposition K](../docs/RESEARCH_CONSTANT_FAMILIES.md) | Gröbner eliminations for E1, E2 and Theorem S's face pairs, the transition resultants, Theorem S by scipy maximization, the crossover curve Ψ |
| [`test_negative_d_numeric.py`](test_negative_d_numeric.py) | [Negative coefficients in D](../docs/RESEARCH_NEGATIVE_D.md) | Direct maximization against the proved constants (A6, B0, B1, V1 to V5, V7), B0's failed restriction, the D-ridge and valley-ridge conditions on 17 cases, the valley onset formula |

Run locally with `python -m pip install -r tests_numeric/requirements.txt` and
`python -m pytest -n auto -p no:cacheprovider tests_numeric`.
