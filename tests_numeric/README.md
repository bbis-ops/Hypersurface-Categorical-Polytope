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
| [`test_zero_set_q1_numeric.py`](test_zero_set_q1_numeric.py) | [The zero-set step at q = 1](../docs/RESEARCH_ZERO_SET_Q1.md) | The valley rule's exact constants, the literal zero-set rule's failures (V1, V2), the direct maximum against both, W1 in three variables |

Run locally with `python -m pip install -r tests_numeric/requirements.txt` and
`python -m pytest -n auto -p no:cacheprovider tests_numeric`.
