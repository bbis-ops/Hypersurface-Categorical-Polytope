# Fisher factorization and the germ law: checks

The checks behind [the bridge note](../../docs/RESEARCH_FISHER_GERM_BRIDGE.md). Run each from the
repository root. They need numpy; `calc_examples.py`, `algebra_checks.py` and `cone_site.py` also
call the calculator (`python -m gitcalculator calc --json --budget quick`).
[← Experiments](../README.md) · [All documents](../../docs/README.md)

| Script | Note section | What it compares |
| :--- | :--- | :--- |
| [`exact_quadratic.py`](exact_quadratic.py) | §2, §4, §5.1 | Legacy gaps against the closed forms (Fractions) and numpy; Φ and ε under rescaling and a moved origin |
| [`germ_proposition.py`](germ_proposition.py) | §2.1 | Proposition FG: localization, same germ with different far data, one pass, the in-block counterexample |
| [`calc_examples.py`](calc_examples.py) | §3, §4 | Calculator per orthant piece, glued by max, against direct maximization on the original box |
| [`algebra_checks.py`](algebra_checks.py) | §5.2, §5.3 | The law under units, added terms, sums, products, gluing and separable products |
| [`cone_site.py`](cone_site.py) | §7 | A sketch of the exact cone site: max gluing, products, distributivity |
