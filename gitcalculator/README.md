# gitcalculator

The face-selection law as a calculator: each answer is computed by the
backend, certified against the theorem in exact arithmetic, attacked by the
counter-arguments, and pinned to the git blob id of every file that produced it.
[← Repository README](../README.md) · [Layout](../README.md#layout) · [Full guide](../docs/GITCALCULATOR.md) · [Web calculator](https://bbis-ops.github.io/Hypersurface-Categorical-Polytope/)

```bash
python -m gitcalculator calc --preset tilted-simplex
```

The receipt opens with `PROVED   Δ(s) = Θ(s^4/3)`. Every command is listed in
the guide's [Quick start](../docs/GITCALCULATOR.md#quick-start).

## Find what you need

| I want to… | Command | Code | Guide |
| :--- | :--- | :--- | :--- |
| Get one certified answer | `calc` | [`receipt.py`](receipt.py) | [Reading a receipt](../docs/GITCALCULATOR.md#reading-a-receipt) |
| See which hypotheses were discharged exactly | `calc` | [`certify.py`](certify.py), [`exact.py`](exact.py) | [The exact certificate](../docs/GITCALCULATOR.md#the-exact-certificate) |
| Check the answer against certified bounds | `calc` | [`measure.py`](measure.py) | [Certified measurement](../docs/GITCALCULATOR.md#certified-measurement) |
| Apply the counter-arguments | `counter` | [`counter.py`](counter.py) | [Counter-arguments](../docs/GITCALCULATOR.md#counter-arguments) |
| Find which exponents a vertex allows, or sweep a family | `design`, `sweep`, `map`, `attack` | [`modes.py`](modes.py) | [Design, Sweep, Map and Attack](../docs/GITCALCULATOR.md#design-sweep-map-and-attack) |
| Replay an input across every commit | `history` | [`history.py`](history.py) | [History](../docs/GITCALCULATOR.md#history-answers-have-commits) |
| Test a candidate law | `conjecture` | [`conjecture.py`](conjecture.py) | [Conjectures](../docs/GITCALCULATOR.md#conjectures), [recorded verdicts](../conjectures/README.md) |
| Record or recheck calculations | `tape` | [`tape.py`](tape.py) | [The tape](../docs/GITCALCULATOR.md#the-tape), [recorded calculations](../calculations/README.md) |
| Answer with the feasible-germ law beside the face law | `tape`, `conjecture` | [`germ.py`](germ.py) | [The germ layer](../docs/GITCALCULATOR.md#the-germ-layer) |
| Write a proof sheet in GitHub Markdown | `calc --markdown` | [`sheet.py`](sheet.py) | [Take it to GitHub](../docs/GITCALCULATOR.md#take-it-to-github) |
| Build or check the web calculator | `site`, `visit`, `serve` | [`site.py`](site.py), [`visit.py`](visit.py), [`web/`](web/) | [The web calculator](../docs/GITCALCULATOR.md#the-web-calculator) |

## The rest of the folder

| File | Responsibility |
| :--- | :--- |
| [`presets.py`](presets.py) | The fourteen canonical calculations, recorded in [`calculations/`](../calculations/README.md) |
| [`provenance.py`](provenance.py) | Git blob ids for every file behind an answer |
| [`__main__.py`](__main__.py) | The command line; `python -m gitcalculator --help` |
| [`web/index.html`](web/index.html), [`web/engine.js`](web/engine.js), [`web/modes.js`](web/modes.js) | The browser calculator and its independent exact JavaScript engine ([two implementations](../docs/GITCALCULATOR.md#two-implementations)) |

---

[← Repository README](../README.md) · [Full guide](../docs/GITCALCULATOR.md)
