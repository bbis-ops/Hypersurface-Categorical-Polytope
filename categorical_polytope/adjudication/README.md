# adjudication

The public face-selection backend, and the harness that adjudicates
model-generated candidates in three domains. Every candidate is untrusted data;
local code decides each one.
[← Package index](../README.md) · [Repository README](../../README.md) · [Backend contract](../../docs/FACE_SELECTION_BACKEND.md) · [Campaign protocol](../../docs/CAMPAIGN.md)

## Find what you need

| I want to… | Go to |
| :--- | :--- |
| Call the face-selection law as a library or JSON process | [`polyhedra/backend.py`](polyhedra/backend.py); [backend contract](../../docs/FACE_SELECTION_BACKEND.md) |
| Run the law forwards or backwards on one polyhedron | [`polyhedra/predict.py`](polyhedra/predict.py); `python -m categorical_polytope.adjudication.polyhedra` |
| Understand the V.22 curved boundary | [`polyhedra/curved.py`](polyhedra/curved.py); [V.22](../../docs/FORMAL_CURVED_REDUCTION.md) |
| See how a campaign stores and judges candidates | [The harness](#the-harness) below; [campaign protocol](../../docs/CAMPAIGN.md) |

## The public backend: `polyhedra/`

Domain three, the exponent laws on a general polyhedron, holds the backend.

| File | Responsibility | Read about it |
| :--- | :--- | :--- |
| [`backend.py`](polyhedra/backend.py) | The production boundary: requests in, licensed or refused answers out | [Backend contract](../../docs/FACE_SELECTION_BACKEND.md) |
| [`predict.py`](polyhedra/predict.py) | The face-selection law run forwards, and run backwards | [Forward and inverse](../../docs/FACE_SELECTION_BACKEND.md#forward-and-inverse-power) |
| [`curved.py`](polyhedra/curved.py) | The exact two-dimensional boundary for quadratic elimination | [V.22](../../docs/FORMAL_CURVED_REDUCTION.md) |
| [`geometry.py`](polyhedra/geometry.py) | $Ax\le b$, vertices and edge directions | [Setup](../../docs/FORMAL_FACE_SELECTION.md#1-setup) |
| [`laws.py`](polyhedra/laws.py) | The V-style exponent laws restated on a general polyhedron | [Polyhedra domain](../../docs/POLYHEDRA.md) |
| [`screening.py`](polyhedra/screening.py) | The law's own three layers as a screen for candidates | [Three-layer principle](../../README.md#the-three-layer-selection-principle) |
| [`domain.py`](polyhedra/domain.py), [`prompts.py`](polyhedra/prompts.py), [`seeds.py`](polyhedra/seeds.py) | The campaign domain, its prompts and untrusted-reply parser, and hand-written seeds | [Polyhedra domain](../../docs/POLYHEDRA.md) |
| [`__main__.py`](polyhedra/__main__.py) | The forward predictor on the command line | — |

## The harness

| File | Responsibility |
| :--- | :--- |
| [`ledger.py`](ledger.py) | A tamper-evident store for adjudicated proposals |
| [`domain.py`](domain.py) | The seam between the ledger and whatever is being adjudicated |
| [`registry.py`](registry.py) | The domains a campaign can run |
| [`screening.py`](screening.py) | What a candidate would be evidence for, decided before spending on it |
| [`status.py`](status.py) | The five-status adjudication vocabulary |

## The other two domains

| Domain | Files | Read about it |
| :--- | :--- | :--- |
| One: the V.7–V.14 vertex-localization laws on a box | [`polytope.py`](polytope.py) | [Verification corpus](../../docs/VERIFICATION_CERTIFICATE.md) |
| Two: property violations in generated code | [`codeprops/`](codeprops/): [`domain.py`](codeprops/domain.py), [`targets.py`](codeprops/targets.py), [`sandbox.py`](codeprops/sandbox.py), [`_worker.py`](codeprops/_worker.py), [`prompts.py`](codeprops/prompts.py), [`seeds.py`](codeprops/seeds.py) | [Code properties](../../docs/CODE_PROPERTIES.md) |

---

[← Package index](../README.md) · [Repository README](../../README.md)
