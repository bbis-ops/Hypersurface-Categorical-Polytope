"""The feasible-germ layer: what the germ law answers for one input.

The face-selection theorem reads the response from the faces of the tangent
cone, at the base's own weights. The feasible-germ note
(docs/RESEARCH_FEASIBLE_GERM_LAW.md) asks which local data decide the response
at all, and its Theorem 3 minimizes over *every* weight, not only the base's.
Under its sign conditions (N1) and (N2) that decides the exponent, and decides
zero response when the selected degree is at least 1.

This module runs Theorem 3 on the exact edge-chart polynomials D and R that
the certificate already computes, with the note's own exact implementation,
``experiments/feasible_germ_check.decide`` (standard library, rational
arithmetic). The receipt prints its answer beside the calculator's own where
the verdict is unlicensed or refused, and no verdict uses it; the tape records
the layer beside each calculation, and the conjecture engine can use it as a
feature.

Status of the result, stated with every answer: Theorem 3 is proved in the
note, which has not been independently reviewed. Theorem 3 gives the exponent
only; it gives no constant.

In two variables the layer also runs Proposition A of the same note, with its
exact checker ``experiments/feasible_side_polar_check.evaluate``: the exponent
from the cornered polar set, with no sign conditions, and the constant C in
Δ(s) ~ C s^γ, recorded exactly as a power C^(r−p) in Q(√d) (q_Γ = p/r). That
answer is conditional: Proposition A's proof is a sketch that has not been
independently reviewed, and every entry says so.
"""

from __future__ import annotations

import importlib.util
from fractions import Fraction
from typing import Any, Mapping

from . import exact as X
from .certify import certify
from .provenance import ROOT, blob_id

SCRIPT = ROOT / "experiments" / "feasible_germ_check.py"
SOURCE = "Theorem 3 of docs/RESEARCH_FEASIBLE_GERM_LAW.md (proved there, not independently reviewed)"
POLAR_SCRIPT = ROOT / "experiments" / "feasible_side_polar_check.py"
POLAR_SOURCE = ("Proposition A of docs/RESEARCH_FEASIBLE_GERM_LAW.md: conditional, its proof is a sketch "
                "that has not been independently reviewed")
_module = None
_polar_module = None


def _decide():
    """The note's exact Theorem 3, loaded from its script; None where the script is absent (the web build)."""
    global _module
    if _module is None:
        if not SCRIPT.exists():
            return None
        spec = importlib.util.spec_from_file_location("gitcalculator_feasible_germ_check", SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _module = module
    return _module.decide


def script_blob() -> str | None:
    return blob_id(SCRIPT.read_bytes()) if SCRIPT.exists() else None


def _outside(reason: str) -> dict[str, Any]:
    return {"status": "outside", "reason": reason, "q_all": None, "gamma": None}


def theorem3(model, links: Mapping[str, str]) -> dict[str, Any]:
    """Theorem 3 on the certificate's exact local model."""
    if model is None:
        return _outside("no simple vertex with an edge chart")
    if not model.polynomial or not model.loss or not model.gain:
        return _outside("D or R is not a nonzero polynomial in the edge chart")
    if links.get("H0") != "exact":
        return _outside("v is not shown to be the unique maximizer of F (Hypothesis 0)")
    if model.dimension not in (2, 3):
        return _outside("the exact sign tests are implemented for two and three variables")
    decide = _decide()
    if decide is None:
        return {"status": "unavailable", "reason": "experiments/feasible_germ_check.py is not present",
                "q_all": None, "gamma": None}
    D = {tuple(s): Fraction(c) for s, c in model.loss.items() if c}
    R = {tuple(s): Fraction(c) for s, c in model.gain.items() if c}
    try:
        status, q_all = decide(D, R)
    except AssertionError as error:  # the script's CheckFailed, e.g. a base without a pure power of a coordinate
        return _outside(str(error))
    gamma = 1 / (1 - q_all) if status == "law" else None
    reasons = {
        "law": "(N1) and (N2) hold and q_all < 1: Δ(s) ~ C s^γ with γ = 1/(1 − q_all); Theorem 3 gives no C",
        "zero": "(N1) and (N2) hold and q_all ≥ 1 (or no weight qualifies): Δ(s) = 0 for all small s",
        "unresolved": "(N2) fails: a face part of R with a zero lies below the selected degree",
        "base": "(N1) fails: a face part of D vanishes in the open orthant; q_all only bounds q above",
        "undecided": "a three-variable sign question that the exact test cannot settle",
    }
    return {"status": status, "reason": reasons[status],
            "q_all": X.label(q_all) if q_all is not None else None,
            "gamma": X.label(gamma) if gamma is not None else None}


def _polar():
    """The exact two-variable Proposition A checker (standard library), or None where it is absent."""
    global _polar_module
    if _polar_module is None:
        if not POLAR_SCRIPT.exists():
            return None
        spec = importlib.util.spec_from_file_location("gitcalculator_feasible_side_polar_check", POLAR_SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _polar_module = module
    return _polar_module


def polar_script_blob() -> str | None:
    return blob_id(POLAR_SCRIPT.read_bytes()) if POLAR_SCRIPT.exists() else None


def _num(value) -> dict[str, Any]:
    """An element a + b·√d of Q(√d), exactly and as a decimal."""
    text = str(value.a) if value.b == 0 else f"{value.a} + {value.b}·√{value.d}"
    return {"exact": text, "decimal": f"{float(value.a) + float(value.b) * value.d ** 0.5:.10g}"}


def _polar_outside(reason: str) -> dict[str, Any]:
    return {"status": "outside", "reason": reason, "q_gamma": None, "gamma": None}


def proposition_a(model, links: Mapping[str, str]) -> dict[str, Any]:
    """Proposition A (n = 2): q_Γ from the cornered polar set, and the constant, in exact arithmetic.

    The checker solves edge polynomials by the rational root theorem and the
    quadratic formula only, and says "unsupported" for any other shape. Its
    answer is conditional on Proposition A, whose proof is a sketch."""
    if model is None:
        return _polar_outside("no simple vertex with an edge chart")
    if not model.polynomial or not model.loss or not model.gain:
        return _polar_outside("D or R is not a nonzero polynomial in the edge chart")
    if links.get("H0") != "exact":
        return _polar_outside("v is not shown to be the unique maximizer of F (Hypothesis 0)")
    if model.dimension != 2:
        return _polar_outside("the exact polar procedure is implemented for two variables")
    module = _polar()
    if module is None:
        return {"status": "unavailable", "reason": "experiments/feasible_side_polar_check.py is not present",
                "q_gamma": None, "gamma": None}
    D = {tuple(s): Fraction(c) for s, c in model.loss.items() if c}
    R = {tuple(s): Fraction(c) for s, c in model.gain.items() if c}
    try:
        found = module.evaluate(D, R)
    except module.Unsupported as error:
        return {"status": "unsupported", "reason": f"the exact checker does not implement this input: {error}",
                "q_gamma": None, "gamma": None}
    q = found["q"]
    if q is None:
        return {"status": "zero", "reason": "no half-branch of the cornered polar set has R > 0: Δ(s) = 0 for small s",
                "q_gamma": None, "gamma": None}
    if q >= 1:
        return {"status": "zero", "reason": "q_Γ ≥ 1: Δ(s) = 0 for small s", "q_gamma": X.label(q), "gamma": None}
    p, r = q.numerator, q.denominator
    return {"status": "law", "reason": "q_Γ < 1: Δ(s) ~ C s^γ with γ = 1/(1 − q_Γ) and C from Theorem 2",
            "q_gamma": X.label(q), "gamma": X.label(1 / (1 - q)),
            "B_power": {"power": r} | _num(found["B^r"]), "C_power": {"power": r - p} | _num(found["C^(r-p)"]),
            # Ten significant digits, so the recorded decimal is the same on every platform's libm.
            "C": f"{float(_num(found['C^(r-p)'])['decimal']) ** (1 / (r - p)):.10g}"}


def germ(inputs: Mapping[str, Any], certified: tuple | None = None) -> dict[str, Any]:
    """The germ layer of one input: Theorem 3's verdict and Proposition A's, each with its source."""
    certificate, model = certified if certified is not None else certify(inputs, {})
    links = {l["id"]: l["status"] for l in certificate.get("links", [])}
    return {"theorem3": theorem3(model, links), "source": SOURCE,
            "proposition_a": proposition_a(model, links) | {"source": POLAR_SOURCE}}


def germ_gamma(inputs: Mapping[str, Any], certified: tuple | None = None):
    """γ as a Fraction, the string "none" for zero response, or None where Theorem 3 makes no claim."""
    t3 = germ(inputs, certified)["theorem3"]
    if t3["status"] == "law":
        return X.to_fraction(t3["gamma"])
    if t3["status"] == "zero":
        return "none"
    return None


def polar_gamma(inputs: Mapping[str, Any], certified: tuple | None = None):
    """Proposition A's γ as a Fraction, "none" for zero response, or None where its exact checker makes no claim."""
    pa = germ(inputs, certified)["proposition_a"]
    if pa["status"] == "law":
        return X.to_fraction(pa["gamma"])
    if pa["status"] == "zero":
        return "none"
    return None
