"""One calculation, end to end: compute, certify, attack, measure, pin.

A receipt lays every step of the theorem out in four columns:

    theorem clause | what the backend computed | the exact certificate | the counter-arguments

and ends with a verdict, certified measurements, and git provenance. Its id is
a content address over the input, the code identity, and the discrete outcome,
so the same calculation on the same code always prints the same id.
"""

from __future__ import annotations

import hashlib
import json
import re
import textwrap
import time
from fractions import Fraction
from typing import Any, Mapping

from categorical_polytope.adjudication.polyhedra.backend import FaceSelectionBackend
from categorical_polytope.curved_reduction import ReductionNotApplicable, reduce_quadratic_channel

from . import exact as X
from .certify import certify
from .germ import SOURCE as GERM_SOURCE, theorem3
from .propk import SOURCE as PROPK_SOURCE
from .counter import REGISTRY, Context, ambient_axes_prediction, assess
from .measure import measure
from .provenance import provenance

SCHEMA = "gitcalculator.receipt.v1"
INPUT_KEYS = ("system", "base", "perturbation", "observed_exponent", "observation_tolerance")
STEP_CHALLENGES = {
    "standing": (), "vertex": ("non-simple",), "transport": ("ambient-axes",),
    "H0": ("isolation-probe",), "H1": (), "H2": ("homogeneity-probe", "loss-absorption"), "H3": (),
    "faces": ("interior-zero", "critical-layer", "tied-coefficient"),
    "H5": ("signed-channel", "signed-sharp"),
    "selection": ("empty-not-zero", "active-set", "finite-scale", "inverse-tolerance"),
    "absorption": ("loss-absorption",),
    "reduction": (),
    "newton": (),
}
VERDICTS = {
    "proved": "Every hypothesis of the theorem is discharged in exact arithmetic.",
    "proved-v22": "The curved-reduction theorem V.22 applies, with exact checks.",
    "licensed": "The backend licenses the answer, but some hypotheses rest on numerical probes.",
    "unlicensed": "An exponent was computed, but a hypothesis fails or is unresolved.",
    "refused": "The input lies outside the law as stated.",
    "contradicted": "Certified lower bounds contradict a licensed exponent: a candidate counterexample.",
}
ABSORBED = "Zero response is proved exactly: the loss absorbs every positive term of the gain (Lemma A)."
NEWTON = ("Proved by Criterion N: weighted AM-GM covers every positive term of −D + sR, and one monomial curve "
          "reaches the same exponent, all checked exactly.")
REDUCED = "Edges that can only lower the response were dropped first (the edge reduction). "


OPEN_VERDICTS = {"licensed", "unlicensed", "refused"}


def prop_k_beside(germ_law: Mapping[str, Any], coefficient: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """Proposition K's constant, beside the answer and never in it, wherever the answer has no exact one.

    It is printed for any verdict, a proved one included, since the calculator's own theorems give the
    exponent and leave the constant to a measurement or to nothing (Criterion N, the 3D face law)."""
    found = germ_law.get("constant") if germ_law.get("status") == "law" else None
    if not found or found["status"] == "failed" or (coefficient and "exact" in coefficient):
        return None
    return {"gamma": germ_law["gamma"], "C": found["C"], "C_power": found["C_power"], "value": found["value"],
            "precision": found["precision"], "weights": found["weights"], "pairs": found["pairs"], "source": PROPK_SOURCE}


def absorbed(certificate: Mapping[str, Any]) -> bool:
    return any(l["id"] == "absorption" and l["status"] == "exact" for l in certificate.get("links", []))


def _meaning(verdict: str, certificate: Mapping[str, Any]) -> str:
    if verdict == "proved" and absorbed(certificate):
        return ABSORBED
    text = NEWTON if verdict == "proved" and certificate.get("basis") == "Criterion N" else VERDICTS[verdict]
    reduced = verdict in {"proved", "proved-v22"} and any(l["id"] == "reduction" for l in certificate.get("links", []))
    return REDUCED + text if reduced else text


_BACKEND: FaceSelectionBackend | None = None


def backend() -> FaceSelectionBackend:
    global _BACKEND
    if _BACKEND is None:
        _BACKEND = FaceSelectionBackend()
    return _BACKEND


def normalize(request: Mapping[str, Any]) -> dict[str, Any]:
    data = dict(request)
    if "perturbation" not in data and "pert" in data:
        data["perturbation"] = data["pert"]
    return {k: data[k] for k in INPUT_KEYS if data.get(k) is not None}


def _blocker_kind(text: str) -> str:
    return text.split(" on face")[0].split(":")[0].strip()


def _curved_on_kept_edges(kept) -> dict[str, Any] | None:
    """V.22 on the face that the edge reduction left, when it has two edges and V.22 applies there."""
    if kept is None or kept.dimension != 2:
        return None
    try:
        reduction = reduce_quadratic_channel(kept.loss, kept.gain, axes=kept.axes)
    except ReductionNotApplicable:
        return None
    return {
        "status": "licensed",
        "gamma": str(reduction.exponent),
        "coefficient": reduction.leading_coefficient()["exact"],
        "effective_weight": str(reduction.effective_weight),
        "eliminated_axis": reduction.eliminated_axis,
        "identity": reduction.to_dict()["identity"],
        "proof_basis": "edge reduction to two edges, then quadratic elimination on them",
    }


def _curved(request: Mapping[str, Any], model) -> dict[str, Any] | None:
    if model is None or not model.polynomial:
        return None
    if model.dimension != 2:
        return _curved_on_kept_edges(model.kept)
    response = backend().handle({"operation": "curved_reduction",
                                 **{k: request[k] for k in ("system", "base", "perturbation")}})
    if response.get("status") != "licensed":
        return {"status": response.get("status"), "blockers": (response.get("scope") or {}).get("blockers", [])}
    scaling, reduction = response["scaling"], response.get("reduction") or {}
    return {
        "status": "licensed",
        "gamma": scaling["response_exponent_exact"],
        "coefficient": scaling["leading_coefficient"]["exact"],
        "effective_weight": scaling["effective_weight_exact"],
        "eliminated_axis": reduction.get("eliminated_axis"),
        "identity": reduction.get("identity"),
        "proof_basis": (response.get("scope") or {}).get("proof_basis"),
    }


def _constant(exact: str) -> Fraction | float | None:
    """V.22's constant as a number: "1/432", or "(3/28) * (1/7)**(4/3)" when it is irrational."""
    if "**" not in exact:
        return Fraction(exact)
    try:
        prefactor, base, power = (float(Fraction(part)) for part in re.findall(r"\(([^()]+)\)", exact))
        return prefactor * base ** power
    except OverflowError:  # beyond a float: the measurement does without the constant
        return None


def _predictions(response, certificate, alternatives) -> list[dict[str, Any]]:
    predictions = []
    universality = response.get("universality_class") or {}
    backend_gamma = universality.get("response_exponent_label")
    if response.get("answered") and backend_gamma:
        coefficient = (response.get("scaling") or {}).get("leading_coefficient") or {}
        predictions.append({"id": "backend", "label": f"face selector ({response.get('status')})",
                            "gamma": Fraction(backend_gamma),
                            "coefficient": coefficient.get("value") if coefficient.get("settled") else None})
    if certificate.get("gamma") and certificate["gamma"] != backend_gamma:
        label = ("Newton polygon, Criterion N" if certificate.get("basis") == "Criterion N"
                 else f"exact face data ({certificate['status']})")
        predictions.append({"id": "exact-faces", "label": label,
                            "gamma": Fraction(certificate["gamma"])})
    curved = alternatives.get("curved_reduction") or {}
    if curved.get("status") == "licensed":
        predictions.append({"id": "curved", "label": "V.22 curved reduction", "gamma": Fraction(curved["gamma"]),
                            "coefficient": _constant(curved["coefficient"])})
    naive = alternatives.get("ambient_axes") or {}
    feasible = certificate.get("gamma") or backend_gamma
    if naive.get("gamma") and naive["gamma"] != feasible:
        predictions.append({"id": "ambient-axes", "label": "ambient-axis counterfactual",
                            "gamma": Fraction(naive["gamma"])})
    return predictions


def _backend_column(key: str, response: Mapping[str, Any]) -> str:
    scope = response.get("scope") or {}
    hyp = scope.get("hypotheses") or {}
    loc = response.get("localization") or {}
    sel = response.get("selection") or {}
    ref = response.get("exact_refinement") or {}
    if key == "standing":
        return f"localization {loc.get('status', '—')}" + (f"; refusal: {scope['refusal']}" if scope.get("refusal") else "")
    if key == "vertex":
        cons = loc.get("constraints") or {}
        return (f"vertex {loc.get('vertex')}, binding {cons.get('binding')}, released {cons.get('released')}, "
                f"simple_vertex={hyp.get('simple_vertex')}")
    if key == "transport":
        ah = response.get("ambient_hierarchy") or {}
        return f"{ah.get('chart_source', 'no exact chart')}; {ah.get('arithmetic', ah.get('status', '—'))}"
    if key == "H0":
        return f"isolation probe: isolated_maximizer={hyp.get('isolated_maximizer')}, margin {hyp.get('isolation_margin')}"
    if key in ("H1", "H2"):
        return (f"edge orders {hyp.get('edge_orders')}, base_homogeneity {hyp.get('base_homogeneity')}, "
                f"weighted_principal_part={hyp.get('weighted_principal_part')}")
    if key == "H3":
        pa = response.get("perturbation_analysis") or {}
        return f"{pa.get('term_count', '—')} top-level term(s), {pa.get('status', '—')}"
    if key == "faces":
        faces = sel.get("faces") or []
        return "; ".join(f"{f.get('edges')}: {f.get('relevance')}" + (f" q={f['degree']:.6g}" if f.get("degree") else "")
                         for f in faces) or "—"
    if key == "H5":
        return (f"selection_complete={ref.get('selection_complete')}, unresolved faces {ref.get('unresolved_faces', [])}")
    universality = response.get("universality_class") or {}
    return (f"status {response.get('status')}, class {universality.get('id', '—')}"
            + (f"; blockers: {', '.join(map(_blocker_kind, scope['blockers']))}" if scope.get("blockers") else ""))


def _verdict(response, certificate, alternatives, measurement) -> tuple[str, str]:
    contradicted = {v["id"] for v in measurement.get("verdicts", []) if v.get("verdict") == "contradicted"}
    status, cert = response.get("status"), certificate.get("status")
    curved = alternatives.get("curved_reduction") or {}
    if (status == "licensed" and "backend" in contradicted) or (cert == "theorem" and "exact-faces" in contradicted):
        return "contradicted", "Certified lower bounds outgrow the licensed exponent; please report this input."
    if cert in {"theorem", "zero_response"}:
        return "proved", certificate["conclusion"]
    if curved.get("status") == "licensed" and "curved" not in contradicted:
        return "proved-v22", f"Δ(s) ~ {curved['coefficient']}·s^{curved['gamma']}"
    gamma = (response.get("universality_class") or {}).get("response_exponent_label")
    if status == "licensed":
        return "licensed", f"Δ(s) = Θ(s^{gamma})"
    if status == "unlicensed":
        return "unlicensed", f"candidate Δ(s) = Θ(s^{gamma}), not licensed"
    if certificate.get("gamma"):
        return "refused", f"refused; the exact face data suggest γ = {certificate['gamma']} without a license"
    return "refused", "no exponent"


def signature(receipt: Mapping[str, Any]) -> dict[str, Any]:
    """The discrete outcome: what the tape records and history compares."""
    answer = receipt["answer"]
    return {
        "verdict": answer["verdict"], "gamma": answer["gamma"], "q_star": answer["q_star"],
        "backend": receipt["backend"]["signature"],
        "certificate": {"status": receipt["certificate"]["status"],
                        "links": {l["id"]: l["status"] for l in receipt["certificate"]["links"]}},
        "curved": receipt["alternatives"].get("curved_reduction"),
        "ambient_gamma": (receipt["alternatives"].get("ambient_axes") or {}).get("gamma"),
        "measurement": {v["id"]: v.get("verdict") for v in receipt["measurement"].get("verdicts", [])},
        "counter": {c["id"]: c["effect"] for c in receipt["counterarguments"]},
    }


def backend_signature(response: Mapping[str, Any]) -> dict[str, Any]:
    universality = response.get("universality_class") or {}
    scope = response.get("scope") or {}
    return {
        "status": response.get("status"), "licensed": response.get("licensed"),
        "gamma": universality.get("response_exponent_label"), "q_star": universality.get("weighted_degree_label"),
        "blockers": sorted({_blocker_kind(b) for b in scope.get("blockers") or []}),
        "refusal": scope.get("refusal"),
    }


def calculate(request: Mapping[str, Any], *, budget: str = "standard", include_backend: bool = False) -> dict[str, Any]:
    """Run one complete gitcalculator calculation and return its receipt."""
    timings: dict[str, float] = {}
    clock = time.perf_counter()
    inputs = normalize(request)
    response = backend().handle(dict(inputs, request_id=request.get("request_id")))
    timings["backend"] = time.perf_counter() - clock

    clock = time.perf_counter()
    certificate, model = certify(inputs, response)
    timings["certificate"] = time.perf_counter() - clock

    clock = time.perf_counter()
    alternatives: dict[str, Any] = {}
    curved = _curved(inputs, model)
    if curved:
        alternatives["curved_reduction"] = curved
    naive = ambient_axes_prediction(model)
    if naive:
        alternatives["ambient_axes"] = naive
    timings["alternatives"] = time.perf_counter() - clock

    clock = time.perf_counter()
    germ_law = theorem3(model, {l["id"]: l["status"] for l in certificate.get("links", [])})
    timings["germ"] = time.perf_counter() - clock

    clock = time.perf_counter()
    predictions = _predictions(response, certificate, alternatives)
    measurement = measure(model, predictions, budget=budget)
    measurement["predictions"] = [{"id": p["id"], "label": p["label"], "gamma": X.label(p["gamma"])} for p in predictions]
    timings["measurement"] = time.perf_counter() - clock

    verdict, headline = _verdict(response, certificate, alternatives, measurement)
    counter = assess(Context(inputs, response, certificate, model, measurement, alternatives, verdict))
    # A license that a counter-argument blocks is not a license: the backend's probe is contradicted by an
    # exact check (for example H2 fails exactly while the backend licensed from a homogeneity probe), so the
    # exponent stays a candidate. Without this the curved valley D = (c0 - c1^2)^2 + c1^6, R = c1 was licensed
    # as Θ(s^4/3) although c0 = c1^2 gives Δ(s) ≥ (5/6)·6^(-1/5)·s^(6/5).
    blocking = [c["id"] for c in counter if c["effect"] == "blocks"]
    if verdict == "licensed" and blocking:
        verdict = "unlicensed"
        gamma_label = (response.get("universality_class") or {}).get("response_exponent_label")
        headline = (f"candidate Δ(s) = Θ(s^{gamma_label}), not licensed: "
                    f"{', '.join(blocking)} blocks the backend's license")
        counter = assess(Context(inputs, response, certificate, model, measurement, alternatives, verdict))
    # A license whose q* the exact face data contradict is not a license either. The backend reads q* from
    # numerically measured edge orders, so a critical layer at q = 1 can come out as 0.99998 and the receipt
    # licensed Θ(s^51173) for D = (c0 - c1 + c0^2)^2 + c0^6 + 2 c0 c1, R = 2 c0 c1, where Δ(s) = 0 for s <= 1.
    agreement = certificate.get("agreement") or {}
    disowned = verdict == "licensed" and agreement.get("q_star") is False
    if disowned:
        verdict = "unlicensed"
        exact_q = agreement.get("exact_q_star")
        found = (f"the exact face data select q* = {exact_q}" if exact_q is not None
                 else "the exact face data select no face below q = 1")
        try:
            backend_q = format(float(Fraction(str(agreement.get("backend_q_star")))), ".8g")
        except (ValueError, ZeroDivisionError):
            backend_q = agreement.get("backend_q_star")
        headline = (f"not licensed: the backend's q* = {backend_q} comes from measured "
                    f"edge orders, and {found}")
        counter = assess(Context(inputs, response, certificate, model, measurement, alternatives, verdict))
    effects = {c["id"]: c for c in counter}

    universality = response.get("universality_class") or {}
    curved_ok = (alternatives.get("curved_reduction") or {}).get("status") == "licensed"
    if certificate.get("status") == "theorem":
        gamma, q_star = certificate["gamma"], certificate["q_star"]
    elif certificate.get("status") == "zero_response":
        gamma, q_star = None, None  # Δ(s) = 0: no exponent, whatever the face data would have licensed
    elif verdict == "proved-v22" and curved_ok:
        gamma, q_star = alternatives["curved_reduction"]["gamma"], None
    elif disowned:  # only the exact face data's exponent, if any, stands as a candidate
        gamma, q_star = certificate.get("gamma"), certificate.get("q_star")
    else:
        gamma = universality.get("response_exponent_label") or certificate.get("gamma")
        q_star = universality.get("weighted_degree_label") or certificate.get("q_star")
    # Theorem 3 of the feasible-germ note, beside the answer and never in it: the note has not been
    # independently reviewed, so no verdict, exponent or headline rests on it. It is shown where no exact
    # theorem of the calculator decides the input, a licensed verdict included, since that rests on probes.
    beside = None
    if verdict in OPEN_VERDICTS and germ_law["status"] in {"law", "zero"}:
        beside = {"status": germ_law["status"], "gamma": germ_law["gamma"], "q_all": germ_law["q_all"],
                  "source": GERM_SOURCE}
    coefficient = None
    if curved_ok and verdict == "proved-v22":
        coefficient = {"exact": alternatives["curved_reduction"]["coefficient"], "source": "V.22 exact"}
    elif ((response.get("scaling") or {}).get("leading_coefficient") or {}).get("settled"):
        coefficient = {"value": response["scaling"]["leading_coefficient"]["value"], "source": "backend, measured"}
    propk = prop_k_beside(germ_law, coefficient)

    steps = []
    order = list(STEP_CHALLENGES)
    for link in sorted(certificate.get("links", []), key=lambda l: order.index(l["id"])):
        steps.append({
            "id": link["id"], "clause": link["clause"], "statement": link["statement"], "doc": link["doc"],
            "backend": _backend_column(link["id"], response),
            "certificate": {k: link[k] for k in ("status", "method", "detail")},
            "challenges": [{"id": cid, "effect": effects[cid]["effect"]} for cid in STEP_CHALLENGES.get(link["id"], ())],
        })

    receipt: dict[str, Any] = {
        "schema": SCHEMA,
        "input": inputs,
        "answer": {
            "verdict": verdict, "meaning": _meaning(verdict, certificate), "headline": headline,
            "gamma": gamma, "q_star": q_star, "coefficient": coefficient, "theorem3": beside, "prop_k": propk,
            "backend_status": response.get("status"), "certificate_status": certificate.get("status"),
        },
        "steps": steps,
        "certificate": {k: v for k, v in certificate.items() if k != "links"} | {"links": certificate.get("links", [])},
        "alternatives": alternatives,
        "measurement": measurement,
        "counterarguments": counter,
        "backend": {
            "signature": backend_signature(response),
            "asset_version": response.get("asset_version"),
            "universality_class": universality.get("id"),
            "blockers": (response.get("scope") or {}).get("blockers", []),
            "refusal": (response.get("scope") or {}).get("refusal"),
        },
    }
    if include_backend:
        receipt["backend"]["response"] = response
    documents = {s["doc"] for s in steps} | {src for c in counter for src in c["sources"]}
    receipt["provenance"] = provenance(sorted(documents))
    receipt["timings"] = {k: round(v, 3) for k, v in timings.items()}
    receipt["signature"] = signature(receipt)
    address = json.dumps({"schema": SCHEMA, "input": inputs, "code": receipt["provenance"]["code_id"],
                          "calculator": receipt["provenance"]["calculator_id"], "signature": receipt["signature"]},
                         sort_keys=True, ensure_ascii=False)
    receipt["id"] = "gc-" + hashlib.sha256(address.encode()).hexdigest()[:16]
    return receipt


# --- rendering ------------------------------------------------------------------------

MARK = {"exact": "■", "probed": "◐", "failed": "✗", "unresolved": "?", "not_reached": "·", "not_applicable": "·"}
EFFECT_MARK = {"blocks": "✗ blocks ", "caveat": "! caveat ", "averted": "✓ averted", "clear": "· clear  "}


def _wrap(label: str, text: str, width: int, indent: int = 15) -> list[str]:
    lines = textwrap.wrap(text, width - indent) or [""]
    return [f"{label:<{indent}}{lines[0]}"] + [" " * indent + line for line in lines[1:]]


def _exponent_line(receipt: Mapping[str, Any]) -> str:
    """γ and q* for the printed tape; a proved zero response has no exponent."""
    a = receipt["answer"]
    if a["gamma"] is None and a["q_star"] is None:
        zero = receipt.get("certificate", {}).get("status") == "zero_response"
        return "γ = none (zero response)" if zero else "γ = none   q* = none"
    return f"γ = {a['gamma']}   q* = {a['q_star']}"


def _beside(answer: Mapping[str, Any]) -> list[str]:
    """Theorem 3's answer, printed under the calculator's own and labelled as unreviewed."""
    t3 = answer.get("theorem3")
    if not t3:
        return []
    said = f"γ = {t3['gamma']}" if t3["status"] == "law" else "Δ(s) = 0 for small s"
    return [f"          beside it, Theorem 3 of the feasible-germ note gives {said}; the note is not independently "
            "reviewed, so no verdict uses it"]


def constant_text(propk: Mapping[str, Any]) -> str:
    """C as the receipt prints it: exact where it is exact, with the power that makes it rational."""
    if propk["C"] is None:
        return f"C ≈ {propk['value']} (numeric)"
    if propk["C_power"]["k"] == 1 or "**" not in propk["C"]:
        return f"C = {propk['C']}"
    return f"C^{propk['C_power']['k']} = {propk['C_power']['value']}, C ≈ {propk['value']}"


def _prop_k(answer: Mapping[str, Any]) -> list[str]:
    """Proposition K's constant, printed under the answer and labelled with its status."""
    pk = answer.get("prop_k")
    if not pk:
        return []
    ties = f" ({pk['pairs']} weights tie for it and their terms do not add)" if pk["pairs"] > 1 else ""
    return [f"          beside it, Proposition K gives Δ(s) ~ C·s^{pk['gamma']} with {constant_text(pk)}{ties}; "
            "it is proved in docs/PROPOSITION_K.md and not independently reviewed, so no verdict uses it"]


def render_text(receipt: Mapping[str, Any], *, width: int = 92) -> str:
    """The printed tape."""
    rule = "─" * width
    a, p = receipt["answer"], receipt["provenance"]
    git = p["git"]
    out = [f"gitcalculator receipt {receipt['id']}", rule]
    inp = receipt["input"]
    out += [f"INPUT     P = {{x : A·x ≤ b}} with (A, b) = {inp['system']}",
            f"          F = {inp['base']}", f"          G = {inp['perturbation']}", rule]
    out += [f"ANSWER    {a['verdict'].upper()}   {a['headline']}",
            f"          {_exponent_line(receipt)}" +
            (f"   C = {a['coefficient'].get('exact') or format(a['coefficient'].get('value'), '.6g')} ({a['coefficient']['source']})"
             if a.get("coefficient") else ""),
            f"          {a['meaning']}", *_beside(a), *_prop_k(a), rule, "THEOREM LEDGER   clause · backend · exact certificate · challenged by"]
    for step in receipt["steps"]:
        cert = step["certificate"]
        out.append(f" {MARK.get(cert['status'], '?')} {step['clause']:<40} {cert['status']}")
        out += _wrap("     backend", step["backend"], width)
        out += _wrap("     exact", cert["detail"], width)
        if step["challenges"]:
            out += _wrap("     attacked", ", ".join(f"{c['id']} ({c['effect']})" for c in step["challenges"]), width)
    out += [rule, "COUNTER-ARGUMENTS"]
    for c in receipt["counterarguments"]:
        out += _wrap(f" {EFFECT_MARK[c['effect']]}  {c['id']}", c["detail"], width, indent=32)
    m = receipt["measurement"]
    out += [rule, "MEASUREMENT   certified lower bounds Δ(s) ≥ L(s) at points verified in P"]
    if m.get("status") == "complete" and m.get("rows"):
        for row in m["rows"][-5:]:
            out.append(f"   s = {row['s']:<12} L(s) ≥ {row['lower_bound']:<20} support {{{', '.join(row['support'])}}}")
        measured = m.get("measured_exponent")
        out.append(f"   measured exponent {'none' if measured is None else measured}")
        for v in m.get("verdicts", []):
            out += _wrap(f"   {v['id']:<14} γ = {v['gamma']:<6}", f"{v.get('verdict')}: {v.get('detail', '')}", width, indent=29)
    else:
        out.append(f"   {m.get('reason') or m.get('summary') or 'no data'}")
    out += [rule, "PROVENANCE",
            f"   commit {git.get('short')} on {git.get('branch')}" + (" (working tree differs)" if git.get("dirty") else ""),
            f"   code {p['code_id']}   calculator {p['calculator_id']}   {p['runtime']['engine']} {p['runtime']['python']}"]
    for path in ("categorical_polytope/adjudication/polyhedra/backend.py", "categorical_polytope/face_selection.py",
                 "categorical_polytope/ambient_face_compiler.py", "gitcalculator/certify.py", "gitcalculator/measure.py"):
        if path in p["sources"]:
            out.append(f"   {p['sources'][path][:12]}  {path}")
    out.append(f"   {p['verify']}")
    return "\n".join(out)


def counter_catalogue() -> list[dict[str, Any]]:
    return [argument.describe() for argument in REGISTRY]
