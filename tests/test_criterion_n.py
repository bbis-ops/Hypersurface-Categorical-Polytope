"""Criterion N: faces must not share negative terms, and a zero response has no exponent. And the edge reduction
that lets it reach vertices with three or more edges: what it drops, what it must keep, and a direct maximum over
all the coordinates that uses none of it."""
import json
import shutil
import subprocess
from fractions import Fraction as F
from math import log2
from pathlib import Path

import pytest

from experiments.edge_reduction_check import bounds, compare, confirms, direct_exponent, inputs, request
from gitcalculator import exact as X
from gitcalculator import newton
from gitcalculator.certify import certify, positive_edges
from gitcalculator.conjecture import features
from gitcalculator.modes import outcome
from gitcalculator.receipt import calculate

ROOT = Path(__file__).resolve().parents[1]
# The loss x0 x1^3/2 absorbs the gain, so the response is zero. The face law alone
# would offer gamma = 12, which must not appear beside the proof.
ABSORBED = {"system": "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])",
            "base": "-(x0**4 + x1**6 + x0*x1**3/2)", "perturbation": "x0**3*x1"}
CUBE = "([[-1,0,0],[0,-1,0],[0,0,-1],[1,0,0],[0,1,0],[0,0,1]], [0,0,0,1,1,1])"
# x0 occurs only in -x0^2, so the edge reduction drops it, and Criterion N decides the other two edges.
SETTLED = {"system": CUBE, "base": "-(x0**2 + x1**6 + x2**6 + x1*x2**2)", "perturbation": "x1**3*x2/100"}
KEPT = dict(SETTLED, perturbation="x1**3*x2/100 + x0*x1")  # one positive term with x0, so x0 has to stay
SOLVE = """
const fs = require("fs"), vm = require("vm");
for (const f of ["engine.js", "modes.js"]) vm.runInThisContext(fs.readFileSync("gitcalculator/web/" + f, "utf8"));
const a = globalThis.GitCalc.solve(JSON.parse(fs.readFileSync(0, "utf8")), { measure: false }).answer;
process.stdout.write(JSON.stringify([a.verdict, a.certificate_status, a.gamma ?? null, a.q_star ?? null]));
"""


def cert(loss, gain):
    return newton.certificate({k: F(v) for k, v in loss.items()}, {k: F(v) for k, v in gain.items()})


def test_face_set_aside_does_not_lend_its_terms_to_another_face():
    # -s c1^2 (c0 - c1)^2 <= 0 is set aside; the face < 0 beside it shared s c0^2 c1^2.
    # Along c0 = c1 = t, P = s (3/2 t^5 - t^6) - t^12 - t^14 > 0: the response is not zero.
    loss = {(12, 0): 1, (0, 14): 1}
    gain = {(6, 0): -1, (4, 1): F(3, 2), (2, 2): -1, (1, 3): 2, (0, 4): -1}
    s, t = F(1, 10**4), F(1, 10)
    assert s * (F(3, 2) * t**5 - t**6) - t**12 - t**14 > 0
    assert cert(loss, gain)["status"] != "zero"


def test_two_faces_set_aside_do_not_share_a_term():
    loss = {(8, 0): 1, (0, 10): 1}
    gain = {(6, 0): -1, (4, 1): 2, (2, 2): -1, (1, 4): 2, (0, 6): -1}
    assert cert(loss, gain)["status"] != "zero"


def test_a_zero_response_proved_by_criterion_n_reports_no_exponent():
    receipt = calculate(ABSORBED, budget="quick")
    answer = receipt["answer"]
    assert receipt["certificate"]["basis"] == "Criterion N"
    assert receipt["backend"]["signature"]["gamma"] == "12"  # the backend's candidate stays on record
    assert [answer[k] for k in ("verdict", "certificate_status", "gamma", "q_star")] == ["proved", "zero_response", None, None]
    assert receipt["signature"]["gamma"] is None and receipt["signature"]["q_star"] is None


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_browser_engine_reports_the_same_zero_response():
    done = subprocess.run(["node", "-e", SOLVE], input=json.dumps(ABSORBED), capture_output=True, text=True,
                          encoding="utf-8", cwd=ROOT, check=True)
    assert json.loads(done.stdout) == ["proved", "zero_response", None, None]


def test_tape_verdicts_unchanged():
    assert cert({(4, 0): 1, (0, 4): 1, (1, 1): 1}, {(1, 1): 1, (0, 3): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(0, 2): -1, (1, 1): 2, (2, 0): -1, (3, 0): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(2, 0): F(-1, 2), (1, 1): F(1, 2), (0, 2): -1})["status"] == "zero"


# --- the edge reduction ---------------------------------------------------------------

def test_the_edge_reduction_settles_a_vertex_with_three_edges():
    receipt = calculate(SETTLED, budget="quick")
    answer, links = receipt["answer"], {link["id"]: link for link in receipt["certificate"]["links"]}
    assert (answer["verdict"], answer["gamma"], answer["theorem3"]) == ("proved", "12", None)
    assert answer["meaning"].startswith("Edges that can only lower the response were dropped first")
    assert receipt["certificate"]["basis"] == "Criterion N" and links["newton"]["values"]["gamma"] == "12"
    assert links["reduction"]["status"] == "exact" and links["reduction"]["values"] == {
        "dropped": ["c0"], "kept": ["c1", "c2"], "loss": "c1·c2^2 + c2^6 + c1^6", "gain": "1/100·c1^3·c2"}
    assert [step["id"] for step in receipt["steps"]][-2:] == ["reduction", "newton"]
    found, established, _ = features(SETTLED, {})  # and a conjecture is held against 12, though not as the face law's
    assert established == {"gamma": 12, "by": "Criterion N after the edge reduction"} and found["licensed"] is False


def test_one_positive_term_keeps_an_edge():
    # With x0·x1 in the gain the response has the order s^3. Dropping x0 all the same would claim s^12.
    certificate, model = certify(KEPT, {})
    assert certificate["status"] == "incomplete" and model.kept is None
    assert "reduction" not in {link["id"] for link in certificate["links"]}
    for asked, gamma in ((SETTLED, 12), (KEPT, 3)):
        _, model = certify(asked, {})
        assert confirms(direct_exponent(model.loss, model.gain), gamma)


def test_a_negative_loss_term_keeps_an_edge():
    # D = c0^2 + (c1 - c2)^2 + c2^8 and R = c1. The term -2·c1·c2 of D raises -D, so c2 has to stay. On the face
    # c2 = 0 the response is s^2/4, while along c1 = c2 it has the order s^(8/7).
    loss, gain = {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 1, 1): F(-2), (0, 0, 2): F(1), (0, 0, 8): F(1)}, {(0, 1, 0): F(1)}
    assert positive_edges(loss, gain, 3) == (1, 2)
    s, t = F(1, 2**70), F(1, 2**11)
    assert s * X.poly_evaluate(gain, (0, t, t)) - X.poly_evaluate(loss, (0, t, t)) > s**2 / 4
    # The same rule where the certificate runs: the two bases differ only in the signs of odd powers of x1·x2.
    for sign, kept in (("-", None), ("+", ("c0", "c1"))):
        certificate, model = certify({"system": CUBE, "base": f"-(x0**6 + x1**6 + x2**6 + (x1{sign}x2)**8)",
                                      "perturbation": "x0*x1**2 - x0**2"}, {})
        assert {link["id"]: link["status"] for link in certificate["links"]}["H0"] == "exact"
        assert (model.kept and model.kept.axes) == kept and certificate.get("gamma") == (kept and "3")


@pytest.mark.parametrize("base, perturbation, dropped, verdict, gamma", [
    ("-(x0**2 + x1**4 + x2**4 + x0*x1)", "x1 - x0", ["c0", "c2"], "proved", "4/3"),  # the face law, on one edge
    ("-(x0**2 + x1**4 + x2**4 + x0*x1)", "x1*x2 - x1**2 - x2**2", ["c0"], "proved", None),  # Lemma 2, on two
    ("-(x0**2 + x1**6 + x2**6)", "x1*x2**2 - x1**2", ["c0"], "proved-v22", "3"),
])
def test_the_other_theorems_answer_on_the_kept_edges(base, perturbation, dropped, verdict, gamma):
    asked = {"system": CUBE, "base": base, "perturbation": perturbation}
    certificate, _ = certify(asked, {})
    (link,) = [link for link in certificate["links"] if link["id"] == "reduction"]
    found = outcome(asked)
    assert (link["values"]["dropped"], found["verdict"], found["gamma"]) == (dropped, verdict, gamma)


def test_the_direct_maximum_brackets_maxima_known_in_closed_form():
    # s·c0 - c0^2 has the maximum s^2/4, s·c0·c1·c2 - c0^6 - c1^6 - c2^6 has s^2/12, and s·c0^2·c1 - c0^2·c1 has none.
    squares, sixths = ({tuple(k if i == j else 0 for j in range(3)): F(1) for i in range(3)} for k in (2, 6))
    for loss, gain, divisor in ((squares, {(1, 0, 0): F(1)}, 4), (sixths, {(1, 1, 1): F(1)}, 12)):
        lower, upper, _ = bounds(loss, gain, 1000)
        assert lower - 1e-6 <= -2000 - log2(divisor) <= upper <= lower + 4
    assert direct_exponent(squares | {(2, 1, 0): F(1)}, {(2, 1, 0): F(1)}) == ("zero", None, None)


def test_random_answers_match_a_direct_maximum_over_all_three_coordinates():
    results = [compare(case) for case in inputs("aimed", 30)]
    assert {maximum for _, maximum, _ in results} == {None, "agrees"}, results
    assert {theorem3 for _, _, theorem3 in results} <= {None, "agrees", "makes no claim"}, results
    assert {by for by, maximum, _ in results if maximum} == {"the face law", "V.22", "Criterion N"}


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_browser_engine_writes_the_same_edge_reduction():
    asked = [SETTLED, KEPT] + [request(*case) for case in inputs("aimed", 30)]
    done = subprocess.run(["node", "tests/engine_conformance.js"], capture_output=True, encoding="utf-8", cwd=ROOT, check=True,
                          input=json.dumps([{"mode": "certificate", "request": r} for r in asked]))
    browser = json.loads(done.stdout)
    assert (browser[0]["verdict"], browser[0]["gamma"], browser[1]["verdict"]) == ("proved", "12", "unlicensed")
    for r, js in zip(asked, browser):
        python, _ = certify(r, {})
        mine = {link["id"]: link for link in python["links"]}
        assert (js["status"], js["gamma"]) == (python["status"], python.get("gamma")), r
        assert js["links"] == {key: link["status"] for key, link in mine.items()}, r
        assert (js["reduction"], js["newton"]) == (mine.get("reduction"), mine.get("newton")), r  # word for word
