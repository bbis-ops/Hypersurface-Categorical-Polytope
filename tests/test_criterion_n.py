"""Criterion N: faces must not share negative terms, and a zero response has no exponent. And the edge reduction
that lets it reach vertices with three or more edges: what it drops, what it must keep, and a direct maximum over
all the coordinates that uses none of it. And the search for a curve: what it finds, and how soon it gives up."""
import json
import random
import shutil
import subprocess
from fractions import Fraction as F
from itertools import product
from math import log2
from pathlib import Path
from time import process_time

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
const asked = JSON.parse(fs.readFileSync(0, "utf8")), start = process.cpuUsage();
const a = globalThis.GitCalc.solve(asked, { measure: false }).answer, used = process.cpuUsage(start);
const answer = [a.verdict, a.certificate_status, a.gamma ?? null, a.q_star ?? null];
process.stdout.write(JSON.stringify([answer, (used.user + used.system) / 1e6]));
"""
# To lowest order the gain is -(x0 - 3 x1)^2, which vanishes on a line without a test point. So the search finds no
# curve and the calculator refuses. Trying all 2,000 weights from scratch took 13 s in Python and 5 s in the browser.
VANISHING = "-(x0-3*x1)**2 + x0**5 + 2*x0**4*x1"
UNDECIDED = {
    "two edges": dict(ABSORBED, base="-(x0**6/3 + x1**6)", perturbation=VANISHING),
    "three edges": dict(SETTLED, base="-(x0**6/3 + x1**6 + 2*x2**2/3 + 3*x1*x2/2 + x0*x1*x2)", perturbation=VANISHING),
}
DOCUMENTED = [  # base, perturbation and exponent, from the table in docs/CRITERION_N.md
    ("-(x0**4 + x1**4 + x0*x1)", "x0*x1 + x1**3", "4"),
    ("-(x0**4 + x1**6 + x0*x1**2/2)", "2*x0**2*x1", "8"),
    ("-(x0**3 + x1**6 + 3*x0**2*x1)", "x0**2/100 + x1**4 + x0*x1/100", "12/5"),
    ("-(x0**6 + x1**6)", "-x0**3 + x0*x1**3 + x1**5/2", "4"),
]


def cert(loss, gain):
    return newton.certificate({k: F(v) for k, v in loss.items()}, {k: F(v) for k, v in gain.items()})


def browser(asked):
    """The browser engine's [verdict, certificate status, gamma, q*], and the processor time it took in seconds."""
    done = subprocess.run(["node", "-e", SOLVE], input=json.dumps(asked), capture_output=True, text=True,
                          encoding="utf-8", cwd=ROOT, check=True)
    return json.loads(done.stdout)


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
    assert browser(ABSORBED)[0] == ["proved", "zero_response", None, None]


def test_tape_verdicts_unchanged():
    assert cert({(4, 0): 1, (0, 4): 1, (1, 1): 1}, {(1, 1): 1, (0, 3): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(0, 2): -1, (1, 1): 2, (2, 0): -1, (3, 0): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(2, 0): F(-1, 2), (1, 1): F(1, 2), (0, 2): -1})["status"] == "zero"


# --- the search for a curve -----------------------------------------------------------

@pytest.mark.parametrize("edges", UNDECIDED)
def test_the_search_gives_up_quickly(edges):
    start = process_time()  # processor time, so a busy machine does not fail the test
    certificate, model = certify(UNDECIDED[edges], {})
    assert process_time() - start < 2
    problem = model.kept or model
    assert certificate["status"] == "incomplete"
    assert newton.certificate(problem.loss, problem.gain)["reason"] == "no monomial curve reaches the upper exponent 6"


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
@pytest.mark.parametrize("edges", UNDECIDED)
def test_the_browser_engine_gives_up_quickly(edges):
    answer, seconds = browser(UNDECIDED[edges])
    assert answer == ["refused", "incomplete", None, None] and seconds < 2


def cancelling(rng):
    """An input on the square. Its gain starts with minus a product of squares; where that is 0, later terms decide."""
    lines = rng.choice([["x0-x1"], ["x0-3*x1"], ["x0-2*x1", "2*x0-x1"]])
    low, late = 2 * len(lines), ""
    for _ in range(3):
        i, j = rng.randint(0, low), rng.randint(1, 2)
        late += f" {rng.choice('++-')} x0**{i}*x1**{low + j - i}"
    return dict(ABSORBED, base=f"-(x0**{low + rng.randint(2, 5)} + x1**{low + rng.randint(2, 5)})",
                perturbation="-" + "*".join(f"({line})**2" for line in lines) + late)


def plain_search(terms, size):
    """What newton.lower looks for, without its shortcuts: all of P, at every test point of every curve."""
    best = None
    for w0, w1, sigma in product(range(1, size + 1), range(1, size + 1), range(1, 2 * size + 1)):
        exponent = {q: q[0] * sigma + q[1] * w0 + q[2] * w1 for q in terms}
        lowest, points = [q for q in terms if exponent[q] == min(exponent.values())], []
        for y, (free, fixed) in product(newton.GRID, ((1, 2), (2, 1))):
            line = {}
            for q in lowest:
                line[q[free]] = line.get(q[free], 0) + terms[q] * y ** q[fixed]
            z, _ = X.positive_point(line)
            points += [] if z is None else [(z, y) if free == 1 else (y, z)]
        for x, y in points + list(product(newton.GRID[:12], repeat=2)):
            series = {}
            for q, c in terms.items():
                series[exponent[q]] = series.get(exponent[q], 0) + c * x ** q[1] * y ** q[2]
            lead = min((e for e, v in series.items() if v), default=None)
            if lead and series[lead] > 0 and (best is None or F(lead, sigma) < best["gamma"]):
                best = {"gamma": F(lead, sigma), "weights": (w0, w1, sigma), "point": (x, y), "coefficient": series[lead]}
    return best


def test_the_search_finds_what_a_plain_search_finds(monkeypatch):
    monkeypatch.setattr(newton, "SEARCH", 2)
    monkeypatch.setattr(newton, "GRID", newton.GRID[:4])  # fewer weights and test points, the same rules
    rng = random.Random(62)
    for _ in range(40):
        _, model = certify(cancelling(rng), {})
        for loss in (model.loss, {**model.loss, (4, 0): F(1), (2, 2): F(-3), (0, 4): F(1)}):  # one takes both signs
            terms = newton.terms_of(loss, model.gain)
            assert newton.lower(terms, None) == plain_search(terms, 2), terms


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_browser_engine_finds_the_same_curves():
    rng = random.Random(62)
    asked = [dict(ABSORBED, base=base, perturbation=perturbation) for base, perturbation, _ in DOCUMENTED]
    asked += [*UNDECIDED.values(), *(cancelling(rng) for _ in range(40))]
    done = subprocess.run(["node", "tests/engine_conformance.js"], capture_output=True, encoding="utf-8", cwd=ROOT,
                          check=True, input=json.dumps([{"mode": "certificate", "request": r} for r in asked]))
    found = json.loads(done.stdout)
    assert [js["gamma"] for js in found[:len(DOCUMENTED)]] == [gamma for _, _, gamma in DOCUMENTED]
    for r, js in zip(asked, found):
        python, _ = certify(r, {})
        mine = {link["id"]: link for link in python["links"]}
        assert (js["status"], js["newton"]) == (python["status"], mine.get("newton")), r  # word for word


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
