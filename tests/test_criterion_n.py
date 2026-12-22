"""Criterion N: faces must not share negative terms, and a zero response has no exponent."""
import json
import shutil
import subprocess
from fractions import Fraction as F
from pathlib import Path

import pytest

from gitcalculator import newton
from gitcalculator.receipt import calculate

ROOT = Path(__file__).resolve().parents[1]
# The loss x0 x1^3/2 absorbs the gain, so the response is zero. The face law alone
# would offer gamma = 12, which must not appear beside the proof.
ABSORBED = {"system": "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])",
            "base": "-(x0**4 + x1**6 + x0*x1**3/2)", "perturbation": "x0**3*x1"}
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
