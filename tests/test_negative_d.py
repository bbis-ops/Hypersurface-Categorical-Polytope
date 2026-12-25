"""Theorem 3 and Proposition K when D has negative coefficients (docs/RESEARCH_NEGATIVE_D.md).

Standard library only. The direct maximizations behind these numbers are in
tests_numeric/test_negative_d_numeric.py.
"""
from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
from fractions import Fraction as Q
from pathlib import Path

import pytest

from gitcalculator.propk import constant

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("fgc_negd", ROOT / "experiments" / "feasible_germ_check.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)


def poly(terms):
    return {m: Q(c) for m, c in terms.items()}


QUARTIC3 = {(4, 0, 0): 1, (0, 4, 0): 1, (0, 0, 4): 1}
# (N1) holds: every face part of D is positive inside, although D has negative coefficients.
A1 = (poly({(4, 0): 1, (2, 2): -1, (0, 4): 1}), poly({(1, 0): 1, (0, 1): 1}))
A6_D = poly({**QUARTIC3, **{(2, 2, 0): Q(-1, 2), (0, 2, 2): Q(-1, 2), (2, 0, 2): Q(-1, 2)}})
A6 = (A6_D, poly({(1, 1, 1): 1}))
A7 = (A6_D, poly({(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}))
A8 = (poly({(6, 0, 0): 1, (0, 6, 0): 1, (0, 0, 6): 1, (2, 2, 2): -1}), poly({(2, 0, 0): -1, (1, 1, 1): 1}))
# D = c0^4 + c1^4 + c2^4 - (3/2)(c0 - c1) c2^3: (N1) holds, D dips below its value on c0 = c1.
B_D = poly({**QUARTIC3, **{(1, 0, 3): Q(-3, 2), (0, 1, 3): Q(3, 2)}})
B0 = (B_D, poly({(2, 0, 0): -1, (1, 1, 0): 2, (0, 2, 0): -1, (0, 0, 1): 1}))
B1 = (B_D, poly({(2, 0, 0): -1, (1, 1, 0): 2, (0, 2, 0): -1, (2, 0, 1): 1}))
# Valleys: a face part of D vanishes inside the orthant, so (N1) fails.
V1 = (poly({(2, 0): 1, (1, 1): -2, (0, 2): 1, (4, 0): 1}), poly({(1, 0): 1}))
V3 = (poly({(2, 0): 1, (1, 2): -2, (0, 4): 1, (0, 6): 1}), poly({(0, 1): 1}))
V4_D = poly({**QUARTIC3, **{(2, 0, 0): 1, (1, 1, 0): -2, (0, 2, 0): 1}})
V4 = (V4_D, poly({(1, 0, 1): 1, (0, 1, 1): -1, (2, 0, 1): 1}))
V9 = (V4_D, poly({(1, 1, 1): 1}))


def onset(a):
    a = Q(a)
    return (poly({(4, 0): 1, (2, 2): -a, (0, 4): 1, (6, 0): 1, (0, 6): 1}), poly({(1, 0): 1, (0, 1): 1}))


@pytest.mark.parametrize("pair, expected", [
    (A1, ("law", Q(1, 4))), (A6, ("law", Q(3, 4))), (A7, ("law", Q(1, 4))), (A8, ("law", Q(2, 3))),
    (B0, ("law", Q(1, 4))), (B1, ("unresolved", None)),
    (V1, ("base", Q(1, 2))), (V3, ("base", Q(1, 4))), (V4, ("base", Q(3, 4))), (V9, ("base", Q(5, 4))),
])
def test_theorem_3_decides_negative_coefficients(pair, expected):
    # Before the AM-GM certificate and the rational witnesses, every three-variable case here was "undecided".
    assert fgc.decide(*pair) == expected


def test_prop_k_constants_with_negative_coefficients():
    c = constant(*A1, Q(1, 4), fgc)
    assert c["C_power"] == {"k": 3, "value": "27/16"}
    for a in (Q(1), Q(19, 10), Q(199, 100), Q(1999, 1000)):
        # C(a)^3 = 27 / (16 (2 - a)): it blows up as the face part c0^4 - a c0^2 c1^2 + c1^4 acquires a zero.
        c = constant(*onset(a), Q(1, 4), fgc)
        assert Q(c["C_power"]["value"]) == Q(27, 16) / (2 - a)
    assert abs(float(constant(*A6, Q(3, 4), fgc)["value"]) - 1 / 32) < 1e-10
    assert abs(float(constant(*A8, Q(2, 3), fgc)["value"]) - 1 / 1728) < 1e-12
    # B0: Theorem RZ's restriction to c0 = c1 would give 3 * 4^(-4/3) = 0.47247; the minimum of D over the
    # fibre lies off c0 = c1, and C = 3 * 4^(-4/3) * (1 - 3 (3/8)^(4/3))^(-1/3).
    exact = 3 * 4 ** (-4 / 3) * (1 - 3 * (3 / 8) ** (4 / 3)) ** (-1 / 3)
    assert abs(float(constant(*B0, Q(1, 4), fgc)["value"]) - exact) < 1e-9


def test_onset_family_turns_into_a_valley_at_a_equals_2():
    assert fgc.decide(*onset(Q(1999, 1000))) == ("law", Q(1, 4))
    assert fgc.decide(*onset(2))[0] == "base"


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_browser_engine_decides_the_same():
    pairs = [A1, A6, A7, A8, B0, B1, V1, V3, V4, V9]
    ser = lambda f: {",".join(map(str, m)): f"{c.numerator}/{c.denominator}" for m, c in f.items()}
    script = (
        "const fs=require('fs'),path=require('path'),vm=require('vm');"
        "const web=path.join(process.argv[1],'gitcalculator','web');"
        "for (const f of ['engine.js','modes.js']) vm.runInThisContext(fs.readFileSync(path.join(web,f),'utf8'),{filename:f});"
        "const G=globalThis.GitCalc, m=(o)=>new Map(Object.entries(o).map(([k,v])=>[k,G.Q.parse(v)]));"
        "const jobs=JSON.parse(fs.readFileSync(0,'utf8'));"
        "process.stdout.write(JSON.stringify({decide: jobs.pairs.map(([d,r])=>{const [s,q]=G.decideTheorem3(m(d),m(r));return [s,q?q.toString():null];}),"
        " faces: jobs.faces.map((f)=>G.faceSigns3d(m(f)))}));"
    )
    faces = [A6_D, B_D, V4_D, {m: -c for m, c in V4_D.items()},
             poly({(4, 0, 0): 1, (2, 2, 0): -4, (0, 4, 0): 5, (1, 2, 1): -2, (2, 0, 2): 1})]
    jobs = {"pairs": [[ser(d), ser(r)] for d, r in pairs], "faces": [ser(f) for f in faces]}
    done = subprocess.run(["node", "-e", script, str(ROOT)], input=json.dumps(jobs), capture_output=True,
                          text=True, encoding="utf-8", check=True)
    out = json.loads(done.stdout)
    for pair, (status, q) in zip(pairs, out["decide"]):
        py_status, py_q = fgc.decide(*pair)
        assert (status, q) == (py_status, str(py_q) if py_q is not None else None)
    for f, js in zip(faces, out["faces"]):
        py = fgc.face_signs_3d(f)
        assert js == (list(py) if py is not None else None)
