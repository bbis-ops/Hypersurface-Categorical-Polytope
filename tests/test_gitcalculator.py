"""Regression tests for the gitcalculator (docs/GITCALCULATOR.md)."""

from __future__ import annotations

import io
import json
import random
import re
import shutil
import socket
import subprocess
import threading
import time
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import pytest

from categorical_polytope.atomic_write import RETRY_WAITS
from gitcalculator import exact as X
from gitcalculator.__main__ import main
from gitcalculator.certify import LINKS
from gitcalculator.counter import REGISTRY, check_witnesses
from gitcalculator.history import BUNDLE_SCHEMA, BundleSource, replay
from gitcalculator.measure import floor_decimal
from gitcalculator.presets import preset_request
from gitcalculator.provenance import ROOT, blob_id
from gitcalculator.receipt import backend, calculate, render_text
from gitcalculator.site import LEDGER_SCHEMA, PYODIDE_VERSION, render_page, server, write_page
from gitcalculator.tape import TAPE, verify
from gitcalculator.visit import visit

SIMPLEX = "([[-1,0],[0,-1],[1,1]], [0,0,1])"


@pytest.fixture(scope="module")
def receipts():
    names = ("tilted-simplex", "signed-sharp", "cross-term", "critical-layer", "tied-maximizers", "pyramid-apex")
    return {name: calculate(preset_request(name)) for name in names}


def links(receipt):
    return {link["id"]: link["status"] for link in receipt["certificate"]["links"]}


def effects(receipt):
    return {c["id"]: c["effect"] for c in receipt["counterarguments"]}


def verdicts(receipt):
    return {v["id"]: v.get("verdict") for v in receipt["measurement"].get("verdicts", [])}


def test_tilted_simplex_is_proved_in_exact_arithmetic(receipts):
    receipt = receipts["tilted-simplex"]
    assert receipt["answer"]["verdict"] == "proved"
    assert (receipt["answer"]["gamma"], receipt["answer"]["q_star"]) == ("4/3", "1/4")
    assert set(links(receipt).values()) == {"exact"}
    assert receipt["certificate"]["agreement"] == {**receipt["certificate"]["agreement"], "q_star": True, "winning_faces": True}
    assert verdicts(receipt) == {"backend": "consistent", "ambient-axes": "contradicted"}
    assert effects(receipt)["ambient-axes"] == "averted"


def test_signed_sharp_contradicts_the_face_minimum_and_proves_v22(receipts):
    receipt = receipts["signed-sharp"]
    answer = receipt["answer"]
    assert (answer["verdict"], answer["gamma"], answer["coefficient"]["exact"]) == ("proved-v22", "3", "1/432")
    assert links(receipt)["H5"] == "unresolved"
    assert verdicts(receipt) == {"exact-faces": "contradicted", "curved": "consistent"}
    assert effects(receipt)["signed-sharp"] == "averted"


def test_cross_term_fails_h2_exactly_and_criterion_n_proves_its_exponent(receipts):
    receipt = receipts["cross-term"]
    assert receipt["backend"]["signature"]["status"] == "licensed"  # from a homogeneity probe
    assert links(receipt)["H2"] == "failed"
    assert effects(receipt)["homogeneity-probe"] == "averted"
    assert receipt["answer"]["verdict"] == "proved" and receipt["answer"]["gamma"] == "2"
    assert links(receipt)["newton"] == "exact" and receipt["certificate"]["basis"] == "Criterion N"


def test_critical_layer_proves_zero_response(receipts):
    receipt = receipts["critical-layer"]
    assert receipt["answer"]["verdict"] == "proved"
    assert receipt["certificate"]["status"] == "zero_response"
    assert receipt["backend"]["signature"]["status"] == "refused"


def test_tied_maximizers_fail_h0_and_the_bounds_find_the_rival(receipts):
    receipt = receipts["tied-maximizers"]
    assert links(receipt)["H0"] == "failed"
    assert verdicts(receipt) == {"backend": "contradicted"}
    assert receipt["measurement"]["boundary_dominated"] is True


def test_non_simple_vertex_is_refused_exactly(receipts):
    receipt = receipts["pyramid-apex"]
    assert links(receipt)["vertex"] == "failed"
    assert effects(receipt)["non-simple"] == "blocks"


def test_vertex_values_are_evaluated_exactly_not_taken_from_the_centered_pullback():
    """Regression: the compiler's pullback is centered, so F(v) and G(v) must be computed."""
    receipt = calculate({"system": SIMPLEX, "base": "-((x0+x1-1)**2 + x0**4) + 5", "perturbation": "x0 + 7"},
                        budget="quick")
    assert links(receipt)["transport"] == "exact"
    assert receipt["answer"]["verdict"] == "proved" and receipt["answer"]["gamma"] == "4/3"
    assert receipt["measurement"]["pullback_consistent"] is True
    falling = calculate({"system": SIMPLEX, "base": "-((x0+x1-1)**2 + x0**4)", "perturbation": "x0 + 3*x1**3 - x0*x1"},
                        budget="quick")
    assert falling["certificate"]["status"] == "zero_response"


def test_every_lower_bound_is_a_certified_inequality(receipts):
    """Re-check witnesses from their printed decimals, and compare with the exact optimum."""
    request = receipts["tilted-simplex"]["input"]
    rows, rhs = (list(map(lambda r: tuple(map(Fraction, r)), eval(request["system"])[0])),
                 list(map(Fraction, eval(request["system"])[1])))
    base, pert = X.parse(request["base"], 2), X.parse(request["perturbation"], 2)
    vertex, generators = (Fraction(0), Fraction(1)), ((Fraction(1), Fraction(-1)), (Fraction(0), Fraction(-1)))
    for row in receipts["tilted-simplex"]["measurement"]["rows"]:
        c = [Fraction(v) for v in row["witness_c"]]
        x = tuple(vertex[k] + sum(ci * u[k] for ci, u in zip(c, generators)) for k in range(2))
        assert all(X.dot(a, x) <= b for a, b in zip(rows, rhs))
        s = Fraction(row["s"])
        gain = X.evaluate_exact(base, x) - X.evaluate_exact(base, vertex) + s * (
            X.evaluate_exact(pert, x) - X.evaluate_exact(pert, vertex))
        assert gain >= Fraction(row["lower_bound"]) and (gain > 0) == (row["lower_bound"] != "0")
        assert float(Fraction(row["lower_bound"])) <= 3 / 4 ** (4 / 3) * float(s) ** (4 / 3) * (1 + 1e-12)


def test_counter_argument_witnesses_hold_at_head():
    report = check_witnesses(backend().handle)
    assert [r["id"] for r in report if not r["passed"]] == []


def _slug(heading: str) -> str:
    text = re.sub(r"[^\w\- ]", "", heading.strip().lower())
    return text.replace(" ", "-")


@pytest.mark.parametrize("source", sorted({doc for _, doc, _ in LINKS.values()}
                                          | {src for argument in REGISTRY for src in argument.sources}))
def test_cited_sources_resolve_to_files_and_headings(source):
    path, _, anchor = source.partition("#")
    text = (ROOT / path).read_text(encoding="utf-8")
    if anchor:
        headings = {_slug(m.group(1)) for m in re.finditer(r"^#+\s+(.+)$", text, re.M)}
        assert anchor in headings, f"{source} has no matching heading"


def test_receipt_ids_are_content_addresses():
    first = calculate(preset_request("tilted-simplex"), budget="quick")
    second = calculate(preset_request("tilted-simplex"), budget="quick")
    other = calculate(dict(preset_request("tilted-simplex"), perturbation="2*x0"), budget="quick")
    assert first["id"] == second["id"] != other["id"]


def test_blob_ids_are_git_object_ids():
    path = ROOT / "categorical_polytope" / "face_selection.py"
    try:
        expected = subprocess.run(["git", "hash-object", str(path)], cwd=ROOT, capture_output=True, text=True,
                                  check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("git is not available")
    assert blob_id(path.read_bytes()) == expected
    assert blob_id(b"a\r\nb\n") == blob_id(b"a\nb\n")


def test_bundled_snapshots_are_checked_against_their_blob_ids(tmp_path):
    good = "print('ok')\n"
    bundle = {"schema": BUNDLE_SCHEMA, "states": [{"code_id": "code-x", "commits": [{}],
                                                    "files": {"categorical_polytope/a.py": blob_id(good.encode())}}],
              "blobs": {blob_id(good.encode()): good}}
    source = BundleSource(bundle, tmp_path)
    assert (source.materialize(source.states()[0]) / "categorical_polytope" / "a.py").read_text() == good
    bundle["blobs"][blob_id(good.encode())] = "print('tampered')\n"
    with pytest.raises(ValueError):
        BundleSource(bundle, tmp_path / "other").materialize(source.states()[0])


def _site(root, head, blobs, page=None):
    """A small published calculator: the real page, a one-preset ledger, a bundle and a stub Pyodide."""
    write_page(root / "index.html", page or render_page(head))
    ledger = {"schema": LEDGER_SCHEMA, "head": head, "live_engine": True,
              "presets": {"tilted-simplex": {"receipt": {"id": "gc-0"}, "history": {"states": []}}}}
    (root / "ledger.json").write_text(json.dumps(ledger), encoding="utf-8")
    bundle = {"schema": BUNDLE_SCHEMA, "head": head, "blobs": blobs, "documents": {}, "calculator": {"files": {}},
              "states": [{"code_id": "code-x", "commits": [], "files": {f"categorical_polytope/{i}.py": b
                                                                        for i, b in enumerate(blobs)}}],
              "pyodide": {"version": PYODIDE_VERSION, "index": "./pyodide/"}}
    (root / "bundle.json").write_text(json.dumps(bundle), encoding="utf-8")
    runtime = root / "pyodide"
    runtime.mkdir(exist_ok=True)
    (runtime / "pyodide.js").write_text("// loader\n")
    (runtime / "pyodide.asm.js").write_text("// runtime\n")
    (runtime / "pyodide.asm.wasm").write_bytes(b"\0asm\x01\0\0\0")
    (runtime / "python_stdlib.zip").write_bytes(b"PK\x03\x04" + bytes(26))
    (runtime / "pyodide-lock.json").write_text(json.dumps({"info": {"version": PYODIDE_VERSION}}))


def _delete(path):
    """Delete ``path``. Windows refuses while any other program has the file open, which happens for a
    moment after a write, so wait that out on the schedule ``write_text_atomic`` uses."""
    for wait in RETRY_WAITS:
        try:
            return path.unlink()
        except PermissionError:
            time.sleep(wait)
    path.unlink()


@pytest.fixture
def published(tmp_path):
    """Serve ``tmp_path`` the way GitHub Pages serves the calculator, and yield its address."""
    httpd = server(tmp_path, 0, quiet=True)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}/"
    httpd.shutdown()
    httpd.server_close()


def test_visit_checks_every_file_a_browser_loads(tmp_path, published):
    head = {"commit": "f" * 40, "short": "fffffff", "dirty": False}
    good = "print('ok')\n"
    _site(tmp_path, head, {blob_id(good.encode()): good})
    report = visit(published)
    assert report["ok"], report["problems"]
    assert [row["path"] for row in report["files"]][:3] == ["index.html", "ledger.json", "bundle.json"]
    assert {row["path"] for row in report["files"] if row["status"] == 200} >= {"pyodide/pyodide.asm.wasm"}
    assert any("not in this clone" in note for note in report["files"][0]["notes"])
    assert report["checked_against_git"] is False

    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["visit", published]) == 0
        assert main(["visit", published, "--commit", "e" * 40]) == 1
    assert "every file it loads checks out" in out.getvalue() and "serving build fffffff, not eeeeeee" in out.getvalue()

    bundle = json.loads((tmp_path / "bundle.json").read_text())
    bundle["blobs"][blob_id(good.encode())] = "print('tampered')\n"
    (tmp_path / "bundle.json").write_text(json.dumps(bundle))
    assert any("does not hash to its id" in p for p in visit(published)["problems"])

    _site(tmp_path, head, {blob_id(good.encode()): good})
    ledger = json.loads((tmp_path / "ledger.json").read_text())
    ledger["head"] = {"commit": "e" * 40}
    (tmp_path / "ledger.json").write_text(json.dumps(ledger))
    _delete(tmp_path / "pyodide" / "python_stdlib.zip")
    problems = visit(published)["problems"]
    assert "ledger.json: from build eeeeeee, but the page is build fffffff" in problems
    assert "pyodide/python_stdlib.zip: HTTP 404" in problems

    engine = (ROOT / "gitcalculator" / "web" / "engine.js").read_text(encoding="utf-8")
    page = render_page(head).replace(engine, engine + "/* edited after the build */\n", 1)
    _site(tmp_path, head, {blob_id(good.encode()): good}, page=page)
    assert "index.html: the inlined engine.js does not hash to its stamped blob id" in visit(published)["problems"]

    with socket.socket() as probe:  # an address where nothing listens
        probe.bind(("127.0.0.1", 0))
        closed = f"http://127.0.0.1:{probe.getsockname()[1]}/"
    unreachable = visit(closed)
    assert not unreachable["ok"] and unreachable["files"][0]["status"] is None


def test_the_page_keeps_its_blob_ids_where_text_mode_writes_crlf(tmp_path, published, monkeypatch):
    """Regression: on Windows, text mode wrote index.html with "\\r\\n", so the inlined engine.js and
    modes.js no longer hashed to their stamped blob ids. Here every platform writes text as Windows does."""
    write_text = Path.write_text

    def as_on_windows(self, data, encoding=None, errors=None, newline=None):
        return write_text(self, data, encoding, errors, "\r\n" if newline is None else newline)

    monkeypatch.setattr(Path, "write_text", as_on_windows)
    good = "print('ok')\n"
    _site(tmp_path, {"commit": "f" * 40, "short": "fffffff", "dirty": False}, {blob_id(good.encode()): good})
    assert (tmp_path / "pyodide" / "pyodide.js").read_bytes() == b"// loader\r\n"  # the simulation is on
    assert b"\r\n" not in (tmp_path / "index.html").read_bytes()
    report = visit(published)
    assert report["ok"], report["problems"]


def _git_text(spec):
    try:
        return subprocess.run(["git", "show", spec], cwd=ROOT, check=True, capture_output=True).stdout.decode()
    except (OSError, subprocess.CalledProcessError):
        return None


@pytest.mark.skipif(_git_text("HEAD:gitcalculator/web/engine.js") is None, reason="needs git and a commit with the engine")
def test_visit_compares_a_clean_build_with_its_commit(tmp_path, published):
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    head = {"commit": commit, "short": commit[:7], "dirty": False}
    engine, modes = _git_text("HEAD:gitcalculator/web/engine.js"), _git_text("HEAD:gitcalculator/web/modes.js")
    stamp = {"engine_blob": blob_id(engine.encode()), "modes_blob": blob_id(modes.encode()),
             "commit": commit, "short": commit[:7]}
    page = (f"<!doctype html><title>gitcalculator</title><script>window.GITCALC_BUILD = {json.dumps(stamp)};</script>\n"
            f"<script>\n{engine}</script>\n<script>\n{modes}</script>\n")
    committed = _git_text("HEAD:gitcalculator/presets.py")
    _site(tmp_path, head, {blob_id(committed.encode()): committed}, page=page)
    report = visit(published, commit=commit)
    assert report["ok"] and report["checked_against_git"], report["problems"]
    assert "every blob is an object in this repository" in report["files"][2]["notes"]

    stray = "print('never committed, 7f3a')\n"
    _site(tmp_path, head, {blob_id(committed.encode()): committed, blob_id(stray.encode()): stray}, page=page)
    assert any("not objects in this repository" in p for p in visit(published, commit=commit)["problems"])

    head = dict(head, dirty=True, dirty_paths=["gitcalculator/presets.py"])
    _site(tmp_path, head, {blob_id(committed.encode()): committed, blob_id(stray.encode()): stray}, page=page)
    assert visit(published)["ok"]
    assert "uncommitted changes" in " ".join(visit(published, commit=commit)["problems"])


def _has_history() -> bool:
    try:
        for ref in ("64db362", "90105c2"):
            subprocess.run(["git", "cat-file", "-e", f"{ref}^{{commit}}"], cwd=ROOT, check=True, capture_output=True)
    except (OSError, subprocess.CalledProcessError):
        return False
    return True


@pytest.mark.skipif(not _has_history(), reason="needs the full git history")
def test_history_finds_the_signed_channel_correction():
    history = replay(preset_request("signed-sharp"))
    by_first = {run["first_commit"]["short"][:7]: run for run in history["states"]}
    old = by_first["64db362"]
    assert old["answer"]["core"]["licensed"] is True and old["answer"]["core"]["gamma"] == "6"
    assert [a["verdict"] for a in old["audit"] if a["probe"] == "core"] == ["contradicted"]
    corrected = by_first["90105c2"]
    assert corrected["answer"]["core"]["licensed"] is False
    assert corrected["answer"]["curved"] == {"status": "licensed", "gamma": "3", "coefficient": "1/432"}
    assert any(change["at"]["short"].startswith("90105c2") for change in history["changes"])


def test_the_recorded_tape_has_not_drifted():
    if not any(TAPE.glob("*.json")):
        pytest.skip("no recorded calculations")
    drifted = {row["name"]: row["drift"] for row in verify() if not row["unchanged"]}
    assert drifted == {}


GERM_ON_PRESETS = {  # Theorem 3 of docs/RESEARCH_FEASIBLE_GERM_LAW.md on each preset: (status, q_all, gamma)
    "tilted-simplex": ("law", "1/4", "4/3"), "sheared-simplex": ("law", "1/4", "4/3"),
    "signed-channel": ("law", "2/3", "3"), "signed-sharp": ("law", "2/3", "3"),
    "curved-cancellation": ("unresolved", None, None), "interior-zero": ("unresolved", None, None),
    "active-set": ("law", "1/4", "4/3"), "tied-faces": ("law", "1/4", "4/3"), "cross-term": ("law", "1/2", "2"),
    "loss-absorption": ("zero", "1", None), "critical-layer": ("zero", "1", None), "cube-3d": ("law", "1/6", "6/5"),
    "tied-maximizers": ("outside", None, None), "pyramid-apex": ("outside", None, None),
}


def test_germ_layer_decides_the_presets_it_covers():
    from gitcalculator.germ import germ
    from gitcalculator.presets import PRESETS
    assert set(GERM_ON_PRESETS) == set(PRESETS)
    found = {}
    for name in PRESETS:
        t3 = germ(preset_request(name))["theorem3"]
        found[name] = (t3["status"], t3["q_all"], t3["gamma"])
    assert found == GERM_ON_PRESETS
    # Where both decide, Theorem 3 agrees with the face theorem and with V.22, as recorded on the tape.
    for path in sorted(TAPE.glob("*.json")):
        stored = json.loads(path.read_text(encoding="utf-8"))
        t3, answer = stored["germ"]["theorem3"], stored["answer"]
        if t3["status"] == "law" and answer["verdict"] in {"proved", "proved-v22"}:
            assert t3["gamma"] == answer["gamma"], stored["name"]
        if t3["status"] == "zero" and answer["verdict"] in {"proved", "proved-v22", "licensed"}:
            assert answer["verdict"] == "proved" and answer["gamma"] is None, stored["name"]


def test_germ_layer_says_why_it_makes_no_claim():
    from gitcalculator.germ import germ
    assert "Hypothesis 0" in germ(preset_request("tied-maximizers"))["theorem3"]["reason"]
    assert "simple vertex" in germ(preset_request("pyramid-apex"))["theorem3"]["reason"]
    assert "(N2) fails" in germ(preset_request("interior-zero"))["theorem3"]["reason"]
    # The layer needs the certificate's exact Hypothesis 0, and gives no answer without it. Here the base
    # (c1 - c0)^2 + c0^4 has a unique maximizer, but the certificate proves isolation only with a diagonal
    # principal part, so the layer stays out rather than assume it.
    square = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"
    t3 = germ({"system": square, "base": "-((x1-x0)**2 + x0**4)", "perturbation": "x0"})["theorem3"]
    assert t3["status"] == "outside" and "Hypothesis 0" in t3["reason"]


def test_a_zero_response_records_no_exponent():
    for name in ("loss-absorption", "critical-layer"):
        answer = calculate(preset_request(name), budget="quick")["answer"]
        assert answer["verdict"] == "proved" and answer["gamma"] is None and answer["q_star"] is None, name


def test_the_text_receipt_says_a_zero_response_has_no_exponent():
    receipt = calculate(preset_request("loss-absorption"), budget="quick")
    text = render_text(receipt)
    assert "γ = none (zero response)" in text and "None" not in text


CUBE = "([[-1,0,0],[0,-1,0],[0,0,-1],[1,0,0],[0,1,0],[0,0,1]], [0,0,0,1,1,1])"
# The four found cases on the tape, lifted to the cube by adding x2^4 to the loss and x0·x2^3 to the gain. The
# gain has a positive term in every variable, so the edge reduction drops no edge, and Criterion N, which decides
# two edges, leaves these open. The added terms do not change the exponent, since c0·c2^3 ≤ c0^4 + c2^4 ≤ D there.
# (base, perturbation, face candidate, Theorem 3's answer; None is zero response)
THEOREM3_BESIDE = {
    "absorption-broken": ("-(x0**4 + x1**4 + x0*x1 + x2**4)", "x0*x1 + x1**3 + x0*x2**3", "2", "4"),
    "absorption-shared": ("-(x0**4 + x1**6 + x0*x1**3/2 + x2**4)", "x0**3*x1 + x0*x2**3", "12", None),
    "absorption-far": ("-(x0**4 + x1**6 + x0*x1**2/2 + x2**4)", "2*x0**2*x1 + x0*x2**3", "3", "8"),
    "absorption-slow": ("-(x0**3 + x1**6 + 3*x0**2*x1 + x2**4)", "x0**2/100 + x1**4 + x0*x1/100 + x0*x2**3", "2", "12/5"),
}


def _on_the_cube(name):
    base, perturbation, _, _ = THEOREM3_BESIDE[name]
    return {"system": CUBE, "base": base, "perturbation": perturbation}


@pytest.mark.parametrize("name", sorted(THEOREM3_BESIDE))
def test_criterion_n_and_theorem_3_agree_on_the_found_cases(name):
    # On the square the face candidate is wrong; Criterion N proves the exponent that Theorem 3 gives.
    stored = json.loads((TAPE / f"{name}.json").read_text(encoding="utf-8"))
    _, _, face, theorem3 = THEOREM3_BESIDE[name]
    assert stored["signature"]["backend"]["gamma"] == face
    assert stored["answer"]["verdict"] == "proved" and stored["answer"]["gamma"] == theorem3
    assert stored["germ"]["theorem3"]["status"] == ("law" if theorem3 else "zero")
    assert stored["germ"]["theorem3"]["gamma"] == theorem3
    # On the cube without the added gain term, x2 can only lower the response, and the edge reduction drops it.
    from gitcalculator.certify import certify
    cube = _on_the_cube(name)
    certificate, _ = certify(dict(cube, perturbation=cube["perturbation"].removesuffix(" + x0*x2**3")), {})
    assert (certificate["gamma"], certificate["basis"]) == (theorem3, "Criterion N")
    assert [l["values"]["dropped"] for l in certificate["links"] if l["id"] == "reduction"] == [["c2"]]


@pytest.mark.parametrize("name", sorted(THEOREM3_BESIDE))
def test_theorem_3_is_printed_beside_the_answer_and_never_in_it(name):
    receipt = calculate(_on_the_cube(name), budget="quick")
    _, _, face, theorem3 = THEOREM3_BESIDE[name]
    answer = receipt["answer"]
    assert answer["verdict"] == "unlicensed" and answer["gamma"] == face and "Theorem 3" not in answer["headline"]
    assert answer["theorem3"]["gamma"] == theorem3 and answer["theorem3"]["status"] == ("law" if theorem3 else "zero")
    assert "not independently reviewed" in answer["theorem3"]["source"]
    text = render_text(receipt)
    said = f"γ = {theorem3}" if theorem3 else "Δ(s) = 0 for small s"
    assert f"Theorem 3 of the feasible-germ note gives {said}; the note is not independently reviewed" in text


def test_theorem_3_is_not_shown_where_the_calculator_decides():
    for name in ("cross-term", "tilted-simplex", "loss-absorption"):
        answer = calculate(preset_request(name), budget="quick")["answer"]
        assert answer["theorem3"] is None, name
    stored = json.loads((TAPE / "absorption-broken.json").read_text(encoding="utf-8"))
    assert calculate(stored["input"], budget="quick")["answer"]["theorem3"] is None  # Criterion N decides it


SEXTIC_ON_THE_CUBE = {"system": CUBE, "base": "-(x0**6+x1**6+x2**6)", "perturbation": "-x0**3+x0*x1**3+x1**5/2+x0*x2**5"}


def test_theorem_3_beside_a_refusal_on_the_sextic():
    # The sextic of the issue #33 record with a third variable that the gain uses, so three edges stay and
    # Criterion N does not apply: the face data suggest 6, Theorem 3 gives 4, and the verdict stays refused.
    receipt = calculate(SEXTIC_ON_THE_CUBE, budget="quick")
    answer = receipt["answer"]
    assert (answer["verdict"], answer["gamma"], answer["theorem3"]["gamma"]) == ("refused", "6", "4")
    from gitcalculator.modes import outcome
    assert outcome(receipt["input"])["gamma"] == "6"


# --- Proposition K: the constant beside the answer ---------------------------------------

# Prop K on the presets where Theorem 3 gives a law: (C or C^k = rational, as the receipt prints it, value)
PROP_K_ON_PRESETS = {
    "tilted-simplex": ("(27/256)**(1/3)", "0.472470393711"), "sheared-simplex": ("(27/256)**(1/3)", "0.472470393711"),
    "active-set": ("(27/256)**(1/3)", "0.472470393711"), "tied-faces": ("(27/32)**(1/3)", "0.944940787421"),
    "signed-channel": ("1/432", "0.00231481481481"), "signed-sharp": ("1/432", "0.00231481481481"),
    "cross-term": ("1/4", "0.25"), "cube-3d": (None, "0.58235593231"),
}
SIGNED_3D = {"system": CUBE, "base": "-(x0**6+x1**6+x2**6)", "perturbation": "-x0**2+x0*x1*x2"}
SEPARATED_TIE_3D = {"system": CUBE, "base": "-(x0**4+x1**4+x2**4+x0**2*x1**2)", "perturbation": "x0+x1+x2"}


def _separated_tie(k):
    return {"system": SQUARE, "base": f"-(x0**6 + {k}*x0**2*x1**2 + x1**6)", "perturbation": "x0+x1"}


def test_prop_k_gives_the_known_constants_on_the_presets():
    from gitcalculator.germ import germ
    from gitcalculator.presets import PRESETS
    found = {}
    for name in PRESETS:
        constant = germ(preset_request(name))["theorem3"].get("constant")
        if constant:
            found[name] = (constant["C"], constant["value"])
    assert found == PROP_K_ON_PRESETS
    # Where V.22 gives the constant exactly, Proposition K gives the same one.
    for name in ("signed-channel", "signed-sharp"):
        stored = json.loads((TAPE / f"{name}.json").read_text(encoding="utf-8"))
        assert stored["answer"]["coefficient"]["exact"] == stored["germ"]["theorem3"]["constant"]["C"] == "1/432"


def test_prop_k_fills_the_constant_criterion_n_leaves_out():
    for name, C in (("absorption-broken", "27/256"), ("absorption-far", "27/16")):
        receipt = calculate(json.loads((TAPE / f"{name}.json").read_text(encoding="utf-8"))["input"], budget="quick")
        answer = receipt["answer"]
        assert answer["verdict"] == "proved" and answer["coefficient"] is None and answer["theorem3"] is None
        assert answer["prop_k"]["C"] == C and answer["prop_k"]["gamma"] == answer["gamma"]
        assert "not independently reviewed" in answer["prop_k"]["source"]
        assert f"Proposition K gives Δ(s) ~ C·s^{answer['gamma']} with C = {C}; it is proved in docs/PROPOSITION_K.md" in render_text(receipt)
    # Beside the answer, never in it: no headline, verdict or coefficient changes.
    proved = calculate(preset_request("tilted-simplex"), budget="quick")["answer"]
    assert proved["coefficient"]["source"] == "backend, measured" and proved["prop_k"]["C_power"] == {"k": 3, "value": "27/256"}
    assert calculate(preset_request("signed-channel"), budget="quick")["answer"]["prop_k"] is None  # V.22 gives it exactly


def test_prop_k_gives_the_three_variable_signed_channel_numerically():
    answer = calculate(SIGNED_3D, budget="quick")["answer"]
    assert answer["verdict"] == "refused" and answer["theorem3"]["gamma"] == "3"
    assert answer["prop_k"]["C"] is None and answer["prop_k"]["precision"].startswith("numeric")
    assert abs(float(answer["prop_k"]["value"]) * 1728 - 1) < 1e-11  # 1/1728, by hand at w = (2, 1, 1)


def test_ties_between_weights_do_not_add():
    # C halves for every k > 0, however small: the two channels sit at different weights (1, 2) and (2, 1).
    whole = calculate(_separated_tie(0), budget="quick")["answer"]["prop_k"]
    assert (whole["C_power"], whole["pairs"]) == ({"k": 5, "value": "3125/1458"}, 1)
    for k in ("1", "1/100", "1/10000"):
        half = calculate(_separated_tie(k), budget="quick")["answer"]["prop_k"]
        assert (half["C_power"], half["pairs"], half["weights"]) == ({"k": 5, "value": "3125/46656"}, 2, [[1, 2], [2, 1]])
        assert Fraction(half["C_power"]["value"]) * 32 == Fraction(whole["C_power"]["value"])  # (1/2)^5


def test_the_tied_coefficient_caveat_says_ties_between_weights_do_not_add():
    receipt = calculate(preset_request("tied-faces"), budget="quick")
    detail = next(c for c in receipt["counterarguments"] if c["id"] == "tied-coefficient")["detail"]
    assert "every tied term enters the coefficient" not in detail
    assert "tied terms add inside one weight, and terms that tie at different weights do not add" in detail


def test_theorem_3_is_shown_beside_a_blocked_license():
    # The backend licenses 4/3 from its probe while its own homogeneity probe blocks, so the verdict is
    # only a candidate; Theorem 3 decides it and is shown beside it.
    receipt = calculate(SEPARATED_TIE_3D, budget="quick")
    answer = receipt["answer"]
    assert answer["backend_status"] == "licensed"
    assert answer["verdict"] == "unlicensed" and answer["gamma"] == "4/3"
    assert "homogeneity-probe blocks the backend's license" in answer["headline"]
    assert answer["theorem3"]["gamma"] == "4/3" and answer["prop_k"]["value"] == "1.29795220593"


def test_a_license_the_exact_face_data_contradict_is_not_a_license():
    # D = D* + R with a valley in D* and R = 2 c0 c1: the exact face data have a critical layer at q = 1 and no
    # qualified face, and Δ(s) = 0 for s <= 1, but measured edge orders of 2.00004 and 2.00008 made the backend
    # license q* = 0.99999 and 0.99998, that is Θ(s^102333) and Θ(s^51173).
    for base in ("-((x0-x1)**2+x0**2*(x0-x1)+x0**4+2*x0*x1)", "-((x0-x1+x0**2)**2+x0**6+2*x0*x1)"):
        receipt = calculate({"system": SQUARE, "base": base, "perturbation": "2*x0*x1"}, budget="quick")
        answer = receipt["answer"]
        assert answer["backend_status"] == "licensed" and receipt["certificate"]["agreement"]["q_star"] is False
        assert answer["verdict"] == "unlicensed" and answer["gamma"] is None and answer["q_star"] is None
        assert "the exact face data select no face below q = 1" in answer["headline"]


def test_a_blocked_license_is_not_a_license():
    # The curved valley D = (c0 - c1^2)^2 + c1^6, R = c1: the backend licensed Θ(s^4/3) from its homogeneity
    # probe although H2 fails exactly; along c0 = c1^2, sR - D = s c1 - c1^6, so Δ(s) >= (5/6)·6^(-1/5)·s^(6/5).
    request = {"system": SQUARE, "base": "-((x0-x1**2)**2+x1**6)", "perturbation": "x1"}
    receipt = calculate(request, budget="quick")
    effects = {c["id"]: c["effect"] for c in receipt["counterarguments"]}
    assert receipt["answer"]["backend_status"] == "licensed" and effects["homogeneity-probe"] == "blocks"
    assert receipt["answer"]["verdict"] == "unlicensed"
    # No receipt keeps a license beside a counter-argument that blocks it.
    for name in ("cube-3d", "tied-faces", "tilted-simplex"):
        r = calculate(preset_request(name), budget="quick")
        assert not (r["answer"]["verdict"] == "licensed" and any(c["effect"] == "blocks" for c in r["counterarguments"]))


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_browser_engine_gives_the_same_prop_k_constants():
    requests = [preset_request(n) for n in PROP_K_ON_PRESETS] + [SIGNED_3D, SEPARATED_TIE_3D, _separated_tie("1/100")]
    requests += [json.loads((TAPE / f"{n}.json").read_text(encoding="utf-8"))["input"] for n in ("absorption-broken", "absorption-far")]
    for request, law in zip(requests, _browser([{"mode": "germ", "request": r} for r in requests])):
        python = germ_law(request)
        assert law.get("constant") == python.get("constant"), request
    answers = _browser([{"mode": "answer", "request": r} for r in requests])
    for request, answer in zip(requests, answers):
        python = calculate(request, budget="quick")["answer"]
        if python["verdict"] != "licensed":  # the browser has no backend, so a licensed verdict reads otherwise there
            assert answer["prop_k"] == python["prop_k"], request


def germ_law(request):
    from gitcalculator.germ import germ
    return germ(request)["theorem3"]


def test_the_tape_reports_germ_drift(tmp_path):
    source = TAPE / "interior-zero.json"
    stored = json.loads(source.read_text(encoding="utf-8"))
    stored["germ"]["theorem3"]["status"] = "law"
    (tmp_path / "interior-zero.json").write_text(json.dumps(stored), encoding="utf-8")
    (row,) = verify(tmp_path)
    assert not row["unchanged"] and any(line.startswith("germ.theorem3.status") for line in row["drift"])


def test_the_tape_records_only_exact_coefficients():
    for path in sorted(TAPE.glob("*.json")):
        coefficient = json.loads(path.read_text(encoding="utf-8"))["answer"]["coefficient"]
        assert coefficient is None or set(coefficient) == {"exact", "source"}, path.name
    assert json.loads((TAPE / "signed-channel.json").read_text(encoding="utf-8"))["answer"]["coefficient"]["exact"] == "1/432"


def test_exact_toolkit():
    assert X.curvature(X.parse("-((x0+x1-1)**2 + x0**4)", 2)) == "concave"
    assert X.curvature(X.parse("-(x0**2+x0*x1+x1**2)", 2)) == "unknown"
    assert X.total_degree(X.parse("x0*x1**3 - 2/3", 2)) == 4 and X.total_degree(X.parse("exp(x0)", 1)) is None
    assert X.feasible([[1, 0], [-1, 0]], [1, 0]) and not X.feasible([[1, 0], [-1, 0]], [1, -2])
    assert sorted(X.vertices([[-1, 0], [0, -1], [1, 1]], [0, 0, 1])) == [(0, 0), (0, 1), (1, 0)]
    with pytest.raises(X.UnsafeExpression):
        X.parse("__import__('os')", 1)
    value = Fraction(1, 3)
    assert Fraction(floor_decimal(value)) <= value < Fraction(floor_decimal(value)) + Fraction(1, 10**12)


def test_expansion_agrees_with_evaluation():
    """A polynomial of total degree at most d that vanishes at every (i, j) with i + j <= d is zero. So evaluation at
    these points decides whether an expansion is right, without multiplying anything out."""
    rng = random.Random(64)

    def expression(depth):
        if not depth:
            return rng.choice(["x0", "x1", "x0", "x1", "3", "1/2", "0.25"])
        a, b = expression(depth - 1), expression(rng.randrange(depth))
        return rng.choice([f"({a} + {b})", f"({a} - {b})", f"({a})*({b})", f"-({a})", f"({a})/4", f"({a})**{rng.randrange(4)}"])

    def number():
        return Fraction(rng.choice([-3, -2, -1, 1, 2, 3]), rng.randint(1, 3))

    texts = [text for text in (expression(3) for _ in range(150)) if X.total_degree(X.parse(text, 2)) <= 8]
    assert len(texts) > 100
    for text in texts:
        tree, chart = X.parse(text, 2), [{(0, 0): number(), (1, 0): number(), (0, 1): number()} for _ in range(2)]
        expansion, degree = X.expand(tree, chart, 2), X.total_degree(tree)
        assert max(map(sum, expansion), default=0) <= degree and all(expansion.values()), text
        for c in ((i, j) for i in range(degree + 1) for j in range(degree + 1 - i)):
            assert X.poly_evaluate(expansion, c) == X.evaluate_exact(tree, [X.poly_evaluate(p, c) for p in chart]), text
    for text in ("exp(x0)", "pi*x0", "x0/x1", "x0**-1", "x0**0.5"):
        with pytest.raises(X.NotExact):
            X.expand(X.parse(text, 2), chart, 2)


def test_command_line_prints_a_json_receipt_and_checks_witnesses():
    out = io.StringIO()
    with redirect_stdout(out):
        code = main(["calc", "--preset", "tilted-simplex", "--budget", "quick", "--json"])
    assert code == 0 and json.loads(out.getvalue())["answer"]["verdict"] == "proved"
    with redirect_stdout(io.StringIO()):
        assert main(["counter"]) == 0


def test_command_line_applies_an_observed_exponent_to_a_preset():
    """Regression: --observed was dropped whenever --preset was given."""
    out = io.StringIO()
    with redirect_stdout(out):
        main(["calc", "--preset", "tilted-simplex", "--observed", "2", "--budget", "quick", "--json"])
    receipt = json.loads(out.getvalue())
    assert receipt["input"]["observed_exponent"] == 2.0
    inverse = next(c for c in receipt["counterarguments"] if c["id"] == "inverse-tolerance")
    assert inverse["effect"] == "caveat" and "no_face_match" in inverse["detail"]


# --- the browser engine against the Python implementation ---------------------------

NODE = shutil.which("node")
SQUARE = "([[-1,0],[0,-1],[1,0],[0,1]], [0,0,1,1])"
DESIGNS = [(SIMPLEX, "-((x0+x1-1)**2 + x0**4)", "3/2"), (SQUARE, "-(x0**4+x1**6)", "3/2")]
SWEEPS = [(SQUARE, "-(x0**4 + x1**2)", "(t - 1/3)*x0 + x1", "-1", "1"),
          (SQUARE, "-(x0**4+x1**4)", "-x0**2 + t*x0*x1 - x1**2", "0", "4")]
ATTACKS = [(SIMPLEX, "-((x0+x1-1)**2 + x0**4)", "x0**2"), (SQUARE, "-(x0**4+x1**4)", "x0+x1**2")]


def _browser(jobs):
    # Node writes UTF-8; without an encoding, text mode decodes with the locale's (cp1252 on Windows).
    completed = subprocess.run([NODE, str(ROOT / "tests" / "engine_conformance.js")], input=json.dumps(jobs),
                               capture_output=True, encoding="utf-8", timeout=300, check=True)
    results = json.loads(completed.stdout)
    assert not [r for r in results if "error" in r], results
    return results


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_matches_the_python_certificate_on_every_preset():
    from gitcalculator.certify import certify
    from gitcalculator.modes import outcome
    from gitcalculator.presets import PRESETS
    names = sorted(PRESETS)
    results = _browser([{"mode": "solve", "request": preset_request(n)} for n in names])
    for name, js in zip(names, results):
        request = preset_request(name)
        python, _ = certify(request, {})
        assert js["status"] == python["status"], name
        assert (js["q_star"], js["gamma"]) == (python.get("q_star"), python.get("gamma")), name
        assert js["links"] == {link["id"]: link["status"] for link in python["links"]}, name
        python_outcome = outcome(request)
        if python_outcome["verdict"] == "proved-v22":
            assert js["curved"] == python_outcome["gamma"], name


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_matches_python_on_design_sweep_and_attack():
    from gitcalculator.modes import attack, design, sweep
    jobs = ([{"mode": "design", "request": {"system": s, "base": b, "target": t}} for s, b, t in DESIGNS]
            + [{"mode": "sweep", "request": {"system": s, "base": b, "perturbation": p, "from": lo, "to": hi}}
               for s, b, p, lo, hi in SWEEPS]
            + [{"mode": "attack", "request": {"system": s, "base": b, "perturbation": p}} for s, b, p in ATTACKS])
    results = iter(_browser(jobs))
    for system, base, target in DESIGNS:
        js, py = next(results), design(system, base, target)
        assert js["spectrum"] == [[e["q"], e["gamma"]] for e in py["spectrum"]]
        assert js["target"] == [py["target"]["achievable"], py["target"]["nearest_below"], py["target"]["nearest_above"]]
    for system, base, perturbation, lo, hi in SWEEPS:
        js, py = next(results), sweep(system, base, perturbation, lo, hi)
        assert [w[:2] for w in js["walls"]] == [[w["kind"], w["at"]] for w in py["walls"]]
        assert all(abs(a[2] - b["value"]) < 1e-9 for a, b in zip(js["walls"], py["walls"]))
        assert js["chambers"] == [[c["outcome"]["verdict"], c["outcome"]["gamma"]] for c in py["chambers"]]
    for system, base, perturbation in ATTACKS:
        js, py = next(results), attack(system, base, perturbation)
        assert js["base"] == [py["base"]["verdict"], py["base"]["gamma"]]
        assert js["mutations"] == [[m["kind"], m["outcome"]["verdict"], m["outcome"]["gamma"], m["changed"]] for m in py["mutations"]]


def _powers(n, d):
    """F = -(x0^2 + x1^d + ... ) and G = x0 on the unit cube in n dimensions, where the exponent is 2."""
    unit = [[int(i == j) for j in range(n)] for i in range(n)]
    return {"system": f"({[[-a for a in row] for row in unit] + unit}, {[0] * n + [1] * n})",
            "base": "-(x0**2" + "".join(f" + x{i}**{d}" for i in range(1, n)) + ")", "perturbation": "x0"}


# The chart identity used to be checked on a grid of (d+1)^n points, at most 4096. For each number of edges, the first
# degree lies just inside that limit and the second just outside. On the tilted simplex, d = 16 is just outside too.
HIGH_DEGREES = [(_powers(n, d), "2") for n, d in ((2, 63), (2, 64), (3, 15), (3, 16), (4, 7), (4, 8), (4, 64))] + [
    ({"system": "([[-1,0,0],[0,-1,0],[0,0,-1],[1,1,1]], [0,0,0,1])",
      "base": "-(x0**2 + x1**2 + (x0+x1+x2-1)**2)**8", "perturbation": "x0"}, "16/15")]


def test_the_chart_identity_is_proved_at_any_degree():
    from gitcalculator.certify import certify
    for asked, gamma in HIGH_DEGREES:
        certificate, _ = certify(asked, {})
        assert (certificate["status"], certificate["gamma"]) == ("theorem", gamma), asked
        assert {link["id"]: link["status"] for link in certificate["links"]}["transport"] == "exact", asked


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_matches_python_at_high_degrees():
    from gitcalculator.certify import certify
    results = _browser([{"mode": "certificate", "request": asked} for asked, _ in HIGH_DEGREES])
    for (asked, gamma), js in zip(HIGH_DEGREES, results):
        python, _ = certify(asked, {})
        assert (js["status"], js["gamma"]) == (python["status"], python["gamma"]) == ("theorem", gamma), asked
        assert js["links"] == {link["id"]: link["status"] for link in python["links"]}, asked


PULLED_BACK = {"system": SQUARE, "base": "-(x0**2 + x1**4)", "perturbation": "x0 + x1"}


def _failed_transport():
    """The end of the transport link's detail, when that link fails and stops the certificate."""
    from gitcalculator.certify import certify
    certificate, _ = certify(PULLED_BACK, {})
    (link,) = [link for link in certificate["links"] if link["id"] == "transport"]
    assert (link["status"], certificate["status"], certificate["conclusion"]) == ("failed", "incomplete", None)
    return link["detail"].partition("; ")[2]


@pytest.mark.parametrize("name, wrong", [("base", {(2, 0): -1, (0, 4): -2}), ("perturbation", {(1, 0): 2, (0, 1): 1}),
                                         ("perturbation", {(1, 0): 1}), ("perturbation", {(2, 0): 1, (0, 1): 1})],
                         ids=["F, coefficient", "G, coefficient", "G, missing term", "G, equal on the old grid"])
def test_a_wrong_pullback_from_the_compiler_is_caught(name, wrong, monkeypatch):
    """The compiler is checked, not trusted. F pulls back to -c0^2 - c1^4 and G to c0 + c1. The last mistake, c0^2 for
    c0, does not show at any point of {0, 1}^2, the grid that used to check a perturbation of degree 1."""
    from gitcalculator import certify
    compiler = certify.transport_ambient_polynomial
    monkeypatch.setattr(certify, "transport_ambient_polynomial", lambda text, vertex, generators: (
        SimpleNamespace(polynomial={s: Fraction(c) for s, c in wrong.items()}) if text == PULLED_BACK[name]
        else compiler(text, vertex, generators)))
    letter = {"base": "F", "perturbation": "G"}[name]
    assert _failed_transport() == f"expanding {letter}(Φ(c)) without the compiler gives other coefficients."


def test_a_wrong_value_at_the_vertex_is_caught(monkeypatch):
    """The compiler leaves out H(v). The evaluator supplies it, and the expansion's constant term must agree."""
    evaluate = X.evaluate_exact
    monkeypatch.setattr(X, "evaluate_exact", lambda tree, point: evaluate(tree, point) + 1)
    assert _failed_transport() == "expanding F(Φ(c)) and G(Φ(c)) without the compiler gives other coefficients."


def test_design_finds_the_quantized_spectrum_and_impossible_targets():
    from gitcalculator.modes import design
    result = design(SIMPLEX, "-((x0+x1-1)**2 + x0**4)", "3/2")
    assert [e["gamma"] for e in result["spectrum"]] == ["4/3", "2", "4"]
    assert result["slacks"][1]["expression"] == "1 - x0 - x1"
    assert result["target"]["achievable"] is False
    assert (result["target"]["nearest_below"], result["target"]["nearest_above"]) == ("4/3", "2")
    reachable = design(SIMPLEX, "-((x0+x1-1)**2 + x0**4)", "4/3")["target"]
    assert [(c["perturbation"], c["check"]["verdict"], c["check"]["gamma"]) for c in reachable["candidates"]] == [("x0", "proved", "4/3")]


def test_sweep_finds_exact_and_positivity_walls():
    from gitcalculator.modes import sweep
    exact = sweep(SQUARE, "-(x0**4 + x1**2)", "(t - 1/3)*x0 + x1", "-1", "1")
    assert [(w["kind"], w["at"]) for w in exact["walls"]] == [("coefficient", "1/3")]
    assert [c["outcome"]["gamma"] for c in exact["chambers"]] == ["2", "4/3"]
    positivity = sweep(SQUARE, "-(x0**4+x1**4)", "-x0**2 + t*x0*x1 - x1**2", "0", "4")
    # The form gains a double root at t = 2, so the positivity wall is exact and not a bracket.
    assert [(w["kind"], w["at"]) for w in positivity["walls"]] == [("coefficient", "0"), ("face form", "2")]
    # Below t = 2 the form is negative definite; the exact sign test proves zero response there.
    assert [c["outcome"]["verdict"] for c in positivity["chambers"]] == ["proved", "proved"]
    assert [c["outcome"]["gamma"] for c in positivity["chambers"]] == [None, "2"]


# One family for each way the outcome can change where no coefficient of G vanishes: (F, G, range, form walls).
FORM_WALLS = [
    ("-(x0**4+x1**4)", "t*x0**2 + x0*x1/2 - x1**2", ("-1", "1"), ["-1/16"]),  # a form along the base's own weights
    ("-(x0**4+x1**6)", "t*x0**2 + x0*x1/2 - x1**2", ("-1", "1"), ["-1/16"]),  # the same form along another line
    ("-(x0**6+x1**3)", "t*x0**2 + x0*x1/2 - x1**2", ("-1", "1"), ["-1/16"]),
    ("-(x0**6+x1**6)", "-x0**3 + t*x0**2*x1 + x0*x1**2/2 - x1**3", ("-1", "3"), [None]),  # irrational, near 1.4707
    ("-(x0**10+x1**10)", "-x0**4 + 6*x0**3*x1 - t*x0**2*x1**2 + 6*x0*x1**3 - x1**4", ("5", "20"), ["11"]),  # two at once
    ("-(x0**4+x1**4)", "-x0**2 + t*x0*x1 - x1**2", ("-4", "4"), ["2"]),  # the double root at t = -2 has z < 0: no wall
]


@pytest.mark.parametrize("base, family, span, expected", FORM_WALLS)
def test_every_chamber_of_a_fan_holds_at_the_points_inside_it(base, family, span, expected):
    from gitcalculator.modes import outcome, sweep
    fan = sweep(SQUARE, base, family, *span)
    assert [w["at"] for w in fan["walls"] if w["kind"] == "face form"] == expected
    assert not [w for w in fan["walls"] if w["kind"] == "outcome"]  # bisection found nothing the walls had missed
    for chamber in fan["chambers"]:
        lo, hi, said = Fraction(chamber["from"]), Fraction(chamber["to"]), chamber["outcome"]
        for z in (Fraction(1, 50), Fraction(3, 7), Fraction(49, 50)):  # none of them a point the fan sampled
            t = lo + (hi - lo) * z
            found = outcome({"system": SQUARE, "base": base, "perturbation": re.sub(r"\bt\b", f"({t})", family)})
            assert found["verdict"].startswith("proved") and said["verdict"].startswith("proved"), (family, str(t))
            assert found["gamma"] == said["gamma"], (family, str(t))


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_fan_has_the_same_form_walls_and_chambers():
    from gitcalculator.modes import sweep
    jobs = [{"mode": "sweep", "request": {"system": SQUARE, "base": b, "perturbation": g, "from": lo, "to": hi}}
            for b, g, (lo, hi), _ in FORM_WALLS]
    for (base, family, span, _), js in zip(FORM_WALLS, _browser(jobs)):
        python = sweep(SQUARE, base, family, *span)
        assert [w[:2] for w in js["walls"]] == [[w["kind"], w["at"]] for w in python["walls"]], family
        assert [w[2] for w in js["walls"]] == pytest.approx([w["value"] for w in python["walls"]]), family
        assert js["chambers"] == [[c["outcome"]["verdict"], c["outcome"]["gamma"]] for c in python["chambers"]], family


def test_a_form_that_loses_a_term_to_a_face_set_aside_is_also_searched():
    # -c1^3 (c0 - c1^2)^2 is set aside whatever t is, and takes c0^2 c1^3 out of the four-term form beside it.
    from types import SimpleNamespace
    from gitcalculator.modes import _forms
    aside, form = [(2, 3), (1, 5), (0, 7)], [(2, 3), (3, 2), (4, 1), (5, 0)]
    model = SimpleNamespace(dimension=2, weights=(Fraction(1, 9), Fraction(1, 9)))
    found = [set(f) for _, _, f in _forms(sorted(set(aside + form)), model, {(0, 1)})]
    assert set(form) in found and set(form[1:]) in found and set(aside) in found
    assert all(len(f) >= 3 for f in found)


def test_a_fan_on_three_edges_has_the_walls_of_the_face_that_the_edge_reduction_keeps():
    # x2 occurs only in the loss, so Criterion N decides the other two edges, on lines that the base's own
    # weights do not see. The walls and chambers are those of the same family on the square, in both engines.
    from gitcalculator.modes import sweep
    lifted = [(base.replace("-(", "-(x2**2+", 1), family, span) for base, family, span, _ in FORM_WALLS[1:4]]
    jobs = [{"mode": "sweep", "request": {"system": CUBE, "base": b, "perturbation": g, "from": lo, "to": hi}}
            for b, g, (lo, hi) in lifted]
    browser = _browser(jobs) if NODE else [None] * len(jobs)
    for (flat, family, span, expected), (base, _, _), js in zip(FORM_WALLS[1:4], lifted, browser):
        square, cube = sweep(SQUARE, flat, family, *span), sweep(CUBE, base, family, *span)
        assert [w["at"] for w in cube["walls"] if w["kind"] == "face form"] == expected, family
        assert [(w["kind"], w["at"], w["value"]) for w in cube["walls"]] == [(w["kind"], w["at"], w["value"]) for w in square["walls"]]
        chambers = [[c["outcome"]["verdict"], c["outcome"]["gamma"]] for c in cube["chambers"]]
        assert chambers == [[c["outcome"]["verdict"], c["outcome"]["gamma"]] for c in square["chambers"]], family
        assert all(verdict.startswith("proved") for verdict, _ in chambers), family
        if js:
            assert [w[:2] for w in js["walls"]] == [[w["kind"], w["at"]] for w in cube["walls"]] and js["chambers"] == chambers


def test_a_wall_on_three_edges_close_to_the_end_of_the_range_is_found():
    # -|x|^2 + t (x0 x1 + x1 x2 + x0 x2) is positive somewhere exactly for t > 1. Only the face with all three
    # edges sees that, so it has no exact wall; the samples near both ends catch it.
    from gitcalculator.modes import sweep
    cube = "([[-1,0,0],[0,-1,0],[0,0,-1],[1,0,0],[0,1,0],[0,0,1]], [0,0,0,1,1,1])"
    fan = sweep(cube, "-(x0**4+x1**4+x2**4)", "-x0**2-x1**2-x2**2+t*(x0*x1+x1*x2+x0*x2)", "19/20", "3")
    (wall,) = [w for w in fan["walls"] if w["kind"] == "outcome"]
    assert Fraction(wall["lo"]) <= 1 <= Fraction(wall["hi"])
    assert all(c["outcome"]["gamma"] is None for c in fan["chambers"] if Fraction(c["to"]) <= Fraction(wall["hi"]))


def test_the_fan_finds_every_real_root():
    from gitcalculator.modes import _roots
    F, rng = Fraction, random.Random(8)
    assert [r["at"] for r in _roots({0: F(1), 1: F(-2), 2: F(1)}, F(-3), F(3))] == [1]  # a double root: no sign change
    close = [F(1), F(1000001, 1000000)]  # far closer than any grid step
    assert [r["at"] for r in _roots({0: close[0] * close[1], 1: -sum(close), 2: F(1)}, F(-3), F(3))] == close
    assert [r["at"] for r in _roots({1: F(-1), 3: F(1)}, F(-1), F(1))] == [-1, 0, 1]  # both ends of the range count
    for _ in range(60):
        roots = [F(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(rng.randint(1, 4))]
        law = {0: F(rng.choice([-2, 1, 3]))}
        for r in [r for r in roots for _ in range(rng.randint(1, 2))] + [None] * rng.randint(0, 1):
            factor = {1: F(1), 0: -r} if r is not None else {2: F(1), 0: F(-2)}  # t - r, or t^2 - 2
            law = {k: sum((a * factor.get(k - i, 0) for i, a in law.items()), F(0)) for k in range(max(law) + max(factor) + 1)}
        found = _roots(law, F(-10), F(10))
        assert {r["at"] for r in found if "at" in r} == set(roots)
        assert all(r["lo"] ** 2 != 2 and (r["lo"] ** 2 - 2) * (r["hi"] ** 2 - 2) < 0 for r in found if "lo" in r)


def test_positive_point_decides_the_sign_on_the_half_line_exactly():
    F = Fraction
    assert X.positive_point({0: F(-1), 1: F(1, 2), 2: F(-1, 2)}) == (None, 0)          # negative definite
    assert X.positive_point({0: F(-1), 1: F(1), 2: F(-1, 4)}) == (None, 1)             # -(z/2 - 1)^2, the curve
    z, roots = X.positive_point({0: F(-1), 1: F(5, 6), 2: F(-1, 6)})                    # positive on (2, 3)
    assert roots == 2 and 2 < z < 3
    z, _ = X.positive_point({2: F(1), 3: F(-1)})                                       # z^2 (1 - z)
    assert 0 < z < 1
    assert X.positive_point({4: F(-1)}) == (None, 0)
    rng = random.Random(5)
    for _ in range(300):
        g = {k: F(rng.randint(-4, 4), rng.randint(1, 3)) for k in range(rng.randint(1, 6))}
        z, _ = X.positive_point(g)
        grid = [F(k, 64) for k in range(1, 64 * 8)]
        value = lambda x: sum(c * x ** k for k, c in g.items())
        if z is None:
            assert all(value(x) <= 0 for x in grid)
        else:
            assert z > 0 and value(z) > 0


def test_exact_sign_test_decides_the_quadratic_form_cells_the_monomial_test_refused():
    from gitcalculator.receipt import calculate
    cells = {("-1/2", "1/2"): ("proved", None), ("-1/4", "1"): ("proved", None),  # inside, and on the curve
             ("-1/6", "5/6"): ("proved", "2"), ("1/2", "1/2"): ("proved", "2")}
    for (t, u), (verdict, gamma) in cells.items():
        r = calculate({"system": SQUARE, "base": "-(x0**4+x1**4)",
                       "perturbation": f"({t})*x0**2 + ({u})*x0*x1 - x1**2"}, budget="quick")
        assert r["certificate"]["status"] in {"theorem", "zero_response"}, (t, u)
        assert r["answer"]["gamma"] == gamma, (t, u)


def test_attack_generates_counterexamples_and_keeps_the_control():
    from gitcalculator.modes import attack
    result = attack(SIMPLEX, "-((x0+x1-1)**2 + x0**4)", "x0**2")
    by_kind = {}
    for m in result["mutations"]:
        by_kind.setdefault(m["kind"], []).append(m)
    assert by_kind["control"][0]["changed"] is False
    assert by_kind["intrusion"][0]["outcome"]["gamma"] == "4/3"
    assert any(m["changed"] for m in by_kind["facet tilt"]) and not all(m["changed"] for m in by_kind["facet tilt"])


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_facets_match_exact_python_geometry():
    """The 3D picture draws facets the browser computes; Python recomputes them exactly."""
    from gitcalculator.certify import parse_system
    names = ("cube-3d", "pyramid-apex", "tilted-simplex")
    results = _browser([{"mode": "geometry", "request": preset_request(n)} for n in names])
    for name, js in zip(names, results):
        rows, rhs = parse_system(preset_request(name)["system"])
        corners = X.vertices(rows, rhs)
        expected = [[i for i, c in enumerate(corners) if X.dot(row, c) == b] for row, b in zip(rows, rhs)]
        assert js["facets"] == expected, name
    cube, pyramid, _ = results
    assert sorted(len(f) for f in cube["facets"]) == [4] * 6 and cube["simple"] and len(cube["active"]) == 3
    assert sorted(len(f) for f in pyramid["facets"] if len(f) >= 3) == [3, 3, 3, 3, 4]
    assert not pyramid["simple"] and len(pyramid["active"]) == 4


# --- proof sheets and the tape from GitHub ------------------------------------------

def _ghmath():
    import importlib.util
    spec = importlib.util.spec_from_file_location("ghmath", ROOT / "experiments" / "ghmath.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def every_receipt():
    from gitcalculator.presets import PRESETS
    return {name: calculate(preset_request(name), budget="quick") for name in sorted(PRESETS)}


def test_proof_sheets_render_on_github_and_pin_their_links(every_receipt):
    from gitcalculator.sheet import sheet
    check = _ghmath().check_text
    for name, receipt in every_receipt.items():
        markdown = sheet(receipt, repository="https://github.com/o/r", ref="abc123", calculator="https://o.github.io/r/")
        assert check(markdown) == [], (name, check(markdown))
        assert markdown.startswith(f"### {receipt['answer']['headline'].replace('>', chr(92) + '>').replace('~', chr(92) + '~')} · ")
        statuses = [line.split(" | ")[1] for line in markdown.splitlines() if line.startswith("| [")]
        assert statuses == [link["status"].replace("_", " ") for link in receipt["certificate"]["links"]], name
        assert "https://github.com/o/r/blob/abc123/docs/" in markdown and "https://o.github.io/r/?system=" in markdown
    proved = sheet(every_receipt["cube-3d"])
    assert "\\frac{1}{1 - \\tfrac{1}{6}} = \\tfrac{6}{5}" in proved
    assert "\\Delta(s) \\sim \\tfrac{1}{432}\\, s^{3}" in sheet(every_receipt["signed-sharp"])
    unpinned = sheet(every_receipt["cube-3d"], repository="https://github.com/o/r", ref="abc123", linkable=[])
    assert "/blob/" not in unpinned and "/commit/" not in unpinned  # nothing links where the files are not known to exist


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_the_browser_writes_the_same_proof_sheet(every_receipt):
    from gitcalculator.sheet import sheet
    from gitcalculator.presets import PRESETS
    options = [{}, {"repository": "https://github.com/o/r", "ref": "abc123", "calculator": "https://o.github.io/r/",
                    "linkable": ["docs/FORMAL_FACE_SELECTION.md"]}]
    jobs = [{"mode": "sheet", "receipt": r, "options": o} for r in every_receipt.values() for o in options]
    jobs += [{"mode": "solve-sheet", "request": preset_request(n), "options": options[1]} for n in sorted(PRESETS)]
    results = _browser(jobs)
    expected = [sheet(r, **o) for r in every_receipt.values() for o in options]
    assert [r["markdown"] for r in results[:len(expected)]] == expected
    check = _ghmath().check_text
    assert {n: check(r["markdown"]) for n, r in zip(sorted(PRESETS), results[len(expected):]) if check(r["markdown"])} == {}


def test_an_irrational_constant_of_v22_is_measured_and_typeset():
    """Regression: V.22's constant (3/28) * (1/7)**(4/3) stopped the receipt, and the sheet split it at its first slash."""
    from gitcalculator.sheet import sheet
    receipt = calculate({"system": SQUARE, "base": "-(x0**6+x1**7)", "perturbation": "-x0**2+x0*x1**2"}, budget="quick")
    assert receipt["answer"]["verdict"] == "proved-v22" and receipt["answer"]["coefficient"]["exact"] == "(3/28) * (1/7)**(4/3)"
    (measured,) = [v for v in receipt["measurement"]["verdicts"] if v["id"] == "curved"]
    assert measured["verdict"] == "consistent" and measured["coefficient_ratio"] == pytest.approx(1, abs=0.01)
    markdown = sheet(receipt)
    assert "\\Delta(s) \\sim \\tfrac{3}{28} \\cdot \\big(\\tfrac{1}{7}\\big)^{4/3}\\, s^{7/3}" in markdown
    assert _ghmath().check_text(markdown) == []
    if NODE:
        assert _browser([{"mode": "sheet", "receipt": receipt}])[0]["markdown"] == markdown


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_the_browser_runner_is_read_as_utf8_whatever_the_locale(every_receipt, monkeypatch):
    """Regression: on Windows the runner's UTF-8 output was decoded as cp1252, so "·" arrived as "Â·".
    Here every platform's locale encoding is cp1252; text mode asks for it on Python 3.11 and later."""
    import locale
    from gitcalculator.sheet import sheet
    receipt = every_receipt["cube-3d"]
    expected = sheet(receipt)
    monkeypatch.setattr(locale, "getencoding", lambda: "cp1252", raising=False)
    [result] = _browser([{"mode": "sheet", "receipt": receipt}])
    assert result["markdown"] == expected


def test_command_line_prints_a_proof_sheet():
    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["calc", "--preset", "cube-3d", "--budget", "quick", "--markdown"]) == 0
    text = out.getvalue()
    assert text.startswith("### Δ(s) = Θ(s^6/5) · proved\n\n```math\n") and "python -m gitcalculator calc --system" in text


def test_command_line_prints_utf8_into_a_pipe():
    """Regression: piped or redirected on Windows, stdout used the ANSI code page, which has no γ or Δ."""
    pipe = io.TextIOWrapper(io.BytesIO(), encoding="cp1252")  # stdout as Windows opens it for a pipe
    with redirect_stdout(pipe):
        assert main(["calc", "--preset", "cube-3d", "--budget", "quick"]) == 0
    pipe.flush()
    assert "γ = 6/5" in pipe.buffer.getvalue().decode("utf-8")


def test_a_new_calculation_can_be_recorded_on_the_tape(tmp_path):
    from gitcalculator import tape
    request = {"system": SIMPLEX, "base": "-((x0+x1-1)**2 + x0**4)", "perturbation": "x0 + x1**3"}
    path = tape.record("orthant-check", request, tmp_path)
    stored = json.loads(path.read_text(encoding="utf-8"))
    assert stored["input"] == request and stored["name"] == "orthant-check"
    assert [row["unchanged"] for row in tape.verify(tmp_path)] == [True]
    with pytest.raises(SystemExit):
        main(["tape", "record", "Not A Name", "--system", SIMPLEX, "--base", "-x0", "--perturbation", "x0"])
    with pytest.raises(SystemExit):
        main(["tape", "record", "two-inputs-missing", "--system", SIMPLEX])


# --- the phase map ----------------------------------------------------------------------

def test_phase_map_finds_the_chambers_and_exact_coefficient_laws():
    from gitcalculator.modes import phase_map
    from gitcalculator.presets import MAP_PRESETS
    family = MAP_PRESETS["two-edges"]
    result = phase_map(family["system"], family["base"], family["perturbation"], resolution=6)
    shares = {(o["verdict"], o["gamma"], o["winners"]): o["cells"] for o in result["outcomes"]}
    assert shares == {("proved", None, ""): 9, ("proved", "4/3", "{c0}"): 18, ("proved", "2", "{c1}"): 9}
    assert {law["monomial"]: law["terms"] for law in result["laws"]} == {"c0": {"1,0": "1"}, "c1": {"0,1": "1"}}
    channel = MAP_PRESETS["signed-channel"]
    curved = phase_map(channel["system"], channel["base"], channel["perturbation"], resolution=4)
    assert {(o["verdict"], o["gamma"]) for o in curved["outcomes"]} == {("proved", None), ("proved-v22", "3"), ("proved", "6")}
    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["map", "--preset", "two-edges", "--resolution", "4"]) == 0
    assert "A  Δ(s) = 0 for small s (proved)" in out.getvalue() and "a(t, u) = t" in out.getvalue()


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_phase_map_matches_python_cell_for_cell():
    from gitcalculator.modes import phase_map
    from gitcalculator.presets import MAP_PRESETS
    names = sorted(MAP_PRESETS)
    requests = [dict(system=MAP_PRESETS[n]["system"], base=MAP_PRESETS[n]["base"], perturbation=MAP_PRESETS[n]["perturbation"],
                     t_from="-1", t_to="1", u_from="-1", u_to="1", resolution=8) for n in names]
    for name, request, js in zip(names, requests, _browser([{"mode": "map", "request": r} for r in requests])):
        python = phase_map(request["system"], request["base"], request["perturbation"], resolution=8)
        cells = [[o["verdict"], o["gamma"], o["winners"]] for o in (python["outcomes"][k] for k in python["grid"])]
        assert js["cells"] == cells, name
        assert js["laws"] == {law["monomial"]: law["terms"] for law in python["laws"]}, name


# --- conjectures -------------------------------------------------------------------------

def test_conjecture_rules_are_a_small_safe_language():
    from gitcalculator.conjecture import NONE, UNKNOWN, RuleError, evaluate, parse_rule
    features = {"face_gamma": Fraction(6), "curved_gamma": Fraction(3), "t": Fraction(-1, 2), "u": Fraction(1, 4), "isolated": True}
    run = lambda rule: evaluate(parse_rule(rule), features)
    assert run("min(face_gamma, curved_gamma)") == 3 and run("1/(1 - 1/4)") == Fraction(4, 3)
    assert run("if(t < 0 and u*u <= -4*t, none, face_gamma)") is NONE
    assert run("min(none, 2)") == 2 and run("max(none, 2)") is NONE  # zero response is an infinite exponent
    assert run("min(ambient_gamma, face_gamma)") == 6 and run("ambient_gamma + 1") is UNKNOWN
    assert run("if(known(ambient_gamma), 2, 3)") == 3 and run("2^-1") == Fraction(1, 2)
    for bad in ["import os", "__class__", "face_gamma.real", "min()", "if(1, 2)", "open('x')", "x" * 3000]:
        with pytest.raises(RuleError):
            parse_rule(bad)


def test_conjectures_meet_theorems_and_certified_witnesses():
    from gitcalculator import conjecture as C
    names = ["tilted-simplex", "signed-sharp", "tied-maximizers", "critical-layer"]
    fastest = C.run({"rule": "min(face_gamma, curved_gamma)"}, {"kind": "presets", "names": names}, "quick")
    verdicts = {i["label"]: i["verdict"] for i in fastest["instances"]}
    assert verdicts == {"tilted-simplex": "agrees", "signed-sharp": "agrees", "tied-maximizers": "contradicted",
                        "critical-layer": "no claim"}
    assert fastest["status"] == "contradicted"
    ambient = C.run({"rule": "ambient_gamma"}, {"kind": "presets", "names": names[:2]}, "quick")
    assert ambient["status"] == "refuted" and "proves γ = 4/3" in ambient["instances"][0]["detail"]
    # every witness is re-checked here from the input alone, in exact arithmetic
    item = next(i for i in fastest["instances"] if i["verdict"] == "contradicted")
    from gitcalculator.certify import certify
    _, model = certify(item["input"], {})
    x = [Fraction(v) for v in item["witness"]["x"]]
    assert all(sum(a * xi for a, xi in zip(row, x)) <= b for row, b in zip(model.rows, model.rhs))
    s = X.to_fraction(item["witness"]["s"])
    gain = (X.evaluate_exact(model.base_tree, x) - model.base_at_vertex
            + s * (X.evaluate_exact(model.perturbation_tree, x) - model.perturbation_at_vertex))
    assert gain >= X.to_fraction(item["witness"]["lower_bound"]) > 0


def test_recorded_conjectures_hold_and_their_sheets_render_on_github():
    from gitcalculator import conjecture as C
    if not any(C.FOLDER.glob("*.json")):
        pytest.skip("no recorded conjectures")
    assert {row["name"]: row["changed"] for row in C.verify() if not row["unchanged"]} == {}
    check = _ghmath().check_text
    for stored in C.recorded():
        markdown = C.sheet(stored, calculator="https://o.github.io/r/")
        assert check(markdown) == [], stored["name"]
        assert markdown.startswith(f"### Conjecture: {stored['title']} · {C.STATUS_TEXT[stored['status']]}")


def test_command_line_tests_a_conjecture():
    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["conjecture", "test", "--rule", "if(isolated, min(face_gamma, curved_gamma), unknown)", "--budget", "quick"]) == 0
    assert "REFUTED BY A THEOREM" in out.getvalue()  # Lemma A, at the loss-absorption preset
    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["conjecture", "test", "--rule", "if(isolated and (principal or loss_mixed_q >= 1), min(face_gamma, curved_gamma), unknown)",
                     "--budget", "quick"]) == 0
    # Criterion N now decides cross-term, so every claim of the rule falls on a decided input.
    assert "All 9 claims fall on inputs that an established theorem decides" in out.getvalue()
    with pytest.raises(SystemExit):
        main(["conjecture", "test", "--rule", "__import__('os')"])


def test_a_family_records_only_the_parameters_its_perturbation_uses():
    out = io.StringIO()
    with redirect_stdout(out):
        assert main(["conjecture", "test", "--rule", "face_gamma", "--system", SQUARE, "--base", "-(x0**6+x1**6)",
                     "--perturbation", "-x0**3 + x0*x1**3 + t*x1**5", "--t-from", "0", "--t-to", "1",
                     "--points", "2", "--budget", "quick", "--json"]) == 0
    corpus = json.loads(out.getvalue())["corpus"]
    assert corpus["t"] == ["0", "1"] and "u" not in corpus


# --- Lemma A: absorption by the loss ------------------------------------------------

ABSORBING = "-(x0**4+x1**4+x0*x1)"


def test_lemma_a_proves_zero_response_where_the_face_law_cannot():
    from gitcalculator.certify import certify
    links = lambda cert: {l["id"]: l for l in cert["links"]}
    for perturbation, pair in (("x0*x1", "c0·c1 by c0·c1"), ("x0*x1**2", "c0·c1^2 by c0·c1"), ("x0*x1 - x0**2", "c0·c1 by c0·c1")):
        cert, model = certify({"system": SQUARE, "base": ABSORBING, "perturbation": perturbation}, {})
        found = links(cert)
        assert cert["status"] == "zero_response" and found["H2"]["status"] == "failed", perturbation
        assert found["absorption"]["status"] == "exact" and found["absorption"]["values"] == {"pairs": [pair], "s0": "1"}
        # the inequality itself, at sample points of the box: s·R ≤ D for s ≤ s0 = 1
        for c in ((Fraction(1, 2), Fraction(1, 3)), (Fraction(1, 10), Fraction(1)), (Fraction(1), Fraction(1))):
            assert X.poly_evaluate(model.gain, c) <= X.poly_evaluate(model.loss, c)
    for base, perturbation in ((ABSORBING, "x0"), (ABSORBING, "x0+x1"), ("-(x0**2+x0*x1+x1**2)", "x0"), ("-(x0**2-x0*x1+x1**2)", "x0*x1")):
        cert, _ = certify({"system": SQUARE, "base": base, "perturbation": perturbation}, {})
        assert cert["status"] != "zero_response" and "absorption" not in links(cert), (base, perturbation)
    receipt = calculate({"system": SQUARE, "base": ABSORBING, "perturbation": "x0*x1"}, budget="quick")
    assert receipt["answer"]["verdict"] == "proved" and "Lemma A" in receipt["answer"]["meaning"]
    assert effects(receipt)["loss-absorption"] == "averted" and effects(receipt)["empty-not-zero"] == "averted"
    assert effects(calculate(preset_request("cross-term"), budget="quick"))["loss-absorption"] == "averted"


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_runs_theorem_3_as_the_python_layer_does():
    from gitcalculator.germ import germ
    stored = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(TAPE.glob("*.json"))]
    requests = [s["input"] for s in stored]
    for request, law in zip(requests, _browser([{"mode": "germ", "request": r} for r in requests])):
        assert law == germ(request)["theorem3"], request
    # Beside the answer, never in it: the browser's verdict and gamma stay the certificate's own.
    undecided = [_on_the_cube(name) for name in sorted(THEOREM3_BESIDE)] + [SEXTIC_ON_THE_CUBE]
    for request, answer in zip(undecided, _browser([{"mode": "answer", "request": r} for r in undecided])):
        python = calculate(request, budget="quick")["answer"]
        assert answer["theorem3"] == python["theorem3"] and "Theorem 3" not in answer["headline"], request
        assert answer["gamma"] == python["gamma"] or python["verdict"] == "refused", request


PLATEAU = {"system": SQUARE, "base": "-(x0**4 + x1**3)", "perturbation": "1/100*x0**2 - 1*x0**3"}


def test_a_contradiction_that_fades_at_smaller_s_is_not_reported():
    # The maximizer sits near x0 = 0.0066 for s >= 1e-3, so bounds grow like s^1.56 there; gamma = 2 holds below.
    receipt = calculate(PLATEAU, budget="quick")
    m = receipt["measurement"]
    assert receipt["answer"]["verdict"] == "proved" and receipt["answer"]["gamma"] == "2"
    assert m["deepened"]["cleared"] == ["backend"] and {v["verdict"] for v in m["verdicts"]} == {"consistent"}
    assert "faded" in m["verdicts"][0]["detail"]


def test_a_persistent_contradiction_is_still_reported():
    m = calculate(preset_request("tied-maximizers"), budget="quick")["measurement"]
    assert m["deepened"]["cleared"] == [] and m["verdicts"][0]["verdict"] == "contradicted"
    assert "persists" in m["verdicts"][0]["detail"]


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_deepens_before_a_contradiction():
    completed = subprocess.run([NODE, "-e", (
        "const fs=require('fs'),path=require('path'),vm=require('vm');"
        "for (const f of ['engine.js','modes.js']) vm.runInThisContext(fs.readFileSync(path.join(process.argv[1],f),'utf8'),{filename:f});"
        "const r=globalThis.GitCalc.solve(JSON.parse(process.argv[2]),{budget:'quick'});"
        "process.stdout.write(JSON.stringify({verdict:r.answer.verdict,deepened:r.measurement.deepened,"
        "verdicts:r.measurement.verdicts.map(v=>v.verdict)}));"), str(ROOT / "gitcalculator" / "web"), json.dumps(PLATEAU)],
        capture_output=True, encoding="utf-8", timeout=120, check=True)
    js = json.loads(completed.stdout)
    python = calculate(PLATEAU, budget="quick")["measurement"]["deepened"]
    assert js["verdict"] == "proved" and js["verdicts"] == ["consistent"]
    assert (js["deepened"]["from"], js["deepened"]["to"]) == (python["from"], python["to"]) and len(js["deepened"]["cleared"]) == 1


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_applies_lemma_a_identically():
    from gitcalculator.certify import certify
    cases = [(ABSORBING, g) for g in ("x0*x1", "x0*x1**2", "x0*x1 - x0**2", "x0", "x0+x1")] + [("-(x0**2+x0*x1+x1**2)", "x0")]
    requests = [{"system": SQUARE, "base": b, "perturbation": g} for b, g in cases]
    for request, js in zip(requests, _browser([{"mode": "certificate", "request": r} for r in requests])):
        python, _ = certify(request, {})
        assert js["status"] == python["status"], request
        assert js["links"] == {l["id"]: l["status"] for l in python["links"]}, request
        mine = next((l for l in python["links"] if l["id"] == "absorption"), None)
        assert (js["absorption"] or {}).get("detail") == (mine or {}).get("detail"), request
        assert (js["absorption"] or {}).get("values") == (mine or {}).get("values"), request
        assert dict(js["counters"])["loss-absorption"] in {"averted", "caveat", "clear"}


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_browser_engine_decides_two_variable_face_signs_identically():
    from gitcalculator.certify import certify
    perturbations = ["(-1/2)*x0**2 + (1/2)*x0*x1 - x1**2", "(-1/4)*x0**2 + x0*x1 - x1**2",
                     "(-1/6)*x0**2 + (5/6)*x0*x1 - x1**2", "-(x0-x1)**2+x0**3", "-x0**2 + 2*x0*x1 - x1**2",
                     "(1/10)*x0*x1 - 2*x1**2", "x0**2*x1 - 3*x0*x1**2 + x1**3"]
    requests = [{"system": SQUARE, "base": "-(x0**4+x1**4)", "perturbation": g} for g in perturbations]
    for request, js in zip(requests, _browser([{"mode": "certificate", "request": r} for r in requests])):
        python, _ = certify(request, {})
        assert js["status"] == python["status"], request
        assert js["links"] == {l["id"]: l["status"] for l in python["links"]}, request
    effects = {r["perturbation"]: dict(js["counters"])["interior-zero"]
               for r, js in zip(requests, _browser([{"mode": "certificate", "request": r} for r in requests]))}
    assert effects["-(x0-x1)**2+x0**3"] == "averted"  # a zero inside the face, and the envelope open: Criterion N
    assert effects["(-1/4)*x0**2 + x0*x1 - x1**2"] == "averted"  # the curve: a zero, but R <= 0 everywhere


# --- counter-arguments beside a proved answer ----------------------------------------

LEMMA_A = "Lemma A (absorption by the loss)"
# The recorded answers that the face law of the whole vertex does not prove: the theorem that does, and the
# counter-arguments that must say so.
OTHER_PROOFS = {
    "absorption-broken": ("Criterion N", {"homogeneity-probe", "loss-absorption"}),
    "absorption-far": ("Criterion N", {"homogeneity-probe", "loss-absorption"}),
    "absorption-shared": ("Criterion N", {"homogeneity-probe", "loss-absorption"}),
    "absorption-slow": ("Criterion N", {"homogeneity-probe", "loss-absorption"}),
    "cross-term": ("Criterion N", {"homogeneity-probe", "loss-absorption"}),
    "interior-zero": ("Criterion N", {"signed-channel", "interior-zero", "empty-not-zero"}),
    "loss-absorption": (LEMMA_A, {"homogeneity-probe"}),
    "signed-channel": ("V.22", {"signed-channel", "empty-not-zero"}),
    "curved-cancellation": ("V.22", {"signed-channel", "empty-not-zero"}),
    "signed-sharp": ("V.22", {"signed-channel", "signed-sharp"}),
    "unit cube": ("the face law after the edge reduction", {"homogeneity-probe", "loss-absorption"}),
}
# Proofs that no recording shows: system, base, perturbation, exponent, theorem, counter-arguments.
UNRECORDED_PROOFS = {
    "Lemma A, signed terms": (SQUARE, ABSORBING, "x0*x1 - 3*x0**2 - 3*x1**2 + x0**2*x1", None, LEMMA_A,
                              {"signed-channel", "homogeneity-probe"}),
    "Lemma A, tied terms": (SQUARE, ABSORBING, "x0**2*x1 + x0*x1**2", None, LEMMA_A, {"homogeneity-probe"}),
    "V.22 on the cube": (CUBE, "-(x0**6+x1**6+x2**2+x0*x2)", "-x0**2+x0*x1**2-x2", "3", "V.22 after the edge reduction",
                         {"signed-channel", "empty-not-zero", "homogeneity-probe"}),
    "V.22 on the cube, a face qualifies": (
        CUBE, "-(x0**6+x1**6+x2**2+x0*x2)", "-x0**2+x0*x1**2+x1**5-x2", "3", "V.22 after the edge reduction",
        {"signed-channel", "signed-sharp", "homogeneity-probe", "loss-absorption"}),
    "V.22 on the cube, no face table": (CUBE, "-(x0**6+x1**6+x2)", "-x0**2+x0*x1**2-x2", "3",
                                        "V.22 after the edge reduction", {"homogeneity-probe"}),
    "Criterion N on the cube": (CUBE, "-(x0**4+x1**4+x0*x1+x2**4)", "x0*x1+x1**3", "4", "Criterion N after the edge reduction",
                                {"homogeneity-probe", "loss-absorption"}),
    "Lemma 2 on the cube": (CUBE, "-(x0**4+x1**4+x2**2)", "-(x0-x1)**2-x2", None, "Lemma 2 after the edge reduction",
                            {"signed-channel", "interior-zero"}),
    "tied faces on the cube, no face table": (CUBE, "-(x0**4+x1**4+x2)", "x0+x1-x2", "4/3",
                                              "the face law after the edge reduction", {"homogeneity-probe"}),
}
# Nothing proves these: a loss with a negative term leaves Hypothesis 0 open. They keep every warning.
OPEN_ANSWERS = {
    "touching zero": (SQUARE, "-(x0**4+x1**4-x0**3*x1**2/3)", "-(x0-x1)**2+x0**3"),
    "signed terms": (SQUARE, "-(x0**6+x1**6-x0**3*x1**4/2)", "-x0**2+x0*x1**2+x1**5"),
    "mixed loss": (SQUARE, "-(x0**4+x1**6-x0**2*x1/2)", "x0*x1"),
}


class _Predictor:
    """The backend with a fixed answer in place of its slow numerical search, on which no proof rests; V.22 still runs."""

    def __init__(self, answer):
        self.real, self.answer = backend(), answer

    def handle(self, request):
        return self.real.handle(request) if request.get("operation") else self.answer


def _request(system, base, perturbation, *_):
    return {"system": system, "base": base, "perturbation": perturbation}


@pytest.fixture(scope="module")
def beside(every_receipt):
    """Every recorded calculation, the unit cube and the proofs that no recording shows, and answers left open."""
    from gitcalculator import receipt as R
    recorded = {path.stem: json.loads(path.read_text(encoding="utf-8"))["input"] for path in sorted(TAPE.glob("*.json"))}
    recorded["unit cube"] = _request(CUBE, "-(x0**4 + x1**4 + x2**2 + x0*x2)", "x0*x1 - x2")
    receipts = {name: every_receipt.get(name) or calculate(request, budget="quick") for name, request in recorded.items()}
    receipts.update((name, calculate(_request(*case), budget="quick")) for name, case in OPEN_ANSWERS.items())
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(R, "_BACKEND", _Predictor({"status": "refused"}))
        receipts.update((name, calculate(_request(*case), budget="quick")) for name, case in UNRECORDED_PROOFS.items())
    return receipts


def _proved(receipt):
    return receipt["answer"]["verdict"] in {"proved", "proved-v22"}


def _doubts(receipt):
    """What stands against a proved answer: a block, a warning about the proof itself, or another answer."""
    gamma = receipt["answer"]["gamma"]
    answer = f"γ = {gamma}" if gamma else "Δ(s) = 0 for small s"
    about_the_reading = {"active-set", "critical-layer", "tied-coefficient", "finite-scale", "inverse-tolerance"}
    doubt = re.compile(r"not a theorem|not proved|No proved|only a candidate|withh[eo]ld|does not deliver|proves neither|"
                       r"does not separate|when dominated|yet certified|finite probe|assessment failed")
    stated = re.compile(r"(?:proves|the feasible chart gives|the same exponent) (γ = [\d/]+|Δ\(s\) = 0 for small s)")
    return [(c["id"], c["effect"], c["detail"]) for c in receipt["counterarguments"]
            if c["effect"] == "blocks" or (c["effect"] == "caveat" and c["id"] not in about_the_reading)
            or doubt.search(c["detail"]) or any(found != answer for found in stated.findall(c["detail"]))]


def test_no_counter_argument_doubts_a_proved_answer(beside):
    proofs = {**OTHER_PROOFS, **{name: case[4:] for name, case in UNRECORDED_PROOFS.items()}}
    assert {n: _doubts(r) for n, r in beside.items() if _proved(r) and _doubts(r)} == {}
    assert {n for n, r in beside.items() if not _proved(r)} == {"pyramid-apex", "tied-maximizers", *OPEN_ANSWERS}
    for name, receipt in beside.items():
        gamma = receipt["answer"]["gamma"]
        theorem, expected = proofs.get(name, (None, set()))
        ending = f"so the face law alone would not prove the answer; {theorem} proves "
        ending += f"γ = {gamma}." if gamma else "Δ(s) = 0 for small s."
        said = {c["id"]: c for c in receipt["counterarguments"] if "the face law alone" in c["detail"]}
        assert set(said) == expected, name
        assert all(c["effect"] == "averted" and c["detail"].endswith(ending) for c in said.values()), (name, said)
    assert {name: beside[name]["answer"]["gamma"] for name in UNRECORDED_PROOFS} == {n: c[3] for n, c in UNRECORDED_PROOFS.items()}
    guide = " ".join((ROOT / "docs" / "GITCALCULATOR.md").read_text(encoding="utf-8").replace("\n> ", " ").split())
    assert next(c for c in beside["interior-zero"]["counterarguments"] if c["id"] == "interior-zero")["detail"] in guide


def test_a_proof_that_is_not_the_face_law_is_not_read_off_the_winning_faces(beside):
    def text(name, counter):
        return next(c for c in beside[name]["counterarguments"] if c["id"] == counter)["detail"]
    # The face data, the ambient axes and the backend may all offer an exponent that the proof overrules.
    assert text("signed-sharp", "ambient-axes") == "Ambient axes would give γ = 6; V.22 proves γ = 3."
    assert text("loss-absorption", "ambient-axes") == f"Ambient axes would give γ = 2; {LEMMA_A} proves Δ(s) = 0 for small s."
    assert text("loss-absorption", "finite-scale") == "No exponent to scale."
    assert text("critical-layer", "tied-coefficient") == "The answer comes from Lemma 2, not from terms that tie at q*."
    assert text("signed-channel", "active-set") == "The answer comes from V.22, not from a leading face."
    assert text("Lemma A, tied terms", "tied-coefficient").startswith(f"The answer comes from {LEMMA_A}")
    # The face law after the edge reduction does read the faces, of the edges that are left if need be.
    assert text("unit cube", "active-set") == "The measured optimizer stays on the leading channel {c0, c1}."
    assert text("tied faces on the cube, no face table", "tied-coefficient").startswith("2 minimal winning face(s) tie at q*")
    observed = calculate(dict(preset_request("interior-zero"), observed_exponent=4), budget="quick")["counterarguments"]
    assert next(c for c in observed if c["id"] == "inverse-tolerance")["detail"].endswith(
        "The answer comes from Criterion N, not from a face degree.")


def test_an_answer_that_nothing_proves_keeps_its_warnings(beside, monkeypatch):
    from gitcalculator import receipt as R
    said = {(name, c["id"]): (c["effect"], c["detail"]) for name in OPEN_ANSWERS for c in beside[name]["counterarguments"]}
    for name, counter, effect, words in (
            ("touching zero", "signed-channel", "blocks", "so the license is withheld"),
            ("touching zero", "interior-zero", "blocks", "and the envelope is not proved."),
            ("touching zero", "isolation-probe", "caveat", "rests on a finite probe."),
            ("signed terms", "signed-sharp", "blocks", "A face qualifies with γ = 6, but a signed term below it is uncontrolled; "
                                                       "the qualified minimum is not a theorem here."),
            ("mixed loss", "loss-absorption", "caveat", "the face data's exponent is only a candidate"),
            ("mixed loss", "homogeneity-probe", "averted", "the backend also withholds the license.")):
        assert said[name, counter][0] == effect and words in said[name, counter][1], (name, counter, said[name, counter])
    # A wrong license that certified bounds contradict is no proved answer either, although the certificate has a proof.
    monkeypatch.setattr(R, "_BACKEND", _Predictor({"status": "licensed", "licensed": True, "answered": True,
                                                   "universality_class": {"response_exponent_label": "4"}}))
    tied = _request(*UNRECORDED_PROOFS["tied faces on the cube, no face table"])
    criterion, reduced = (calculate(request, budget="quick") for request in (
        {"system": SQUARE, "base": "-(x0**2+x0*x1+x1**2)", "perturbation": "x0+x1"}, tied))
    for receipt in criterion, reduced:
        assert (receipt["answer"]["verdict"], receipt["certificate"]["status"]) == ("contradicted", "theorem")
    assert criterion["certificate"]["basis"] == "Criterion N"
    assert {i: e for i, e in effects(criterion).items() if e in {"blocks", "caveat"}} == {
        "homogeneity-probe": "blocks", "loss-absorption": "caveat", "tied-coefficient": "caveat", "finite-scale": "caveat"}
    assert next(c for c in reduced["counterarguments"] if c["id"] == "active-set")["detail"].startswith("No proved leading channel")


@pytest.mark.skipif(NODE is None, reason="node is not installed")
def test_the_browser_prints_the_same_counter_arguments(beside):
    results = _browser([{"mode": "counters", "request": r["input"]} for r in beside.values()])
    for (name, receipt), js in zip(beside.items(), results):
        assert (receipt["answer"]["verdict"], receipt["answer"]["gamma"]) == (js["verdict"], js["gamma"]) or name in OPEN_ANSWERS
        differ = {c["id"]: c["detail"] for c in receipt["counterarguments"] if [c["effect"], c["detail"]] != js["counters"][c["id"]]}
        # The browser does not run the numerical backend. Beside a proof only its measured constant is missing there.
        if name in OPEN_ANSWERS:
            assert set(differ) <= {"ambient-axes", "empty-not-zero", "finite-scale", "homogeneity-probe", "isolation-probe"}, name
        else:
            assert set(differ) <= {"finite-scale"} and all("'backend'" in detail for detail in differ.values()), (name, differ)


def test_numbers_are_printed_as_javascript_prints_them():
    from gitcalculator.sheet import number
    assert [number(v) for v in (3.0, 0.955713, 1e20, 1.5e47, "4/3")] == ["3", "0.955713", "1" + "0" * 20, "1.5e+47", "4/3"]


def test_conjectures_count_claims_beyond_the_theorems_and_lemma_a_refutes_issue_33():
    from gitcalculator import conjecture as C
    restated = C.run({"rule": "if(isolated and principal, min(face_gamma, curved_gamma), unknown)"},
                     {"kind": "presets"}, "quick")
    assert restated["status"] == "theorems-only" and restated["claims"] == {"made": 8, "decided": 8, "beyond": 0, "beyond_verdicts": {}}
    assert "tests nothing beyond the theorems" in C.claims_text(restated) and "tests nothing beyond" in C.sheet(restated)
    corpus = {"kind": "inputs", "inputs": [
        {"label": "absorbed", "system": SQUARE, "base": ABSORBING, "perturbation": "x0*x1"},
        {"label": "cross-term", "system": SQUARE, "base": "-(x0**2+x0*x1+x1**2)", "perturbation": "x0"}]}
    issue = C.run({"rule": "if(isolated and not principal, face_gamma, unknown)"}, corpus, "quick")
    verdicts = {i["label"]: (i["prediction"], i["verdict"]) for i in issue["instances"]}
    assert issue["status"] == "refuted" and verdicts["absorbed"] == ("2", "refuted")
    assert "Lemma A (absorption by the loss) proves zero response" in issue["instances"][0]["detail"]
    refined = C.run({"rule": "if(isolated and not principal and loss_mixed_q >= 1, face_gamma, unknown)"}, corpus, "quick")
    assert [i["features"].get("loss_mixed_q") for i in refined["instances"]] == ["1/2", "1"]
    assert {i["label"]: i["verdict"] for i in refined["instances"]} == {"absorbed": "no claim", "cross-term": "agrees"}
    # Criterion N decides cross-term, so the refinement now only restates theorems.
    assert refined["status"] == "theorems-only" and refined["claims"]["beyond"] == 0
    no_mixed, _, _ = C.features({"system": SQUARE, "base": "-(x0**4+x1**2)", "perturbation": "x0"}, {})
    assert no_mixed["loss_mixed_q"] is C.NONE  # no mixed term: infinitely far above any degree


def test_a_curved_channel_refutes_the_unabsorbed_rule_on_the_sextic():
    from gitcalculator import conjecture as C
    stored = json.loads((C.FOLDER / "unabsorbed-fastest-channel.json").read_text(encoding="utf-8"))
    sextic = {"system": SQUARE, "base": "-(x0**6+x1**6)", "perturbation": "-x0**3 + x0*x1**3 + x1**5"}
    found, established, _ = C.features(sextic, {})
    assert C.evaluate(C.parse_rule(stored["rule"]), found) == 6
    assert established == {"gamma": 4, "by": "Criterion N"}  # the rule's 6 is refuted
    # The point x = (s/16, s^(2/3)/4) of the square, with s = sigma^3 so that it is
    # rational, gives Delta(s) >= s^4/4096: the response is not O(s^6).
    for t in (Fraction(1, 8), Fraction(1, 2), Fraction(1)):  # the family has t > 0
        for sigma in (Fraction(1), Fraction(1, 2), Fraction(1, 10), Fraction(1, 1000)):
            s = sigma**3
            x0, x1 = s / 16, sigma**2 / 4
            value = -(x0**6 + x1**6) + s * (-x0**3 + x0 * x1**3 + t * x1**5)
            assert value == s**4 / 2048 - s**6 / 16**6 + t * s * sigma**10 / 1024
            assert value >= s**4 / 4096
