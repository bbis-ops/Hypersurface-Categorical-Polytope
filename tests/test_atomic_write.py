"""
Saving state while another program has the file open.

Windows refuses to replace a file that anything else has open, and virus scanners
and sibling processes open freshly written files all the time. Every state writer
has to outlast a brief refusal, and a lasting one must not cost the old file.
"""

import json
import os
import sys
import threading
import time

import pytest

from categorical_polytope.adjudication import Ledger
from categorical_polytope.api_rate_limit import reserve_request
from experiments import migrate_corpus_schema, run_72h_verification


def save_ledger(path):
    Ledger(path=path).save()


def reserve_slot(path):
    reserve_request(path, base_interval=60, batch_size=8, now=1000)


def write_72h_state(path):
    run_72h_verification._write(path, {"cycle": 1})


def migrate_corpus(path):
    path.write_text('{"schema_version": 1, "records": []}', encoding="utf-8")
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(sys, "argv", ["migrate", "--corpus", str(path)])
        assert migrate_corpus_schema.main() == 0


@pytest.fixture
def refuse_replaces(monkeypatch):
    """Refuse the first `times` replaces the way Windows does, without really waiting."""
    real, attempts = os.replace, []

    def arm(times):
        def replace(src, dst):
            attempts.append(dst)
            if len(attempts) <= times:
                raise PermissionError(13, "Access is denied", str(src), 5, str(dst))
            real(src, dst)

        monkeypatch.setattr(os, "replace", replace)
        monkeypatch.setattr(time, "sleep", lambda seconds: None)
        return attempts

    return arm


@pytest.mark.parametrize("write", [save_ledger, reserve_slot, write_72h_state, migrate_corpus])
def test_every_state_writer_outlasts_a_brief_refusal(write, tmp_path, refuse_replaces):
    path = tmp_path / "state.json"
    attempts = refuse_replaces(3)

    write(path)

    assert len(attempts) == 4
    assert json.loads(path.read_text(encoding="utf-8"))
    assert not list(tmp_path.glob("*.tmp"))


def test_a_lasting_refusal_raises_and_keeps_the_old_corpus(tmp_path, refuse_replaces):
    ledger = Ledger(path=tmp_path / "corpus.json")
    ledger.state["backend"] = "old"
    ledger.save()

    ledger.state["backend"] = "new"
    refuse_replaces(10**9)
    with pytest.raises(PermissionError):
        ledger.save()

    assert Ledger.load(ledger.path).state["backend"] == "old"
    assert [p.name for p in tmp_path.iterdir()] == ["corpus.json"]


def test_save_waits_for_a_real_reader_to_close_the_corpus(tmp_path):
    # Nothing is faked here: on Windows the open reader itself causes WinError 5.
    ledger = Ledger(path=tmp_path / "corpus.json")
    ledger.save()
    ledger.state["backend"] = "new"

    reader = ledger.path.open(encoding="utf-8")
    closer = threading.Timer(0.2, reader.close)
    closer.start()
    try:
        ledger.save()
    finally:
        closer.join()

    assert Ledger.load(ledger.path).state["backend"] == "new"
