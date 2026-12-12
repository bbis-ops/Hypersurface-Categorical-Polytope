import json
import sys

from experiments import migrate_corpus_schema


def _v1_state():
    return {
        "schema_version": 1,
        "records": [{
            "law": "V.7",
            "name": "custom",
            "expr": "sigma",
            "base_expr": "",
            "status": "verified",
            "reason": "kept",
            "metrics": {"evidence": 1},
            "note": "",
        }],
    }


def _paths(directory, label):
    # The test's own temporary folder, not experiments/: on Windows, deleting a
    # file there just after writing it can be refused, which failed these tests.
    corpus = directory / f"{label}.json"
    return corpus, migrate_corpus_schema._backup_path(corpus)


def test_custom_corpus_gets_its_own_verified_backup(tmp_path, monkeypatch):
    corpus, backup = _paths(tmp_path, "custom_migration")
    original = _v1_state()
    corpus.write_text(json.dumps(original), encoding="utf-8")
    monkeypatch.setattr(sys, "argv", ["migrate", "--corpus", str(corpus)])

    assert migrate_corpus_schema.main() == 0

    assert json.loads(backup.read_text(encoding="utf-8")) == original
    assert json.loads(corpus.read_text(encoding="utf-8"))["schema_version"] == 2


def test_migration_refuses_unrelated_existing_backup(tmp_path, monkeypatch):
    corpus, backup = _paths(tmp_path, "conflicting_migration")
    corpus.write_text(json.dumps(_v1_state()), encoding="utf-8")
    backup.write_text(json.dumps({"different": True}), encoding="utf-8")
    monkeypatch.setattr(sys, "argv", ["migrate", "--corpus", str(corpus)])

    assert migrate_corpus_schema.main() == 2
    assert json.loads(corpus.read_text(encoding="utf-8"))["schema_version"] == 1
