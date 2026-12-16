"""Regression tests for the stage 039 control layer."""

import csv
import importlib.util
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "controls039", ROOT / "scripts/stage039/build_release.py"
)
release = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(release)
BASE = ROOT / "data/releases/amylodb-2026.12.03.graph1"
REVIEW = ROOT / "data/curation/001-003"


@pytest.fixture
def db():
    with closing(sqlite3.connect(":memory:")) as con:
        con.executescript("""
        CREATE TABLE assay_outcomes_030(observation_id,endpoint,label,
            PRIMARY KEY(observation_id,endpoint,label));
        INSERT INTO assay_outcomes_030 VALUES('test','amyloid_fibrils','conditional_negative');
        """)
        con.execute("PRAGMA foreign_keys=ON")
        con.executescript((release.HERE / "schema.sql").read_text())
        yield con


def insert(db, **updates):
    fields = [r[1] for r in db.execute("pragma table_info(control_review)")]
    row = dict.fromkeys(fields, "test")
    row.update(
        endpoint="amyloid_fibrils",
        wave="A",
        review_status="conditional_negative",
        source_label="conditional_negative",
        audit_reviewed=1,
        decision_applied=1,
        material_level="sequence",
        morphology_method="TEM",
        morphology_negative_verified=1,
        morphology_window_min=48,
        morphology_window_max=48,
        morphology_window_unit="h",
        input_sha256="0" * 64,
    )
    row.update(updates)
    db.execute(
        "INSERT INTO control_review VALUES (" + ",".join("?" for _ in fields) + ")",
        tuple(row.values()),
    )


@pytest.mark.parametrize(
    "bad",
    [
        {"morphology_window_min": None},
        {"morphology_window_max": 12},
        {"morphology_method": "ThT"},
        {"morphology_negative_verified": 0},
        {"material_level": "fraction"},
        {"material_level": "unresolved_preparation"},
        {"endpoint": "aggregation"},
        {"decision_applied": 0},
        {"sequence": None},
        {"applied_at": None},
    ],
)
def test_invalid_negative(db, bad):
    with pytest.raises(sqlite3.IntegrityError):
        insert(db, **bad)


@pytest.mark.parametrize(
    "level,applied,sequence",
    [("sequence", 1, 1), ("defined_construct", 1, 0), ("fraction", 0, 0)],
)
def test_scope(db, level, applied, sequence):
    extra = (
        {}
        if applied
        else {
            "wave": "C",
            "review_status": "DEFER",
            "decision_applied": 0,
            "applied_at": None,
        }
    )
    insert(db, material_level=level, **extra)
    assert db.execute("select count(*) from applied_fibril_controls").fetchone() == (
        applied,
    )
    assert db.execute("select count(*) from sequence_fibril_controls").fetchone() == (
        sequence,
    )


def test_failed_import_rolls_back_schema():
    with closing(sqlite3.connect(":memory:")) as con:
        with pytest.raises(ValueError, match="Column mismatch"):
            release.install(con, b"bad header", b"")
        assert not con.execute("SELECT name FROM sqlite_master").fetchall()


def test_refuse_overwrite_and_nested_output(tmp_path):
    for out in (tmp_path, tmp_path / "base/new", tmp_path / "review/new"):
        with pytest.raises(ValueError, match="fresh output"):
            release.build(tmp_path / "base", tmp_path / "review", out)


def test_untrusted_parent(tmp_path):
    (tmp_path / "SHA256SUMS").write_text("invalid")
    with pytest.raises(ValueError, match="Checksum"):
        release.build(tmp_path, tmp_path, tmp_path.with_name("unused"))


@pytest.mark.integration
def test_release_round_trip(tmp_path):
    if not BASE.exists() or not REVIEW.exists():
        pytest.skip("Requires local graph1 and frozen control packets")
    out = tmp_path / "release"
    other = tmp_path / "repeat"
    original = {p.name: release.sha(p) for p in BASE.iterdir() if p.is_file()}
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "registry.tsv").write_text("altered")
    with pytest.raises(ValueError, match="Checksum"):
        release.build(BASE, bad, out)
    assert not out.exists()
    release.build(BASE, REVIEW, out)
    release.build(BASE, REVIEW, other)
    assert original == {p.name: release.sha(p) for p in BASE.iterdir() if p.is_file()}
    assert (out / "SHA256SUMS").read_bytes() == (other / "SHA256SUMS").read_bytes()
    for line in (out / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ")
        assert release.sha(out / name) == digest
    with closing(
        sqlite3.connect((out / "amylodb.sqlite").as_uri() + "?mode=ro", uri=True)
    ) as con:
        con.execute(
            "ATTACH DATABASE ? AS parent",
            ((BASE / "amylodb.sqlite").as_uri() + "?mode=ro",),
        )
        query = (
            "SELECT * FROM {}reviewed_assays_036 ORDER BY observation_id,endpoint,label"
        )
        raw = con.execute(query.format("parent.")).fetchall()
        assert len(raw) == 218 and con.execute(query.format("")).fetchall() == raw
        assert con.execute("SELECT * FROM release_version").fetchall() == [
            (release.VERSION, 39)
        ]
        assert con.execute(
            "SELECT count(*) FROM applied_fibril_controls WHERE wave='C'"
        ).fetchone() == (0,)
        assert con.execute(
            "SELECT morphology_negative_verified,morphology_window_min FROM control_review WHERE observation_id='029:B2M54-screen'"
        ).fetchone() == (0, None)
        assert con.execute(
            "SELECT count(*) FROM morphology_points WHERE role='repeat' AND time=2 AND unit='weeks'"
        ).fetchone() == (2,)
        assert con.execute(
            "SELECT count(*) FROM sequence_fibril_controls WHERE wave='A'"
        ).fetchone() == (4,)
    assert (out / "control_review.tsv").read_bytes() == (
        REVIEW / "registry.tsv"
    ).read_bytes()
    for name, n in [
        ("applied_fibril_controls", 10),
        ("sequence_fibril_controls", 7),
        ("morphology_points", 12),
        ("migration_log", 15),
    ]:
        with (out / (name + ".tsv")).open() as f:
            assert len(list(csv.DictReader(f, delimiter="\t"))) == n
