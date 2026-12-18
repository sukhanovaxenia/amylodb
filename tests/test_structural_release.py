"""Structural audit contract, with an optional full local release regression."""

import csv
import importlib.util
import shutil
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "release040", ROOT / "scripts/stage040/build_release.py"
)
r = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(r)
BASE = ROOT / "data/releases" / ("amylodb-" + r.PARENT)
REVIEW = ROOT / "data/curation/040.7"
local = pytest.mark.skipif(
    not (BASE.exists() and REVIEW.exists()), reason="Needs controls1 and 040.7"
)


@pytest.fixture
def db():
    with closing(sqlite3.connect(":memory:")) as c:
        c.executescript(r.hashed(r.HERE / "schema.sql", r.SCHEMA_HASH).decode())
        yield c


def parent(c):
    values = dict(
        pdb_id="1ABC",
        audit_structure_id="040:PDB:1ABC",
        audit_stage="040.2",
        pair_type="control_match",
        priority_tier="CONTROL",
        assembly_heterogeneity="homomeric_single_state",
        citation_status="verified",
    )
    fields = c.execute("pragma table_info(structural_audit_structures)").fetchall()[:-4]
    params = ",".join("?" for _ in fields)
    c.execute(
        f"INSERT INTO structural_audit_structures ({','.join(m[1] for m in fields)}) VALUES ({params})",
        [values.get(m[1], 1 if m[2] == "INTEGER" else "test") for m in fields],
    )


@pytest.mark.parametrize("field", (*r.FLAGS, "review_status"))
def test_default_and_lock(db, field):
    parent(db)
    assert db.execute("SELECT * FROM structural_audit_structures").fetchone()[-4:] == (
        "pending_review",
        0,
        0,
        0,
    )
    with pytest.raises(sqlite3.IntegrityError, match="CHECK"):
        db.execute(f"UPDATE structural_audit_structures SET {field}=1")


def test_composite_keys_and_cascade(db):
    parent(db)
    sql = """INSERT INTO structural_polymer_entities
    (pdb_id,audit_structure_id,entity_id,uniprot_accession,polymer_sequence,polymer_length,monomers)
    VALUES (?,'040:PDB:1ABC','1','UNK','X',1,'UNK')"""
    with pytest.raises(sqlite3.IntegrityError, match="FOREIGN KEY"):
        db.execute(sql, ("2ABC",))
    db.execute(sql, ("1ABC",))
    with pytest.raises(sqlite3.IntegrityError):
        db.execute(sql, ("1ABC",))
    db.execute("DELETE FROM structural_audit_structures")
    assert db.execute(
        "SELECT count(*) FROM structural_polymer_entities"
    ).fetchone() == (0,)


def test_busy_writer(tmp_path):
    path = tmp_path / "busy.sqlite"
    with (
        closing(sqlite3.connect(path)) as first,
        closing(sqlite3.connect(path, timeout=0)) as second,
    ):
        first.execute("BEGIN IMMEDIATE")
        with pytest.raises(sqlite3.OperationalError, match="locked"):
            r.install(second, {})
        assert not second.in_transaction
        first.rollback()
        assert not r.schema_objects(second)


def test_invalid_packet(db):
    with pytest.raises(ValueError, match="inventory"):
        r.install(db, {})
    assert not db.in_transaction


def compare_legacy(old, new):
    for name, obj in r.schema_objects(old).items():
        assert r.schema_objects(new)[name] == obj
        if obj[0] not in ("table", "view") or name == "release_version":
            continue
        rowid = (
            "rowid,"
            if obj[0] == "table" and "WITHOUT ROWID" not in obj[2].upper()
            else ""
        )
        query = f'SELECT {rowid}* FROM "{name}"'
        assert Counter(map(repr, old.execute(query))) == Counter(
            map(repr, new.execute(query))
        ), name


@local
def test_full_release(tmp_path):
    out = tmp_path / "release"
    original = r.sha(BASE / "amylodb.sqlite")
    raw = r.read_review(REVIEW)
    r.build(BASE, REVIEW, out)
    with pytest.raises(ValueError, match="fresh"):
        r.build(BASE, REVIEW, out)
    for line in (out / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ")
        assert r.sha(out / name) == h
    for f in BASE.glob("*.tsv"):
        assert r.sha(out / f.name) == r.sha(f)
    path = out / "amylodb.sqlite"
    committed = r.sha(path)
    with (
        closing(
            sqlite3.connect(
                (BASE / "amylodb.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True
            )
        ) as old,
        closing(sqlite3.connect(path)) as new,
    ):
        compare_legacy(old, new)
        assert not r.install(new, raw)
        assert new.total_changes == 0
        assert new.execute("SELECT * FROM release_version").fetchall() == [
            (r.VERSION, 40)
        ]
        for suffix, count in r.COUNTS.items():
            t = "structural_" + suffix
            with (out / (t + ".tsv")).open(encoding="utf8", newline="") as fp:
                exported = list(csv.reader(fp, delimiter="\t"))
            meta = new.execute(f"pragma table_info({t})").fetchall()
            assert exported[0] == [m[1] for m in meta]
            assert len(exported) == count + 1
            for line, actual in zip(exported[1:], r.ordered(new, t, meta), strict=True):
                assert (
                    tuple(
                        r.convert(m[1], m[2], v)
                        for m, v in zip(meta, line, strict=True)
                    )
                    == actual
                )
            for field in (*r.FLAGS, "review_status"):
                with pytest.raises(sqlite3.IntegrityError, match="CHECK"):
                    new.execute(f"UPDATE {t} SET {field}=1 WHERE rowid=1")
                new.rollback()
        k = "structural_citations.tsv"
        with pytest.raises(ValueError, match="conflict"):
            r.install(new, {**raw, k: raw[k] + b"x"})
        assert not new.in_transaction
    assert r.sha(path) == committed
    assert r.sha(BASE / "amylodb.sqlite") == original


@local
def test_failure_rolls_back(tmp_path, monkeypatch):
    path = tmp_path / "rollback.sqlite"
    shutil.copyfile(BASE / "amylodb.sqlite", path)

    def fail(c, raw):
        assert c.execute("SELECT count(*) FROM structural_citations").fetchone() == (
            205,
        )
        raise ValueError("injected")

    monkeypatch.setattr(r, "validate", fail)
    with closing(sqlite3.connect(path)) as c:
        with pytest.raises(ValueError, match="injected"):
            r.install(c, r.read_review(REVIEW))
        assert not c.in_transaction
        assert "structural_segments" not in r.schema_objects(c)
    assert r.sha(path) == r.sha(BASE / "amylodb.sqlite")
