"""Build the reviewed fibril control layer on a fresh copy of the graph1 release."""

import argparse
import csv
import hashlib
import io
import json
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERSION = "2026.12.16.controls1"
PARENT = "2026.12.03.graph1"
PARENT_SUMS = "621163d821c5eed55de1b5d0653c3bf300727f655c883d1945a3ae511ebd306e"
INPUTS = {
    "registry.tsv": "81e9c4f245209579830d786810e2c60fe535f34f81ba0a4b6b163e13ecf420f2",
    "morphology_points.tsv": "e630d515fe29cf142fb8b9602869909d6d8e3bafae6bf14b58538f77c35173b5",
    "migration_log.tsv": "cc9c0aa223b83501e93bb92847c86683b66038d190ff635261f4555a60c52e95",
}
FLAGS = {"decision_applied", "audit_reviewed", "morphology_negative_verified"}
NOTES = """Schema 039 adds the reviewed control layer for packets 001–003.
control_review.tsv mirrors control_review. applied_fibril_controls.tsv contains
five conditional negatives and five positive comparators. sequence_fibril_controls.tsv
restricts those rows to sequence-level material. morphology_points.tsv preserves
individual time points. migration_log.tsv records the original decisions.
The source labels in assays.tsv and fibril_conditions.tsv remain unchanged.
Use the reviewed views for control selection. Parent notes follow below.
"""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verified(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Checksum mismatch: {path}")
    return data


def decode(field, value):
    if value == "NULL":
        return None
    if field in FLAGS:
        return {"true": 1, "false": 0}[value]
    return value


def load_table(db, table, data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    fields = [r[1] for r in db.execute(f"PRAGMA table_info({table})")]
    if table == "morphology_points":
        fields.remove("endpoint")
    if fields != reader.fieldnames:
        raise ValueError(f"Column mismatch: {table}")
    sql = f"INSERT INTO {table} ({','.join(fields)}) VALUES ({','.join('?' for _ in fields)})"
    db.executemany(sql, ([decode(k, row[k]) for k in fields] for row in reader))


def validate(db):
    waves = db.execute("""SELECT wave,count(*),sum(decision_applied)
        FROM control_review GROUP BY wave ORDER BY wave""").fetchall()
    if waves != [("A", 5, 5), ("B", 5, 5), ("C", 5, 0)]:
        raise ValueError("Unexpected review waves")
    matched = db.execute("""SELECT count(*) FROM control_review c
        JOIN reviewed_assays_036 a USING(observation_id,endpoint,assay_pmid,source_key)
        WHERE c.source_label=a.label""").fetchone()
    if matched != (15,):
        raise ValueError("Source evidence mismatch")
    if db.execute("""SELECT observation_id FROM reviewed_assays_036
        WHERE endpoint='amyloid_fibrils' AND label='conditional_negative'
        EXCEPT SELECT observation_id FROM control_review WHERE wave IN ('A','C')""").fetchone():
        raise ValueError("Unreviewed source negative")
    expected = db.execute("""SELECT observation_id, morphology_method, morphology_window_min,
        morphology_window_unit, 'primary' FROM control_review
        WHERE morphology_window_min IS NOT NULL""").fetchall()
    expected.extend(
        (f"hCT-control-{seq}", "TEM", 2, "weeks", "repeat") for seq in ("DFN", "FNKF")
    )
    actual = db.execute(
        "SELECT observation_id,method,time,unit,role FROM morphology_points"
    ).fetchall()
    if len(actual) != 12 or sorted(actual) != sorted(expected):
        raise ValueError("Morphology points disagree with registry")
    if db.execute("SELECT count(*) FROM sequence_fibril_controls").fetchone() != (7,):
        raise ValueError("Unexpected sequence control count")
    if (
        db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]
        or db.execute("PRAGMA foreign_key_check").fetchone()
    ):
        raise ValueError("SQLite integrity check failed")


def install(db, registry, points):
    db.execute("PRAGMA foreign_keys=ON")
    with db:
        # The schema opens BEGIN IMMEDIATE so DDL and all rows roll back together.
        db.executescript((HERE / "schema.sql").read_text(encoding="utf-8"))
        load_table(db, "control_review", registry)
        load_table(db, "morphology_points", points)
        updated = db.execute(
            """UPDATE release_version SET version=?,schema_stage=39
            WHERE version=? AND schema_stage=38""",
            (VERSION, PARENT),
        )
        if updated.rowcount != 1:
            raise ValueError("Unexpected parent version")
        validate(db)


def export(db, out, table, order):
    results = db.execute(f"SELECT * FROM {table} ORDER BY {order}")
    fields = [col[0] for col in results.description]
    with (out / f"{table}.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for row in results:
            writer.writerow(
                "NULL" if v is None else str(bool(v)).lower() if k in FLAGS else v
                for k, v in zip(fields, row)
            )


def build(base, review, out):
    base, review, out = (p.resolve() for p in (base, review, out))
    if out.exists() or out.is_relative_to(base) or out.is_relative_to(review):
        raise ValueError("Choose a fresh output directory outside both inputs")
    sums = verified(base / "SHA256SUMS", PARENT_SUMS).decode()
    inputs = {name: verified(review / name, h) for name, h in INPUTS.items()}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        for line in sums.splitlines():
            digest, name = line.split("  ", 1)
            (stage / name).write_bytes(verified(base / name, digest))
        manifest = json.loads((stage / "manifest.json").read_bytes())
        if (manifest["release"], manifest["schema_stage"]) != (PARENT, 38):
            raise ValueError("Wrong manifest")
        path = stage / "amylodb.sqlite"
        parent_hash = sha(path)
        with closing(sqlite3.connect(path)) as db:
            install(db, inputs["registry.tsv"], inputs["morphology_points.tsv"])
            for view in (
                "control_review",
                "applied_fibril_controls",
                "sequence_fibril_controls",
            ):
                export(db, stage, view, "wave,observation_id")
            export(db, stage, "morphology_points", "observation_id,role,time,unit")
        if (stage / "control_review.tsv").read_bytes() != inputs["registry.tsv"]:
            raise ValueError("Registry round trip failed")
        (stage / "migration_log.tsv").write_bytes(inputs["migration_log.tsv"])
        manifest.update(
            release=VERSION,
            schema_stage=39,
            parent_release=PARENT,
            parent_database_sha256=parent_hash,
            parent_checksums_sha256=PARENT_SUMS,
            builder_sha256=sha(Path(__file__)),
            control_schema_sha256=sha(HERE / "schema.sql"),
            control_inputs_sha256=INPUTS,
            control_review={
                "conditional_negative": 5,
                "positive_comparator": 5,
                "DEFER": 5,
                "morphology_points": 12,
            },
        )
        (stage / "manifest.json").write_text(
            json.dumps(manifest, sort_keys=True, indent=2) + "\n"
        )
        doc = stage / "README.md"
        doc.write_text(
            f"# AmyloDB {VERSION}\n\n" + NOTES + "\n" + doc.read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        checks = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(stage.iterdir()))
        (stage / "SHA256SUMS").write_text(checks)
        stage.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("base", "review", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    build(args.base, args.review, args.out)
