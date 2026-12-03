"""Extend the final stage-032 snapshot with source-checked conditions."""
import argparse
import csv
import hashlib
import json
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile


SCHEMA = """
CREATE TABLE condition_evidence_033 (
    observation_id TEXT PRIMARY KEY NOT NULL REFERENCES observations_030,
    source_key TEXT NOT NULL, label TEXT NOT NULL, reviewed_pmid TEXT NOT NULL,
    source_url TEXT NOT NULL, supplement_url TEXT, ph REAL CHECK(ph BETWEEN 0 AND 14),
    temperature_c REAL, concentration REAL CHECK(concentration > 0), concentration_unit TEXT,
    medium_or_material TEXT NOT NULL, time_evidence TEXT NOT NULL,
    observation_evidence TEXT NOT NULL, separate_procedure TEXT, locator TEXT NOT NULL,
    CHECK((concentration IS NULL) = (concentration_unit IS NULL))
);
CREATE VIEW fibril_conditions_033 AS
SELECT b.observation_id, b.label, b.source_key, b.strict_block, b.fold, b.original_conditions,
       CASE WHEN e.observation_id IS NOT NULL THEN 'in_vitro' ELSE b.sample_context END AS sample_context,
       CASE WHEN e.observation_id IS NOT NULL THEN 'sample_protocol_verified'
            WHEN b.review_status='outside_032_queue' THEN 'pending_review'
            ELSE b.review_status END AS review_status,
       coalesce(e.ph,b.ph) AS ph, b.ph_description, coalesce(e.temperature_c,b.temperature_c) AS temperature_c,
       b.temperature_description, coalesce(e.concentration,b.concentration) AS concentration,
       coalesce(e.concentration_unit,b.concentration_unit) AS concentration_unit,
       CASE WHEN e.concentration IS NOT NULL THEN 'reported' ELSE b.concentration_qualifier END AS concentration_qualifier,
       coalesce(e.medium_or_material,b.medium_or_material) AS medium_or_material, b.agitation, b.seeding,
       coalesce(e.time_evidence,b.time_evidence) AS time_evidence, coalesce(e.observation_evidence,b.observation_evidence) AS observation_evidence,
       coalesce(e.separate_procedure,b.separate_procedure) AS separate_procedure,
       coalesce(e.locator,b.locator) AS locator, coalesce(e.reviewed_pmid,b.reviewed_pmid) AS reviewed_pmid,
       coalesce(e.supplement_url,b.supplement_url) AS supplement_url
FROM fibril_conditions_032 b LEFT JOIN condition_evidence_033 e USING(observation_id);
"""


def apply(db, table):
    # Reject the earlier 032 snapshots that omit the completed LALBA or B2M review.
    old = dict(db.execute("SELECT review_status,count(*) FROM fibril_conditions_032 GROUP BY review_status"))
    ivanova = db.execute("""
        SELECT observation_evidence FROM fibril_conditions_032
        WHERE observation_id='029:B2M54-screen'
    """).fetchone()
    expected = {'outside_032_queue': 56, 'sample_protocol_verified': 10, 'tissue_origin_verified': 2}
    if old != expected or not ivanova or 'Congo red' not in (ivanova[0] or ''):
        raise ValueError("Expected the final 032 snapshot after the Ivanova Table 3 review")

    db.executescript(SCHEMA)
    columns = [row[1] for row in db.execute("PRAGMA table_info(condition_evidence_033)")]
    with table.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != columns:
            raise ValueError("Unexpected columns in conditions.tsv")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed TSV row: {reader.line_num}")
            db.execute("INSERT INTO condition_evidence_033 VALUES (" + ",".join("?" for _ in columns) + ")",
                       [row[k] or None for k in columns])
    bad = db.execute("""
        SELECT e.observation_id FROM condition_evidence_033 e
        LEFT JOIN fibril_conditions_032 b USING(observation_id)
        WHERE b.observation_id IS NULL OR b.source_key!=e.source_key OR b.label!=e.label
           OR b.review_status!='outside_032_queue'
    """).fetchall()
    if bad:
        raise ValueError(f"Records disagree with 032: {bad}")
    counts = dict(db.execute("SELECT review_status,count(*) FROM fibril_conditions_033 GROUP BY review_status"))
    if counts != {'pending_review':50, 'sample_protocol_verified':16, 'tissue_origin_verified':2}:
        raise ValueError(f"Unexpected coverage: {counts}")
    labels = dict(db.execute("SELECT label,count(*) FROM fibril_conditions_033 WHERE review_status!='pending_review' GROUP BY label"))
    if labels != {'conditional_negative':8,'positive':10}:
        raise ValueError(f"Unexpected reviewed class counts: {labels}")
    if db.execute("PRAGMA foreign_key_check").fetchone() or db.execute("PRAGMA integrity_check").fetchone() != ('ok',):
        raise ValueError("SQLite integrity check failed")
    return counts, labels


def build(base, out):
    if out.exists():
        raise FileExistsError(out)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        result = Path(temp) / "result"
        result.mkdir()
        table = Path(__file__).with_name("conditions.tsv")
        with closing(sqlite3.connect(base.as_uri()+"?mode=ro", uri=True)) as src, closing(sqlite3.connect(result/"final-033.sqlite")) as db:
            src.backup(db)
            db.execute("PRAGMA foreign_keys=ON")
            with db:
                counts, labels = apply(db, table)
            queue = db.execute("""
                SELECT f.source_key, f.observation_id, f.label, f.strict_block, f.fold,
                       f.original_conditions, a.readout, a.locator, a.reference
                FROM fibril_conditions_033 f JOIN reviewed_assays_030 a USING(observation_id)
                WHERE f.review_status='pending_review' AND a.endpoint='amyloid_fibrils' AND a.label=f.label
                ORDER BY f.source_key,f.observation_id
            """)
            rows = queue.fetchall()
            if len(rows) != counts['pending_review'] or len({r[1] for r in rows}) != len(rows):
                raise ValueError("Queue does not contain one row per pending observation")
            with (result/"remaining.tsv").open("w",encoding="utf-8",newline="") as stream:
                writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
                writer.writerow([d[0] for d in queue.description])
                writer.writerows(rows)
        summary = dict(input_sha256=hashlib.sha256(base.read_bytes()).hexdigest(),
                       curation_sha256=hashlib.sha256(table.read_bytes()).hexdigest(),
                       status=counts, reviewed_labels=labels, pending_source_keys=len({r[0] for r in rows}))
        (result/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n", encoding="utf-8")
        result.rename(out)
    print(json.dumps(summary,sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path, help="new result directory")
    args = parser.parse_args()
    build(args.db.resolve(strict=True), args.out)
