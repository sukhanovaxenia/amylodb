"""Build the stage-034 condition review from the stage-033 snapshot."""
import argparse
import csv
import hashlib
import json
import math
import sqlite3
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path


CONDITIONS = """
sample_context review_status ph ph_description temperature_c temperature_description
concentration concentration_unit concentration_qualifier medium_or_material agitation
seeding time_evidence observation_evidence separate_procedure locator reviewed_pmid
""".split()
EXTRA = ["source_url", "supplement_url", "follow_up"]
FIELDS = ["observation_id", "source_key", *CONDITIONS, *EXTRA]
NUMERIC = {"ph", "temperature_c", "concentration"}
OPEN = {"source_link_review", "partial_source_evidence"}
STATUSES = OPEN | {"sample_protocol_verified", "tissue_origin_verified"}


def read_review(file):
    with file.open(encoding="utf-8", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        if table.fieldnames != FIELDS:
            raise ValueError(f"Unexpected TSV columns in {file}")
        rows = list(table)
    for row in rows:
        key = row["observation_id"]
        if None in row or None in row.values():
            raise ValueError(f"Wrong number of fields: {key}")
        if row["review_status"] not in STATUSES or (row["review_status"] in OPEN) != bool(row["follow_up"]):
            raise ValueError(f"Invalid status or follow-up: {key}")
        if not (row["locator"] and row["observation_evidence"] and row["reviewed_pmid"].isdigit()):
            raise ValueError(f"Missing evidence: {key}")
        if row["source_url"] != f"https://pubmed.ncbi.nlm.nih.gov/{row['reviewed_pmid']}/":
            raise ValueError(f"Source URL and PMID disagree: {key}")
        if bool(row["concentration"]) != bool(row["concentration_unit"]):
            raise ValueError(f"Concentration requires a value and unit: {key}")
        for column in NUMERIC:
            if row[column]:
                value = float(row[column])
                if not math.isfinite(value) or (column == "concentration" and value <= 0):
                    raise ValueError(f"Invalid {column} for {key}")
                row[column] = value
    return rows


def write_tsv(path, cursor):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([c[0] for c in cursor.description])
        writer.writerows(cursor)


def build(db, rows, out):
    original = "fibril_conditions_033"
    current = "fibril_conditions_034"
    before = db.execute(f"SELECT observation_id, source_key FROM {original} WHERE review_status='pending_review' AND label='positive'").fetchall()
    if len(before) != 50 or sorted(before) != sorted((r["observation_id"], r["source_key"]) for r in rows):
        raise ValueError("Input must match all 50 positive observation IDs and source keys from 033.")
    db.execute("PRAGMA foreign_keys=ON")
    columns = [f"{c} {'REAL' if c in NUMERIC else 'TEXT'}" for c in FIELDS]
    columns += ["PRIMARY KEY(observation_id)", "FOREIGN KEY(observation_id) REFERENCES observations_030(observation_id)"]
    table = "condition_evidence_034"
    db.execute(f"CREATE TABLE {table} ({', '.join(columns)})")
    markers = ", ".join("?" for _ in FIELDS)
    db.executemany(f"INSERT INTO {table} VALUES ({markers})", [[r[c] if r[c] != "" else None for c in FIELDS] for r in rows])
    old_fields = [r[1] for r in db.execute(f"PRAGMA table_info({original})")]
    # Use the entire reviewed row. NULL is meaningful and must not fall through
    # to a value from a different preparation.
    projection = []
    for c in old_fields:
        if c in CONDITIONS or c == "supplement_url":
            projection.append(f"CASE WHEN e.observation_id IS NULL THEN b.{c} ELSE e.{c} END AS {c}")
        else:
            projection.append(f"b.{c}")
    projection += ["COALESCE(e.source_url, 'https://pubmed.ncbi.nlm.nih.gov/' || b.reviewed_pmid || '/') AS source_url", "e.follow_up"]
    db.execute(f"CREATE VIEW {current} AS SELECT {', '.join(projection)} FROM {original} b LEFT JOIN {table} e USING (observation_id)")
    counts = dict(db.execute(f"SELECT review_status, count(*) FROM {current} GROUP BY review_status"))
    if sum(counts.values()) != 68 or "pending_review" in counts:
        raise ValueError(f"Unexpected review totals: {counts}")
    cols = ", ".join(old_fields)
    old = db.execute(f"SELECT {cols} FROM {original} WHERE review_status <> 'pending_review' EXCEPT SELECT {cols} FROM {current}").fetchall()
    if old or db.execute("PRAGMA foreign_key_check").fetchone() or db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise ValueError("Baseline or integrity check failed.")
    write_tsv(out/"remaining.tsv", db.execute(f"SELECT observation_id, source_key, reviewed_pmid, review_status, locator, follow_up, source_url FROM {table} WHERE follow_up IS NOT NULL ORDER BY review_status, observation_id"))
    write_tsv(out/"fibril_conditions_034.tsv", db.execute(f"SELECT * FROM {current} ORDER BY observation_id"))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--review", type=Path, default=Path(__file__).with_name("conditions.tsv"))
    args = parser.parse_args()
    base = args.db.resolve(strict=True)
    target = args.out.resolve()
    if target.exists():
        parser.error("--out must be a new directory")
    rows = read_review(args.review)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        stage = Path(tmp)/"result"
        stage.mkdir()
        with closing(sqlite3.connect(base.as_uri()+"?mode=ro", uri=True)) as src, closing(sqlite3.connect(stage/"final-034.sqlite")) as db:
            src.backup(db)
            with db:
                counts = build(db, rows, stage)
        summary = {
            "stage": "034", "reviewed_input_rows": len(rows),
            "stage_034_statuses": dict(Counter(r["review_status"] for r in rows)),
            "all_68_statuses": counts, "base_sha256": hashlib.sha256(base.read_bytes()).hexdigest(),
            "conditions_tsv_sha256": hashlib.sha256(args.review.read_bytes()).hexdigest()
        }
        (stage/"summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True)+"\n", encoding="utf-8")
        stage.rename(target)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
