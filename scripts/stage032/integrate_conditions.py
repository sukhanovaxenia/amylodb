"""Add endpoint-specific literature curation to a new snapshot of AmyloDB 030."""
import argparse
import csv
import hashlib
import json
import os
import sqlite3
import tempfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET = "amyloid_fibrils"
SOURCE_FIELDS = "source_key pmid methods_checked results_checked supplement_checked supplement_url".split()
FIELDS = (
    "observation_id source_key label sample_context review_status ph ph_description "
    "temperature_c temperature_description concentration concentration_unit concentration_qualifier "
    "medium_or_material agitation seeding time_evidence observation_evidence separate_procedure locator"
).split()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def unique(rows):
    by_id = {row["observation_id"]: row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError("Duplicate observation_id in input")
    return by_id


def insert_rows(db, table, fields, rows):
    values = []
    for row in rows:
        if set(row) != set(fields):
            raise ValueError(f"Unexpected TSV columns for {table}")
        values.append([row[k] or None for k in fields])
    params = ",".join("?" for _ in fields)
    db.executemany(f"INSERT INTO {table} ({','.join(fields)}) VALUES ({params})", values)


def build(db, counts):
    queue = unique(read_tsv(counts / "condition_review.tsv"))
    folds = unique(read_tsv(counts / "fold_assignments.tsv"))
    reviewed = unique(read_tsv(HERE / "conditions.tsv"))
    if set(reviewed) != set(queue) or len(queue) != 12:
        raise ValueError("The curated IDs must match the complete stage-031 review queue")
    blocks = dict(db.execute("SELECT observation_id, source_material_sequence_parent FROM split_blocks_030"))
    labels = dict(db.execute("SELECT observation_id,label FROM cohort_outcomes_030 WHERE endpoint=?", (TARGET,)))
    sources = dict(db.execute("SELECT observation_id,source_key FROM observations_030"))
    if set(folds) != set(blocks) or len(folds) != 199:
        raise ValueError("Cohort differs from 031")
    fold_blocks = {}
    for key, item in folds.items():
        fold = int(item["fold"])
        block = blocks[key]
        if (block != item["strict_block"] or labels.get(key, "") != item["amyloid_fibrils_label"]
                or fold_blocks.setdefault(block, fold) != fold or not 1 <= fold <= 5):
            raise ValueError(f"Invalid fold assignment: {key}")
    for key, item in reviewed.items():
        for field, expected in (("source_key", sources[key]), ("label", labels[key])):
            if not (item[field] == queue[key][field] == expected):
                raise ValueError(f"{key}: inconsistent {field}")
        if any(queue[key][k] != folds[key][k] for k in ("strict_block","fold")):
            raise ValueError(f"{key}: queue and fold manifest disagree")

    db.executescript("""
    CREATE TABLE condition_sources_032 (
        source_key TEXT PRIMARY KEY NOT NULL, pmid TEXT NOT NULL, methods_checked TEXT NOT NULL,
        results_checked TEXT NOT NULL, supplement_checked TEXT NOT NULL, supplement_url TEXT
    );
    CREATE TABLE condition_evidence_032 (
        observation_id TEXT PRIMARY KEY NOT NULL REFERENCES observations_030,
        source_key TEXT NOT NULL REFERENCES condition_sources_032,
        label TEXT NOT NULL, endpoint TEXT NOT NULL DEFAULT 'amyloid_fibrils' CHECK (endpoint='amyloid_fibrils'),
        sample_context TEXT NOT NULL CHECK(sample_context IN ('in_vitro','ex_vivo')),
        review_status TEXT NOT NULL CHECK(review_status IN ('sample_protocol_verified','tissue_origin_verified','abstract_only')),
        ph REAL CHECK(ph BETWEEN 0 AND 14), ph_description TEXT,
        temperature_c REAL, temperature_description TEXT, concentration REAL CHECK(concentration > 0),
        concentration_unit TEXT, concentration_qualifier TEXT, medium_or_material TEXT NOT NULL,
        agitation TEXT, seeding TEXT, time_evidence TEXT, observation_evidence TEXT NOT NULL,
        separate_procedure TEXT, locator TEXT NOT NULL,
        FOREIGN KEY(observation_id,endpoint,label) REFERENCES assay_outcomes_030(observation_id,endpoint,label),
        CHECK ((concentration IS NULL)=(concentration_unit IS NULL) AND
               (concentration IS NULL)=(concentration_qualifier IS NULL)),
        CHECK (sample_context!='ex_vivo' OR (ph IS NULL AND temperature_c IS NULL AND concentration IS NULL
               AND agitation IS NULL AND seeding IS NULL AND time_evidence IS NULL))
    );
    CREATE TABLE cohort_folds_032 (
        observation_id TEXT PRIMARY KEY NOT NULL REFERENCES split_blocks_030,
        fold INTEGER NOT NULL CHECK(fold BETWEEN 1 AND 5)
    );
    """)
    insert_rows(db, "condition_sources_032", SOURCE_FIELDS, read_tsv(HERE / "sources.tsv"))
    insert_rows(db, "condition_evidence_032", FIELDS, reviewed.values())
    db.executemany("INSERT INTO cohort_folds_032 VALUES (?,?)",
                   [(key,int(item["fold"])) for key,item in sorted(folds.items())])
    db.execute("""
        CREATE VIEW fibril_conditions_032 AS
        SELECT a.observation_id, a.label, a.source_key, s.source_material_sequence_parent AS strict_block,
               f.fold, a.conditions AS original_conditions, e.sample_context,
               coalesce(e.review_status,'outside_032_queue') AS review_status, e.ph, e.ph_description,
               e.temperature_c, e.temperature_description, e.concentration, e.concentration_unit,
               e.concentration_qualifier, e.medium_or_material, e.agitation, e.seeding,
               e.time_evidence, e.observation_evidence, e.separate_procedure, e.locator,
               p.pmid AS reviewed_pmid, p.supplement_url
        FROM reviewed_assays_030 a JOIN split_blocks_030 s USING(observation_id)
        JOIN cohort_folds_032 f USING(observation_id)
        LEFT JOIN condition_evidence_032 e ON (a.observation_id,a.endpoint,a.label)=(e.observation_id,e.endpoint,e.label)
        LEFT JOIN condition_sources_032 p ON p.source_key=e.source_key
        WHERE a.cohort=1 AND a.endpoint='amyloid_fibrils'
    """)
    found = dict(db.execute("SELECT label,count(*) FROM fibril_conditions_032 GROUP BY label"))
    if found != {"positive": 60, "conditional_negative": 8} or sum(found.values()) != len(labels):
        raise ValueError("Fibril outcome counts changed")
    if db.execute("PRAGMA foreign_key_check").fetchone() or db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise ValueError("SQLite integrity check failed")
    return dict(Counter(item["review_status"] for item in reviewed.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--counts", type=Path, required=True, help="directory with stage-031 outputs")
    parser.add_argument("--out", type=Path, required=True, help="new SQLite file")
    args = parser.parse_args()
    base = args.db.resolve(strict=True)
    expected = json.loads((args.counts / "summary.json").read_text())["input_sha256"]
    if hashlib.sha256(base.read_bytes()).hexdigest() != expected:
        raise ValueError("Input DB differs from the snapshot used for stage 031")
    if args.out.exists():
        raise FileExistsError(args.out)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
        dest = Path(temp) / "snapshot.sqlite"
        src = sqlite3.connect(base.as_uri() + "?mode=ro", uri=True)
        db = sqlite3.connect(dest)
        try:
            src.backup(db)
            db.execute("PRAGMA foreign_keys=ON")
            with db:
                summary = build(db, args.counts)
        finally:
            db.close()
            src.close()
        os.link(dest, args.out)
    print(json.dumps(summary, sort_keys=True))
    print(args.out)


if __name__ == "__main__":
    main()
