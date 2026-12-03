"""Record SP and EX as experimental arms of the same stage-034 Ure2 observation."""
import argparse
import csv
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path


PARENT = "Ure2-1-354"
ARMS = [
    ("SP", "spontaneous", "U-Ile-SP-Ure2p"),
    ("EX", "extract-seeded", "U-Ile-EX-Ure2p"),
]


def export(db, path, query):
    cur = db.execute(query)
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([field[0] for field in cur.description])
        writer.writerows(cur)


def build(db, folder):
    db.execute("PRAGMA foreign_keys=ON")
    parent = db.execute("""
        SELECT reviewed_pmid, label, review_status FROM fibril_conditions_034
        WHERE observation_id=?
    """, (PARENT,)).fetchall()
    if parent != [("21497604", "positive", "partial_source_evidence")]:
        raise ValueError("Expected the reviewed full-length Ure2 record from stage 034")
    db.execute("""
        CREATE TABLE assay_arms_035 (
            observation_id TEXT NOT NULL REFERENCES observations_030(observation_id),
            arm_code TEXT NOT NULL,
            seeding TEXT NOT NULL,
            publication_sample TEXT NOT NULL,
            PRIMARY KEY (observation_id, arm_code)
        )
    """)
    db.executemany("INSERT INTO assay_arms_035 VALUES (?,?,?,?)",
                   [(PARENT, *arm) for arm in ARMS])
    # Keep one row per observation for counts and training splits.
    updated = {
        "review_status": "'condition_arms_verified'",
        "follow_up": "NULL",
        "separate_procedure": "'Proteinase K treatment and isotope labeling are analytical details. No arm-specific polymorph assignment.'",
    }
    cols = [col[1] for col in db.execute("PRAGMA table_info(fibril_conditions_034)")]
    projection = []
    for col in cols:
        if col in updated:
            projection.append(f"CASE WHEN a.observation_id IS NULL THEN b.{col} ELSE {updated[col]} END AS {col}")
        else:
            projection.append(f"b.{col}")
    db.execute(f"""
        CREATE VIEW fibril_conditions_035 AS
        SELECT {', '.join(projection)} FROM fibril_conditions_034 b
        LEFT JOIN (SELECT DISTINCT observation_id FROM assay_arms_035) a USING(observation_id)
    """)
    db.execute("""
        CREATE VIEW fibril_assay_arms_035 AS
        SELECT a.observation_id, a.arm_code, a.publication_sample, a.seeding,
               b.label, b.reviewed_pmid, b.locator, b.source_url, b.strict_block, b.fold
        FROM assay_arms_035 a JOIN fibril_conditions_035 b USING(observation_id)
    """)
    counts = db.execute("""
        SELECT count(*), count(DISTINCT observation_id), count(DISTINCT strict_block),
               count(DISTINCT fold) FROM fibril_assay_arms_035
    """).fetchone()
    if counts != (2, 1, 1, 1):
        raise ValueError(f"Unexpected Ure2 arm membership: {counts}")
    other = " WHERE observation_id <> ?"
    diff = "SELECT * FROM fibril_conditions_034"+other+" EXCEPT SELECT * FROM fibril_conditions_035"+other
    if db.execute(diff, (PARENT, PARENT)).fetchone():
        raise ValueError("Another observation changed")
    size = db.execute("SELECT count(*), count(DISTINCT observation_id) FROM fibril_conditions_035").fetchone()
    if size != (68, 68) or db.execute("PRAGMA foreign_key_check").fetchone() or db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise ValueError("Snapshot validation failed")
    export(db, folder/"ure2_arms.tsv", "SELECT * FROM fibril_assay_arms_035 ORDER BY arm_code DESC")
    export(db, folder/"remaining.tsv", """
        SELECT observation_id, source_key, reviewed_pmid, review_status, locator, follow_up, source_url
        FROM fibril_conditions_035 WHERE follow_up IS NOT NULL ORDER BY review_status, observation_id
    """)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    base = args.db.resolve(strict=True)
    target = args.out.resolve()
    if target.exists():
        parser.error("--out must be a new directory")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        stage = Path(tmp)/"result"
        stage.mkdir()
        with closing(sqlite3.connect(base.as_uri()+"?mode=ro", uri=True)) as src, closing(sqlite3.connect(stage/"final-035.sqlite")) as db:
            src.backup(db)
            with db:
                build(db, stage)
        stage.rename(target)
    print(f"68 observations; 2 Ure2 arms in 1 block. Output: {target}")


if __name__ == "__main__":
    main()
