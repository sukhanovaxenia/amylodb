"""Resolve two endpoint-specific fibril sources in a copy of the stage-035 snapshot."""
import argparse
import csv
import json
import sqlite3
import tempfile
from collections import defaultdict
from contextlib import closing
from pathlib import Path

PAPERS = [
    ("Nab3-full-length", "26954508", "10.1371/journal.pone.0150865",
     "Determinants of Amyloid Formation for the Yeast Termination Factor Nab3."),
    ("ApCPEB-full-length", "23435382", "10.1038/nsmb.2503",
     "Characterization of prion-like conformational changes of the neuronal isoform of Aplysia CPEB."),
]


def write_tsv(path, cursor):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([c[0] for c in cursor.description])
        writer.writerows(cursor)


def resolved_projection(db, view, replacements):
    fields = [r[1] for r in db.execute(f"PRAGMA table_info({view})")]
    if not replacements.keys() <= set(fields):
        raise ValueError(f"Unexpected columns in {view}")
    return ", ".join(
        f"CASE WHEN e.pmid IS NULL THEN b.{c} ELSE {replacements[c]} END AS {c}"
        if c in replacements else f"b.{c}" for c in fields
    )


def audit(db):
    membership = dict((oid, (block, fold)) for oid, block, fold in db.execute("""
        SELECT observation_id,source_material_sequence_parent,fold
        FROM cohort_folds_032 JOIN split_blocks_030 USING(observation_id)
    """))
    if set(membership) != {r[0] for r in db.execute("SELECT observation_id FROM observations_030 WHERE cohort=1")}:
        raise ValueError("Incomplete cohort")
    doi_map = {}
    for pmid, doi in db.execute("SELECT pmid,lower(trim(doi)) FROM papers WHERE nullif(trim(doi),'') IS NOT NULL"):
        doi_map.setdefault(doi, set()).add("pmid:" + pmid)
    groups = defaultdict(set)
    for oid, key in db.execute("""
        SELECT observation_id,source_id FROM source_groups_025_snapshot
        UNION SELECT observation_id,source_key FROM observations_030
        UNION SELECT observation_id,'pmid:'||assay_pmid FROM reviewed_assays_036
        UNION SELECT observation_id,'pmid:'||reviewed_pmid FROM fibril_conditions_036
    """):
        if oid in membership and key:
            key = key.strip().lower()
            for alias in {key} | doi_map.get(key, set()):
                groups[alias].add(membership[oid])
    crossings = [key for key, places in groups.items() if len(places) > 1]
    if crossings:
        raise ValueError(f"Publication keys crossing strict blocks or folds: {crossings}")
    return {"cohort": len(membership), "blocks": len({b for b, f in membership.values()}),
            "folds": len({f for b, f in membership.values()}), "publication_keys_crossing_blocks_or_folds": len(crossings)}


def build(db, folder):
    db.execute("PRAGMA foreign_keys=ON")
    db.execute("""CREATE TABLE assay_publications_036 (
        observation_id TEXT NOT NULL, endpoint TEXT NOT NULL, label TEXT NOT NULL,
        pmid TEXT NOT NULL REFERENCES papers(pmid),
        PRIMARY KEY(observation_id,endpoint,label),
        FOREIGN KEY(observation_id,endpoint,label) REFERENCES assay_outcomes_030
    )""")
    for oid, pmid, doi, title in PAPERS:
        pending = db.execute("SELECT reviewed_pmid,review_status FROM fibril_conditions_035 WHERE observation_id=?", (oid,)).fetchall()
        source = db.execute("""SELECT DISTINCT source_id FROM source_groups_025_snapshot
            WHERE observation_id=? AND endpoint='amyloid_fibrils' AND label='positive'""", (oid,)).fetchall()
        if pending != [(pmid, "source_link_review")] or source != [("pmid:" + pmid,)]:
            raise ValueError(f"Sources disagree for {oid}")
        db.execute("""INSERT INTO papers(pmid,doi,title,processed_at) VALUES (?,?,?,NULL)
                      ON CONFLICT(pmid) DO NOTHING""", (pmid, doi, title))
        if db.execute("SELECT lower(trim(doi)) FROM papers WHERE pmid=?", (pmid,)).fetchone() != (doi,):
            raise ValueError(f"Publication identity mismatch: {pmid}")
        db.execute("INSERT INTO assay_publications_036 VALUES (?,'amyloid_fibrils','positive',?)", (oid, pmid))
    projection = resolved_projection(db, "reviewed_assays_030", {"assay_pmid": "e.pmid"})
    db.execute(f"""CREATE VIEW reviewed_assays_036 AS SELECT {projection}
        FROM reviewed_assays_030 b LEFT JOIN assay_publications_036 e USING(observation_id,endpoint,label)""")
    projection = resolved_projection(db, "fibril_conditions_035", {"review_status": "'assay_source_verified'", "follow_up": "NULL"})
    db.execute(f"""CREATE VIEW fibril_conditions_036 AS SELECT {projection}, 'pmid:'||b.reviewed_pmid AS reviewed_source_key
        FROM fibril_conditions_035 b LEFT JOIN assay_publications_036 e
        ON e.observation_id=b.observation_id AND e.endpoint='amyloid_fibrils' AND e.label=b.label""")
    queue = """SELECT observation_id,source_key,reviewed_pmid,review_status,locator,follow_up,source_url
               FROM fibril_conditions_036 WHERE follow_up IS NOT NULL ORDER BY observation_id"""
    n = db.execute("SELECT count(*),count(DISTINCT observation_id),count(follow_up) FROM fibril_conditions_036").fetchone()
    if n != (68, 68, 12):
        raise ValueError(f"Unexpected fibril cohort or queue: {n}")
    diff = db.execute("""
        SELECT observation_id,endpoint,label FROM (
            SELECT * FROM reviewed_assays_036 EXCEPT SELECT * FROM reviewed_assays_030
        ) ORDER BY observation_id
    """).fetchall()
    if diff != sorted((oid, "amyloid_fibrils", "positive") for oid, *_ in PAPERS):
        raise ValueError("Unexpected change to assay attribution")
    summary = audit(db)
    if db.execute("PRAGMA integrity_check").fetchone() != ("ok",) or db.execute("PRAGMA foreign_key_check").fetchone():
        raise ValueError("Snapshot integrity check failed")
    write_tsv(folder/"remaining.tsv", db.execute(queue))
    write_tsv(folder/"source_links.tsv", db.execute("""
        SELECT e.observation_id,e.endpoint,b.source_key AS grouping_source,e.pmid AS assay_pmid,
               p.doi,b.strict_block,b.fold,b.locator FROM assay_publications_036 e
        JOIN papers p USING(pmid) JOIN fibril_conditions_036 b USING(observation_id)
        ORDER BY e.observation_id
    """))
    summary.update(fibril_observations=n[0], remaining=n[2], resolved_endpoint_links=len(diff))
    (folder/"audit.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    base, target = args.db.resolve(strict=True), args.out.resolve()
    if target.exists():
        parser.error("--out must be a new directory")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp)/"result"
        folder.mkdir()
        with closing(sqlite3.connect(base.as_uri()+"?mode=ro", uri=True)) as src, closing(sqlite3.connect(folder/"final-036.sqlite")) as db:
            src.backup(db)
            with db:
                build(db, folder)
        folder.rename(target)
    print((target/"audit.json").read_text())


if __name__ == "__main__":
    main()
