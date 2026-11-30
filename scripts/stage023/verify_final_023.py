"""Verify the saved stage-022 checkpoint without rebuilding or modifying inputs."""
import argparse
import csv
import hashlib
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path


def require(condition, message):
    """Fail explicitly even when Python assertions are disabled."""
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        rows = list(reader)
        require(all(None not in r and None not in r.values() for r in rows),
                f"Malformed TSV width: {path}")
        return rows


def connect(path):
    db = sqlite3.connect(path.resolve(strict=True).as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return db


def rows(db, table):
    return [dict(r) for r in db.execute(f'SELECT * FROM "{table}"')]


def key(row):
    return row["source_db"], row["record_id"]


def multiset(items):
    return Counter(json.dumps(r, sort_keys=True, ensure_ascii=False) for r in items)


def validate(db, base, source, curation):
    """Check every source row, inherited table, decision and form in the snapshot."""
    require(db.execute("PRAGMA integrity_check").fetchone()[0] == "ok", "SQLite integrity")
    base_counts = {}
    for entry in base.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"):
        name = entry[0]
        require(list(map(tuple, db.execute(f'PRAGMA table_info("{name}")'))) ==
                list(map(tuple, base.execute(f'PRAGMA table_info("{name}")'))), f"Changed base schema: {name}")
        before, after = rows(base, name), rows(db, name)
        require(multiset(before) == multiset(after), f"Changed base rows: {name}")
        base_counts[name] = len(before)
    saved = rows(db, "source_records_021")
    require(multiset(saved) == multiset(source), "Changed stage-021 source records")
    index = {key(r): r for r in saved}
    require(len(index) == len(saved), "Duplicate source key")
    targets = {key(r) for r in saved if r["record_level"] == "region" and
               (not r["sequence"] or r["sequence_coverage_status"] in
                {"region_length_mismatch", "invalid_sequence"})}
    review = rows(db, "region_review_022")
    require(len(review) == len(targets) and {key(r) for r in review} == targets,
            "Review queue differs from all stage-021 targets")
    forms = rows(db, "form_chains_022")
    form_ids = [(key(f), f["observation_id"], f["chain_id"]) for f in forms]
    require(len(form_ids) == len(set(form_ids)), "Duplicate form key")
    for r in review:
        require(r["action"] in {"include", "exclude", "candidate", "negative_control", "modifier", "source_only"},
                "Unknown decision")
        ids = set(filter(None, r["observation_ids"].split("|")))
        linked = {f["observation_id"] for f in forms if key(f) == key(r)}
        require(ids == linked, "Decision/form link mismatch")
        require(r["action"] == "pending" or bool(r["reference"]), "Unsourced decision")
        if r["action"] in {"source_only", "exclude"}:
            require(not ids, "Observation on pending/excluded record")
        if r["action"] in {"include", "candidate", "negative_control", "modifier"}:
            require(bool(ids), "Included record without observation")
    controls = rows(db, "negative_controls_022")
    for f in forms + controls:
        seq, state = f["sequence"], f["sequence_status"]
        length = int(f["form_length"]) if f["form_length"] else None
        require(state in {"complete", "partial", "missing"}, "Unknown sequence status")
        require((state == "missing") == (not seq), "Sequence/status mismatch")
        require(not set(seq) - set("ACDEFGHIKLMNPQRSTVWYOU"), "Invalid form alphabet")
        require(length is None or 0 <= len(seq) <= length and length > 0, "Invalid form length")
        if state == "complete":
            require(len(seq) == length, "Complete form length mismatch")
        if state == "partial":
            require(length is None or len(seq) < length, "Partial form is complete")
        require(bool(f["reference"]), "Unsourced form")
        sites = set()
        for segment in filter(None, f["observed_segments"].split("|")):
            lo, hi = map(int, segment.split("-"))
            require(bool(f["pdb_id"]) and length is not None and 1 <= lo <= hi <= length,
                    "Invalid form-relative structural interval")
            sites.update(range(lo, hi + 1))
        if "structural_fraction" in f:
            expected = len(sites) / length if sites else None
            actual = float(f["structural_fraction"]) if f["structural_fraction"] is not None else None
            require(actual == expected, "Structural fraction differs from interval union")
    for c in controls:
        require(c["action"] == "negative_control" and
                all(c[k] for k in ("conditions", "assay", "result")), "Incomplete negative control")
    checks = rows(db, "amypro_region_checks_022")
    expected = {key(r) for r in review if r["source_db"] == "AmyPro" and r["reason"] == "region_length_mismatch"}
    require(len(checks) == len(expected) and {key(r) for r in checks} == expected, "AmyPro check coverage")
    for c in checks:
        r = index[key(c)]
        lo, hi = int(r["region_start"]), int(r["region_end"])
        require(1 <= lo <= hi <= len(r["sequence"]), "Invalid AmyPro interval")
        require(c["source_region"] == f"{lo}-{hi}", "AmyPro interval differs")
        for field, sequence in [("form_sha256", r["sequence"]), ("region_sha256", r["sequence"][lo-1:hi])]:
            require(hashlib.sha256(sequence.encode()).hexdigest() == c[field], "AmyPro sequence hash differs")
    observations = rows(db, "reviewed_observations_022")
    require(len({(r["observation_id"], r["chain_id"]) for r in observations}) == len(observations),
            "Duplicate reviewed observation")
    for filename, table in [("polymorphism_022.tsv", "polymorphs_022"),
                            ("core_comparisons_022.tsv", "core_comparisons_022"),
                            ("amypro_region_checks_022.tsv", "amypro_region_checks_022"),
                            ("negative_controls_022.tsv", "negative_controls_022"),
                            ("regional_evidence_022.tsv", "regional_evidence_022"),
                            ("batch_intervals_022.tsv", "batch_intervals_022"),
                            ("variant_measurements_022.tsv", "variant_measurements_022"),
                            ("observation_evidence_022.tsv", "observation_evidence_022")]:
        require(multiset(rows(db, table)) == multiset(read_tsv(curation / filename)),
                f"Checkpoint differs from current source: {filename}")
    decisions = {key(r): r for r in review}
    for proposal in read_tsv(curation / "batch_decisions_022.tsv"):
        actual = decisions[key(proposal)]
        for field in ("action", "reason", "reference"):
            require(actual[field] == proposal[field], f"Decision differs: {key(proposal)}, {field}")
    stored_outcomes = rows(db, "assay_outcomes_022")
    expected_outcomes = read_tsv(curation / "assay_outcomes_022.tsv")
    for item in rows(db, "observation_evidence_022"):
        expected_outcomes.append({k: item[k] for k in ("observation_id", "endpoint", "label")})
    require(multiset(stored_outcomes) == multiset(expected_outcomes), "Assay outcomes differ")
    reviewed_ids = {r["observation_id"] for r in observations}
    labeled = {r["observation_id"] for r in stored_outcomes}
    require(labeled <= reviewed_ids, "Endpoint outside reviewed observations")
    coverage_by_action = {}
    for action in sorted({r["action"] for r in observations}):
        ids = {r["observation_id"] for r in observations if r["action"] == action}
        coverage_by_action[action] = {"observations": len(ids), "with_endpoint": len(ids & labeled),
                                      "without_endpoint": len(ids - labeled)}
    statuses = Counter(r["status"] for r in rows(db, "proteins"))
    return {
        "endpoint_coverage": coverage_by_action, "base_tables_equal": base_counts, "proteins_total": sum(statuses.values()),
        "kept": statuses["kept"], "dropped": sum(v for k, v in statuses.items() if k.startswith("dropped:")),
        "source_records": len(saved), "review_rows": len(review),
        "actions": dict(Counter(r["action"] for r in review)),
        "pending_by_source": dict(Counter(r["source_db"] for r in review if r["action"] == "pending")),
        "amypro_checks": len(checks), "form_chains": len(forms),
        "form_sequence_statuses": dict(Counter(f["sequence_status"] for f in forms)),
        "reviewed_observations": len(observations),
        "observation_actions": dict(Counter(r["action"] for r in observations)),
        "polymorph_rows": len(rows(db, "polymorphs_022")),
        "core_comparisons": len(rows(db, "core_comparisons_022")),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--gaps", type=Path, help="Write one row per reviewed observation lacking an endpoint")
    args = parser.parse_args()
    curation = args.repo / "scripts/stage022"
    source = read_tsv(args.source)
    inputs = [args.base, args.db, args.source, *sorted(curation.glob("*.tsv"))]
    before = {str(p.resolve()): sha(p) for p in inputs}
    with closing(connect(args.db)) as db, closing(connect(args.base)) as base:
        result = validate(db, base, source, curation)
        gaps = db.execute("""
            SELECT o.observation_id, o.action, GROUP_CONCAT(DISTINCT o.molecule) AS molecule,
                   GROUP_CONCAT(DISTINCT o.form_level) AS form_level,
                   GROUP_CONCAT(DISTINCT o.reference) AS source_references
            FROM reviewed_observations_022 o
            WHERE NOT EXISTS (SELECT 1 FROM assay_outcomes_022 a
                              WHERE a.observation_id = o.observation_id)
            GROUP BY o.observation_id, o.action ORDER BY o.action, o.observation_id
        """).fetchall()
        expected = sum(v["without_endpoint"] for v in result["endpoint_coverage"].values())
        require(len(gaps) == expected, "Endpoint queue differs from coverage report")
        controls = {
            "inherited_protein_change": "UPDATE proteins SET protein_name='tampered' WHERE id=(SELECT min(id) FROM proteins)",
            "missing_review_row": "DELETE FROM region_review_022 WHERE rowid=(SELECT min(rowid) FROM region_review_022)",
            "broken_observation_link": "UPDATE region_review_022 SET observation_ids='foreign' WHERE action='include'",
            "invalid_form_length": "UPDATE form_chains_022 SET form_length='1' WHERE sequence_status='complete'",
            "invalid_structural_fraction": "UPDATE form_chains_022 SET structural_fraction='1.5' WHERE structural_fraction IS NOT NULL",
            "missing_endpoint": "DELETE FROM assay_outcomes_022 WHERE rowid=(SELECT min(rowid) FROM assay_outcomes_022)",
            "changed_measurement": "UPDATE variant_measurements_022 SET experimental_value='tampered' WHERE rowid=(SELECT min(rowid) FROM variant_measurements_022)",
            "changed_amypro_hash": "UPDATE amypro_region_checks_022 SET region_sha256='bad'",
        }
        result["negative_controls"] = {}
        with closing(sqlite3.connect(":memory:")) as changed:
            changed.row_factory = sqlite3.Row
            db.backup(changed)
            for name, mutation in controls.items():
                changed.execute("SAVEPOINT control")
                changed.execute(mutation)
                try:
                    validate(changed, base, source, curation)
                except ValueError as error:
                    result["negative_controls"][name] = str(error)
                else:
                    raise ValueError(f"Tampered input accepted: {name}")
                finally:
                    changed.execute("ROLLBACK TO control")
                    changed.execute("RELEASE control")
    after = {str(p.resolve()): sha(p) for p in inputs}
    require(before == after, "Input changed during verification")
    result["input_sha256"] = after
    result["inputs_unchanged"] = True
    result["scope"] = "Offline technical self-verification; scientific interpretation not re-reviewed."
    if args.gaps:
        with args.gaps.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["observation_id", "action", "molecule", "form_level", "source_references"])
            writer.writerows(gaps)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
