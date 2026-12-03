"""Freeze the local AmyloDB release from stage 036 and the reconciled catalogue."""
import argparse
import csv
import gzip
import hashlib
import json
import shutil
import sqlite3
import sys
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path
from urllib.parse import quote

VERSION = "2026.12.03"
HERE = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def dump(db, path, query):
    cur = db.execute(query)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([c[0] for c in cur.description])
        writer.writerows(cur)


def apply_review(db):
    rows = read_rows(HERE/"final_review.tsv")
    expected = db.execute("""SELECT observation_id,reviewed_pmid FROM fibril_conditions_036
                             WHERE follow_up IS NOT NULL ORDER BY observation_id""").fetchall()
    check(len(expected) == 12 and expected == sorted((r["observation_id"], r["pmid"]) for r in rows),
          "Review keys must match the stage-036 queue including primary PMIDs")
    db.execute("""CREATE TABLE final_review_037(
        observation_id TEXT PRIMARY KEY NOT NULL REFERENCES observations_030,
        pmid TEXT NOT NULL, review_status TEXT NOT NULL CHECK(review_status IN ('reviewed_partial','sample_protocol_verified')),
        locator TEXT NOT NULL, release_finding TEXT NOT NULL, remaining_uncertainty TEXT NOT NULL,
        ph REAL, medium_or_material TEXT, temperature_description TEXT, agitation TEXT)""")
    cols = [c[1] for c in db.execute("pragma table_info(final_review_037)")]
    check(list(rows[0]) == cols, "Unexpected review columns")
    db.executemany("INSERT INTO final_review_037 VALUES (?,?,?,?,?,?,?,?,?,?)",
                   [[r[c] or None for c in cols] for r in rows])
    inherited = [c[1] for c in db.execute("pragma table_info(fibril_conditions_036)")]
    expressions = {"review_status": "coalesce(r.review_status,b.review_status)",
                   "observation_evidence": "coalesce(r.release_finding,b.observation_evidence)",
                   "follow_up": "CASE WHEN r.observation_id IS NULL THEN b.follow_up END"}
    for col in ("ph", "locator", "medium_or_material", "temperature_description", "agitation"):
        expressions[col] = f"coalesce(r.{col},b.{col})"
    select = ", ".join(expressions.get(c, "b."+c)+" AS "+c for c in inherited)
    db.execute(f"""CREATE VIEW release_conditions AS SELECT {select},r.remaining_uncertainty AS final_review_limit
        FROM fibril_conditions_036 b LEFT JOIN final_review_037 r USING(observation_id)""")
    # Keep the older sequence layer available for comparisons between releases.
    row = db.execute("""SELECT sequence,coalesce(ptms,''),reference FROM observation_sequences_030
                        WHERE observation_id='AmyPro-AP00025-region' AND chain_id=''""").fetchall()
    check(row == [('DIQKVAGTWY', '', 'PMC9037834')], "Terminal modification target changed")
    db.execute("""CREATE VIEW release_sequences AS SELECT observation_id,chain_id,sequence,sequence_sha256,
        sequence_status,reference,interval,variant,
        CASE WHEN observation_id='AmyPro-AP00025-region' AND chain_id=''
             THEN 'N-terminal acetylation | C-terminal amidation' ELSE ptms END AS ptms
        FROM observation_sequences_030""")
    db.execute("""CREATE VIEW release_condensate_assays AS SELECT a.observation_id,a.endpoint,a.label,
        a.assay_pmid,a.reference,a.locator,a.readout,a.conditions,a.source_key,a.cohort,
        (SELECT group_concat(parent_key,'|') FROM (SELECT p.parent_key FROM observation_parents_030 p
            WHERE p.observation_id=a.observation_id ORDER BY p.parent_key)) AS parent_keys
        FROM reviewed_assays_036 a
        WHERE a.endpoint IN ('llps','condensate_membership','condensate_formation','cellular_puncta')""")
    check(db.execute("SELECT count(*),count(DISTINCT observation_id),count(follow_up) FROM release_conditions").fetchone()
          == (68,68,0), "Unexpected condition cohort")
    check(db.execute("SELECT count(*) FROM release_condensate_assays").fetchone()[0] == 11, "Unexpected condensate outcomes")
    db.execute("CREATE TABLE release_version (version TEXT PRIMARY KEY NOT NULL, schema_stage INTEGER NOT NULL)")
    db.execute("INSERT INTO release_version VALUES (?,37)", (VERSION,))


def catalogue(db, base, out, feature_tools):
    feature_columns, feature_row = feature_tools
    records = read_rows(base/"records.tsv")
    cols = [x[1] for x in db.execute("pragma table_info(source_records_021)")]
    data = {r[0]:r for r in db.execute("SELECT * FROM source_records_021")}
    check(len(records) == len(data) == len({r["record_id"] for r in records}) and
          all(tuple(r[c] for c in cols) == data.get(r["record_id"]) for r in records),
          "Catalogue rows differ from SQLite")
    sequences = {r["record_id"]:r["sequence"] for r in records}
    ids = set(sequences)
    with gzip.open(base/"features.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        check(header == ["record_id", *feature_columns()] and len(header)==445, "Feature header mismatch")
        seen = set()
        for rid,*values in reader:
            check(rid in ids and rid not in seen, "Unknown or duplicate feature ID")
            seen.add(rid)
            check(values == [f"{v:.6g}" for v in feature_row(sequences[rid])], f"Feature mismatch: {rid}")
        check(seen == ids, "Missing feature rows")
    graph = json.loads((base/"graph.json").read_text())
    nodes = {n["id"] for n in graph["nodes"]}
    check(len(nodes)==len(graph["nodes"]) and {n["id"] for n in graph["nodes"] if n["provenance"] not in ("derived","reference")}==ids,
          "Graph nodes disagree with catalogue")
    # The archived 037 graph is the only supported legacy file with external labels.
    legacy = digest(base/"graph.json") == "0d54b3b1f86485ab20a6c135d5fbe20abaa84a80199fe7eb0b8864d6cfbde32c"
    check(all(e["source"] in nodes and (e["target"] in nodes or (legacy and e.get("external")))
              for e in graph["edges"]),
          "Invalid internal edge")
    for f in ("records.tsv","features.tsv.gz","graph.json","conflicts.json","reconcile_stats.json"):
        shutil.copyfile(base/f, out/f)
    return len(ids),len(header)-1


def write_fasta(db, out):
    seen = set()
    with (out/"observations.fasta").open("w", encoding="ascii") as stream:
        rows = db.execute("SELECT observation_id,chain_id,sequence,sequence_sha256 FROM release_sequences ORDER BY observation_id,chain_id")
        for oid,chain,seq,expected in rows:
            key = quote(oid, safe="")+"|"+quote(chain, safe="")
            check(key not in seen and hashlib.sha256(seq.encode("ascii")).hexdigest()==expected,
                  f"Duplicate FASTA identifier or sequence hash mismatch: {oid} / {chain}")
            seen.add(key)
            stream.write(">"+key+"\n")
            for i in range(0,len(seq),80):
                stream.write(seq[i:i+80]+"\n")
    return len(seen)


def materialize(db_path, base, repo, out):
    # Reuse the repository's role normalization, publication links and numerical features.
    sys.path[:0] = [str(repo/"src"),str(repo/"scripts")]
    from export_mined import export
    from amylodb.pipeline import _write_modifiers_tsv
    from amylodb.mining.adapter import has_modifier_role, is_condensate
    from amylodb.features_matrix import feature_columns, feature_row
    target = out/"amylodb.sqlite"
    with closing(sqlite3.connect(db_path.as_uri()+"?mode=ro", uri=True)) as src, closing(sqlite3.connect(target)) as db:
        src.backup(db)
        db.execute("PRAGMA foreign_keys=ON")
        with db:
            apply_review(db)
        total,width = catalogue(db,base,out,(feature_columns,feature_row))
        count_seq = write_fasta(db,out)
        for name,query in {
            "assays":"SELECT * FROM reviewed_assays_036 ORDER BY observation_id,endpoint,label",
            "observation_sequences":"SELECT * FROM release_sequences ORDER BY observation_id,chain_id",
            "fibril_conditions":"SELECT * FROM release_conditions ORDER BY observation_id",
            "condition_limits":"SELECT observation_id,pmid,review_status,locator,remaining_uncertainty FROM final_review_037 ORDER BY observation_id",
            "condensate_assays":"SELECT * FROM release_condensate_assays ORDER BY observation_id,endpoint,label",
            "ure2_arms":"SELECT * FROM fibril_assay_arms_035 ORDER BY observation_id,arm_code",
            "folds":"SELECT observation_id,source_material_sequence_parent AS strict_block,fold FROM split_blocks_030 JOIN cohort_folds_032 USING(observation_id) ORDER BY observation_id",
        }.items():
            dump(db,out/(name+".tsv"),query)
        counts = dict(db.execute("SELECT review_status,count(*) FROM release_conditions GROUP BY review_status"))
        check(db.execute("pragma integrity_check").fetchone()==("ok",) and not db.execute("pragma foreign_key_check").fetchall(),"SQLite check failed")
    mined = export(str(target))
    side_counts = {}
    for name,predicate in (("condensate_candidates",is_condensate),("modifiers",has_modifier_role)):
        selected = [r for r in mined if predicate(r)]
        path = out/(name+".tsv")
        _write_modifiers_tsv(selected,str(path))
        old = read_rows(base/path.name)
        new = read_rows(path)
        check(Counter(tuple(r.items()) for r in old)==Counter(tuple(r.items()) for r in new),
              f"Side-table drift requires review: {name}")
        side_counts[name]=len(selected)
    shutil.copyfile(HERE/"README.md",out/"README.md")
    manifest = {"release":VERSION,"schema_stage":37,"parent_database_sha256":digest(db_path),
                "review_sha256":digest(HERE/"final_review.tsv"),"builder_sha256":digest(Path(__file__)),
                "catalogue_records":total,"catalogue_feature_width":width,
                "observation_sequences":count_seq,"fibril_review_status":counts,**side_counts}
    (out/"manifest.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
    (out/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(out.iterdir())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo","db","catalogue","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    target = args.out.resolve()
    check(not target.exists(), "Use a new output directory")
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp)/"release"
        folder.mkdir()
        materialize(args.db.resolve(strict=True),args.catalogue.resolve(strict=True),args.repo.resolve(strict=True),folder)
        folder.rename(target)
    print((target/"manifest.json").read_text())


if __name__=="__main__":
    main()
