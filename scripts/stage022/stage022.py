"""Prepare, build and audit the stage-022 curation layer (Python standard library)."""
import argparse
import csv
import hashlib
import os
import re
import sqlite3
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def keyed(rows):
    result = {(r["source_db"], r["record_id"]): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Duplicate source_db + record_id")
    return result


def apply_candidate_forms(decisions, forms):
    candidates = read(Path(__file__).with_name("candidate_forms_022.tsv"))
    for key, candidate in keyed(candidates).items():
        decision = decisions[key]
        if decision["action"] != "pending" or decision["observation_ids"]:
            continue
        if any((f["source_db"], f["record_id"]) == key for f in forms):
            raise ValueError(f"Pending candidate already has a curated form: {key}")
        old_note = decision["note"]
        note = candidate["conditions"]
        superseded = ("DFNKFH is listed as fibril-forming in the supplementary table. "
                      "Its cited discovery paper tested DFNKF and DFNK. Direct assay of DFNKFH awaits adjudication.")
        if old_note and (key != ("AmyPro", "AP00002#1") or old_note != superseded):
            note = old_note + " | " + note
        forms.append(candidate)
        decision.update(action="candidate", observation_ids=candidate["observation_id"],
                        reference=candidate["reference"], note=note)


def apply_review_notes(decisions):
    htt = decisions[("Cross-Beta DB", "CB_105")]
    if htt["action"] == "pending" and not htt["observation_ids"]:
        old_note = "HTT exon 1 Q44. Native-relative tract 18-61; tested product retains GRELEF after cleavage. Awaiting classification of this experimental form."
        prior_note = htt["note"]
        note = ("Tested HTT exon 1 Q44 retains GRELEF after cleavage. "
                "PolyQ tract: 18-61 in HTT numbering, 24-67 in the tested product. "
                "Experimental evidence for polyQ participation in the fibril core; "
                "exclude this construct from natural-sequence training positives.")
        htt.update(action="exclude", reference="10.1073/pnas.1521933113 | Fig. 1A",
                   note=note if prior_note in ("", old_note) else prior_note + " | " + note)
    row = decisions[("Cross-Beta DB", "CB_106")]
    if row["action"] == "pending" and not row["observation_ids"]:
        row.update(action="exclude", reference="PMID:16114037 | 10.1002/prot.20536",
                   note="Synthetic poly(L-alanine) model peptide. This experiment does not establish a natural PABPN1 A20 form.")


def apply_batch(decisions, forms):
    directory = Path(__file__).parent
    proposals = keyed(read(directory / "batch_decisions_022.tsv"))
    by_source = {}
    for form in read(directory / "batch_forms_022.tsv"):
        key = (form["source_db"], form["record_id"])
        if key not in proposals:
            raise ValueError(f"Batch form without review decision: {key}")
        by_source.setdefault(key, []).append(form)
    for key, proposal in proposals.items():
        row = decisions[key]
        if row["reason"] != proposal["reason"]:
            raise ValueError(f"Changed review scope: {key}")
        if row["action"] != "pending":
            continue
        if row["observation_ids"] or any((f["source_db"], f["record_id"]) == key for f in forms):
            raise ValueError(f"Pending review already contains observations: {key}")
        new_forms = by_source.get(key, [])
        ids = "|".join(dict.fromkeys(f["observation_id"] for f in new_forms))
        forms.extend(new_forms)
        row.update(action=proposal["action"], observation_ids=ids, reference=proposal["reference"],
                   note=" | ".join(filter(None, [row["note"], proposal["note"]])))


def prepare(a):
    records = keyed(read(a.snapshot / "rebuilt/records.tsv"))
    missing = keyed(read(a.snapshot / "region021/regions_to_review.tsv"))
    targets = {k for k,r in records.items() if r["record_level"] == "region" and not r["sequence"]}
    if targets != missing.keys():
        raise ValueError("Queue does not match the rebuilt snapshot")
    forms = read(Path(__file__).with_name("initial_forms.tsv"))
    decisions = []
    for key, r in records.items():
        status = r["sequence_coverage_status"]
        if key in missing:
            status = missing[key]["status"]
        elif r["record_level"] != "region" or status not in ("region_length_mismatch","invalid_sequence"):
            continue
        matches = [f for f in forms if f["source_db"] == key[0] and f["record_id"] == key[1]]
        decisions.append(dict(source_db=key[0], record_id=key[1], protein_name=r["protein_name"],
            reason=status, action="include" if matches else "pending",
            observation_ids="|".join(dict.fromkeys(f["observation_id"] for f in matches)),
            reference=matches[0]["reference"] if matches else "", note=""))
    review_index = keyed(decisions)
    apply_candidate_forms(review_index, forms)
    apply_review_notes(review_index)
    apply_batch(review_index, forms)
    if len(decisions) != 319 or len(targets) != 176:
        raise ValueError("Expected stage 021 with 176 + 143 review targets")
    a.out.mkdir(parents=True, exist_ok=False)
    atlas = read(a.repo/"data/curated/AmyloidAtlas.tsv")
    explorer = read(a.repo/"data/curated/AmyloidExplorer.tsv")
    evidence = []
    for d in decisions:
        pdb = d["record_id"].split("#")[0].upper()
        if not re.fullmatch("[0-9][A-Z0-9]{3}", pdb):
            continue
        for r in atlas:
            if r["PDB_ID"].upper() == pdb:
                evidence.append(dict(record_id=d["record_id"], source_db=d["source_db"], pdb_id=pdb,
                    evidence_source="AmyloidAtlas", description=r["Fibril_Origins"],
                    reported_range=r["Residues_Ordered"], reference=r["DOI_URL"]))
        for r in explorer:
            if r["Name"].upper() == pdb:
                evidence.append(dict(record_id=d["record_id"], source_db=d["source_db"], pdb_id=pdb,
                    evidence_source="AmyloidExplorer", description=r["Description"],
                    reported_range=r["Range"], reference=r["DOI"] or r["PMID"] or "PDB:"+pdb))
    write(a.out/"pdb_source_evidence.tsv", evidence[0], evidence)
    write(a.out/"review.tsv", decisions[0], decisions)
    write(a.out/"forms.tsv", forms[0], forms)
    raw = read(a.repo/"data/curated/amylobase.txt")
    variants = []
    for line,r in enumerate(raw, 2):
        row = {k.strip():v.strip() for k,v in r.items() if k and k.strip()}
        group = (row["Protein ID"],row["Start"],row["Stop"])
        rid = {("P14620","2","99"):"AB_P14620_0",("P05067","672","713"):"AB_P05067_56"}.get(group)
        if rid:
            variants.append(dict(record_id=rid, source_line=line, **row))
    write(a.out/"variant_experiments.tsv", variants[0], variants)
    print(len(decisions), "review rows;", len(variants), "original variant experiments")


def connect_ro(path):
    return sqlite3.connect(path.resolve(strict=True).as_uri()+"?mode=ro", uri=True)


def coverage(row):
    seq = row["sequence"]
    length = int(row["form_length"]) if row["form_length"] else None
    state = row["sequence_status"]
    if state not in {"complete","partial","missing"} or (state == "missing") != (not seq):
        raise ValueError("Invalid sequence_status")
    if seq and not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYOU]+",seq):
        raise ValueError("Invalid sequence alphabet")
    if length is not None and (length < 1 or len(seq) > length):
        raise ValueError("Invalid form length")
    if state == "complete" and len(seq) != length:
        raise ValueError("Complete form length mismatch")
    if state == "partial" and len(seq) == length:
        raise ValueError("Partial sequence equals full length")
    sites = set()
    for s in filter(None,row["observed_segments"].split("|")):
        lo,hi = map(int,s.split("-"))
        if not (row["pdb_id"] and length and 1 <= lo <= hi <= length):
            raise ValueError("Expected form-relative, 1-based closed segments")
        sites.update(range(lo,hi+1))
    return len(sites)/length if sites else None


def put(db, name, rows, primary, extra="", fields=None):
    if fields is None:
        fields = list(rows[0])
    if not all(re.fullmatch(r"[a-zA-Z_][a-zA-Z_0-9]*", k) for k in fields):
        raise ValueError("Unexpected TSV columns")
    db.execute(f'CREATE TABLE {name} (' + ','.join(k+' TEXT' for k in fields)
               + ', PRIMARY KEY ('+primary+')'+extra+')')
    db.executemany(f'INSERT INTO {name} VALUES ('+','.join('?' for _ in fields)+')',
                   ([r[k] for k in fields] for r in rows))


def build(a):
    records = read(a.snapshot/"rebuilt/records.tsv")
    index = keyed(records)
    q = read(a.out/"review.tsv")
    targets = {k for k,r in index.items() if r["record_level"]=="region" and
               (not r["sequence"] or r["sequence_coverage_status"] in {"region_length_mismatch","invalid_sequence"})}
    if keyed(q).keys() != targets:
        raise ValueError("Review keys differ from 021")
    forms = read(a.out/"forms.tsv")
    decisions = keyed(q)
    reviewed_forms = read(Path(__file__).with_name("initial_forms.tsv"))
    apply_candidate_forms(decisions, forms)
    apply_review_notes(decisions)
    for key in dict.fromkeys((f["source_db"], f["record_id"]) for f in reviewed_forms):
        decision = decisions[key]
        if decision["action"] != "pending" or decision["observation_ids"]:
            continue
        if any((f["source_db"], f["record_id"]) == key for f in forms):
            continue
        added = [f for f in reviewed_forms if (f["source_db"], f["record_id"]) == key]
        forms.extend(added)
        decision.update(action="include", reference=added[0]["reference"],
                        observation_ids="|".join(dict.fromkeys(f["observation_id"] for f in added)))
    apply_batch(decisions, forms)
    # Extend only the two exact, previously shipped review decisions.
    additions = [
        (("AmyloidExplorer", "7LC9"), {"7LC9-arch", "7LC9-hairpin"}, "SNCA-41-140-minor-S12"),
        (("AmyPro", "AP00023"), {"INS-isolated-B-fibrils", "INS-B11-17-3HYD"},
         "INS-isolated-B-protofilaments"),
    ]
    for key, previous, new_id in additions:
        decision = decisions[key]
        ids = decision["observation_ids"].split("|")
        if decision["action"] == "include" and set(ids) == previous:
            if not any(f["observation_id"] == new_id for f in forms):
                forms.append(next(f for f in reviewed_forms if f["observation_id"] == new_id))
            decision["observation_ids"] = "|".join([*ids, new_id])
    components = read(Path(__file__).with_name("7QKF_sample.tsv"))
    evidence = read(Path(__file__).with_name("8RVT_evidence.tsv"))
    evidence.extend(read(Path(__file__).with_name("8R1S_evidence.tsv")))
    evidence.extend(read(Path(__file__).with_name("7LC9_evidence.tsv")))
    evidence.extend(read(Path(__file__).with_name("7NCJ_evidence.tsv")))
    evidence.extend(read(Path(__file__).with_name("tau_intervals_022.tsv")))
    evidence.extend(read(Path(__file__).with_name("reviewed_intervals_022.tsv")))
    ordered = {(r["pdb_id"],r["chain_id"]): r for r in evidence
               if r["evidence_type"] in {"ordered_range_in_atlas", "modeled_residues_wwpdb", "modeled_position_union"}}
    # The two chain groups in 8TTL model different segments of one 0N4R tau core.
    short_arm = ordered[("8TTL", "D,E,F")]
    long_arm = ordered[("8TTL", "A,B,C")]
    if short_arm["form_length"] != long_arm["form_length"]:
        raise ValueError("Inconsistent 8TTL form lengths")
    ordered[("8TTL", "A,B,C,D,E,F")] = dict(
        form_length=short_arm["form_length"],
        segments_1based=short_arm["segments_1based"] + "|" + long_arm["segments_1based"],
        source="Union of wwPDB 8TTL modeled positions across D,E,F and A,B,C (0N4R numbering)")
    links = {(r["source_db"],r["record_id"],r["observation_id"]) for r in forms}
    literature = read(Path(__file__).with_name("literature_forms_022.tsv"))
    for f in literature:
        pdb_record = (f["source_db"] == "PDB" and f["pdb_id"] and f["record_id"] == f["pdb_id"])
        pubmed_record = (f["source_db"] == "PubMed" and f["record_id"].isdigit()
                         and f["reference"].split(" | ")[0] == "PMID:" + f["record_id"])
        if not f["reference"] or not (pdb_record or pubmed_record):
            raise ValueError(f"Invalid literature observation: {f}")
        f["coverage_source"] = f["reference"] if f["observed_segments"] else ""
        f["structural_fraction"] = coverage(f)
    batch_intervals = read(Path(__file__).with_name("batch_intervals_022.tsv"))
    batch_sources = {(r["source_db"], r["record_id"], r["observation_id"]): r for r in batch_intervals}
    for f in forms:
        if (f["source_db"],f["record_id"]) not in index or not f["reference"]:
            raise ValueError(f"Unknown or unsourced form {f}")
        annotation = ordered.get((f["pdb_id"], f["chain_id"]))
        f.setdefault("coverage_source", "")
        if annotation:
            interval = annotation["segments_1based"]
            if f["observed_segments"] not in ("", interval) or f["form_length"] != annotation["form_length"]:
                raise ValueError(f"{f['pdb_id']} coverage conflicts with the reviewed annotation")
            f["observed_segments"] = interval
            f["coverage_source"] = annotation["source"]
        batch_interval = batch_sources.get((f["source_db"], f["record_id"], f["observation_id"]))
        if batch_interval and f["observed_segments"]:
            if batch_interval["form_relative_segments"] != f["observed_segments"]:
                raise ValueError(f"Batch structural interval mismatch: {f['observation_id']}")
            f["coverage_source"] = batch_interval["reference"]
        f["structural_fraction"] = coverage(f)
    actions = {"pending","candidate","include","negative_control","modifier","exclude","unresolved","source_only"}
    for r in q:
        act = r["action"]
        ids = set(filter(None,r["observation_ids"].split("|")))
        linked = {i for s,k,i in links if (s,k)==(r["source_db"],r["record_id"])}
        if act not in actions or (act != "pending" and not r["reference"]) or linked != ids:
            raise ValueError(f"Invalid decision or links: {r}")
        if act in {"include","candidate","negative_control","modifier"} and not ids:
            raise ValueError(f"Missing observation: {r}")
        if act in {"exclude","pending","source_only"} and ids:
            raise ValueError(f"Unexpected observation: {r}")
    if a.final and any(r["action"]=="pending" for r in q):
        raise ValueError("Pending rows in review.tsv")
    polys = read(Path(__file__).with_name("polymorphism_022.tsv"))
    comparisons = read(Path(__file__).with_name("core_comparisons_022.tsv"))
    morph_counts = Counter((p["study_doi"], p["sample_group"]) for p in polys)
    for c in comparisons:
        if morph_counts[(c["study_doi"], c["sample_group"])] < 2:
            raise ValueError(f"Core comparison requires multiple morphs: {c['sample_group']}")
    for p in polys:
        for src in filter(None,p["source_rows"].split("|")):
            if tuple(src.split("/",1)) not in index:
                raise ValueError(src)
    controls = read(Path(__file__).with_name("negative_controls_022.tsv"))
    included = {i for r in q if r["action"] == "include" for i in r["observation_ids"].split("|")}
    outcomes = read(Path(__file__).with_name("assay_outcomes_022.tsv"))
    control_ids = {c["observation_id"] for c in controls}
    known_ids = {f["observation_id"] for f in reviewed_forms} | control_ids
    outcome_ids = included | control_ids
    for row in outcomes:
        if (row["observation_id"] not in known_ids or row["endpoint"] not in {"aggregation", "amyloid_fibrils", "mature_fibrils"}
                or row["label"] not in {"positive", "conditional_negative"}):
            raise ValueError(f"Invalid assay outcome: {row}")
    mappings = [r for r in read(Path(__file__).with_name("reference_mappings_022.tsv"))
                if r["observation_id"] in included]
    for control in controls:
        coverage(control)
        if control["action"] != "negative_control" or not all(
                control[field] for field in ("reference", "conditions", "assay", "result")):
            raise ValueError(f"Incomplete negative control: {control['observation_id']}")
    region_checks = read(Path(__file__).with_name("amypro_region_checks_022.tsv"))
    expected = {k for k, r in decisions.items() if k[0] == "AmyPro" and r["reason"] == "region_length_mismatch"}
    if keyed(region_checks).keys() != expected:
        raise ValueError("AmyPro verification rows differ from the snapshot")
    for check in region_checks:
        row = index[(check["source_db"], check["record_id"])]
        start, end = int(row["region_start"]), int(row["region_end"])
        form = row["sequence"]
        if (f"{start}-{end}" != check["source_region"] or not 1 <= start <= end <= len(form)
                or hashlib.sha256(form.encode()).hexdigest() != check["form_sha256"]
                or hashlib.sha256(form[start-1:end].encode()).hexdigest() != check["region_sha256"]):
            raise ValueError(f"AmyPro entry or region differs from the verified source: {check['record_id']}")
    dest = a.out/a.name
    if dest.exists():
        raise FileExistsError(dest)
    fd, tmp = tempfile.mkstemp(dir=a.out)
    os.close(fd)
    try:
        with closing(connect_ro(a.base)) as base, closing(sqlite3.connect(tmp)) as db:
            base.execute("SELECT count(*) FROM proteins").fetchone()
            base.backup(db)
            put(db,"source_records_021",records,"source_db,record_id")
            put(db,"amypro_region_checks_022",region_checks,"source_db,record_id")
            put(db,"region_review_022",q,"source_db,record_id")
            put(db,"form_chains_022",forms + literature,"source_db,record_id,observation_id,chain_id")
            put(db,"sample_components_022",components,"pdb_id,sample_group,component")
            put(db,"structural_evidence_022",evidence,"pdb_id,chain_id,evidence_type")
            put(db,"negative_controls_022",controls,"observation_id")
            put(db,"polymorphs_022",polys,"study_doi,pdb_id,conformation")
            put(db,"core_comparisons_022",comparisons,"study_doi,sample_group")
            db.execute("""CREATE TABLE reference_mappings_022 (
                observation_id TEXT NOT NULL, reference_accession TEXT NOT NULL,
                reference_length INTEGER NOT NULL, reference_form TEXT NOT NULL,
                segments_1based TEXT NOT NULL, PRIMARY KEY (observation_id, reference_accession))""")
            db.executemany("""INSERT INTO reference_mappings_022 VALUES
                (:observation_id, :reference_accession, :reference_length, :reference_form, :segments_1based)""",
                mappings)
            db.execute("""CREATE VIEW reviewed_observations_022 AS
                SELECT DISTINCT f.observation_id, f.chain_id, f.molecule, f.form_level,
                    f.parent_accession, f.variant_type, f.variant, f.PTMs, f.parent_segments,
                    f.sequence, f.sequence_status, f.form_length, f.pdb_id, f.conformation,
                    f.observed_segments, CAST(f.structural_fraction AS REAL) AS structural_fraction,
                    f.coverage_source, f.conditions, COALESCE(q.action,'include') AS action, f.reference
                FROM form_chains_022 f LEFT JOIN region_review_022 q USING (source_db,record_id)
                WHERE q.action IN ('include','negative_control','modifier','unresolved')
                   OR (f.source_db IN ('PDB','PubMed') AND q.record_id IS NULL)
                UNION ALL
                SELECT observation_id, '', molecule, form_level, parent_accession, variant_type,
                    '', '', parent_segments, sequence, sequence_status, form_length, pdb_id, '',
                    observed_segments, NULL, '', conditions || '; ' || assay || ': ' || result,
                    action, reference FROM negative_controls_022""")
            db.execute("""CREATE VIEW reviewed_candidates_022 AS
                SELECT f.*, q.action, q.note
                FROM form_chains_022 f JOIN region_review_022 q USING (source_db,record_id)
                WHERE q.action = 'candidate'""")
            db.execute("""CREATE TABLE assay_outcomes_022 (
                observation_id TEXT NOT NULL, endpoint TEXT NOT NULL, label TEXT NOT NULL,
                PRIMARY KEY (observation_id, endpoint))""")
            db.executemany("INSERT INTO assay_outcomes_022 VALUES (:observation_id, :endpoint, :label)",
                           (row for row in outcomes if row["observation_id"] in outcome_ids))
            directory = Path(__file__).parent
            batch_ids = {f["observation_id"] for f in read(directory / "batch_forms_022.tsv")}
            batch_links = {(f["source_db"], f["record_id"], f["observation_id"])
                           for f in read(directory / "batch_forms_022.tsv")}
            all_ids = {f["observation_id"] for f in forms}
            sources = keyed(read(directory / "batch_decisions_022.tsv"))
            for table, primary in (
                    ("regional_evidence_022", "source_db,record_id,observation_id,start,end"),
                    ("batch_intervals_022", "source_db,record_id,observation_id"),
                    ("variant_measurements_022", "record_id,source_line"),
                    ("observation_evidence_022", "observation_id,endpoint")):
                data = read(directory / (table + ".tsv"))
                fields = list(data[0])
                active = []
                for item in data:
                    oid = item["observation_id"]
                    if table == "variant_measurements_022":
                        review_key = ("Amylobase", item["record_id"])
                        if review_key not in sources:
                            raise ValueError(f"Unknown measurement source: {review_key}")
                        if decisions[review_key]["action"] != sources[review_key]["action"]:
                            continue
                    elif table == "observation_evidence_022":
                        if oid not in batch_ids or not item["reference"]:
                            raise ValueError(f"Unlinked endpoint: {oid}")
                        if oid not in all_ids:
                            continue
                    else:
                        link = (item["source_db"], item["record_id"], oid)
                        if link not in batch_links:
                            raise ValueError(f"Unlinked evidence: {link}")
                        if link not in links:
                            continue
                        if table == "regional_evidence_022":
                            seq = index[link[:2]]["sequence"]
                            start, end = int(item["start"]), int(item["end"])
                            if not 1 <= start <= end <= len(seq) or seq[start-1:end] != item["sequence"]:
                                raise ValueError(f"Regional sequence mismatch: {link}")
                    active.append(item)
                put(db, table, active, primary, fields=fields)
            db.execute("""INSERT INTO assay_outcomes_022
                SELECT observation_id, endpoint, label FROM observation_evidence_022""")
            db.execute("""CREATE VIEW reviewed_condensate_evidence_022 AS
                SELECT observation_id, endpoint, label, reference FROM observation_evidence_022
                WHERE endpoint IN ('condensate_membership','condensate_formation','cellular_puncta','llps')""")
            duplicate = db.execute("""SELECT observation_id,chain_id FROM reviewed_observations_022
                GROUP BY observation_id,chain_id HAVING count(*)>1 LIMIT 1""").fetchone()
            if duplicate:
                raise ValueError(f"Inconsistent duplicate observation: {duplicate}")
            db.commit()
            if db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
                raise ValueError("SQLite integrity check failed")
        os.link(tmp,dest)
    finally:
        os.unlink(tmp)
    print(dest,dict(Counter(r["action"] for r in q)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest="cmd", required=True)
    for cmd in ("prepare","build"):
        s = subs.add_parser(cmd)
        s.add_argument("--snapshot",required=True,type=Path)
        s.add_argument("--out",required=True,type=Path)
        if cmd=="prepare":
            s.add_argument("--repo",required=True,type=Path)
        else:
            s.add_argument("--base",required=True,type=Path)
            s.add_argument("--name",default="review.sqlite",choices=["review.sqlite","final.sqlite"])
            s.add_argument("--final",action="store_true")
    a = p.parse_args()
    if a.cmd=="build" and (a.name=="final.sqlite") != a.final:
        p.error("--name final.sqlite requires --final and vice versa")
    (prepare if a.cmd=="prepare" else build)(a)


if __name__=="__main__":
    main()
