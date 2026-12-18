"""Build the frozen structural audit on a private copy of controls1."""

import argparse
import csv
import hashlib
import io
import itertools
import json
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERSION = "2026.12.18.structures1"
PARENT = "2026.12.16.controls1"
PARENT_SUMS = "200f2dcc089533b2dbd24652a332012bf2f629c1d3609b735df7c9885804bb4e"
SCHEMA_HASH = "503cc5b4e96f3b768ceba8b7d2887019de8c91ee48bd4641974b28a8a7b04ce2"
INPUTS = {
    "structural_citations.tsv": "650bc316d90b62597244572b3e25f60f13b3d81b6e3deb7d06c1eb59cbeab082",
    "structural_discontinuities.tsv": "5d79b3c055035365b36b3877e4c4edda5333a2a8ca2a105a08a81cee67f699d4",
    "structural_polymer_entities.tsv": "1342b16b7be175097274e7309db74e8423ec6d8d927f5d9d58a9886c49544e1b",
    "structural_reference_mappings.tsv": "2ec4d9dd77c74a926b4bebd83caa13dd2f03f0e61842b40d574a32d0ca8ef26f",
    "structural_residue_mapping.tsv": "493a0715642480b8cccf2b8540ca39525fb7549eeb2c60b2dc1aa811216b2272",
    "structural_segments.tsv": "e18f45c94832427fda1651bac0d6cc379843aab13e4388dc7a4fd1244fe1d729",
    "structures_52_registry.tsv": "2c2a8b9a2bfa50c9cf699d5d411464bd0288a27caff2a9832293e219ca4387a9",
}
COUNTS = dict(
    audit_structures=52,
    polymer_entities=59,
    reference_mappings=6604,
    residue_mapping=81200,
    segments=1229,
    discontinuities=138,
    citations=205,
)
FLAGS = ("material_identity_verified", "conditions_verified", "decision_applied")
BOOL = FLAGS + (
    "sequence_verified",
    "has_atoms",
    "has_CA",
    "modification_coordinate_verified",
    "publication_deposit_identifier_conflict",
)


def require(condition, error):
    if not condition:
        raise ValueError(error)


def hashed(path, pin):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == pin, str(path))
    return data


def convert(name, typ, value):
    if name in BOOL:
        require(value in ("true", "false"), name)
        return int(value == "true")
    if typ == "TEXT":
        return value
    if value == "":
        return None
    if typ == "INTEGER":
        require(value.isascii() and value.isdigit(), name)
        return int(value)
    return float(value)


def records(raw, table, meta):
    name = (
        "structures_52_registry" if table == "structural_audit_structures" else table
    ) + ".tsv"
    reader = csv.reader(
        io.StringIO(raw[name].decode("utf8"), newline=""), delimiter="\t", strict=True
    )
    names = [m[1] for m in meta]
    require(next(reader) == names, name + " header")
    for row in reader:
        require(len(row) == len(meta), name + " width")
        require(
            row[-4:] == ["pending_review", "false", "false", "false"],
            name + " review lock",
        )
        yield tuple(convert(m[1], m[2], v) for m, v in zip(meta, row))


def validate(c, raw):
    def scalar(sql):
        return c.execute(sql).fetchone()[0]

    def none(sql):
        row = c.execute(sql).fetchone()
        require(row is None, (sql, row))

    require(scalar("PRAGMA foreign_keys") == 1, "FK disabled")
    none("PRAGMA foreign_key_check")
    require(c.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "integrity")
    for suffix, count in COUNTS.items():
        t = "structural_" + suffix
        require(scalar("SELECT count(*) FROM " + t) == count, t)
        none(
            f"SELECT pdb_id FROM {t} WHERE review_status!='pending_review' OR material_identity_verified OR conditions_verified OR decision_applied"
        )
    # 1. Cohort and controls.
    require(
        dict(
            c.execute(
                "SELECT audit_stage,count(*) FROM structural_audit_structures GROUP BY audit_stage"
            )
        )
        == {"040.2": 2, "040.3": 4, "040.4": 6, "040.5": 4, "040.6": 36},
        "cohort",
    )
    none(
        "SELECT pdb_id FROM structural_audit_structures WHERE (pair_type='control_match')!=(pdb_id IN ('2BEG','6GK3'))"
    )
    # 2. Every CA has exactly one owner, with chain, model, letter and raw ranges intact.
    none("""SELECT r.pdb_id,r.label_seq_id FROM structural_residue_mapping r
        LEFT JOIN structural_segments s USING(audit_structure_id,model,entity_id,label_asym_id)
        WHERE r.has_CA=1 GROUP BY r.rowid
        HAVING sum(CASE WHEN r.label_seq_id BETWEEN s.label_seq_start AND s.label_seq_end
          AND r.auth_asym_id=s.auth_asym_id AND substr(s.segment_sequence,r.label_seq_id-s.label_seq_start+1,1)=r.aa
          THEN 1 ELSE 0 END)!=1""")
    none("""SELECT s.pdb_id FROM structural_segments s JOIN structural_audit_structures a USING(audit_structure_id)
         WHERE s.atlas_region_raw!=a.atlas_region_raw OR s.explorer_region_raw!=a.explorer_region_raw""")
    for col, t, expr in [
        ("ca_residue_count", "residue_mapping", "sum(has_CA)"),
        ("ca_residue_count", "segments", "sum(length(segment_sequence))"),
        ("segment_count", "segments", "count(*)"),
        ("polymer_entity_count", "polymer_entities", "count(*)"),
        ("model_count", "residue_mapping", "count(distinct model)"),
        ("chain_count", "residue_mapping", "count(distinct label_asym_id)"),
        ("discontinuity_count", "discontinuities", "count(*)"),
    ]:
        none(
            f"SELECT pdb_id FROM structural_audit_structures a WHERE {col}!=(SELECT {expr} FROM structural_{t} b WHERE a.audit_structure_id=b.audit_structure_id)"
        )
    # 3–4. Entity, reference and coordinate layers.
    none("""SELECT r.pdb_id FROM structural_residue_mapping r JOIN structural_reference_mappings t
         USING(audit_structure_id,entity_id,label_seq_id) JOIN structural_polymer_entities e USING(audit_structure_id,entity_id)
         WHERE r.accession!=t.accession OR r.uniprot_position IS NOT t.uniprot_position
         OR r.mature_position IS NOT t.mature_position OR r.isoform!=t.isoform OR r.isoform_position IS NOT t.isoform_position
         OR r.tau441 IS NOT t.tau441 OR r.variant_mutation!=t.variant_mutation OR substr(e.polymer_sequence,r.label_seq_id,1)!=r.aa
         OR (r.mon_id='UNK' AND r.accession!='UNK') OR (r.pdb_id='8TEQ' AND r.has_CA AND r.accession!='Q92734')""")
    for p in ("9FOF", "9FOR"):
        require(
            {
                r[0]
                for r in c.execute(
                    "SELECT accession FROM structural_segments WHERE pdb_id=?", (p,)
                )
            }
            == {"Q13148", "P50995"},
            p,
        )
    none("""SELECT pdb_id FROM structural_residue_mapping WHERE has_CA AND (
      (pdb_id='9FH4' AND uniprot_position IS NOT label_seq_id+671+6*(label_seq_id>18)) OR
      (pdb_id='2E8D' AND cast(atom_auth_seq_id as integer)!=label_seq_id+22*(instr('ABCD',label_asym_id)-1)) OR
      (pdb_id='2BEG' AND atom_auth_seq_id=scheme_auth_seq_num))""")
    none("""SELECT pdb_id FROM structural_segments WHERE
         (pdb_id='9FH4' AND conformational_class!=CASE WHEN label_asym_id IN ('A','C','E','G','I') THEN 'G-fold' ELSE 'S-fold' END)
         OR (pdb_id='9CKK' AND conformational_class!='Polymorph A')
         OR (pdb_id='9CKL' AND conformational_class!='Polymorph B')""")
    require(
        scalar("""SELECT count(*) FROM structural_discontinuities WHERE pdb_id IN ('8ORE','8P34')
         AND left_auth='274' AND right_auth='306' AND discontinuity_type='numbering_jump_continuous_peptide_bond'""")
        == 4,
        "3R",
    )
    # 5. Both segment endpoints.
    none("""SELECT d.pdb_id FROM structural_discontinuities d JOIN structural_segments l
        USING(audit_structure_id,model,entity_id,label_asym_id) JOIN structural_segments r
        USING(audit_structure_id,model,entity_id,label_asym_id)
        WHERE l.segment_index=d.left_segment_index AND r.segment_index=d.right_segment_index
        AND (l.label_seq_end!=d.left_label OR r.label_seq_start!=d.right_label OR l.atom_auth_end!=d.left_auth OR r.atom_auth_start!=d.right_auth)""")
    require(
        dict(
            c.execute(
                "SELECT discontinuity_type,count(*) FROM structural_discontinuities GROUP BY 1"
            )
        )
        == dict(
            unmodeled_gap=116,
            spatial_jump_with_numbering_shift=6,
            numbering_jump_continuous_peptide_bond=14,
            cn_geometry_anomaly=2,
        ),
        "gaps",
    )
    # 6. Coordinate chemistry.
    require(
        c.execute("""SELECT mon_id,coalesce(tau441,0),count(*) FROM structural_residue_mapping
       WHERE pdb_id='8FNZ' AND modification_coordinate_verified GROUP BY 1,2 ORDER BY 1,2""").fetchall()
        == [("ACE", 0, 8), ("ALY", 274, 48), ("ALY", 280, 48)],
        "chemistry",
    )
    none(
        "SELECT pdb_id FROM structural_residue_mapping WHERE pdb_id='2BEG' AND mature_position=35 AND mon_id!='MET'"
    )
    # 7. Raw citation evidence and conflicts.
    none("""SELECT c.pdb_id FROM structural_citations c JOIN structural_audit_structures a USING(audit_structure_id)
       WHERE c.citation_status!=a.citation_status OR (c.citation_role='atlas_raw_doi' AND c.identifier_raw!=a.atlas_doi_raw)
       OR (c.citation_role='explorer_raw_doi' AND c.identifier_raw!=a.explorer_doi_raw)
       OR c.publication_deposit_identifier_conflict!=(c.pdb_id IN ('9HGR','9HGS'))""")
    # Compare every typed value in primary key order, independent of physical row placement.
    for suffix in COUNTS:
        t = "structural_" + suffix
        meta = c.execute("PRAGMA table_info(" + t + ")").fetchall()
        pk = primary_key(meta)
        expected = sorted(
            records(raw, t, meta), key=lambda row: tuple(row[m[0]] for m in pk)
        )
        for i, (a, b) in enumerate(
            itertools.zip_longest(expected, ordered(c, t, meta)), 1
        ):
            require(a == b, (t, i, "roundtrip"))


def primary_key(meta):
    return sorted((m for m in meta if m[5]), key=lambda m: m[5])


def ordered(db, table, meta):
    order = ",".join(m[1] for m in primary_key(meta))
    return db.execute(f"SELECT * FROM {table} ORDER BY {order}")


def read_review(folder):
    return {name: hashed(folder / name, h) for name, h in INPUTS.items()}


def schema_objects(db):
    return {
        name: (kind, tbl, sql)
        for name, kind, tbl, sql in db.execute(
            "SELECT name,type,tbl_name,sql FROM sqlite_schema"
        )
    }


def install(db, raw):
    """Install on the staged copy. An identical second call validates without writes."""
    require(not db.in_transaction, "Active transaction")
    db.execute("PRAGMA foreign_keys=ON")
    require(db.execute("PRAGMA foreign_keys").fetchone() == (1,), "FK disabled")
    db.execute("BEGIN IMMEDIATE")
    try:
        require(raw.keys() == INPUTS.keys(), "040.7 inventory")
        for name, h in INPUTS.items():
            require(
                hashlib.sha256(raw[name]).hexdigest() == h, f"040.7 conflict: {name}"
            )
        ddl = hashed(HERE / "schema.sql", SCHEMA_HASH).decode()
        with closing(sqlite3.connect(":memory:")) as scratch:
            scratch.executescript(ddl)
            wanted = schema_objects(scratch)
        version = db.execute(
            "SELECT version,schema_stage FROM release_version"
        ).fetchall()
        current = schema_objects(db)
        fresh = version == [(PARENT, 39)]
        if fresh:
            require(
                not set(map(str.casefold, current)).intersection(
                    map(str.casefold, wanted)
                ),
                "Schema collision",
            )
            # executescript would commit the open transaction on the target.
            stmt = ""
            for line in ddl.splitlines(keepends=True):
                stmt += line
                if sqlite3.complete_statement(stmt):
                    if not stmt.strip().startswith("PRAGMA"):
                        db.execute(stmt)
                    stmt = ""
            require(not stmt.strip(), "Incomplete schema")
            for suffix in COUNTS:
                table = "structural_" + suffix
                meta = db.execute(f"PRAGMA table_info({table})").fetchall()
                cols = ",".join(m[1] for m in meta[:-4])
                params = ",".join("?" for _ in meta[:-4])
                db.executemany(
                    f"INSERT INTO {table} ({cols}) VALUES ({params})",
                    (row[:-4] for row in records(raw, table, meta)),
                )
            db.execute(
                "UPDATE release_version SET version=?,schema_stage=40 WHERE version=? AND schema_stage=39",
                (VERSION, PARENT),
            )
        else:
            require(version == [(VERSION, 40)], "Unexpected release")
        actual = schema_objects(db)
        require(all(actual.get(k) == v for k, v in wanted.items()), "Schema mismatch")
        require(
            db.execute("SELECT version,schema_stage FROM release_version").fetchall()
            == [(VERSION, 40)],
            "Version mismatch",
        )
        validate(db, raw)
        db.commit()
        return fresh
    except BaseException:
        db.rollback()
        raise


def export(db, folder):
    for suffix in COUNTS:
        table = "structural_" + suffix
        meta = db.execute(f"PRAGMA table_info({table})").fetchall()
        fields = [m[1] for m in meta]
        with (folder / (table + ".tsv")).open("x", encoding="utf-8", newline="") as fp:
            writer = csv.writer(fp, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            for row in ordered(db, table, meta):
                writer.writerow(
                    "" if v is None else str(bool(v)).lower() if k in BOOL else v
                    for k, v in zip(fields, row)
                )


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(base, review, out):
    base, review, out = (p.resolve() for p in (base, review, out))
    require(
        not out.exists()
        and not out.is_relative_to(base)
        and not out.is_relative_to(review),
        "Choose a fresh output directory outside inputs",
    )
    sums = hashed(base / "SHA256SUMS", PARENT_SUMS).decode()
    raw = read_review(review)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        for line in sums.splitlines():
            h, name = line.split("  ", 1)
            (stage / name).write_bytes(hashed(base / name, h))
        path = stage / "amylodb.sqlite"
        parent_hash = sha(path)
        manifest = json.loads((stage / "manifest.json").read_bytes())
        require(
            (manifest["release"], manifest["schema_stage"]) == (PARENT, 39),
            "Unexpected manifest",
        )
        with closing(sqlite3.connect(path)) as db:
            install(db, raw)
            export(db, stage)
        manifest.update(
            release=VERSION,
            schema_stage=40,
            parent_release=PARENT,
            parent_database_sha256=parent_hash,
            parent_checksums_sha256=PARENT_SUMS,
            builder_sha256=sha(Path(__file__)),
            structural_schema_sha256=SCHEMA_HASH,
            structural_packet="040.7",
            structural_inputs_sha256=INPUTS,
            structural_counts={"structural_" + k: v for k, v in COUNTS.items()},
        )
        (stage / "manifest.json").write_text(
            json.dumps(manifest, sort_keys=True, indent=2) + "\n", encoding="utf-8"
        )
        doc = stage / "README.md"
        notes = (HERE / "README.md").read_text(encoding="utf-8")
        doc.write_text(
            notes
            + "\n## Inherited release notes\n\n"
            + doc.read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        (stage / "SHA256SUMS").write_text(
            "".join(f"{sha(p)}  {p.name}\n" for p in sorted(stage.iterdir())),
            encoding="utf-8",
        )
        require(not out.exists(), "Output appeared during build")
        stage.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("base", "review", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    build(args.base, args.review, args.out)
