"""Generate a standalone browsable catalogue from a completed graph release."""

import argparse
import json
from pathlib import Path
import sqlite3

from atlas_layout import layout
from atlas_stats import statistics


def build(database, target, condensatedb=None):
    db = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    try:
        version = db.execute("SELECT version FROM release_version").fetchone()[0]
        nodes = {}
        for r in db.execute("SELECT payload FROM graph_node ORDER BY node_id"):
            n = json.loads(r[0])
            nodes[n["id"]] = {
                k: n.get(k)
                for k in (
                    "id",
                    "protein_name",
                    "gene_name",
                    "uniprot_id",
                    "organism",
                    "level",
                    "provenance",
                    "string_id",
                    "is_amyloid",
                )
            }
        for r in db.execute(
            "SELECT record_id,organism,gene_name,pmid,source_pmids,region_start,region_end,source_db FROM source_records_021"
        ):
            n = nodes[r["record_id"]]
            n.update(
                organism=r["organism"],
                gene_name=r["gene_name"],
                start=r["region_start"],
                end=r["region_end"],
                source_db=r["source_db"],
            )
            n["pmids"] = (r["source_pmids"] or r["pmid"] or "").split(";")
        for (
            r
        ) in db.execute("""SELECT l.record_id,l.pdb_id FROM record_structure_links_030 l
            JOIN source_records_021 s ON s.source_db=l.source_db AND s.record_id=l.record_id
            ORDER BY l.record_id,l.pdb_id"""):
            nodes[r["record_id"]].setdefault("pdb", []).append(r["pdb_id"])
        edges = [
            json.loads(r[0])
            for r in db.execute("SELECT payload FROM graph_edge ORDER BY edge_no")
        ]
        stats = statistics(db, database, condensatedb)
        assays = {}
        for r in db.execute("""SELECT p.parent_key,a.observation_id,a.endpoint,a.label,a.assay_pmid,a.reference,
            a.locator,a.related_structure FROM reviewed_assays_036 a JOIN observation_parents_030 p USING(observation_id)
            ORDER BY a.observation_id,a.endpoint,a.label"""):
            if r["parent_key"].startswith("uniprot:"):
                assays.setdefault(r["parent_key"][8:], []).append(dict(r))
    finally:
        db.close()
    coords, geography = layout(nodes, edges)
    for i, point in coords.items():
        nodes[i]["xy"] = point
    data = json.dumps(
        dict(
            version=version,
            nodes=nodes,
            edges=edges,
            assays=assays,
            stats=stats,
            layout=geography,
        ),
        ensure_ascii=False,
        separators=(",", ":"),
    )
    template = Path(__file__).with_name("catalogue.html").read_text()
    template = template.replace(
        "/*ATLAS_STYLE*/", Path(__file__).with_name("atlas.css").read_text()
    )
    template = template.replace(
        "/*ATLAS_SCRIPT*/", Path(__file__).with_name("atlas.js").read_text()
    )
    target.write_text(
        template.replace('"__AMYLODB_RELEASE__"', data.replace("<", "\\u003c")),
        encoding="utf-8",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--db", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--condensatedb",
        type=Path,
        help="CondensateDB 002 SQLite for DrLLPS class statistics",
    )
    args = p.parse_args()
    build(args.db, args.out, args.condensatedb)
