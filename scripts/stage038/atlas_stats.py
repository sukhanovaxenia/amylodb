"""Count typed catalogue records and separately summarise DrLLPS annotations."""

import hashlib
import re
from collections import Counter, defaultdict
import sqlite3
from contextlib import closing


def statistics(db, database, condensatedb):
    labels = {"True": "Amyloidogenic", "False": "Non-amyloidogenic", "": "Candidate"}
    amyloid = {}
    for (
        level,
        flag,
        count,
    ) in db.execute("""SELECT record_level,coalesce(is_amyloid,''),count(*)
            FROM source_records_021 GROUP BY record_level,is_amyloid"""):
        amyloid.setdefault(level, {})[labels[flag]] = count
    accession_pattern = re.compile(
        r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?"
    )
    by_accession = defaultdict(set)
    omitted = 0
    for accession, flag in db.execute(
        "SELECT uniprot_id,is_amyloid FROM source_records_021 WHERE record_level='protein'"
    ):
        if accession_pattern.fullmatch(accession or ""):
            by_accession[accession].add(labels[flag or ""])
        else:
            omitted += 1
    distinct = Counter(
        next(iter(flags)) if len(flags) == 1 else "Mixed labels"
        for flags in by_accession.values()
    )
    outcomes = [
        list(r)
        for r in db.execute("""SELECT endpoint,label,count(*)
        FROM release_condensate_assays GROUP BY endpoint,label ORDER BY endpoint,label""")
    ]
    observations = db.execute(
        "SELECT count(DISTINCT observation_id) FROM release_condensate_assays"
    ).fetchone()[0]
    sources = [
        list(r)
        for r in db.execute(
            "SELECT source_db,count(*) FROM source_records_021 GROUP BY source_db ORDER BY count(*) DESC,source_db"
        )
    ]
    stats = dict(
        amyloid=amyloid,
        accessions=distinct,
        omitted=omitted,
        outcomes=outcomes,
        observations=observations,
        sources=sources,
    )
    if condensatedb is None:
        return stats
    with closing(
        sqlite3.connect(condensatedb.resolve().as_uri() + "?mode=ro", uri=True)
    ) as con:
        expected = con.execute(
            "SELECT sha256 FROM import_source WHERE file_name='condensate_candidates.tsv'"
        ).fetchone()
        if (
            not expected
            or hashlib.sha256(
                database.with_name("condensate_candidates.tsv").read_bytes()
            ).hexdigest()
            != expected[0]
        ):
            raise ValueError(
                "CondensateDB candidate snapshot differs from the AmyloDB release"
            )
        scopes = {}
        for label, restrict in [
            (
                "shared",
                "WHERE d.drllps_id IN (SELECT drllps_id FROM drllps_candidate_match)",
            ),
            ("all", ""),
        ]:
            counts = dict(
                con.execute(
                    f"SELECT role,count(*) FROM drllps_entry d {restrict} GROUP BY role"
                )
            )
            terms = [
                list(r)
                for r in con.execute(f"""SELECT c.condensate,count(DISTINCT d.drllps_id)
                FROM drllps_entry d JOIN drllps_condensate c USING(drllps_id) {restrict}
                GROUP BY c.condensate ORDER BY count(DISTINCT d.drllps_id) DESC,c.condensate""")
            ]
            scopes[label] = dict(total=sum(counts.values()), roles=counts, terms=terms)
        stats["drllps"] = scopes
    return stats
