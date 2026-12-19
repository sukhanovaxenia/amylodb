"""Validate evidence by stable keys without parsing suffixes."""

import re


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def key(x):
    return x["snapshot_id"], x["segment_input_id"], x["source_segment_ordinal"]


def identity(rec):
    p = rec._origin
    return dict(
        source_name=rec.source_db,
        pdb_id=(rec.pdb_id or "").upper() or "NO_PDB",
        source_file_sha256=p["source_file_sha256"],
        start=rec.region_start,
        end=rec.region_end,
        protein_name=rec.protein_name,
        uniprot_id=rec.uniprot_id or "",
    )


def apply(records, snapshot, rows, reference):
    by_id = {r._origin["segment_input_id"]: r for r in records}
    ensure(len(by_id) == len(records), "duplicate input")
    updates = []
    seen = set()
    audit = []
    for x in rows:
        k = key(x)
        ensure(
            k[0] == snapshot and k not in seen and reference.get(k) == x,
            "untrusted evidence",
        )
        seen.add(k)
        r = by_id.get(k[1])
        ensure(
            r is not None and not r.sequence and r.record_level.value == "region",
            "empty winner required",
        )
        ensure(
            all(x[field] == v for field, v in identity(r).items()),
            "source or region mismatch",
        )
        parts = [
            p
            for p in r._origin["parsed_segments"]
            if p["source_segment_ordinal"] == k[2]
        ]
        ensure(
            len(parts) == 1
            and (parts[0]["source_start"], parts[0]["source_end"])
            == (x["start"], x["end"]),
            "part mismatch",
        )
        if x["status"] == "filled":
            ensure(
                x["entity_id"].isdigit()
                and x["chains"]
                and all(x["chains"].split(","))
                and re.fullmatch("[a-f0-9]{64}", x["proof_sha256"]),
                "missing proof",
            )
            ensure(
                x["proof_url"]
                .rstrip("/")
                .split("/")[-1]
                .removesuffix(".cif.gz")
                .upper()
                == x["pdb_id"],
                "proof pdb",
            )
            ensure(
                len(x["sequence"]) == x["end"] - x["start"] + 1
                and re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", x["sequence"]),
                "sequence",
            )
            updates.append((r, x["sequence"]))
        else:
            ensure(not x["sequence"], "pending sequence")
        audit.append(dict(**x, assigned_record_id=r.record_id))
    ensure(seen == set(reference), "missing keys")
    for r, s in updates:
        r.sequence = s
    return audit


def crosswalk(old, new, links):
    """Explicit reviewed one-to-one mapping between independently anchored manifests."""
    used = set()
    targets = set()
    out = []
    for link in links:
        k, z = link["old"], link["new"]
        ensure(
            k in old
            and z in new
            and k[0] != z[0]
            and k not in used
            and z not in targets
            and link["reviewed"] is True,
            "unapproved crosswalk",
        )
        a, b = old[k], new[z]
        ensure(
            key(a) == k
            and key(b) == z
            and link["source_sha256"] == a["source_file_sha256"]
            and link["target_sha256"] == b["source_file_sha256"],
            "snapshot mismatch",
        )
        ensure(
            all(
                a[f] == b[f]
                for f in (
                    "source_name",
                    "pdb_id",
                    "start",
                    "end",
                    "entity_id",
                    "chains",
                    "protein_name",
                    "uniprot_id",
                    "proof_sha256",
                    "sequence",
                    "status",
                )
            ),
            "identity mismatch",
        )
        used.add(k)
        targets.add(z)
        out.append(b)
    ensure(used == set(old), "missing mapping")
    return out
