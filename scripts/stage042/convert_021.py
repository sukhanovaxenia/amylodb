"""One-time migration on a local copy. No release writes."""

from pathlib import Path
import csv, hashlib
from amylodb.stable_evidence import ensure, identity, key
from amylodb.legacy_trace import snapshot_id, sha, ANCHOR_SHA, RECORDS_SHA
from amylodb.reconcile import reconcile
from amylodb.pipeline import _assign_record_ids


def bootstrap(records, snapshot, evidence, historical_path):
    data = evidence.read_bytes()
    ensure(
        hashlib.sha256(data).hexdigest()
        == "af0f5290cdd2321137d49fa54db964687cc432cedc6dfc460ad548e67d5bfded",
        "021 evidence digest",
    )
    with open(historical_path, newline="") as f:
        historical = {r["record_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    lookup = {r.record_id: r for r in records}
    result = {}
    with open(evidence, newline="") as f:
        for i, x in enumerate(csv.DictReader(f, delimiter="\t"), 1):
            old = x["record_id"]
            r = lookup[old]
            h = historical[old]
            ensure(
                all(
                    x[k] == h[k]
                    for k in (
                        "source_db",
                        "region_start",
                        "region_end",
                        "sequence",
                        "uniprot_id",
                        "protein_name",
                    )
                ),
                "historical identity",
            )
            ensure(
                (
                    r.source_db,
                    r.protein_name,
                    r.uniprot_id or "",
                    r.region_start,
                    r.region_end,
                )
                == (
                    x["source_db"],
                    x["protein_name"],
                    x["uniprot_id"],
                    int(x["region_start"]),
                    int(x["region_end"]),
                ),
                "bootstrap",
            )
            p = r._origin
            (part,) = p["parsed_segments"]
            row = dict(
                snapshot_id=snapshot,
                segment_input_id=p["segment_input_id"],
                source_segment_ordinal=part["source_segment_ordinal"],
                **identity(r),
                evidence_row=i,
                legacy_id=old,
                entity_id=x["entity_id"],
                chains=x["label_asym_ids"],
                sequence=x["sequence"],
                status=x["status"],
                proof_sha256=x["source_sha256"],
                proof_url=x["source_url"],
            )
            ensure(key(row) not in result, "duplicate evidence")
            result[key(row)] = row
    ensure(len(result) == 672, "evidence count")
    return result


if __name__ == "__main__":
    import argparse
    from amylodb.pipeline import load_curated
    from amylodb.__main__ import _load_mined

    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "records", "evidence", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    for filename, digest in [
        (args.records, RECORDS_SHA),
        (
            args.evidence,
            "af0f5290cdd2321137d49fa54db964687cc432cedc6dfc460ad548e67d5bfded",
        ),
    ]:
        ensure(
            sha(Path(filename).read_bytes()) == digest,
            "021 digest mismatch " + str(filename),
        )

    import io, json

    cfg = json.loads(args.config.read_text())
    inputs = cfg["sources"]
    result = reconcile(load_curated(inputs) + _load_mined(cfg["mined"])[0])
    _assign_record_ids(result.consensus)
    anchor = bootstrap(
        result.consensus, snapshot_id(inputs, cfg["mined"]), args.evidence, args.records
    )
    stream = io.StringIO()
    writer = csv.DictWriter(
        stream,
        fieldnames=next(iter(anchor.values())),
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(anchor.values())
    data = stream.getvalue().encode()
    ensure(sha(data) == ANCHOR_SHA, "Unreviewed anchor")
    with open(args.out, "xb") as f:
        f.write(data)
