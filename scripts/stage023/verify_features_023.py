"""Recompute all saved feature rows with the explicitly selected Python runtime."""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

from amylodb.features_matrix import feature_columns, feature_row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True, help='Directory with records.tsv and features.tsv.gz')
    build = parser.parse_args().build
    inputs = [build / "records.tsv", build / "features.tsv.gz"]
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    with inputs[0].open(newline="", encoding="utf-8") as stream:
        source = list(csv.DictReader(stream, delimiter="\t"))
    records = {r["record_id"]: r for r in source}
    if len(records) != len(source):
        raise ValueError("Duplicate record ID")
    differences, counts, widths, seen = [], Counter(), Counter(), set()
    with gzip.open(inputs[1], "rt", newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        if header != ["record_id", *feature_columns()]:
            raise ValueError("Feature columns differ")
        for rid, *values in reader:
            if rid in seen or rid not in records or len(values) != 444:
                raise ValueError(f"Duplicate/unknown ID or wrong feature width: {rid}")
            seen.add(rid)
            widths[len(values)] += 1
            expected = [f"{v:.6g}" for v in feature_row(records[rid]["sequence"])]
            changed = [{"column": c, "stored": a, "recomputed": b}
                       for c, a, b in zip(header[1:], values, expected) if a != b]
            if changed:
                differences.append({"record_id": rid, "differences": changed})
                counts.update(c["column"] for c in changed)
    if seen != records.keys():
        raise ValueError("Missing feature rows")
    after = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    if before != after:
        raise ValueError("Source changed during verification")
    print(json.dumps({"python": sys.version, "executable": sys.executable,
                      "records": len(records), "matrix_rows": len(seen),
                      "widths": dict(widths), "ids_equal": True, "header_matches": True,
                      "changed_rows": len(differences), "changed_columns": dict(counts),
                      "differences": differences, "input_sha256": after,
                      "inputs_unchanged": True}, ensure_ascii=False, indent=2))

    if differences:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
