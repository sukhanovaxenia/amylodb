# AmyloDB 2026.12.18.curation1 (schema 041)

This release adds proposed coordinate resolutions for 50 PDB entries. Zero
structural decisions are applied. The parent audit remains pending and the
control views keep their previous meaning. Of the 62 inherited tables, only
the release_version row changes in the copy. All 21 views are retained.

## Storage and provenance

The four STRICT tables bring the total to 66. The layer adds seven explicit
indexes and two triggers checking JSON intervals on insert and update.

| Table | Rows | Meaning |
| --- | ---: | --- |
| structural_curation_decisions | 59 | 55 source resolutions and 4 derived_041.7 resolutions from 041.3 |
| structural_curation_evidence | 11,090 | Links to source rows, including 1,608 from 040.7 |
| structural_curation_followups | 83 | 59 deferred material checks and 24 open issues including four open C–N observations for 8FNZ |
| structural_curation_import_manifest | 1 | Packet, schema and base digests, counts and imported_at_utc |

Composite foreign keys bind each decision to its audit and PDB, and each
child to its decision and audit. CHECK constraints keep reviewer_status at
proposed and decision_applied_to_040, material_identity_verified and
conditions_verified at zero. No material or experimental equivalence follows
from a coordinate proposal. See schema.sql for the complete contract.

## Build and verification

Use Python 3.11+ with SQLite STRICT and JSON support. From the repository
root, supply the two adjacent frozen release directories under data/releases
and the original packet tree under data/curation or AMYLODB_PACKETS.
The builder reads packet_041_XX.zip in each amylodb-041-XX (01 through 06)
and all files listed by both checksum manifests in amylodb-041-07.
Use --review to specify the latter directory separately. AMYLODB_RELEASES
overrides the releases root. Keep all data outside Git.

```sh
tmp=$(mktemp -d)
python -B -W error scripts/stage041/build_release.py --out "$tmp/release"
(cd "$tmp/release" && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c DATA_SHA256SUMS)
python -B -W error scripts/stage041/build_release.py --target "$tmp/release/amylodb.sqlite" --export "$tmp/export"
```

The builder validates pinned inputs, stages a fresh copy, enables foreign
keys and uses BEGIN IMMEDIATE for DDL, inserts and the release marker.
A failure rolls back the transaction. Only a verified directory is renamed
into place. Use --target on private copies only. A matching repeat checks
schema, manifest and every exported row, returns idempotent_noop and leaves
the database hash unchanged. Payload drift raises VersionPayloadConflictError.
Use --export-only with --target and --export for read-only extraction.

TSV and JSONL preserve source_ordinal order, textual booleans and the NULL
sentinel of 041.7. DATA_SHA256SUMS covers these six byte-stable files.
SHA256SUMS covers all release files except itself. Independent SQLite builds
can differ in SHA256 because imported_at_utc records actual import time.
