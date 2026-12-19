# AmyloDB 2026.12.19.trace1

Stage 042 retains the 041 catalogue, features, graph and annotations. The only
change to amylodb.sqlite is release_version. The curation import timestamp is
inherited. All 59 decisions remain proposed, 83 follow-ups remain recorded and
zero decisions were applied. Research proposals are outside this release.

## Local build

Run from the repository root with the archived sources in configs/trace_021.json,
the 021 build and the 041 release. Keep source order fixed. Paths are relative
to the working directory. Use Python 3.10+ and SQLite 3.37+ with JSON functions.

```sh
export PYTHONPATH=src
work=$(mktemp -d)
s=data/mining_v3/run-009-010-uugT4A/stage-021-regions-bgSP5g/region021
python -B -W error scripts/stage042/convert_021.py --config configs/trace_021.json \
  --records "$s/build/records.tsv" --evidence "$s/region_evidence.tsv" --out "$work/anchor.tsv"
AMYLODB_TRACE_ANCHOR="$work/anchor.tsv" python -B -W error -m pytest -q -p no:cacheprovider tests/test_legacy_trace.py
python -B -W error scripts/stage042/build_release.py --config configs/trace_021.json \
  --base data/releases/amylodb-2026.12.18.curation1 --anchor "$work/anchor.tsv" --out "$work/release"
(cd "$work/release" && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c DATA_SHA256SUMS)
```

Only convert_021 uses the assigned ID to bootstrap the exact historical pair
of files. It pins both hashes and checks the result against the reviewed digest.
For subsequent runs use the exported evidence_anchor.tsv directly. To replay
just the observer use the following command with a fresh output directory.

```sh
python -B -W error -m amylodb.legacy_trace --config configs/trace_021.json \
  --anchor "$work/release/evidence_anchor.tsv" --out "$work/replay"
```

## Audit contract

trace.sqlite holds one legacy run. parser_origins covers all 8,364 parser
outputs before enrichment. dedup_segment_inputs and dedup_group_members cover
the 1,454 inputs in 650 groups touching Atlas or Explorer. The 1,449 intervals
in source_segment_bridge include A/B chain parts without extra votes. The
coverage flag requires matching source, PDB and interval. It cannot establish
material identity or structural completeness. Keep the 17 inversions as supplied.

Join evidence_anchor to evidence_binding on (snapshot_id, segment_input_id,
source_segment_ordinal). Assigned IDs and suffixes are outputs. Validate all
672 bindings before filling 496 sequences. The 176 pending rows include two
8A9L records awaiting entity assignment. snapshot_crosswalk is empty. A new
snapshot requires independent review and a new pinned anchor with an explicit
mapping. No automatic transfer or experimental regrouping is enabled.

Check integrity_check, foreign_key_check, trace_errors and evidence_errors.
SHA256SUMS covers this build. DATA_SHA256SUMS covers six curation exports
and nine ordered trace TSVs (empty field for SQL NULL, SQLite preserves types).
Compare logical contents across SQLite versions. Run IDs incorporate observer
code and ordered source digests.
