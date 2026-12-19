# amylodb

A unified amyloid database that **reconciles two independently developed data
lines** into one versioned, ML-ready dataset:

1. **Curated sources** — nine curated amyloid databases (WALTZ-DB, Cross-Beta DB,
   AmyLoad, AmyloidExplorer, AmyloidAtlas, Amylobase, AmyPro, AmyloGraph,
   CPAD peptides + structures), parsed into a common record with an 11-level
   structural classification and physicochemical features.
2. **Literature mining** — protein-level extractions mined from PubMed abstracts.
   The recommended `models` mode combines OpenBioNER-v2 (typed NER), the PDBEurope
   protein-structure NER (experimental methods), mDeBERTa-v3 zero-shot NLI
   (aggregation, reversibility, structure, functional class, LLPS) and an
   optional LLM only for fields NLI leaves undecided. All models are frozen and
   run on CPU or Apple GPU.

The two lines use different units (curated records are **peptide/region**
centred; mined records are **protein** centred), so amylodb does not merge them
mechanically. It lifts both into one schema, keeps their identity notions
apart, and reconciles overlaps with tier-weighted voting. Every record carries
its **provenance**, a single ordered **evidence tier**, and a **prion class**.

Outputs feed two downstream projects: the amyloidogenicity predictor
(`amylobert`) consumes the fixed feature matrix, and the graded
classification graph consumes the graph export.

## Open the database and network atlas

Run the commands below from the root of `amylodb`. The frozen graph release is
`2026.12.03.graph1` (SQLite schema 038). The `data/` directory is excluded
from Git. For an existing release, place the complete release folder under
`data/releases/`, retaining its TSV files and `SHA256SUMS`.

```bash
release=data/releases/amylodb-2026.12.03.graph1
(cd "$release" && shasum -a 256 -c SHA256SUMS)
sqlite3 -readonly -header -column "$release/amylodb.sqlite" \
  'SELECT * FROM release_version;
   SELECT kind, count(*) AS edges FROM graph_edge GROUP BY kind ORDER BY kind;'
```

The graph has 8,244 nodes and 7,071 edges, including 2,172 STRING associations.
Use `sqlite3 -readonly "$release/amylodb.sqlite"` for an interactive SQL
session. Type `.tables` to list tables and views, and `.quit` to exit.

### Trace legacy membership (release 042)

The optional [trace build and migration guide](scripts/stage042/README.md)
replays the archived inputs and emits a separate `trace.sqlite`. It keeps
the existing deduplication key, votes and suffix assignment. For
`2026.12.19.trace1`, the builder checks the 6,533 representatives and six
conflicts against 041 byte for byte. It binds 672 pieces of region evidence
by snapshot and source segment, including 176 pending cases. No proposed
curation decision is applied. Existing builds require no new arguments.

### Build the structural curation release (schema 041)

The local release `2026.12.18.curation1` extends a verified copy of
structures1 with 59 proposed decisions for 50 structures, 11,090 evidence
links and 83 follow-ups. **Zero structural decisions are applied.** The
66 tables and 21 views retain the earlier control selections. See the
[schema, input layout and export contract](scripts/stage041/README.md)
for composite keys, JSON triggers, provenance and timestamp behavior.

Use the frozen controls1 and structures1 directories side by side. Keep
the original 041.1–041.7 packets in data/curation or set AMYLODB_PACKETS.
Choose a fresh output directory for each build.

```bash
release=data/releases/amylodb-2026.12.18.curation1
python -B -W error scripts/stage041/build_release.py \
  --base data/releases/amylodb-2026.12.18.structures1 \
  --packets "${AMYLODB_PACKETS:-data/curation}" --out "$release"
(cd "$release" && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c DATA_SHA256SUMS)
PYTHONPATH=src python -B -W error -m pytest -q -p no:cacheprovider tests/test_structural_release.py tests/test_curation_release.py
```

### Build the structural audit (schema 040)

The local release `2026.12.18.structures1` extends the frozen controls1
snapshot with 52 deposit audits and six related tables. All 89,487 new rows
remain pending review. Keep using the controls1 views for applied decisions.
See the [schema and export contract](scripts/stage040/README.md) for keys,
coordinate systems, modification coverage and limitations.

Place the seven original 040.7 TSVs under `data/curation/040.7/` outside Git.
Use Python 3.10+ with SQLite 3.37+ and a fresh destination for each build.

```bash
base=data/releases/amylodb-2026.12.16.controls1
review=data/curation/040.7
release=data/releases/amylodb-2026.12.18.structures1
python scripts/stage040/build_release.py --base "$base" --review "$review" --out "$release"
(cd "$release" && shasum -a 256 -c SHA256SUMS)
sqlite3 -readonly "$release/amylodb.sqlite" '
  SELECT * FROM release_version;
  SELECT audit_stage, count(*), sum(ca_residue_count), sum(decision_applied)
  FROM structural_audit_structures GROUP BY audit_stage ORDER BY audit_stage;'
python -m pytest -q tests/test_structural_release.py
```

The integration tests use both local inputs and skip when either is absent.
The synthetic constraint and writer-lock tests run without the data. The
builder keeps the parent directory intact and exports all seven tables in
primary key order. Select controls1 again to roll back.

### Build the reviewed fibril controls (schema 039)

The local release `2026.12.16.controls1` extends the frozen graph1 database.
Keep the parent intact. The builder checks the pinned parent manifest of hashes
and each listed file. It also checks the exact approved exports of packets
001 (rechecked), 002 and 003. Place `registry.tsv`, `morphology_points.tsv` and
`migration_log.tsv` from the 2026-12-16 15:57:09 UTC registry snapshot in
`data/curation/001-003/`. These inputs and release binaries are outside Git.
Run from the repository root with Python 3.11. Choose a new output directory
for each verification build.

```bash
base=data/releases/amylodb-2026.12.03.graph1
review=data/curation/001-003
release=data/releases/amylodb-2026.12.16.controls1
python scripts/stage039/build_release.py --base "$base" --review "$review" --out "$release"
(cd "$release" && shasum -a 256 -c SHA256SUMS)
sqlite3 -readonly -header -column "$release/amylodb.sqlite" '
  SELECT wave, review_status, count(*) AS observations, sum(decision_applied) AS applied
  FROM control_review GROUP BY wave, review_status ORDER BY wave;
  SELECT observation_id, material_level, morphology_method, morphology_window_min,
         morphology_window_unit FROM applied_fibril_controls
  WHERE review_status = "conditional_negative";'
python -m pytest -q tests/test_control_release.py
```

The integration test needs both local inputs and otherwise skips. Synthetic
constraint and rollback tests run without them. The builder uses a transaction
on a temporary copy and publishes the directory only after validation. For
rollback, select the parent directory again. The optional HTML atlas can be
rebuilt separately and reports original assay labels.

| SQLite table or view and matching TSV stem | Rows | Interpretation |
| --- | ---: | --- |
| `control_review` | 15 | Five confirmed negatives (A), five positive comparators (B), five deferred (C) |
| `applied_fibril_controls` | 10 | A and B only |
| `sequence_fibril_controls` | 7 | Four negatives and three comparators at sequence level |
| `morphology_points` | 12 | Ten dated primary observations and two separate hCT repeats |

`migration_log.tsv` preserves the original application timestamps. TSV uses
`NULL` for missing values and `true` / `false` for flags. Join by
`(observation_id, endpoint)`. The 218 source outcomes, `assays.tsv` and
`fibril_conditions.tsv` retain their source labels. Filter the reviewed views
for decisions on `amyloid_fibrils`. Aggregation and hydrogel outcomes remain
separate. A deferred row can have a verified negative image for a fraction
without identifying the assayed molecule. The material levels are `sequence`,
`defined_construct`, `fraction` and `unresolved_preparation`. The neutral SMA
observation applies only to mica. Its AFM result is reported in text. The
six-day time marks oligomer deposits. No final time is assigned to later deposits.
Neither material level nor application of a decision grants training eligibility.

### Build and open the English atlas

Use the project's Python 3.11 environment (`conda activate amylodb`). For a
fresh environment, create one with `conda create -n amylodb python=3.11 pip`,
activate it, then run `python -m pip install -e .` from the repository root.
The core dependencies include NumPy for the graph layout.

```bash
release=data/releases/amylodb-2026.12.03.graph1
python scripts/stage038/build_preview.py \
  --db "$release/amylodb.sqlite" \
  --condensatedb ../condensatedb/data/run-002/condensatedb-002.sqlite \
  --out "$release/AmyloDB.html"
open "$release/AmyloDB.html"  # macOS
```

On Linux use `xdg-open "$release/AmyloDB.html"`, or open the HTML file directly
in a browser. The atlas works offline. Search for `FUS` or `P35637` to zoom
to the protein, then click the node to open the experimental observations.
**Fit all** restores the whole graph. **Statistics** shows catalogue labels,
curated assay outcomes and graph coverage. The optional `--condensatedb`
argument adds DrLLPS roles and condensate class frequencies. Omit that argument
for a standalone AmyloDB atlas. Keep `condensate_candidates.tsv` beside
the SQLite file when enabling DrLLPS statistics so the builder can verify the
source snapshot.

### Rebuild the SQLite release

The starting point is the frozen stage 037 release directory. Both release
builders require a new output directory. If the destination already contains a
release, choose a fresh path for a verification build or use the existing release
with the commands above.

```bash
base=data/releases/amylodb-2026.12.03
release=data/releases/amylodb-2026.12.03.graph1
python scripts/stage038/build_release.py --base "$base" --out "$release"
(cd "$release" && shasum -a 256 -c SHA256SUMS)
sqlite3 -readonly "$release/amylodb.sqlite" 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

A successful integrity check prints `ok`; the foreign key check returns zero
rows. To recreate stage 037 as well, run the following block **first**, using
the archived stage 036 SQLite and stage 021 catalogue. These are local project
inputs. The source-parsing CLI described below produces the reconciled
catalogue used earlier in the workflow.

```bash
run="$PWD/data/mining_v3/run-009-010-uugT4A"
python scripts/stage037/build_release.py \
  --repo "$PWD" \
  --db "$run/stage-036-sources-wCIdbW/result/final-036.sqlite" \
  --catalogue "$run/stage-021-regions-bgSP5g/rebuilt" \
  --out "$PWD/data/releases/amylodb-2026.12.03"
```

## Architecture

```
curated sources ──▶ parsers ─┐
                             ├─▶ lift to AmyloidRecord ─▶ reconcile ─▶ features (444-wide)
literature ─▶ mining ─▶ adapter ┘        (level-aware)   (tier vote)  ├─▶ graph (nodes + edges)
(PubMed/NER/NLI/LLM, on host)                                          └─▶ records.tsv / sqlite / fasta
```

- **Curated path** runs anywhere, no network or models required.
- **Mining path** runs on a host with PubMed / UniProt / model access and
  writes a JSON of extractions, which is fed back in via `--mined`.

## Install

```bash
pip install -e ".[ml]"          # core + downstream ML baselines
pip install -e ".[mining]"      # add PubMed/NER/NLI/LLM mining (host with models)
pip install -e ".[dev]"         # tests + lint
```

## Build a catalogue from source files

```bash
# 1. edit configs/default.yaml with your curated source paths
# 2. (optional) run mining on a host with model access -> mined.json
# 3. build
python -m amylodb build --config configs/default.yaml
# or explicitly:
python -m amylodb build --waltzdb waltzdb.csv --amyload AmyLoad.csv --out build/out
```

### Outputs (under `output_dir`)

| File | Content |
|------|---------|
| `records.tsv` | one row per consensus record: metadata, provenance, record level, prion class, evidence tier, mined fields |
| `features.tsv.gz` | fixed **444-wide** feature matrix keyed by `record_id` (21 physicochemical + 20 AA + 400 dipeptide + 3 grouped) |
| `graph.json` | nodes (records + protein hubs) and edges (`belongs_to`, `interaction`, `co_mention`) for the graded-classification graph |
| `conflicts.json` | region groups whose label conflict was too close to resolve |
| `reconcile_stats.json` | counts: input, groups, consensus, conflicts, levels, prion-like |

## The model: provenance, evidence tiers, prion class

- **Provenance** — `curated`, `mined`, or `predicted`.
- **Evidence tier** (ordered, higher = stronger): `COMPUTATIONAL < TEXT_MINED <
  LITERATURE_CURATED < STAINING_BINDING < KINETIC < STRUCTURAL`. A literature-mined
  claim never outranks a structurally resolved one; the tier is the single
  source of truth for the consensus voting weight.
- **Prion class** — `not_prion`, `prion_like_domain`, `transmissible_prion`.
  Prion-like-domain RBPs (FUS, hnRNPA1, TDP-43, PRRC2A/B) are **kept and tagged**,
  never dropped, because they are central to translation-coupled RNP condensates.
  Only transmissible mammalian prion pathology can be excluded, and only on
  request (`--exclude-transmissible-prion`).

### Candidate eligibility and evidence of self-aggregation

The curator's decision of 2026-11-14 distinguishes an **amyloidogenicity
candidate** from a protein with demonstrated self-aggregation. At least one
source-specific observation of the protein or a defined region may support
candidate eligibility: aggregation, condensate formation,
a low-complexity region (LCR), an aggregation-prone region (APR), or a
computational prediction of aggregation. Record the entity, source and method
behind each basis. A condensate, LCR/APR or prediction alone does not establish
amyloid formation.

Review candidate eligibility separately from evidence of the protein's own
amyloid aggregation. An appropriately marked `model_only` record with a positive
model vote may be retained as a candidate. Text classification by NLI is distinct
from sequence-based prediction; neither should be presented as experimental
confirmation. "Not established in the reviewed material" is not a negative
experimental result. Entity, organism, role and subtype errors remain errors;
co-mention or regulation of another protein's assembly does not establish the
candidate's own property.

This decision does not select new LCR/APR methods or thresholds, change functional
roles, or modify the saved database automatically. The amylodb-004 audit compares
all **1870 v3e rows against their saved status/evidence**, not historical y/n
correctness marks. It identifies **15 text-supported inclusion proposals**
(13 aggregation, 2 LCR), **9 conditional NLI-only proposals**, and **39 unresolved
rejected rows**. The other 1807 retain their status in this bounded audit; this
is not a new certification of their scientific correctness. No database changes
were applied. See [`docs/changes_from_source.md`](docs/changes_from_source.md),
section 9.15, for provenance, the NLI false-positive control, and limitations.
Candidates without confirmed amyloid evidence remain excluded from training
sets that require confirmed positives.

Curator decisions are carried by two further support values (section 9.16):
`curator_review`, with the basis `aggregation_text` (label `amyloid`) or
`LCR_text` (label `candidate`, `is_amyloid` empty), and `unresolved` (label
`candidate`, no vote). For a UniProt with several rows the reported support is
the strongest one — curated > curator review of an aggregation description >
text > model_only > curator review of an LCR > unresolved — and every row's
decision, with its PMIDs and region or construct scope, is kept in
`evidence_items`.

For eIF3a (mining row 1399), the curator's decision of 2026-11-17 accepts
stress-granule membership as a condensate-component annotation, **not an
aggregator assignment**. A possible modulatory role remains unresolved; no
modifier subtype or confirmed modifier assignment follows from membership.
This record-specific decision does not establish experimental non-amyloidicity
or introduce a general selection rule (section 9.18).

See `docs/running.md` for setup, model download (`scripts/fetch_models.py`),
model validation (`scripts/check_models.py`), mining and the quality audit
(`scripts/audit_mining.py`); `docs/mining.md` for how claims become fields; and
`docs/changes_from_source.md` for the differences from the two source branches
and the measured defects behind them.

## Development

```bash
pip install -e ".[dev]"
pytest -q
ruff check src tests
```

## License

MIT © 2026 Xenia Sukhanova. ORCID 0000-0001-7022-0832.
