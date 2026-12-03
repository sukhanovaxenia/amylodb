# Stage 038 · Resolve the AmyloDB interaction graph

Build from the immutable stage 037 release and the packaged reference index.

```bash
python scripts/stage038/build_release.py \
  --base data/releases/amylodb-2026.12.03 \
  --out data/releases/amylodb-2026.12.03.graph1
```

The parent release retains the mining tables and the historic name-based graph. The new SQLite contains graph_node, graph_edge and graph_interaction_decision including both endpoint FKs. Unique, undirected STRING functional associations store the pair of species-qualified STRING identifiers, network version and score (0–1000). The audit counts each original assertion, including repetitions. The score is a STRING association score. Experimental observations and amyloid/LLPS labels are curated independently.

The packaged index is bounded to assertions seen in the parent release. The normal pipeline audits new assertions outside that index for review. The resolver recovers partner identifiers from the original SQLite by source accession, organism and partner label. For a human source lacking such a row it allows an exact unique official STRING preferred name. Both routes require independent network support for the exact protein pair. Scores are from v12.5 when available, otherwise v12.0. All partner IDs in the source mining table have taxon 9606. Cross-species imports are rejected. Mouse, fly and bovine associations would require a new, species-specific source query.

Protein nodes use UniProt identifiers. Distinct STRING loci sharing an accession can have separate reference nodes with organism, gene and STRING identifiers. Source accession mapping uses an approved HGNC locus when unambiguous. For targets the primary cross-reference uses reviewed human UniProt and STRING aliases. Secondary routes use an approved HGNC cross-reference or a current human UniProt entry confirmed by its accession. See target_id_basis in the audit. Reference membership does not assert amyloid or LLPS status.

Two historical targets lack an active protein-level match in the checked references. ENSP00000493701 maps to ENSG00000231767 (RPS27AP5); its former UniProt A0A2R8Y422 is deleted. ENSP00000480571 maps to HGNC:51504 (CYP3A7-CYP3A51P readthrough) and its source pair also lacks support in the checked networks.

The compact index in src/amylodb/resources/string_index.tsv is sufficient for an offline release build. references.json records URLs and exact SHA-256 digests for rebuilding the index from the source snapshots. Place the reference files in one directory under the filenames used in that manifest. UniProt and HGNC URLs can change contents between releases. Validate the reference files before regenerating this snapshot:

```bash
python - "$refs" <<'PY'
import hashlib, json, pathlib, sys
root = pathlib.Path(sys.argv[1])
for filename, meta in json.loads(pathlib.Path("scripts/stage038/references.json").read_text()).items():
    assert hashlib.sha256((root/filename).read_bytes()).hexdigest() == meta["sha256"], filename
PY
python scripts/stage038/build_index.py --release data/releases/amylodb-2026.12.03 \
  --refs "$refs" --out /tmp/amylodb-string-index.tsv
cmp /tmp/amylodb-string-index.tsv src/amylodb/resources/string_index.tsv
```

Generate the offline catalogue preview, open it in a browser and follow the FUS card. Search covers names, accessions, record IDs, indexed publications and linked PDB records. Region-level records and STRING partner cards are separate. Curator outcomes on protein cards identify the actual material under observation.

```bash
python scripts/stage038/build_preview.py --db data/releases/amylodb-2026.12.03.graph1/amylodb.sqlite --out /tmp/AmyloDB.html
open /tmp/AmyloDB.html
```
