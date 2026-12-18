# AmyloDB 2026.12.18.structures1

Schema 040 adds a structural audit of 52 deposits to 2026.12.16.controls1.
The only change to an inherited row is the release_version marker.
All seven new tables have matching UTF-8 TSV files in primary key order.
Empty numeric cells represent SQL NULL. Text preserves empty strings, question
marks and original ranges. Boolean values are lowercase true or false.

| Table | Rows | Key within audit_structure_id |
| --- | ---: | --- |
| structural_audit_structures | 52 | One row per PDB, 50 boundary discrepancies and two controls |
| structural_polymer_entities | 59 | entity_id |
| structural_reference_mappings | 6,604 | entity_id, label_seq_id |
| structural_residue_mapping | 81,200 | model, entity_id, label_asym_id, label_seq_id |
| structural_segments | 1,229 | model, entity_id, label_asym_id, segment_index |
| structural_discontinuities | 138 | model, entity_id, label_asym_id, left_segment_index |
| structural_citations | 205 | citation_index |

The registry key has the form 040:PDB:9FH4. Both audit_structure_id and
pdb_id identify a deposit. Use the complete chain and model key for segments.
Entity numbers are local. 9FOF and 9FOR contain two proteins each. 8TEQ maps
one polymer to two references. Keep unknown entities separate. The registry
retains source ranges verbatim, including reversed Explorer bounds. Only
9FH4 from the 9FH series is in scope. A shared PMID cannot identify a chain.

The segment lengths cover 39,142 Cα positions once. Coordinates do not imply
a rigid core or an experimental endpoint. Of 138 boundaries, 116 have missing
polymer positions, six have a spatial and numbering jump, 14 preserve the
peptide bond across a numbering change and two flag local C–N geometry.
For 9FH4 use the residue map across the deletion. Track alternative locations
and chemical groups by chain. For 8FNZ eight chains have modeled ACE atoms
and all 48 have both ALY positions. Citation roles preserve conflicting
identifiers for 9HGR and 9HGS. Verified metadata does not imply full-text review.

CHECK constraints keep review_status at pending_review and decision_applied,
material_identity_verified and conditions_verified at zero. No assay labels or
training decisions follow from this audit. Preserve the controls1 views for
reviewed fibril controls. Use the parent release directory for rollback.

## Build contract

Python 3.10+ and SQLite 3.37+ with foreign keys and STRICT support are required.
The repository builder verifies the parent checksum manifest, each listed file,
the exact 040.8 DDL and seven pinned 040.7 TSVs. The input registry is named
structures_52_registry.tsv. The output is structural_audit_structures.tsv.
The six other stems are unchanged. The manifest records the input hashes.

BEGIN IMMEDIATE protects DDL, inserts, validation and the release marker
on a temporary copy. A second install on an identical database validates
without writing. Conflicting inputs fail. The CLI requires a new output
directory. SHA256SUMS covers the release payload including all seven exports.
