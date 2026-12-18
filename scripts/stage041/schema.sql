PRAGMA foreign_keys = ON;

CREATE TABLE structural_curation_decisions (
  decision_id TEXT PRIMARY KEY,
  audit_structure_id TEXT NOT NULL,
  pdb_id TEXT NOT NULL CHECK(pdb_id GLOB '[0-9][A-Z0-9][A-Z0-9][A-Z0-9]' AND pdb_id NOT IN ('2BEG','6GK3')),
  source_packet TEXT NOT NULL CHECK(source_packet IN ('041.1','041.2','041.3','041.4','041.5','041.6')),
  decision_category TEXT NOT NULL CHECK(decision_category IN ('inverted_span','multi_segment_loss','variant_polymorph_citation','nonlinear_mapping_alt_repr','variant_mod_unk_altloc','residual_shift_core_link')),
  resolution_type TEXT NOT NULL CHECK(resolution_type IN ('align_to_mmcif_segments','exclude_unk_from_core_span','flag_variant_discrepancy','link_external_citation_keep_raw','normalize_via_label_to_mature','preserve_alternative_registers','preserve_altloc_ambiguity','preserve_continuous_peptide_jump','preserve_core_and_full_layers','record_per_chain_mod_coverage','remap_to_canonical_uniprot','restore_all_mmcif_segments','separate_modeled_and_dynamic','split_by_chain_and_gap','split_by_chain_or_segment','split_by_conformation_and_align','split_heteromer_entities')),
  resolution_origin TEXT NOT NULL DEFAULT 'source' CHECK(resolution_origin IN ('source','derived_041.7')),
  coordinate_system TEXT NOT NULL CHECK(coordinate_system IN ('mature_chain','uniprot_precursor','pdb_auth_seq_id','register_union','mixed_entities')),
  raw_atlas_region TEXT NOT NULL,
  raw_explorer_region TEXT NOT NULL,
  resolved_segments_json TEXT NOT NULL CHECK(CASE WHEN json_valid(resolved_segments_json) THEN json_type(resolved_segments_json)='array' AND json_array_length(resolved_segments_json)>0 ELSE 0 END),
  entity_id TEXT NOT NULL,
  conformational_class TEXT,
  base_release_id TEXT NOT NULL CHECK(base_release_id='040'),
  base_release_sha256 TEXT NOT NULL CHECK(base_release_sha256='d9b041ba5fd58a0d9e885fb3d7de2a8a8a42572ea836b47d8e1f23da94b90a0f'),
  source_packet_sha256 TEXT NOT NULL CHECK(length(source_packet_sha256)=64 AND source_packet_sha256 NOT GLOB '*[^0-9a-f]*'),
  source_ordinal INTEGER NOT NULL UNIQUE CHECK(source_ordinal BETWEEN 1 AND 59),
  reviewer_status TEXT NOT NULL DEFAULT 'proposed' CHECK(reviewer_status='proposed'),
  decision_applied_to_040 INTEGER NOT NULL DEFAULT 0 CHECK(decision_applied_to_040=0),
  material_identity_verified INTEGER NOT NULL DEFAULT 0 CHECK(material_identity_verified=0),
  conditions_verified INTEGER NOT NULL DEFAULT 0 CHECK(conditions_verified=0),
  CHECK(decision_id GLOB (source_packet||':'||pdb_id||':[1-9]*')),
  CHECK((source_packet='041.3')=(resolution_origin='derived_041.7')),
  UNIQUE(decision_id,audit_structure_id),
  FOREIGN KEY(audit_structure_id,pdb_id) REFERENCES structural_audit_structures(audit_structure_id,pdb_id) ON DELETE CASCADE,
  FOREIGN KEY(audit_structure_id,entity_id) REFERENCES structural_polymer_entities(audit_structure_id,entity_id) ON DELETE CASCADE
) STRICT;

CREATE TABLE structural_curation_evidence (
  evidence_id TEXT PRIMARY KEY,
  decision_id TEXT NOT NULL,
  audit_structure_id TEXT NOT NULL,
  evidence_type TEXT NOT NULL CHECK(evidence_type IN ('segment_group','chain_coverage','loss_scope','mapping_rule','variant_check','modification_coverage','altloc_check','cn_geometry','citation_link','entity_isolation')),
  source_packet TEXT NOT NULL CHECK(source_packet IN ('040.7','041.1','041.2','041.3','041.4','041.5','041.6')),
  entity_id TEXT,
  chain_scope TEXT NOT NULL,
  verified_value_json TEXT NOT NULL CHECK(CASE WHEN json_valid(verified_value_json) THEN
    json_type(verified_value_json)='object' AND
    (json_type(verified_value_json,'$.pdb_id') IS 'text' OR json_type(verified_value_json,'$.decision_id') IS 'text') AND
    CASE evidence_type
      WHEN 'cn_geometry' THEN json_type(verified_value_json,'$.left_label') IS 'text' AND json_type(verified_value_json,'$.right_label') IS 'text'
      WHEN 'entity_isolation' THEN json_type(verified_value_json,'$.entity_id') IS 'text'
      WHEN 'modification_coverage' THEN json_type(verified_value_json,'$.modification_code') IS 'text'
      WHEN 'altloc_check' THEN json_type(verified_value_json,'$.altloc') IS 'text'
      WHEN 'chain_coverage' THEN json_type(verified_value_json,'$.label_asym_id') IS 'text'
      ELSE 1 END ELSE 0 END),
  source_file TEXT NOT NULL CHECK(source_file GLOB '*.tsv'),
  source_row_ref INTEGER NOT NULL CHECK(source_row_ref>=2),
  source_ordinal INTEGER NOT NULL UNIQUE CHECK(source_ordinal BETWEEN 1 AND 11090),
  reviewer_status TEXT NOT NULL DEFAULT 'proposed' CHECK(reviewer_status='proposed'),
  decision_applied_to_040 INTEGER NOT NULL DEFAULT 0 CHECK(decision_applied_to_040=0),
  material_identity_verified INTEGER NOT NULL DEFAULT 0 CHECK(material_identity_verified=0),
  conditions_verified INTEGER NOT NULL DEFAULT 0 CHECK(conditions_verified=0),
  UNIQUE(decision_id,source_packet,source_file,source_row_ref),
  FOREIGN KEY(decision_id,audit_structure_id) REFERENCES structural_curation_decisions(decision_id,audit_structure_id) ON DELETE CASCADE,
  FOREIGN KEY(audit_structure_id,entity_id) REFERENCES structural_polymer_entities(audit_structure_id,entity_id) ON DELETE CASCADE
) STRICT;

CREATE TABLE structural_curation_followups (
  followup_id TEXT PRIMARY KEY,
  decision_id TEXT,
  audit_structure_id TEXT NOT NULL,
  pdb_id TEXT NOT NULL,
  followup_type TEXT NOT NULL CHECK(followup_type IN ('cn_geometry_anomaly','publication_deposit_conflict','variant_label_conflict','species_ambiguity','import_loss_unverified','parser_cause_unverified','material_identity_pending')),
  followup_status TEXT NOT NULL CHECK(followup_status IN ('open','deferred_to_deep_check')),
  blocks_041_7_consolidation INTEGER NOT NULL DEFAULT 0 CHECK(blocks_041_7_consolidation=0),
  details_json TEXT NOT NULL CHECK(CASE WHEN json_valid(details_json) THEN json_type(details_json)='object' AND
    CASE followup_type
      WHEN 'material_identity_pending' THEN json_extract(details_json,'$.scope') IS 'coordinates_only'
      WHEN 'cn_geometry_anomaly' THEN json_type(details_json,'$.cn_angstrom') IS 'text' AND json_type(details_json,'$.label_asym_id') IS 'text'
      WHEN 'publication_deposit_conflict' THEN json_extract(details_json,'$.identifier_in_text_conflict') IS 'true'
      WHEN 'parser_cause_unverified' THEN json_type(details_json,'$.cause') IS 'text' OR json_type(details_json,'$.parser_cause') IS 'text'
      WHEN 'import_loss_unverified' THEN json_extract(details_json,'$.pdb_id') IS pdb_id
      ELSE json_type(details_json,'$.catalogue') IS 'object' END ELSE 0 END),
  source_ordinal INTEGER NOT NULL UNIQUE CHECK(source_ordinal BETWEEN 1 AND 83),
  reviewer_status TEXT NOT NULL DEFAULT 'proposed' CHECK(reviewer_status='proposed'),
  decision_applied_to_040 INTEGER NOT NULL DEFAULT 0 CHECK(decision_applied_to_040=0),
  material_identity_verified INTEGER NOT NULL DEFAULT 0 CHECK(material_identity_verified=0),
  conditions_verified INTEGER NOT NULL DEFAULT 0 CHECK(conditions_verified=0),
  FOREIGN KEY(audit_structure_id,pdb_id) REFERENCES structural_audit_structures(audit_structure_id,pdb_id) ON DELETE CASCADE,
  FOREIGN KEY(decision_id,audit_structure_id) REFERENCES structural_curation_decisions(decision_id,audit_structure_id) ON DELETE CASCADE
) STRICT;

CREATE TABLE structural_curation_import_manifest (
  packet_id TEXT PRIMARY KEY CHECK(packet_id='041.7'),
  schema_version TEXT NOT NULL CHECK(schema_version='041.8'),
  base_release_sha256 TEXT NOT NULL CHECK(base_release_sha256='d9b041ba5fd58a0d9e885fb3d7de2a8a8a42572ea836b47d8e1f23da94b90a0f'),
  data_sha256sums_digest TEXT NOT NULL CHECK(length(data_sha256sums_digest)=64 AND data_sha256sums_digest NOT GLOB '*[^0-9a-f]*'),
  schema_sha256 TEXT NOT NULL CHECK(length(schema_sha256)=64 AND schema_sha256 NOT GLOB '*[^0-9a-f]*'),
  decisions_count INTEGER NOT NULL CHECK(decisions_count=59),
  evidence_count INTEGER NOT NULL CHECK(evidence_count=11090),
  followups_count INTEGER NOT NULL CHECK(followups_count=83),
  imported_at_utc TEXT NOT NULL CHECK(datetime(imported_at_utc) IS NOT NULL AND substr(imported_at_utc,-1)='Z')
) STRICT;
CREATE INDEX idx_scd_pdb ON structural_curation_decisions(pdb_id);
CREATE INDEX idx_scd_packet ON structural_curation_decisions(source_packet);
CREATE INDEX idx_scd_category ON structural_curation_decisions(decision_category);
CREATE INDEX idx_sce_decision ON structural_curation_evidence(decision_id,evidence_type);
CREATE INDEX idx_sce_source ON structural_curation_evidence(source_packet,source_file,source_row_ref);
CREATE INDEX idx_scf_pdb_type ON structural_curation_followups(pdb_id,followup_type,followup_status);
CREATE INDEX idx_scf_decision ON structural_curation_followups(decision_id);

CREATE TRIGGER scd_intervals_insert BEFORE INSERT ON structural_curation_decisions
BEGIN
  SELECT RAISE(ABORT,'invalid segment array') WHERE NOT json_valid(NEW.resolved_segments_json);
  SELECT RAISE(ABORT,'invalid interval') WHERE EXISTS (
    SELECT 1 FROM (
      SELECT type,value,CAST(substr(value,1,instr(value,'-')-1) AS INTEGER) AS lo,
        CAST(substr(value,instr(value,'-')+1) AS INTEGER) AS hi
      FROM json_each(NEW.resolved_segments_json)
    ) WHERE type <> 'text' OR lo<1 OR hi<lo OR value<>printf('%d-%d',lo,hi)
  );
END;

CREATE TRIGGER scd_intervals_update BEFORE UPDATE OF resolved_segments_json ON structural_curation_decisions
BEGIN
  SELECT RAISE(ABORT,'invalid segment array') WHERE NOT json_valid(NEW.resolved_segments_json);
  SELECT RAISE(ABORT,'invalid interval') WHERE EXISTS (
    SELECT 1 FROM (
      SELECT type,value,CAST(substr(value,1,instr(value,'-')-1) AS INTEGER) AS lo,
        CAST(substr(value,instr(value,'-')+1) AS INTEGER) AS hi
      FROM json_each(NEW.resolved_segments_json)
    ) WHERE type <> 'text' OR lo<1 OR hi<lo OR value<>printf('%d-%d',lo,hi)
  );
END;
