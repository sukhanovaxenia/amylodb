PRAGMA foreign_keys=ON;
CREATE TABLE dedup_run_manifest(
 run_id TEXT PRIMARY KEY, code_rev TEXT NOT NULL, snapshot_sha256 TEXT NOT NULL CHECK(length(snapshot_sha256)=64),
 mode TEXT NOT NULL UNIQUE CHECK(mode='legacy_trace'),
 input_count INTEGER NOT NULL CHECK(input_count=8364), consensus_count INTEGER NOT NULL,
 decision_applied_to_041 INTEGER NOT NULL DEFAULT 0 CHECK(decision_applied_to_041=0)
) STRICT;
CREATE TABLE dedup_segment_inputs(
 run_id TEXT NOT NULL REFERENCES dedup_run_manifest,segment_input_id TEXT NOT NULL,
 source_name TEXT NOT NULL,source_record_id TEXT NOT NULL COLLATE BINARY,pdb_id TEXT NOT NULL,
 chain_scope TEXT NOT NULL,raw_range TEXT NOT NULL,parsed_start INTEGER,parsed_end INTEGER,is_inverted INTEGER,
 sequence_state TEXT NOT NULL CHECK(sequence_state IN ('present','empty_after_parse','enriched_later')),
 sequence_state_at_parse TEXT NOT NULL CHECK(sequence_state_at_parse IN ('present','empty_after_parse')),
 source_sha256 TEXT NOT NULL CHECK(length(source_sha256)=64),source_row_ordinal INTEGER NOT NULL,
 segment_ordinal INTEGER NOT NULL,curated_ordinal INTEGER NOT NULL,variant_token TEXT NOT NULL,
 evidence_tier INTEGER NOT NULL,confidence REAL NOT NULL,
 CHECK((parsed_start IS NULL)=(parsed_end IS NULL) AND is_inverted IS (parsed_start>parsed_end)),
 PRIMARY KEY(run_id,segment_input_id),UNIQUE(run_id,curated_ordinal),
 UNIQUE(run_id,source_sha256,source_row_ordinal,segment_ordinal),
 FOREIGN KEY(run_id,segment_input_id) REFERENCES dedup_group_members(run_id,segment_input_id) DEFERRABLE INITIALLY DEFERRED
) STRICT;
CREATE TABLE dedup_groups(
 run_id TEXT NOT NULL REFERENCES dedup_run_manifest,dedup_group_id TEXT NOT NULL,
 dedup_key_legacy TEXT NOT NULL CHECK(json_type(dedup_key_legacy)='array'),
 effective_key TEXT NOT NULL CHECK(json_type(effective_key)='array'),
 member_count INTEGER NOT NULL CHECK(member_count>0),distinct_pdb_count INTEGER NOT NULL CHECK(distinct_pdb_count BETWEEN 0 AND member_count),
 cross_pdb_collision_flag INTEGER NOT NULL CHECK(cross_pdb_collision_flag=(distinct_pdb_count>1)),
 selected_segment_input_id TEXT NOT NULL, assigned_record_id TEXT NOT NULL,selected INTEGER NOT NULL DEFAULT 1 CHECK(selected=1),
 PRIMARY KEY(run_id,dedup_group_id), UNIQUE(run_id,effective_key), UNIQUE(run_id,assigned_record_id),
 UNIQUE(run_id,dedup_group_id,assigned_record_id),
 FOREIGN KEY(run_id,dedup_group_id,selected_segment_input_id,selected) REFERENCES dedup_group_members(run_id,dedup_group_id,segment_input_id,is_selected_representative) DEFERRABLE INITIALLY DEFERRED
) STRICT;
CREATE TABLE dedup_group_members(
 run_id TEXT NOT NULL,dedup_group_id TEXT NOT NULL,segment_input_id TEXT NOT NULL,
 candidate_rank INTEGER NOT NULL CHECK(candidate_rank>0),is_selected_representative INTEGER NOT NULL CHECK(is_selected_representative IN (0,1)),
 assigned_record_id TEXT NOT NULL, coverage_eligible INTEGER NOT NULL CHECK(coverage_eligible IN (0,1)),
 selection_basis TEXT NOT NULL CHECK(selection_basis IN ('first_in_group_order','rank_tiebreak')),
 PRIMARY KEY(run_id,dedup_group_id,segment_input_id),UNIQUE(run_id,segment_input_id),
 UNIQUE(run_id,dedup_group_id,candidate_rank), UNIQUE(run_id,dedup_group_id,segment_input_id,is_selected_representative),
 FOREIGN KEY(run_id,segment_input_id) REFERENCES dedup_segment_inputs,
 FOREIGN KEY(run_id,dedup_group_id,assigned_record_id) REFERENCES dedup_groups(run_id,dedup_group_id,assigned_record_id)
) STRICT;
CREATE UNIQUE INDEX one_winner ON dedup_group_members(run_id,dedup_group_id) WHERE is_selected_representative;
CREATE TABLE source_segment_bridge(
 run_id TEXT NOT NULL,segment_input_id TEXT NOT NULL,source_segment_ordinal INTEGER NOT NULL,chain_scope TEXT NOT NULL,
 raw_token TEXT NOT NULL,source_start INTEGER NOT NULL,source_end INTEGER NOT NULL,legacy_coordinates_present INTEGER NOT NULL CHECK(legacy_coordinates_present IN (0,1)),
 PRIMARY KEY(run_id,segment_input_id,source_segment_ordinal),
 FOREIGN KEY(run_id,segment_input_id) REFERENCES dedup_segment_inputs
) STRICT;
CREATE VIEW trace_errors AS
 SELECT g.run_id,g.dedup_group_id FROM dedup_groups g JOIN dedup_group_members m USING(run_id,dedup_group_id)
 JOIN dedup_segment_inputs i USING(run_id,segment_input_id) GROUP BY g.run_id,g.dedup_group_id
 HAVING count(*)<>g.member_count OR max(candidate_rank)<>count(*) OR count(distinct nullif(i.pdb_id,''))<>g.distinct_pdb_count OR sum(is_selected_representative)<>1
 UNION ALL SELECT g.run_id,g.dedup_group_id FROM dedup_groups g JOIN dedup_group_members m USING(run_id,dedup_group_id)
 JOIN dedup_segment_inputs i USING(run_id,segment_input_id) JOIN dedup_segment_inputs w ON w.run_id=g.run_id AND w.segment_input_id=g.selected_segment_input_id
 WHERE coverage_eligible<>(i.source_name=w.source_name AND i.pdb_id=w.pdb_id AND i.pdb_id<>'' AND i.is_inverted IS 0 AND i.parsed_start IS w.parsed_start AND i.parsed_end IS w.parsed_end)
 UNION ALL SELECT b.run_id,b.segment_input_id FROM source_segment_bridge b JOIN dedup_segment_inputs i USING(run_id,segment_input_id)
 WHERE b.legacy_coordinates_present<>(i.parsed_start IS NOT NULL) OR (b.legacy_coordinates_present AND (b.source_start<>i.parsed_start OR b.source_end<>i.parsed_end));
CREATE TABLE parser_origins(
 snapshot_id TEXT NOT NULL,segment_input_id TEXT NOT NULL,input_ordinal INTEGER NOT NULL,
 source_name TEXT NOT NULL,source_file_sha256 TEXT NOT NULL CHECK(length(source_file_sha256)=64),
 source_row_ordinal INTEGER NOT NULL CHECK(source_row_ordinal>0),source_element_ordinal INTEGER NOT NULL CHECK(source_element_ordinal>0),
 raw_record_id TEXT NOT NULL,parser_record_id TEXT NOT NULL,raw_pdb_id TEXT NOT NULL,pdb_id TEXT NOT NULL,
 raw_range_text TEXT NOT NULL,parsed_segments TEXT NOT NULL CHECK(json_type(parsed_segments)='array'),
 parse_sequence_state TEXT NOT NULL CHECK(parse_sequence_state IN ('present','empty_after_parse')),variant_token TEXT NOT NULL,
 PRIMARY KEY(snapshot_id,segment_input_id),UNIQUE(snapshot_id,input_ordinal),
 UNIQUE(snapshot_id,source_file_sha256,source_row_ordinal,source_element_ordinal)) STRICT;
CREATE TABLE evidence_anchor(
 snapshot_id TEXT NOT NULL,segment_input_id TEXT NOT NULL,source_segment_ordinal INTEGER NOT NULL,
 source_name TEXT NOT NULL,pdb_id TEXT NOT NULL,source_file_sha256 TEXT NOT NULL,start INTEGER NOT NULL,end INTEGER NOT NULL,
 protein_name TEXT NOT NULL,uniprot_id TEXT NOT NULL,evidence_row INTEGER NOT NULL,legacy_id TEXT NOT NULL,
 entity_id TEXT NOT NULL,chains TEXT NOT NULL,sequence TEXT NOT NULL,status TEXT NOT NULL,proof_sha256 TEXT NOT NULL,proof_url TEXT NOT NULL,
 CHECK((status='filled' AND entity_id<>'' AND chains<>'' AND length(proof_sha256)=64 AND length(sequence)=end-start+1 AND end>=start) OR (status<>'filled' AND sequence='')),
 PRIMARY KEY(snapshot_id,segment_input_id,source_segment_ordinal),
 FOREIGN KEY(snapshot_id,segment_input_id) REFERENCES parser_origins) STRICT;
CREATE TABLE evidence_binding(
 run_id TEXT NOT NULL REFERENCES dedup_run_manifest,snapshot_id TEXT NOT NULL,segment_input_id TEXT NOT NULL,source_segment_ordinal INTEGER NOT NULL,assigned_record_id TEXT NOT NULL,
 PRIMARY KEY(run_id,snapshot_id,segment_input_id,source_segment_ordinal),
 FOREIGN KEY(snapshot_id,segment_input_id,source_segment_ordinal) REFERENCES evidence_anchor) STRICT;
CREATE TABLE snapshot_crosswalk(
 old_snapshot TEXT NOT NULL,old_id TEXT NOT NULL,old_part INTEGER NOT NULL,new_snapshot TEXT NOT NULL,new_id TEXT NOT NULL,new_part INTEGER NOT NULL,
 source_sha256 TEXT NOT NULL,target_sha256 TEXT NOT NULL,reviewed INTEGER NOT NULL CHECK(reviewed=1 AND old_snapshot<>new_snapshot),
 PRIMARY KEY(old_snapshot,old_id,old_part),UNIQUE(new_snapshot,new_id,new_part),
 FOREIGN KEY(old_snapshot,old_id,old_part) REFERENCES evidence_anchor,FOREIGN KEY(new_snapshot,new_id,new_part) REFERENCES evidence_anchor) STRICT;
CREATE VIEW evidence_errors AS
 SELECT b.run_id,b.segment_input_id FROM evidence_binding b
 JOIN evidence_anchor e USING(snapshot_id,segment_input_id,source_segment_ordinal)
 JOIN parser_origins p USING(snapshot_id,segment_input_id)
 JOIN dedup_run_manifest r USING(run_id)
 LEFT JOIN dedup_group_members m USING(run_id,segment_input_id)
 WHERE b.snapshot_id<>r.snapshot_sha256 OR p.source_file_sha256<>e.source_file_sha256
 OR p.source_name<>e.source_name OR p.pdb_id<>e.pdb_id
 OR NOT EXISTS (SELECT 1 FROM json_each(p.parsed_segments) j
 WHERE json_extract(j.value,'$.source_segment_ordinal')=e.source_segment_ordinal
 AND json_extract(j.value,'$.source_start')=e.start AND json_extract(j.value,'$.source_end')=e.end)
 OR (p.source_name IN ('AmyloidAtlas','AmyloidExplorer') AND
 (m.is_selected_representative IS NOT 1 OR m.assigned_record_id IS NOT b.assigned_record_id))
 UNION ALL SELECT r.run_id,e.segment_input_id FROM dedup_run_manifest r JOIN evidence_anchor e ON r.snapshot_sha256=e.snapshot_id
 LEFT JOIN evidence_binding b USING(run_id,snapshot_id,segment_input_id,source_segment_ordinal) WHERE b.run_id IS NULL;
