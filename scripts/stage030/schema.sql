CREATE TABLE observations_030 (
    observation_id TEXT PRIMARY KEY NOT NULL,
    origin TEXT NOT NULL CHECK(origin IN ('024','027','029')),
    source_key TEXT NOT NULL,
    assay_pmid TEXT REFERENCES papers(pmid),
    conditions TEXT,
    description TEXT,
    cohort INTEGER NOT NULL CHECK(cohort IN (0,1))
);
CREATE TABLE observation_sequences_030 (
    observation_id TEXT NOT NULL REFERENCES observations_030,
    chain_id TEXT NOT NULL DEFAULT '',
    sequence TEXT NOT NULL CHECK(length(sequence)>0 AND sequence NOT GLOB '*[^ACDEFGHIKLMNPQRSTVWY]*'),
    sequence_sha256 TEXT NOT NULL CHECK(length(sequence_sha256)=64),
    sequence_status TEXT NOT NULL, reference TEXT, interval TEXT, variant TEXT, ptms TEXT,
    PRIMARY KEY(observation_id,chain_id)
);
CREATE INDEX seq030_hash ON observation_sequences_030(sequence_sha256);
CREATE TABLE observation_parents_030 (
    observation_id TEXT NOT NULL REFERENCES observations_030,
    parent_key TEXT NOT NULL,
    PRIMARY KEY(observation_id,parent_key)
);
CREATE VIEW observation_protein_links_030 AS
    SELECT p.observation_id, p.parent_key, t.id AS protein_id
    FROM observation_parents_030 p JOIN proteins t ON p.parent_key='uniprot:' || upper(t.uniprot_id);
CREATE TABLE assay_outcomes_030 (
    observation_id TEXT NOT NULL REFERENCES observations_030,
    endpoint TEXT NOT NULL, label TEXT NOT NULL, readout TEXT, locator TEXT, reference TEXT,
    PRIMARY KEY(observation_id,endpoint,label)
);
CREATE VIEW cohort_outcomes_030 AS
    SELECT e.* FROM assay_outcomes_030 e JOIN observations_030 o USING(observation_id) WHERE o.cohort=1;
CREATE TABLE split_blocks_030 (
    observation_id TEXT PRIMARY KEY NOT NULL REFERENCES observations_030,
    source TEXT NOT NULL, source_material TEXT NOT NULL,
    source_material_sequence TEXT NOT NULL, source_material_sequence_parent TEXT NOT NULL
);
CREATE VIEW endpoint_blocks_030 AS
    SELECT endpoint,label,count(*) AS observations,count(DISTINCT source) AS source,
        count(DISTINCT source_material) AS source_material,
        count(DISTINCT source_material_sequence) AS source_material_sequence,
        count(DISTINCT source_material_sequence_parent) AS source_material_sequence_parent
    FROM cohort_outcomes_030 JOIN split_blocks_030 USING(observation_id) GROUP BY endpoint,label;
CREATE TABLE assay_structure_evidence_030 (
    observation_id TEXT PRIMARY KEY NOT NULL REFERENCES observations_030,
    source_db TEXT NOT NULL, record_id TEXT NOT NULL,
    pdb_id TEXT NOT NULL, assay_link_basis TEXT NOT NULL,
    FOREIGN KEY(source_db, record_id, pdb_id) REFERENCES record_structure_links_030(source_db, record_id, pdb_id)
);
CREATE VIEW reviewed_assays_030 AS
    SELECT o.observation_id,o.origin,o.cohort,o.assay_pmid,o.source_key,coalesce(nullif(v.control_conditions,''),o.conditions) AS conditions,
           q.endpoint,q.label,coalesce(q.readout,v.evidence_note) AS readout,q.locator,q.reference,
           a.source_db,a.record_id,a.pdb_id AS related_structure,
           s.structural_pmid,a.assay_link_basis
    FROM observations_030 o JOIN assay_outcomes_030 q USING(observation_id)
    LEFT JOIN endpoint_evidence_024 v ON v.observation_id=q.observation_id AND v.endpoint=q.endpoint AND v.label=q.label
    LEFT JOIN assay_structure_evidence_030 a USING(observation_id) LEFT JOIN structures_030 s ON s.pdb_id=a.pdb_id;
CREATE TABLE build_inputs_030 (input_name TEXT PRIMARY KEY NOT NULL, sha256 TEXT NOT NULL);
