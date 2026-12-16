BEGIN IMMEDIATE;
CREATE TABLE control_review (
    observation_id TEXT NOT NULL,
    assay_pmid TEXT NOT NULL,
    source_key TEXT NOT NULL,
    assay_group_id TEXT NOT NULL,
    sequence TEXT,
    parent_accession TEXT,
    coordinates TEXT,
    termini_and_modifications TEXT,
    material_homogeneity TEXT NOT NULL,
    material_description TEXT NOT NULL,
    conditions_text TEXT NOT NULL,
    morphology_method TEXT,
    morphology_result TEXT NOT NULL,
    morphology_negative_verified INTEGER NOT NULL CHECK(morphology_negative_verified IN (0,1)),
    morphology_window_min REAL,
    morphology_window_max REAL,
    morphology_window_unit TEXT,
    dye_readout_summary TEXT,
    dye_window_text TEXT,
    morphology_locator TEXT,
    contrast_observation_ids TEXT,
    condition_delta_summary TEXT,
    crystal_reference TEXT,
    review_status TEXT NOT NULL,
    decision_applied INTEGER NOT NULL CHECK(decision_applied IN (0,1)),
    review_blocker TEXT,
    source_access TEXT NOT NULL,
    endpoint TEXT NOT NULL CHECK(endpoint='amyloid_fibrils'),
    material_level TEXT NOT NULL CHECK(material_level IN
        ('sequence','defined_construct','fraction','unresolved_preparation')),
    review_packet_id TEXT NOT NULL,
    wave TEXT NOT NULL,
    audit_reviewed INTEGER NOT NULL CHECK(audit_reviewed=1),
    input_sha256 TEXT NOT NULL CHECK(length(input_sha256)=64),
    source_label TEXT NOT NULL,
    applied_at TEXT,
    PRIMARY KEY (observation_id,endpoint),
    FOREIGN KEY (observation_id,endpoint,source_label)
        REFERENCES assay_outcomes_030(observation_id,endpoint,label),
    CHECK ((morphology_window_min IS NULL AND morphology_window_max IS NULL
            AND morphology_window_unit IS NULL)
        OR (typeof(morphology_window_min)='real' AND morphology_window_min>0
            AND typeof(morphology_window_max)='real' AND morphology_window_max>=morphology_window_min
            AND morphology_window_unit IS NOT NULL AND morphology_window_unit='h')),
    CHECK (decision_applied=(applied_at IS NOT NULL)),
    CHECK ((wave='C' AND review_status='DEFER' AND decision_applied=0
            AND review_blocker IS NOT NULL AND source_label='conditional_negative')
        OR (wave='B' AND review_status='positive_comparator' AND decision_applied=1
            AND source_label='positive' AND morphology_negative_verified=0)
        OR (wave='A' AND review_status='conditional_negative' AND decision_applied=1
            AND source_label='conditional_negative' AND morphology_negative_verified=1
            AND material_level IN ('sequence','defined_construct') AND sequence IS NOT NULL
            AND morphology_window_min IS NOT NULL AND morphology_locator IS NOT NULL
            AND morphology_method IS NOT NULL AND morphology_method IN ('TEM','EM','AFM')))
) WITHOUT ROWID;

CREATE TABLE morphology_points (
    observation_id TEXT NOT NULL,
    method TEXT NOT NULL,
    time REAL NOT NULL CHECK(typeof(time)='real' AND time>0),
    unit TEXT NOT NULL CHECK(unit IN ('h','weeks')),
    role TEXT NOT NULL CHECK(role IN ('primary','repeat')),
    result TEXT NOT NULL,
    locator TEXT NOT NULL,
    endpoint TEXT NOT NULL DEFAULT 'amyloid_fibrils' CHECK(endpoint='amyloid_fibrils'),
    PRIMARY KEY (observation_id,endpoint,role,time,unit),
    FOREIGN KEY (observation_id,endpoint) REFERENCES control_review
) WITHOUT ROWID;

CREATE VIEW applied_fibril_controls AS SELECT * FROM control_review WHERE decision_applied=1;
CREATE VIEW sequence_fibril_controls AS SELECT * FROM applied_fibril_controls
    WHERE material_level='sequence';
