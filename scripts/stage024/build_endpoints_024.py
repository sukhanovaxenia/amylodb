"""Add stage-024 evidence to a new SQLite snapshot. The stage-022 tables remain queryable."""
import argparse
import csv
import json
import os
from collections import Counter
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile


FIELDS = ('observation_id', 'action', 'endpoint', 'label', 'reference',
          'source_url', 'evidence_note', 'control_conditions')
ALLOWED = {
    'aggregation': {'positive'},
    'amyloid_fibrils': {'positive', 'conditional_negative'},
    'amyloid_structure': {'positive'},
    'tht_response': {'positive', 'conditional_negative'},
    'condensate_formation': {'candidate'},
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def build(db, evidence):
    targets = {}
    for oid, action, ref in db.execute("""
        SELECT DISTINCT observation_id, action, reference FROM reviewed_observations_022 o
        WHERE NOT EXISTS (SELECT 1 FROM assay_outcomes_022 a WHERE a.observation_id=o.observation_id)
    """):
        actions, refs = targets.setdefault(oid, (set(), set()))
        actions.add(action)
        refs.add(ref)
    controls = dict(db.execute('SELECT observation_id, conditions FROM negative_controls_022'))
    check(set(targets) == {r['observation_id'] for r in evidence},
          'The evidence IDs do not match the unlabeled observations in the input database')
    for r in evidence:
        oid = r['observation_id']
        actions, refs = targets[oid]
        check(all(r[k] and r[k].strip() for k in FIELDS[:-1]), f'Missing evidence: {oid}')
        check(actions == {r['action']} and r['reference'] in refs, f'Source or action mismatch: {oid}')
        check(r['label'] in ALLOWED.get(r['endpoint'], ()), f'Invalid outcome: {oid}')
        check(r['source_url'].startswith(('https://doi.org/', 'https://pubmed.ncbi.nlm.nih.gov/',
                                          'https://www.rcsb.org/structure/')), f'Invalid source URL: {oid}')
        check(r['control_conditions'] == controls.get(oid, ''), f'Control conditions mismatch: {oid}')
        if r['label'] == 'conditional_negative':
            check(oid in controls, f'Conditional negative lacks a matching control: {oid}')
    for oid in targets.keys() & controls.keys():
        check(any(r['observation_id'] == oid and r['label'] == 'conditional_negative' for r in evidence),
              f'Control is missing its assay-specific result: {oid}')
    db.execute("""CREATE TABLE endpoint_evidence_024 (
        observation_id TEXT NOT NULL, action TEXT NOT NULL, endpoint TEXT NOT NULL,
        label TEXT NOT NULL, reference TEXT NOT NULL, source_url TEXT NOT NULL,
        evidence_note TEXT NOT NULL, control_conditions TEXT NOT NULL,
        PRIMARY KEY (observation_id, endpoint))""")
    db.executemany('INSERT INTO endpoint_evidence_024 VALUES (?,?,?,?,?,?,?,?)',
                   (tuple(r[k] for k in FIELDS) for r in evidence))
    db.execute("""CREATE VIEW assay_outcomes_024 AS
        SELECT observation_id, endpoint, label FROM assay_outcomes_022
        UNION ALL SELECT observation_id, endpoint, label FROM endpoint_evidence_024""")
    db.execute("""CREATE VIEW reviewed_condensate_evidence_024 AS
        SELECT observation_id, endpoint, label, reference FROM reviewed_condensate_evidence_022
        UNION ALL SELECT observation_id, endpoint, label, reference FROM endpoint_evidence_024
        WHERE endpoint IN ('condensate_membership','condensate_formation','cellular_puncta','llps')""")
    coverage = db.execute("""
        SELECT action, count(*), sum(EXISTS(
            SELECT 1 FROM assay_outcomes_024 a WHERE a.observation_id=o.observation_id))
        FROM (SELECT DISTINCT action, observation_id FROM reviewed_observations_022) o
        GROUP BY action ORDER BY action""").fetchall()
    check(all(total == covered for _, total, covered in coverage), 'Incomplete endpoint coverage')
    check(db.execute('PRAGMA integrity_check').fetchall() == [('ok',)], 'SQLite integrity check failed')
    return {'new_observations': len(targets), 'new_outcomes': len(evidence),
            'new_by_endpoint': dict(Counter(r['endpoint'] for r in evidence)),
            'coverage': {a: {'observations': t, 'with_endpoint': c} for a, t, c in coverage}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--evidence', type=Path, default=Path(__file__).with_name('endpoint_evidence_024.tsv'))
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f'Output already exists: {args.out}')
    with args.evidence.open(encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        check(tuple(reader.fieldnames or ()) == FIELDS, 'Unexpected evidence header')
        evidence = list(reader)
        check(all(None not in r and None not in r.values() for r in evidence), 'Malformed TSV row')
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        staged = Path(tmp) / 'build.sqlite'
        uri = args.db.resolve(strict=True).as_uri() + '?mode=ro'
        with closing(sqlite3.connect(uri, uri=True)) as source, closing(sqlite3.connect(staged)) as db:
            source.backup(db)
            with db:
                result = build(db, evidence)
        os.link(staged, args.out)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
