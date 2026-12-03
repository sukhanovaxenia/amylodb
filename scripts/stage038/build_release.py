"""Publish a resolved graph and relational graph tables as a new AmyloDB release."""
import argparse
import csv
import hashlib
import json
import shutil
import sqlite3
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src'))
from amylodb.graph_identity import INDEX, resolve_interactions

VERSION = '2026.12.03.graph1'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(base, out):
    manifest = json.loads((base/'manifest.json').read_text())
    if (manifest['release'],manifest['schema_stage']) != ('2026.12.03',37):
        raise ValueError('Expected AmyloDB 2026.12.03, schema 037')
    for line in (base/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        if Path(name).name != name or sha(base/name) != digest:
            raise ValueError(f'Parent release checksum failed for {name}')
        shutil.copyfile(base/name, out/name)
    graph = json.loads((out/'graph.json').read_text())
    with (base/'records.tsv').open(newline='',encoding='utf-8') as stream:
        species = {r['record_id']:r['organism'] for r in csv.DictReader(stream,delimiter='\t')}
    assertions = [(e['source'],e['target']) for e in graph['edges'] if e['kind']=='interaction']
    graph['edges'] = [e for e in graph['edges'] if e['kind']!='interaction']
    resolve_interactions(graph,species,assertions)
    audit = graph.pop('interaction_audit')
    with (out/'interaction_resolution.tsv').open('w',newline='',encoding='utf-8') as stream:
        w = csv.DictWriter(stream,fieldnames=list(audit[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(audit)
    (out/'graph.json').write_text(json.dumps(graph,ensure_ascii=False,indent=2)+'\n')

    db = sqlite3.connect(out/'amylodb.sqlite')
    try:
        db.execute('PRAGMA foreign_keys=ON')
        db.executescript("""
        CREATE TABLE graph_node(node_id TEXT PRIMARY KEY, level TEXT NOT NULL, provenance TEXT NOT NULL,
            uniprot_id TEXT, protein_name TEXT, payload TEXT NOT NULL);
        CREATE TABLE graph_edge(edge_no INTEGER PRIMARY KEY,
            source TEXT NOT NULL REFERENCES graph_node(node_id), target TEXT NOT NULL REFERENCES graph_node(node_id),
            kind TEXT NOT NULL, payload TEXT NOT NULL);
        CREATE INDEX graph_edge_source ON graph_edge(source);
        CREATE INDEX graph_edge_target ON graph_edge(target);
        CREATE INDEX graph_node_accession ON graph_node(uniprot_id);
        CREATE TABLE graph_interaction_decision(input_row INTEGER PRIMARY KEY,
            source TEXT NOT NULL REFERENCES graph_node(node_id), source_accession TEXT, organism TEXT,
            original_label TEXT, status TEXT NOT NULL, target TEXT REFERENCES graph_node(node_id),
            target_accession TEXT, source_string TEXT, target_string TEXT, partner_id_basis TEXT, target_id_basis TEXT, network_version TEXT, combined_score INTEGER);
        """)
        with db:
            db.executemany('INSERT INTO graph_node VALUES(?,?,?,?,?,?)', (
                (n['id'],n['level'],n['provenance'],n.get('uniprot_id'),n.get('protein_name'),json.dumps(n))
                for n in graph['nodes']))
            db.executemany('INSERT INTO graph_edge VALUES(?,?,?,?,?)', (
                (i,e['source'],e['target'],e['kind'],json.dumps(e)) for i,e in enumerate(graph['edges'],1)))
            db.executemany('INSERT INTO graph_interaction_decision VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)', (
                (i,r['source'],r['source_accession'],r['organism'],r['original_label'],r['status'],
                 r['target'] or None,r['target_accession'],r['source_string'],r['target_string'],r['partner_id_basis'],r['target_id_basis'],r['network_version'],r['combined_score'] or None)
                for i,r in enumerate(audit,1)))
            db.execute('UPDATE release_version SET version=?,schema_stage=38 WHERE version=? AND schema_stage=37',
                       (VERSION,manifest['release']))
            if db.execute('SELECT * FROM release_version').fetchall() != [(VERSION,38)]:
                raise ValueError('Unexpected parent database version')
        if db.execute('PRAGMA integrity_check').fetchall()!=[('ok',)] or db.execute('PRAGMA foreign_key_check').fetchone():
            raise ValueError('Failed SQLite integrity check')
    finally:
        db.close()
    previous = (out/'README.md').read_text()
    (out/'README.md').write_text(f'# AmyloDB {VERSION}\n\n'+
        'Schema 038 adds graph_node, graph_edge and graph_interaction_decision. Each edge references two declared nodes. '
        'Reference partners have a human UniProt accession and an independently verified functional association in STRING 12.5 or 12.0. '
        'Original assertions and their disposition are in interaction_resolution.tsv. The following notes describe the parent dataset.\n\n'+previous)
    manifest.update(release=VERSION,schema_stage=38,parent_release='2026.12.03',
                    parent_database_sha256=sha(base/'amylodb.sqlite'),builder_sha256=sha(Path(__file__)),
                    graph_resolver_sha256=sha(ROOT/'src/amylodb/graph_identity.py'),
                    interaction_index_sha256=sha(INDEX),graph=graph['stats'])
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    (out/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(out.iterdir()) if p.name!='SHA256SUMS'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', required=True,type=Path)
    parser.add_argument('--out', required=True,type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Choose a new release directory')
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp)/'release'
        folder.mkdir()
        build(args.base,folder)
        folder.rename(args.out)
