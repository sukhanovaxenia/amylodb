"""Audit overlap between reviewed observations before splitting the stage-024 cohort."""
import argparse
import csv
import hashlib
import json
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory


def tsv(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def canonical(accession):
    return 'uniprot:' + re.sub(r'-\d+$', '', accession.strip().upper())


def partition(ids, indices):
    # Connected components ensure every matched pair stays together, including
    # overlaps between different deposits of the same multichain protein.
    links = {i: i for i in ids}

    def root(i):
        while i != links[i]:
            links[i] = links[links[i]]
            i = links[i]
        return i

    for index in indices:
        for members in index.values():
            anchor = min(members)
            for i in members:
                a, b = root(anchor), root(i)
                links[max(a, b)] = min(a, b)
    groups = defaultdict(list)
    for i in sorted(ids):
        groups[root(i)].append(i)
    return {i: 'B-' + sha('\n'.join(members))[:16]
            for members in groups.values() for i in members}


def run(db, links, catalog, out):
    forms = list(db.execute('''SELECT observation_id, action, parent_accession, sequence,
                              sequence_status FROM reviewed_observations_022'''))
    ids = {r[0] for r in forms}
    outcomes = set(db.execute('''SELECT DISTINCT a.observation_id, a.endpoint, a.label
                                FROM assay_outcomes_024 a JOIN reviewed_observations_022 r
                                USING (observation_id)'''))
    if {(r['observation_id'], r['endpoint'], r['label']) for r in links} != outcomes:
        raise ValueError('Stage-025 endpoint coverage differs from the input SQLite snapshot')
    source = defaultdict(set)
    experiments = defaultdict(set)
    for r in links:
        source[r['source_block']].add(r['observation_id'])
        experiments[r['experiment_group']].add(r['observation_id'])
    if sum(map(len, source.values())) != len(ids) or set.union(*source.values()) != ids:
        raise ValueError('Source blocks must partition the cohort')
    source_of = {i: k for k, members in source.items() for i in members}
    parent = defaultdict(set)
    sequence = defaultdict(set)
    donor = defaultdict(set)
    partial = set()
    blanks = {r[0] for r in forms if not r[2]}
    if len(catalog) != len(blanks) or {r['observation_id'] for r in catalog} != blanks:
        raise ValueError('Curated identity links do not match records with missing parent accessions')
    for oid, _, acc, seq, status in forms:
        if not seq or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', seq) or status not in ('complete','partial'):
            raise ValueError(f'Unexpected sequence or coverage status for {oid}')
        sequence[sha(seq)].add(oid)
        if status == 'partial':
            partial.add(oid)
        if acc:
            parent[canonical(acc)].add(oid)
    for oid, acc in db.execute('SELECT observation_id,reference_accession FROM reference_mappings_022'):
        if oid in ids:
            parent[canonical(acc)].add(oid)
    for r in catalog:
        parent[r['parent_key']].add(r['observation_id'])
        if r['shared_material']:
            donor[r['shared_material']].add(r['observation_id'])
    if set.union(*parent.values()) != ids:
        raise ValueError('Missing parent identity')
    policies = {
        'source': [source],
        'source_material': [source, donor],
        'source_material_sequence': [source, donor, sequence],
        'source_material_sequence_parent': [source, donor, sequence, parent],
    }
    blocks = {k: partition(ids, indices) for k, indices in policies.items()}
    strict = blocks['source_material_sequence_parent']
    for index in [source, experiments, donor, sequence, parent]:
        if any(len({strict[i] for i in members}) != 1 for members in index.values()):
            raise ValueError('A verified group crosses strict blocks')
    rows = []
    for oid in sorted(ids):
        rows.append(dict(observation_id=oid, source_block_025=source_of[oid],
                         has_partial_chain=int(oid in partial),
                         parent_keys='|'.join(sorted(k for k, v in parent.items() if oid in v)),
                         **{policy: b[oid] for policy,b in blocks.items()}))
    write(out/'split_blocks.tsv', rows)
    endrows = []
    for ep, label in sorted({(ep,label) for _,ep,label in outcomes}):
        selected = {o for o,e,l in outcomes if (e,l)==(ep,label)}
        endrows.append(dict(endpoint=ep, label=label, observations=len(selected),
                            **{k:len({b[o] for o in selected}) for k,b in blocks.items()}))
    write(out/'endpoint_blocks.tsv', endrows)
    audit = []
    for kind, index in [('material', donor), ('exact_chain_sequence', sequence), ('parent', parent)]:
        for k,members in sorted(index.items()):
            ss = {source_of[i] for i in members}
            if len(ss)>1:
                audit.append(dict(link_type=kind, key=k, observations=len(members), source_blocks=len(ss),
                                  observation_ids='|'.join(sorted(members))))
    write(out/'cross_source_links.tsv', audit)
    return dict(observations=len(ids), experiment_groups=len(experiments), outcomes=len(outcomes),
                complete_and_partial_chain_rows=dict(Counter(row[4] for row in forms)),
                nonempty_parent_keys=len(parent), distinct_chain_sequences=len(sequence),
                cross_source_links=dict(Counter(r['link_type'] for r in audit)),
                policies={k:dict(blocks=len(set(b.values())),
                                 largest_block=max(Counter(b.values()).values())) for k,b in blocks.items()})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', type=Path, required=True)
    p.add_argument('--groups', type=Path, required=True)
    p.add_argument('--parent-links', type=Path, default=Path(__file__).with_name('parent_links.tsv'))
    p.add_argument('--out', type=Path, required=True, help='New directory')
    a=p.parse_args()
    if a.out.exists():
        p.error('Output already exists')
    with TemporaryDirectory(dir=a.out.parent) as tmp:
        folder=Path(tmp)/'results'
        folder.mkdir()
        with closing(sqlite3.connect(a.db.resolve(strict=True).as_uri()+'?mode=ro',uri=True)) as db:
            summary=run(db,tsv(a.groups),tsv(a.parent_links),folder)
        report=json.dumps(summary,indent=2)+'\n'
        (folder/'summary.json').write_text(report,encoding='utf-8')
        folder.rename(a.out)
    print(report,end='')


if __name__ == '__main__':
    main()
