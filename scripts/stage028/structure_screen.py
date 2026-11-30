"""Screen condition-labelled catalogue rows against deposited chains and SIFTS."""
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import load_workbook


def workbook_rows(path, sheet):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        values = book[sheet].values
        fields = next(values)
        yield from (dict(zip(fields, row)) for row in values)
    finally:
        book.close()


def clean(value):
    return '' if value is None or str(value).strip() in ('N.A.', '-', 'NA') else str(value).strip()


ACCESSION = re.compile(r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?')


def catalogue(db, raw):
    records = db.execute("""SELECT source_db,record_id,upper(sequence),protein_name
                            FROM source_records_021 WHERE experimental_label='non-amyloid'
                            ORDER BY source_db,record_id""")
    rows = {(src, rid): dict(source_db=src, record_id=rid, sequence=seq or '', protein_name=name,
                             parent_accessions='', source_structure='', source_model='', source_pmid='',
                             direct_pdb='', source_method='', parent_link_basis='', parent_link_records='') for src, rid, seq, name in records}
    if len(rows) != 3064:
        raise ValueError(f'Expected 3064 rows, found {len(rows)}')
    seen = set()

    def attach(key, seq, acc, structure, model, pmid):
        if key not in rows:
            return
        row = rows[key]
        if clean(seq).upper() != row['sequence']:
            raise ValueError(f'Source sequence mismatch for {key}')
        row.update(parent_accessions='|'.join(sorted(set(ACCESSION.findall(clean(acc))))),
                   source_structure=clean(structure), source_model=clean(model), source_pmid=clean(pmid))
        if row['parent_accessions']:
            row['parent_link_basis'] = 'source_accession'
        seen.add(key)

    def parent_name(name):
        return re.sub(r'[^a-z0-9]', '', re.sub(r'\s*\(.*|\s+precursor$', '', clean(name).casefold()))

    shared = defaultdict(list)
    for i, r in enumerate(workbook_rows(raw/'CPAD/aggregating_peptides.xlsx', 'peptide'), 2):
        attach(('CPAD', f'CPAD_{i}'), r['Peptide'], r['Uniprot ID'], r['Amyloid Structure'], '', r['PMID'])
        if ('AmyLoad' in clean(r['Source (Waltz-DB,CPAD,AmyLoad,Waltz)'])
                and clean(r['Classification']).lower() == 'non-amyloid'
                and ACCESSION.fullmatch(clean(r['Uniprot ID'])) and r['Protein Name']):
            shared[clean(r['Peptide']).upper()].append((parent_name(r['Protein Name']), clean(r['Uniprot ID']), f'CPAD_{i}'))
    with (raw/'waltzdb.csv').open(encoding='utf-8-sig', newline='') as f:
        for i, r in enumerate(csv.DictReader(f)):
            seq = r['Sequence'].strip().upper()
            attach(('WALTZ-DB', f'WDB_{seq}_{i}'), seq, r['UniProt ID'], r['Structures'], r['Model'], r['Reference'])
    with (raw/'AmyLoad.csv').open(encoding='utf-8-sig', newline='') as f:
        for i, r in enumerate(csv.DictReader(f)):
            key = ('AmyLoad', f'AL_{i}')
            attach(key, r['Sequence'], '', '', '', '')
            if key in rows:
                matches = shared[rows[key]['sequence']]
                # Skip parenthetical AmyLoad names; their qualifier may identify the organism.
                name = clean(r['Protein Name'])
                candidates = [(a, rid) for n, a, rid in matches if '(' not in name and n == parent_name(name)]
                if candidates and len({a for _, a, _ in matches}) == 1:
                    rows[key].update(parent_accessions=candidates[0][0], parent_link_basis='CPAD cites AmyLoad; peptide, label and parent name agree',
                                     parent_link_records='|'.join(sorted({rid for _,rid in candidates})))
    for r in workbook_rows(raw/'CPAD/amyloid_structure.xlsx', 'final data'):
        pdb = clean(r['PDB-ID']).upper()
        key = ('CPAD-Structures', pdb)
        if key not in rows or clean(r['amyloid/Non-amyloid']).lower() != 'non-amyloid':
            continue
        row = rows[key]
        row['direct_pdb'] = pdb
        # A deposit may contain several entities. Use only the named source entity for metadata.
        if clean(r['Protein Name']).casefold() == row['protein_name'].strip().casefold():
            row.update(parent_accessions='|'.join(sorted(set(ACCESSION.findall(clean(r['UniProt AC']))))),
                       source_method=clean(r['Method']), source_pmid=clean(r['PMID']))
        if row['parent_accessions']:
            row['parent_link_basis'] = 'source_accession'
        seen.add(key)
    if set(rows) != seen:
        raise ValueError(f'Missing raw rows: {sorted(set(rows) - seen)[:12]}')
    return list(rows.values())


def mappings(path, wanted):
    by_chain = defaultdict(list)
    by_acc = defaultdict(set)
    with gzip.open(path, 'rt') as f:
        version = next(f).strip()
        for r in csv.DictReader(f, delimiter='\t'):
            acc = r['SP_PRIMARY']
            if acc in wanted:
                chain = r['PDB'].upper() + '_' + r['CHAIN']
                by_chain[chain].append((acc, int(r['RES_BEG']), int(r['RES_END'])))
                by_acc[acc].add(r['PDB'].upper())
    return version, by_chain, by_acc


def proteins(path):
    name = ''
    seq = []
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if name:
                    yield name, ''.join(seq)
                name = line[1:].split()[0] if ' mol:protein ' in line else ''
                seq = []
            elif name:
                seq.append(line.strip().upper())
    if name:
        yield name, ''.join(seq)


def screen(db, raw, cache, out, write):
    rows = catalogue(db, raw)
    wanted = defaultdict(set)
    sequences = {r['sequence'] for r in rows if r['sequence']}
    for r in rows:
        for acc in filter(None, r['parent_accessions'].split('|')):
            wanted[acc].add(r['sequence'])
    version, regions, parent_pdb = mappings(cache/'pdb_chain_uniprot.tsv.gz', wanted)
    obs_version, observed, _ = mappings(cache/'uniprot_segments_observed.tsv.gz', wanted)
    exact, same_parent, covered = defaultdict(set), defaultdict(set), defaultdict(set)
    deposited = set()
    for chain, seq in proteins(cache/'pdb_seqres.txt.gz'):
        pdb, auth = chain.split('_', 1)
        pdb = pdb.upper()
        key = pdb + '_' + auth
        deposited.add(pdb)
        if seq in sequences:
            exact[seq].add(key)
        for spans, hits in ((regions.get(key, ()), same_parent), (observed.get(key, ()), covered)):
            for acc, begin, end in spans:
                fragment = seq[begin-1:end]
                for target in wanted[acc]:
                    if target and target in fragment:
                        hits[acc, target].add(key)
    stats = Counter()
    for row in rows:
        seq = row['sequence']
        accs = list(filter(None, row['parent_accessions'].split('|')))
        direct = row['direct_pdb']
        ex = exact.get(seq, set())
        parent = set().union(*(parent_pdb[a] for a in accs))
        segment = set().union(*(same_parent[a,seq] for a in accs))
        obs = set().union(*(covered[a,seq] for a in accs))
        status = ('catalog_pdb' if direct and direct in deposited else 'catalog_id_check' if direct else
                  'exact_deposited_chain' if ex else 'observed_parent_segment' if obs else
                  'parent_seqres_segment' if segment else 'parent_structure_only' if parent else 'no_link_in_screen')
        row.update(structure_status=status, catalog_id_in_seqres=int(direct in deposited) if direct else '',
                   exact_chain_count=len(ex), exact_chains='|'.join(sorted(ex)),
                   observed_parent_chain_count=len(obs), observed_parent_examples='|'.join(sorted(obs)[:5]),
                   parent_segment_chain_count=len(segment), parent_segment_examples='|'.join(sorted(segment)[:5]),
                   parent_pdb_count=len(parent), parent_pdb_examples='|'.join(sorted(parent)[:5]))
        stats[status] += 1
    write(out/'negative_structures.tsv', rows)
    return dict(rows=len(rows), by_source=dict(Counter(r['source_db'] for r in rows)), by_status=dict(stats),
                sifts=version, sifts_observed=obs_version, deposited_protein_entries=len(deposited),
                exact_peptides=len({r['sequence'] for r in rows if r['exact_chain_count']}),
                rows_with_accession=sum(bool(r['parent_accessions']) for r in rows),
                rows_with_parent_and_exact=sum(bool(r['parent_pdb_count'] and r['exact_chain_count']) for r in rows))
