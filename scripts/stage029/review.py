"""Resolve the 46 priority catalogue records screened in AmyloDB stage 028."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from openpyxl import load_workbook


HERE = Path(__file__).resolve().parent


def read(path, delimiter='\t'):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def keyed(rows, columns):
    index = {tuple(r[k] for k in columns): r for r in rows}
    if len(index) != len(rows):
        raise ValueError(f'Duplicate key: {columns}')
    return index


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_rows(raw, peptides):
    matches = []
    def add(src, rid, seq, label, reference, tem='', ftir='', proteostat='', parent='', upstream=''):
        if seq in peptides:
            rawref = str(reference or '').strip()
            matches.append(dict(source_db=src, record_id=rid, sequence=seq, raw_label=label,
                                reference_raw=rawref, pmid=rawref if re.fullmatch('[1-9][0-9]*',rawref) else '',
                                tem_field=tem, ftir_peaks=ftir, proteostat=proteostat,
                                parent=parent or '', cited_catalogues=upstream or ''))

    for i, r in enumerate(read(raw/'waltzdb.csv', ',')):
        seq = r['Sequence']
        add('WALTZ-DB', f'WDB_{seq}_{i}', seq, r['Classification'], r['Reference'],
            r['TEM Staining'], r['FTIR peaks'], r['Proteostat binding'], r['UniProt ID'])
    for i, r in enumerate(read(raw/'AmyLoad.csv', ',')):
        add('AmyLoad', f'AL_{i}', r['Sequence'], r['Amyloidogenic'], '', parent=r['Protein Name'])
    book = load_workbook(raw/'CPAD/aggregating_peptides.xlsx', read_only=True, data_only=True)
    try:
        table = book['peptide'].values
        fields = next(table)
        for i, values in enumerate(table, 2):
            r = dict(zip(fields, values))
            add('CPAD', f'CPAD_{i}', r['Peptide'], r['Classification'], r['PMID'],
                parent=r['Uniprot ID'], upstream=r['Source (Waltz-DB,CPAD,AmyLoad,Waltz)'])
    finally:
        book.close()
    return sorted(matches, key=lambda x: (x['sequence'], x['source_db'], x['record_id']))


def build(stage, raw, out):
    catalog = keyed(read(stage/'negative_structures.tsv'), ['source_db','record_id'])
    direct = read(stage/'direct_deposition_review.tsv')
    exact = read(stage/'exact_chain_review.tsv')
    depos = keyed(read(HERE/'depositions.tsv'), ['pdb_id'])
    assays = read(HERE/'assays.tsv')
    controls = [a for a in assays if a['label'] == 'conditional_negative']
    keyed(assays, ['arm_id','endpoint'])
    by_record = defaultdict(list)
    by_deposit = defaultdict(list)
    for r in exact:
        k = (r['source_db'],r['record_id'])
        by_record[k].append(r)
        by_deposit[r['pdb_chain'].split('_')[0]].append(r)
    direct_ids = {r['pdb_id'] for r in direct}
    if (len(direct),len(direct_ids),len(by_record),len(exact)) != (23,23,23,36):
        raise ValueError('Stage-028 cohort differs from the reviewed snapshot')
    if set(depos) != {(p,) for p in direct_ids | by_deposit.keys()}:
        raise ValueError('Incomplete deposition review')
    peptides = {catalog[k]['sequence'] for k in by_record}
    raw_rows = source_rows(raw, peptides)
    raw_index = keyed(raw_rows, ['source_db','record_id'])
    by_peptide = defaultdict(list)
    for r in raw_rows:
        by_peptide[r['sequence']].append(r)
    pmid_of = {r['pdb_id']: r['primary_pmid'] for r in direct}
    method_of = {r['pdb_id']: r['method'] for r in direct}
    for pdb, hits in by_deposit.items():
        pmid_of[pdb], = {r['pdb_pmid'] for r in hits}
        method_of[pdb], = {r['pdb_method'] for r in hits}
    negative = defaultdict(list)
    for a in assays:
        k = a['source_db'], a['record_id']
        if k not in catalog or (catalog[k]['sequence'] and catalog[k]['sequence'] != a['sequence']):
            raise ValueError(f'Control identity mismatch: {k}')
        if a['structure_pmid'] != pmid_of[a['pdb_id']]:
            raise ValueError('Check structural publication')
        if a['label'] == 'conditional_negative':
            negative[k].append(a)
    results = []
    links = []
    def record(k,pdb_ids,action,basis,seq,source_ref,source_pmid):
        ref = catalog[k]
        arm = negative.get(k, [])
        results.append(dict(source_db=k[0],record_id=k[1],parent_name=ref['protein_name'],
            sequence=seq, source_label='non-amyloid', review_decision=action,
            eligible_fibril_control=int(bool(arm)), arm_id=arm[0]['arm_id'] if arm else '',
            assay_pmid=arm[0]['assay_pmid'] if arm else '', source_reference_raw=source_ref,
            source_pmid=source_pmid, pdb_ids='|'.join(pdb_ids),
            structural_pmids='|'.join(sorted({pmid_of[p] for p in pdb_ids})), rationale=basis))
    for r in direct:
        p = r['pdb_id']
        decision = depos[p,]
        k = ('CPAD-Structures',r['record_id'])
        arm = negative.get(k, [])
        record(k,[p],decision['review_decision'],decision['rationale'],arm[0]['sequence'] if arm else '',
               r['source_pmid'],r['source_pmid'])
        links.append(dict(source_db=k[0],record_id=k[1],pdb_id=p,matched_chains='',full_CA_match_chains='',
                          link_basis='explicit_catalog_deposition', chemical_identity='see_deposition_review'))
    for k,hits in sorted(by_record.items()):
        r = raw_index[k]
        seq = r['sequence']
        if seq != catalog[k]['sequence'] or r['raw_label'].lower() not in ('no','non-amyloid'):
            raise ValueError(f'Catalogue row mismatch: {k}')
        siblings = by_peptide[seq]
        positive = any(s['raw_label'].lower() in ('amyloid','yes') for s in siblings)
        if k in negative:
            action = 'retain_conditional_control'
            basis = 'Confirmed independently in the primary screen. Keep the independently traced negative assay separate from the positive secondary labels.'
        elif positive:
            action = 'conflicting_catalogue_labels'
            basis = 'Positive and negative source annotations exist for the same peptide. A condition-specific negative experiment is untraced.'
        else:
            action = 'catalogue_negative_only'
            basis = 'Secondary annotations agree; the source of the negative experiment and its row-specific conditions are unverified.'
        pdbs = sorted({h['pdb_chain'].split('_')[0] for h in hits})
        record(k,pdbs,action,basis,seq,r['reference_raw'],r['pmid'])
        for p in pdbs:
            ph = [h for h in hits if h['pdb_chain'].split('_')[0]==p]
            links.append(dict(source_db=k[0],record_id=k[1],pdb_id=p,
                              matched_chains='|'.join(sorted(h['pdb_chain'] for h in ph)),
                              full_CA_match_chains='|'.join(sorted(h['pdb_chain'] for h in ph if h['full_standard_CA_match']=='1')),
                              link_basis='exact_one_letter_sequence',
                              chemical_identity='phosphorylated_form_only_in_deposition' if p=='6CF4' else 'standard_residue_sequence_match'))
    keyed(results,['source_db','record_id'])
    keyed(links,['source_db','record_id','pdb_id'])
    checked = {(r['source_db'],r['record_id']) for r in results}
    if set(negative)-checked or len(checked)!=46:
        raise ValueError('Review coverage differs from target keys')
    for r in assays:
        r['primary_source'] = 'https://pubmed.ncbi.nlm.nih.gov/'+r['assay_pmid']+'/'
    structures = [dict(**r, method=method_of[p], structural_pmid=pmid_of[p],
                       pdb_url='https://www.rcsb.org/structure/'+p,
                       paper_url='https://pubmed.ncbi.nlm.nih.gov/'+pmid_of[p]+'/') for (p,),r in sorted(depos.items())]
    write(out/'priority_review.tsv', sorted(results,key=lambda r:(r['source_db'],r['record_id'])))
    write(out/'structures.tsv', structures)
    write(out/'record_structure_links.tsv', links)
    write(out/'source_crosscheck.tsv', raw_rows)
    write(out/'conditional_controls.tsv', controls)
    write(out/'paired_assay_outcomes.tsv', assays)
    summary = dict(priority_records=len(results), exact_sequences=len(peptides), unique_depositions=len(structures),
                   direct_records=len(direct), exact_records=len(by_record), record_pdb_links=len(links),
                   control_arms=len({r['arm_id'] for r in controls}), control_endpoints=len(controls), reviewed_assay_endpoints=len(assays),
                   catalogue_records_without_paper_level_negative=sum(r['review_decision'] in ('conflicting_catalogue_labels','catalogue_negative_only') for r in results),
                   decisions=dict(sorted(Counter(r['review_decision'] for r in results).items())),
                   nonnumeric_source_references={s:sum(r['source_reference_raw']==s for r in results) for s in sorted({r['source_reference_raw'] for r in results if r['source_reference_raw'] and not r['source_pmid']})},
                   input_sha256={p.name:digest(p) for p in [stage/'negative_structures.tsv',stage/'direct_deposition_review.tsv',
                     stage/'exact_chain_review.tsv',raw/'waltzdb.csv',raw/'AmyLoad.csv',raw/'CPAD/aggregating_peptides.xlsx',
                     HERE/'depositions.tsv',HERE/'assays.tsv']})
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='input_sha256'},indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('stage028','curated','out'):
        parser.add_argument('--'+key,type=Path,required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Choose a new output directory')
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        result = Path(tmp)/'counts'
        result.mkdir()
        build(args.stage028,args.curated,result)
        result.rename(args.out)


if __name__ == '__main__':
    main()
