"""Refresh the compact identifier and association index from local reference snapshots."""
import argparse
import csv
import gzip
import json
import sqlite3
from collections import defaultdict
from pathlib import Path


def tsv(path):
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as stream:
        yield from csv.reader(stream, delimiter='\t')


def compile_index(release, refs, out):
    with (release/'records.tsv').open(newline='') as stream:
        records = {r['record_id']: r for r in csv.DictReader(stream, delimiter='\t')}
    graph = json.loads((release/'graph.json').read_text())
    requested = set()
    for edge in graph['edges']:
        if edge['kind'] == 'interaction':
            record = records[edge['source']]
            requested.add((record['uniprot_id'], record['organism'], edge['target']))
    partner_ids = defaultdict(set)
    db = sqlite3.connect((release/'amylodb.sqlite').resolve().as_uri()+'?mode=ro', uri=True)
    try:
        for acc, species, label, sid in db.execute("""
            SELECT p.uniprot_id,p.organism,i.partner_name,i.partner_string_id
            FROM proteins p JOIN string_interactions i ON p.id=i.protein_id
        """):
            key = acc, species, label
            if key in requested and sid:
                partner_ids[key].add(sid)
    finally:
        db.close()

    info = {r[0]:r[1] for r in tsv(refs/'info125.gz') if r[0].startswith('9606.')}
    by_name = defaultdict(set)
    for sid, name in info.items():
        by_name[name].add(sid)
    recovered = set()
    for key in requested:
        acc, species, label = key
        if species == 'Homo sapiens' and not partner_ids[key] and len(by_name[label]) == 1:
            partner_ids[key].update(by_name[label])
            recovered.add(key)

    uni = {}
    uni_strings = defaultdict(set)
    for row in tsv(refs/'uniprot.tsv.gz'):
        acc, gene, taxon, string_ids, _, name = row
        if taxon == '9606':
            uni[acc] = gene, name
            uni_strings[acc].update(i for i in string_ids.split(';') if i)

    target_ids = {i for ids in partner_ids.values() for i in ids}
    sources = {acc for acc, species, _ in requested if species == 'Homo sapiens'}
    with (refs/'hgnc.tsv').open(newline='',encoding='utf-8') as stream:
        approved = [r for r in csv.DictReader(stream,delimiter='\t') if r['status']=='Approved']
    locus = {r['hgnc_id']:r['uniprot_ids'].split('|') for r in approved if r['uniprot_ids']}
    locus_by_gene = {r['symbol']:r['hgnc_id'] for r in approved}
    with (refs/'extra.tsv').open(newline='',encoding='utf-8') as stream:
        extra = {r['Entry']:r for r in csv.DictReader(stream,delimiter='\t')
                 if r['Organism (ID)']=='9606'}
    ensembl_genes = defaultdict(set)
    locus_ids = defaultdict(set)
    direct_extra = defaultdict(set)
    ids_by_locus = defaultdict(set)
    alias_sids = defaultdict(set)
    for sid, acc, authority in tsv(refs/'aliases125.gz'):
        if authority == 'Ensembl_HGNC_hgnc_id':
            ids_by_locus[acc].add(sid)
        if sid in target_ids:
            if authority == 'Ensembl_gene':
                ensembl_genes[sid].add(acc)
            if authority == 'Ensembl_HGNC_hgnc_id':
                locus_ids[sid].add(acc)
            if authority == 'UniProt_AC' and acc in extra:
                xrefs = set(extra[acc]['STRING'].strip(';').split(';')) - {''}
                if not xrefs or sid in xrefs:
                    direct_extra[sid].add(acc)
        if authority == 'UniProt_AC' and acc in uni:
            alias_sids[acc].add(sid)
    accs_for = defaultdict(set)
    sids_for = {}
    for acc in uni:
        historical = alias_sids[acc]
        current = uni_strings[acc]
        # An absent cross-reference is allowed. Conflicting assignments are not.
        candidates = historical & current if historical and current else historical or current
        if len(candidates) == 1:
            sid, = candidates
            sids_for[acc] = sid
            accs_for[sid].add(acc)
    source_sids = dict(sids_for)
    for acc in sources & uni.keys():
        hgnc = locus_by_gene.get(uni[acc][0])
        if hgnc and acc in locus.get(hgnc, []):
            loci = ids_by_locus[hgnc]
            if len(loci) == 1:
                source_sids[acc], = loci
            elif len(loci) > 1 and source_sids.get(acc) not in loci:
                source_sids.pop(acc, None)
    seed_ids = {source_sids[a] for a in sources if a in source_sids}
    scores = {}
    for filename, version in [('links125.gz','12.5'), ('links.gz','12.0')]:
        with gzip.open(refs/filename, 'rt') as stream:
            next(stream)
            for line in stream:
                a,b,score = line.split()
                if a in seed_ids and b in target_ids:
                    scores.setdefault((a,b),(int(score),version))
                if b in seed_ids and a in target_ids:
                    scores.setdefault((b,a),(int(score),version))
    with out.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('source_accession','organism','original_label','status','source_string',
                         'target_string','target_accession','preferred_name','protein_name','combined_score','partner_id_basis','network_version','target_id_basis','hgnc_ids','ensembl_genes','distinct_locus'))
        for key in sorted(requested):
            acc, species, label = key
            ids = sorted(partner_ids[key])
            src = source_sids.get(acc,'')
            sid = ids[0] if len(ids)==1 else ''
            accs = sorted(accs_for[sid])
            target = accs[0] if len(accs)==1 else ''
            basis = 'UniProt_STRING_accession' if target else ''
            name = uni[target][1] if target else ''
            if not accs and len(locus_ids[sid]) == 1:
                hgnc, = locus_ids[sid]
                mapped = locus.get(hgnc, [])
                if len(mapped) == 1 and mapped[0] in uni:
                    target = mapped[0]
                    name = uni[target][1]
                    basis = 'HGNC_locus:' + hgnc
            if not accs and not target and len(direct_extra[sid]) == 1:
                target, = direct_extra[sid]
                name = extra[target]['Protein names']
                basis = 'UniProt_STRING_accession:' + extra[target]['Reviewed']
            # One protein accession can cover several translated loci. Only reuse
            # its catalogue node when the partner belongs to its primary gene.
            primary_locus = locus_by_gene.get(uni.get(target, ('',''))[0])
            distinct = bool(target in uni and primary_locus and ids_by_locus[primary_locus]
                            and sid not in ids_by_locus[primary_locus])
            if target in uni and not distinct and not primary_locus and sids_for.get(target, sid) != sid:
                distinct = True
            score, version = scores.get((src,sid),(None,''))
            if species != 'Homo sapiens':
                status = 'source_taxon_mismatch'
            elif not ids:
                status = 'missing_mining_identity'
            elif len(ids) != 1:
                status = 'conflicting_partner_ids'
            elif not src:
                status = 'source_accession_unresolved'
            elif sid not in info or not target:
                status = 'target_accession_unresolved'
            elif not score:
                status = 'association_unverified'
            else:
                status = 'verified'
            writer.writerow((*key,status,src,'|'.join(ids),target,info.get(sid,''),
                             name,score or '',
                             'STRING_preferred_name' if key in recovered else 'mining_sqlite' if ids else '',version,basis,
                             '|'.join(sorted(locus_ids[sid])), '|'.join(sorted(ensembl_genes[sid])),int(distinct)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('release','refs','out'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    compile_index(args.release, args.refs, args.out)
