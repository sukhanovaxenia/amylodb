"""Resolve historical STRING assertions against a pinned identifier and pair index."""
import csv
from collections import Counter, defaultdict
from pathlib import Path

INDEX = Path(__file__).with_name('resources') / 'string_index.tsv'


def resolve_interactions(graph, organism_by_id, assertions):
    """Consume name-based assertions before export. Keep the decision for each input row."""
    with INDEX.open(encoding='utf-8', newline='') as stream:
        index = {(r['source_accession'], r['organism'], r['original_label']): r
                 for r in csv.DictReader(stream, delimiter='\t')}
    nodes = {n['id']: n for n in graph['nodes']}
    if len(nodes) != len(graph['nodes']):
        raise ValueError('Duplicate graph node ID')
    hubs = defaultdict(set)
    for n in graph['nodes']:
        if n['level'] == 'protein' and n.get('uniprot_id'):
            hubs[n['uniprot_id']].add(n['id'])
    audit = []
    pairs = set()
    edges = graph['edges']
    for source, label in assertions:
        acc = nodes[source].get('uniprot_id') or ''
        species = organism_by_id.get(source, '')
        row = index.get((acc, species, label), {})
        status = row.get('status', 'outside_reference_index')
        target = ''
        if status == 'verified':
            protein = row['target_accession']
            locus_specific = row['distinct_locus'] == '1'
            key = 'string:' + row['target_string'] if locus_specific else protein
            choices = hubs[key]
            if len(choices) > 1:
                status = 'ambiguous_catalogue_hub'
            elif choices and organism_by_id.get(next(iter(choices))) not in (None, '', species):
                status = 'catalogue_taxon_conflict'
            else:
                if choices:
                    target, = choices
                else:
                    target = key if locus_specific else 'uniprot:' + protein
                    if target in nodes:
                        raise ValueError(f'Graph ID collision: {target}')
                    node = dict(id=target, level='protein', provenance='reference', uniprot_id=protein,
                                protein_name=row['preferred_name'] if locus_specific else row['protein_name'],
                                gene_name=row['preferred_name'], hgnc_ids=row['hgnc_ids'].split('|') if row['hgnc_ids'] else [],
                                ensembl_genes=row['ensembl_genes'].split('|') if row['ensembl_genes'] else [],
                                accession_basis=row['target_id_basis'],
                                organism=species, taxon_id=9606, string_id=row['target_string'],
                                is_amyloid=None, undergoes_llps=None)
                    graph['nodes'].append(node)
                    nodes[target] = node
                    choices.add(target)
                pair = tuple(sorted((source, target)))
                if source == target and row['source_string'] != row['target_string']:
                    raise ValueError(f'Distinct STRING proteins collapsed to one node: {source}')
                if pair in pairs:
                    status = 'duplicate_verified'
                else:
                    pairs.add(pair)
                    edges.append(dict(source=source, target=target, kind='interaction', directed=False,
                                      database='STRING', network='functional', version=row['network_version'],
                                      source_string=row['source_string'], target_string=row['target_string'],
                                      combined_score=int(row['combined_score'])))
        audit.append(dict(source=source, source_accession=acc, organism=species, original_label=label,
                          status=status, target=target, target_accession=row.get('target_accession',''),
                          source_string=row.get('source_string',''), target_string=row.get('target_string',''),
                          partner_id_basis=row.get('partner_id_basis',''),
                          target_id_basis=row.get('target_id_basis',''),network_version=row.get('network_version',''),
                          combined_score=row.get('combined_score','')))
    for edge in edges:
        if edge['source'] not in nodes or edge['target'] not in nodes:
            raise ValueError(f'Unresolved graph endpoint: {edge}')
    counts = Counter(r['status'] for r in audit)
    graph['stats'].update(nodes=len(nodes),edges=len(edges),interaction_edges=len(pairs),
                          reference_proteins=sum(n['provenance']=='reference' for n in nodes.values()),
                          interaction_assertions=len(audit),interaction_decisions=dict(sorted(counts.items())))
    graph['interaction_audit'] = audit
    return graph
