"""Count source-traceable study arms in the curated stage-024 population.

An arm is a reported material/condition within a study; its true number of
biological preparations is unknown unless separately reported. An unlinked
singleton is a documentary proxy. No replicate counts are inferred.
"""
import argparse
import csv
import json
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path


# Alternative source identifiers in this snapshot; a PDB DOI is not a publication.
PAPER_FOR_PDB = {
    '8KF6': '10.1038/s41589-025-01921-4', '8PK2': '10.7554/elife.93562',
    '8PKG': '10.1038/s41467-023-43301-3', '9IIO': '10.3390/ijms26031179',
    '9JB2': '10.1016/j.jmb.2025.169092', '4R0P': '10.1021/ja509648u',
}
# Combine related depositions at the stated evidence level. A common study arm
# does not imply that every aliquot was taken from the same physical tube.
ARMS = [
    ('hiapp-salt-free', '7YKW 7YL0 7YL3 7YL7', 'study_arm', 'Slim and thick classes of the same salt-free hIAPP study arm; Fig. 1 and cryo-EM classification.'),
    ('tau-ad-series', '8Q27 8Q2J 8Q7M', 'time_series', 'AD-condition series, repeated sampling and intermediate classes.'),
    ('tau-cte-series', '8Q8X 8Q9A 8Q9K', 'time_series', 'CTE-condition series, repeated sampling and intermediate classes.'),
    ('syn-case1', '7NCH 7NCJ', 'shared_material', 'Distinct reconstructions from the same case-derived input and in vitro study arm.'),
    ('syn-truncation', '7LC9', 'classification', 'Major and minor classes from the same image-processing experiment; Fig. 4E and Fig. S12.'),
    ('tdp-anxa', '9FOR 9FOF', 'shared_dataset', 'Processing variants of EMPIAR-12248; Extended Data Table 2.'),
    ('tdp-sega', '6N3A 6N3B', 'study_arm', 'Same SegA preparation series; Fig. 1 and Table 1.'),
    ('syn-py39', '6L1T 6L1U', 'study_arm', 'Twist dimer and trimer classes from the same phosphorylated material; Table 1.'),
    ('syn-polymorph2', '6RT0 6RTB', 'study_arm', 'Two polymorphs of the same wild-type assembly arm.'),
    ('syn-a53t', '9CKK 9CKL', 'study_arm', 'Polymorph A and B reconstructions of the same acetylated A53T study arm.'),
    ('uppsala-vitro', '9FH3 9FH4', 'study_arm', 'In vitro polymorphs 2 and 3 of the same synthetic peptide series.'),
    ('ab42-4b', '9K0D 9K0E 9K0F', 'study_arm', 'Three polymorphs in the same Aβ42–4b arm.'),
]
ARM_FOR_PDB = {p: (key, level, note) for key, ids, level, note in ARMS for p in ids.split()}
PMID = re.compile(r'PMID:\s*(\d+)', re.I)
DOI = re.compile(r'10\.\d+/[\w./-]+', re.I)
PDB = re.compile(r'\bPDB:\s*([0-9][A-Za-z0-9]{3})\b', re.I)


def sources(ref, pdb, oid):
    if oid == 'AP00018-1-50-WT':
        return [('pmid:10411933', 'Ex vivo aortic amyloid identification.'),
                ('pmid:17679143', 'In vitro fibrillation of the mature peptide.')]
    if oid == 'AmyPro-AP00049-region':
        return [('pmid:25977257', 'Morphology of the isolated peptide; the additional modulation study is contextual for this fibril endpoint.')]
    if oid == 'MOT3-WT-cellular':
        return [('pmid:19345193', 'Cell lysate SDD-AGE of endogenous Mot3; Fig. 6C.'),
                ('pmid:23540696', 'WT cellular Mot3 aggregation tested in the second study; Fig. 3.')]
    if oid.startswith('MOT3-'):
        pmid = '19345193'
        return [('pmid:'+pmid, 'Primary assay selected for the curated construct and readout; additional reference retained in source field.')]
    if pdb in PAPER_FOR_PDB:
        return [(PAPER_FOR_PDB[pdb], 'Article linked through the deposition or its Data availability section.')]
    dois = [d.rstrip('.').lower() for d in DOI.findall(ref) if not d.startswith('10.2210/')]
    pmids = PMID.findall(ref)
    if dois:
        # The Data S1 DOI follows its primary article in the curated reference.
        return [(dois[0], '')]
    if len(pmids) == 1:
        return [('pmid:'+pmids[0], '')]
    pmc = re.search(r'PMC\d+', ref)
    if pmc and not pmids:
        return [(pmc[0], '')]
    if pdb and not pmids:
        return [('deposition:'+pdb, 'Deposition used as source; publication not resolved.')]
    raise ValueError(f'Unresolved study for {oid}: {ref}')


def assign(oid, pdb, paper, note, n_in_pdb):
    key = pdb or oid
    level = 'deposition_proxy' if pdb else 'form_condition'
    reasons = []
    if pdb:
        reasons.append('One deposited experiment; separate biological preparations are not enumerated.')
        if n_in_pdb > 1:
            level = 'shared_reconstruction'
            reasons = ['Multiple rows describe one deposited reconstruction.']
    else:
        reasons.append('One curated material/condition per source; replicate count not inferred.')
    if pdb in ARM_FOR_PDB or oid == 'SNCA-41-140-minor-S12':
        key, level, why = ARM_FOR_PDB[pdb or '7LC9']
        reasons = [why]
    if pdb in {'8E7E', '8E7J', '8TDO', '8R47', '9EME'}:
        level = 'specimen'
        reasons = ['Distinct source specimen within the publication (curated ATTR sample group or AL light-chain source).']
    if pdb == '8PK2':
        reasons.append('Historical deposition superseded by 33XC; same lineage, counted once.')
    if note:
        reasons.append(note)
    return paper+'::'+key, level, ' '.join(reasons)


def collect(db):
    forms = defaultdict(list)
    for r in db.execute('SELECT DISTINCT observation_id,action,pdb_id,reference FROM reviewed_observations_022'):
        forms[r[0]].append(tuple(r[1:]))
    pcounts = Counter()
    for oid, entries in forms.items():
        if len(entries) != 1:
            raise ValueError(f'Multiple form references require explicit review: {oid}')
        pdb = entries[0][1]
        if pdb:
            pcounts[pdb] += 1
    evidence = {}
    for table in ('endpoint_evidence_024', 'observation_evidence_022'):
        for oid, ep, ref in db.execute(f'SELECT observation_id,endpoint,reference FROM {table}'):
            evidence[oid, ep] = ref
    results = []
    coverage = set()
    for oid, ep, label in db.execute('SELECT * FROM assay_outcomes_024 ORDER BY 1,2'):
        if oid not in forms:
            continue
        coverage.add(oid)
        action, pdb, form_ref = forms[oid][0]
        ref = evidence.get((oid, ep), form_ref)
        pdb_match = PDB.search(ref)
        pdb = pdb or (pdb_match[1].upper() if pdb_match else '')
        for paper, note in sources(ref, pdb, oid):
            group, level, why = assign(oid, pdb, paper, note, pcounts[pdb])
            results.append(dict(observation_id=oid, action=action, endpoint=ep, label=label,
                                pdb_id=pdb, source_id=paper, experiment_group=group,
                                grouping_basis=level, rationale=why, reference=ref))
    if set(forms) != coverage:
        raise ValueError('Some reviewed observations lack an outcome')
    return results


def summarize(rows):
    groups = defaultdict(list)
    per = defaultdict(list)
    # Blocking by source and shared observation ID keeps multi-paper forms together.
    blocks = {}
    def root(p):
        blocks.setdefault(p, p)
        while blocks[p] != p:
            p = blocks[p]
        return p
    by_observation = {}
    for r in rows:
        oid, paper = r['observation_id'], r['source_id']
        a, b = root(paper), root(by_observation.setdefault(oid, paper))
        blocks[max(a,b)] = min(a,b)
        groups[r['experiment_group']].append(r)
        per[(r['endpoint'], r['label'])].append(r)
    for r in rows:
        r['source_block'] = root(r['source_id'])
    def unique(rs, col):
        return sorted({r[col] for r in rs})
    group_rows = []
    for k, rs in sorted(groups.items()):
        group_rows.append(dict(experiment_group=k, source_id=rs[0]['source_id'],
                               source_block=rs[0]['source_block'], grouping_basis=rs[0]['grouping_basis'],
                               n_observations=len(unique(rs,'observation_id')),
                               observation_ids=' | '.join(unique(rs,'observation_id')),
                               pdb_ids=' | '.join(unique(rs,'pdb_id')).strip(),
                               rationale=' | '.join(unique(rs,'rationale'))))
    balances = [dict(endpoint=e, label=l, observation_ids=len(unique(rs,'observation_id')),
                     experiment_groups=len(unique(rs,'experiment_group')),
                     source_blocks=len(unique(rs,'source_block'))) for (e,l),rs in sorted(per.items())]
    return group_rows, balances


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True, help='New output directory')
    a = p.parse_args()
    with closing(sqlite3.connect(a.db.resolve(strict=True).as_uri()+'?mode=ro', uri=True)) as db:
        rows = collect(db)
    groups, endpoints = summarize(rows)
    summary = dict(observations=len({r['observation_id'] for r in rows}),
                   observation_outcomes=len({(r['observation_id'],r['endpoint']) for r in rows}),
                   evidence_links=len(rows), experiment_groups=len(groups),
                   groups_with_multiple_observations=sum(g['n_observations']>1 for g in groups),
                   source_ids=len({r['source_id'] for r in rows}),
                   deposition_only_sources=sorted({r['source_id'] for r in rows if r['source_id'].startswith('deposition:')}),
                   source_blocks=len({r['source_block'] for r in rows}),
                   by_group_basis=dict(Counter(g['grouping_basis'] for g in groups)))
    a.out.mkdir(parents=True,exist_ok=False)
    write(a.out/'observation_groups.tsv', rows)
    write(a.out/'experiment_groups.tsv', groups)
    write(a.out/'endpoint_counts.tsv', endpoints)
    (a.out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
