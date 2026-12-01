"""Build the AmyloDB stage-030 SQLite snapshot and recount split blocks."""
import argparse
import csv
import hashlib
import importlib.util
import json
import re
import sqlite3
from collections import defaultdict
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
POLICIES = ('source', 'source_material', 'source_material_sequence', 'source_material_sequence_parent')
# PubMed, DOI and PMC aliases for the three independently traced assay papers.
PAPERS = {
    '16537488': ('10.1073/pnas.0511298103', 'PMC1449649'),
    '21131979': ('10.1038/nsmb.1948', 'PMC3058263'),
    '31043593': ('10.1038/s41467-019-09902-7', 'PMC6494871'),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def add_rows(db, name, rows, constraint, integers=()):
    """Import a versioned TSV with its column names and relational constraints."""
    fields = list(rows[0])
    check(all(re.fullmatch('[a-zA-Z_][a-zA-Z0-9_]*', f) for f in fields), 'Unexpected TSV header')
    columns = ','.join('"'+f+'" '+('INTEGER' if f in integers else 'TEXT') for f in fields)
    db.execute(f'CREATE TABLE {name} ({columns}, {constraint})')
    values = ([r[f] if r[f] != '' else None for f in fields] for r in rows)
    db.executemany(f'INSERT INTO {name} VALUES ({",".join("?" for _ in fields)})', values)


def put_paper(db, pmid, doi=None, title=None):
    check(re.fullmatch(r'[1-9][0-9]*', pmid), f'Invalid publication identifier {pmid}')
    row = db.execute('SELECT doi FROM papers WHERE pmid=?', (pmid,)).fetchone()
    if row is None:
        db.execute('INSERT INTO papers(pmid,doi,title,processed_at) VALUES (?,?,?,NULL)', (pmid,doi,title))
    elif doi and row[0]:
        check(row[0].lower()==doi.lower(), f'Conflicting DOI for PMID {pmid}')
    elif doi:
        db.execute('UPDATE papers SET doi=? WHERE pmid=?', (doi,pmid))
    if row and title:
        db.execute("UPDATE papers SET title=? WHERE pmid=? AND nullif(title,'') IS NULL",(title,pmid))


def add_sequence(db, oid, chain, seq, status, reference, interval, variant=None, ptms=None, expected_hash=None):
    checksum = hashlib.sha256(seq.encode('ascii')).hexdigest()
    check(expected_hash is None or expected_hash == checksum, f'Sequence checksum mismatch for {oid}')
    db.execute('INSERT INTO observation_sequences_030 VALUES (?,?,?,?,?,?,?,?,?)',
               (oid,chain or '',seq,checksum,status,reference,interval,variant,ptms))


def catalogues(db, s28, s29):
    foreign_catalog = 'FOREIGN KEY(source_db,record_id) REFERENCES source_records_021(source_db,record_id)'
    rows = read(s28/'negative_structures.tsv')
    for r in rows:
        raw = r['source_pmid']
        r['source_reference_raw'] = raw
        r['source_pmid'] = raw if re.fullmatch('[1-9][0-9]*',raw) else ''
    add_rows(db,'catalogue_screen_030',rows,'PRIMARY KEY(source_db,record_id), '+foreign_catalog,
             ('catalog_id_in_seqres','exact_chain_count','observed_parent_chain_count','parent_segment_chain_count','parent_pdb_count'))
    structures = read(s29/'structures.tsv')
    bib = read(HERE/'publications.tsv')
    check({r['structural_pmid'] for r in structures} <= {p['pmid'] for p in bib},'Missing structural paper metadata')
    for p in bib:
        put_paper(db,p['pmid'],p['doi'],p['title'])
    add_rows(db,'structures_030',structures,'PRIMARY KEY(pdb_id), FOREIGN KEY(structural_pmid) REFERENCES papers(pmid)')
    add_rows(db,'catalogue_review_030',read(s29/'priority_review.tsv'),
             'PRIMARY KEY(source_db,record_id), FOREIGN KEY(source_db,record_id) REFERENCES catalogue_screen_030(source_db,record_id)',('eligible_fibril_control',))
    add_rows(db,'record_structure_links_030',read(s29/'record_structure_links.tsv'),
             'PRIMARY KEY(source_db,record_id,pdb_id), FOREIGN KEY(source_db,record_id) REFERENCES catalogue_review_030(source_db,record_id), FOREIGN KEY(pdb_id) REFERENCES structures_030(pdb_id)')
    add_rows(db,'source_crosscheck_030',read(s29/'source_crosscheck.tsv'),'PRIMARY KEY(source_db,record_id)')


def prior(db, s25, s28):
    groups = read(s25/'observation_groups.tsv')
    baseline = {r['observation_id']:r for r in read(s28/'split_blocks.tsv')}
    legacy = {r['observation_id'] for r in groups}
    actual = set(db.execute('''SELECT DISTINCT a.observation_id, a.endpoint, a.label
        FROM assay_outcomes_024 a JOIN reviewed_observations_022 r USING(observation_id)'''))
    check(actual == {(r['observation_id'],r['endpoint'],r['label']) for r in groups}, 'Wrong 024/025 snapshot')
    links = {r['observation_id']:r for r in groups}
    legacy_sources = defaultdict(set)
    for r in groups:
        legacy_sources[r['observation_id']].add(r['source_id'])
    legacy_conditions = defaultdict(set)
    for oid,cond in db.execute('SELECT observation_id,conditions FROM reviewed_observations_022'):
        if cond:
            legacy_conditions[oid].add(cond)
    for oid in sorted(legacy):
        source = links[oid]['source_block']
        pmid = None
        match = re.fullmatch(r'pmid:(\d+)',source,re.I)
        unique_source = len(legacy_sources[oid]) == 1
        if unique_source and match:
            pmid = match[1]
            put_paper(db,pmid)
        elif unique_source and source.startswith('10.'):
            found = db.execute('SELECT pmid FROM papers WHERE lower(doi)=?',(source.lower(),)).fetchall()
            if len(found)==1:
                pmid = found[0][0]
        conditions = legacy_conditions[oid]
        db.execute('INSERT INTO observations_030 VALUES (?,?,?,?,?,?,1)',
                   (oid,'024',source,pmid,next(iter(conditions)) if len(conditions)==1 else None,None))
    for oid,chain,seq,status,ref,span,variant,ptms in db.execute('''SELECT observation_id,chain_id,sequence,sequence_status,
          reference,parent_segments,variant,PTMs FROM reviewed_observations_022 ORDER BY observation_id,chain_id'''):
        add_sequence(db,oid,chain,seq,status,ref,span,variant,ptms)
    endpoint_rows = {(r['observation_id'],r['endpoint'],r['label']):r for r in groups}
    for r in endpoint_rows.values():
        db.execute('INSERT INTO assay_outcomes_030 VALUES (?,?,?,?,?,?)',
                   (r['observation_id'],r['endpoint'],r['label'],None,None,r['reference']))
    # Keep the stage-025 group, rationale and material provenance queryable.
    add_rows(db,'source_groups_025_snapshot',groups,
             'PRIMARY KEY(observation_id,endpoint,label,experiment_group), FOREIGN KEY(observation_id,endpoint,label) REFERENCES assay_outcomes_030(observation_id,endpoint,label)')
    forms = read(s28/'form_sequences.tsv')
    fr = {r['observation_id']:r for r in forms}
    evidence = read(s28/'assay_outcomes_028.tsv')
    for oid,r in sorted(fr.items()):
        entries = [e for e in evidence if e['observation_id']==oid]
        check(entries and all((e['pmid'],e['doi'].lower(),e['sequence_sha256'],e['conditions'])==
              (r['pmid'],r['doi'].lower(),r['sequence_sha256'],entries[0]['conditions']) for e in entries),f'027 evidence mismatch for {oid}')
        put_paper(db,r['pmid'],r['doi'])
        db.execute('INSERT INTO observations_030 VALUES (?,?,?,?,?,?,?)',
                   (oid,'027',r['doi'].lower(),r['pmid'],entries[0]['conditions'],entries[0]['form'],int(bool(r['sequence']))))
        if r['sequence']:
            add_sequence(db,oid,'',r['sequence'],r['sequence_status'],r['sequence_reference'],r['interval'],expected_hash=r['sequence_sha256'])
    for e in evidence:
        db.execute('INSERT INTO assay_outcomes_030 VALUES (?,?,?,?,?,?)',(e['observation_id'],e['endpoint'],e['label'],
                   e['method_or_readout'],e['locator'],'https://pubmed.ncbi.nlm.nih.gov/'+e['pmid']+'/'))
    add_rows(db,'form_links_028_snapshot',forms,'PRIMARY KEY(observation_id), FOREIGN KEY(observation_id) REFERENCES observations_030',('length',))
    add_rows(db,'assay_details_028_snapshot',evidence,'PRIMARY KEY(observation_id,endpoint,label), FOREIGN KEY(observation_id,endpoint,label) REFERENCES assay_outcomes_030(observation_id,endpoint,label)')
    check(set(baseline)==(legacy | {k for k,r in fr.items() if r['sequence']}),'028 cohort identity mismatch')
    for oid,r in baseline.items():
        db.executemany('INSERT INTO observation_parents_030 VALUES (?,?)',[(oid,p) for p in r['parent_keys'].split('|')])
    return baseline


def import_reviewed_arms(db, s29):
    assays = read(s29/'paired_assay_outcomes.tsv')
    negatives = read(s29/'conditional_controls.tsv')
    check(negatives==[r for r in assays if r['label']=='conditional_negative'],'029 controls differ from outcomes')
    seen = defaultdict(list)
    for r in assays:
        seen['029:'+r['arm_id']].append(r)
    for oid,items in sorted(seen.items()):
        r = items[0]
        for field in ('source_db','record_id','conditions','assay_pmid','parent_accession','sequence','pdb_id','structure_pmid'):
            check(len({e[field] for e in items})==1,f'Conflicting {field} for arm {oid}')
        pmid,key,seq = r['assay_pmid'], 'uniprot:'+r['parent_accession'], r['sequence']
        check(pmid in PAPERS and (oid!='029:B2M54-screen' or pmid=='16537488'),
              f'Uncorrected or unreviewed assay paper for {oid}; rebuild stage 029 with fix-stage029.patch')
        doi,pmc = PAPERS[pmid]
        put_paper(db,pmid,doi)
        # Compare identities before appending. Different conditions/chemistry in
        # a single paper can be valid separate arms and require explicit review.
        prior_matches = db.execute('''SELECT DISTINCT o.observation_id FROM observations_030 o
            JOIN observation_sequences_030 s USING(observation_id) JOIN observation_parents_030 p USING(observation_id)
            WHERE sequence=? AND parent_key=? AND (assay_pmid=? OR lower(source_key) IN (?,?,?))''',
            (seq,key,pmid,'pmid:'+pmid,doi,pmc.lower())).fetchall()
        check(not prior_matches,f'Existing same-paper form for {oid}: {prior_matches}')
        structure, = db.execute('SELECT structural_pmid FROM structures_030 WHERE pdb_id=?',(r['pdb_id'],)).fetchone()
        check(structure==r['structure_pmid'],f'Structure reference mismatch for {oid}')
        db.execute('INSERT INTO observations_030 VALUES (?,?,?,?,?,?,1)',
                   (oid,'029',doi,pmid,r['conditions'],'isolated peptide'))
        db.execute('INSERT INTO observation_parents_030 VALUES (?,?)',(oid,key))
        add_sequence(db,oid,'',seq,'complete_assayed_peptide',r['parent_accession'],None)
        db.execute('INSERT INTO assay_structure_evidence_030 VALUES (?,?,?,?,?)',
                   (oid,r['source_db'],r['record_id'],r['pdb_id'],r['assay_link_basis']))
        for e in items:
            db.execute('INSERT INTO assay_outcomes_030 VALUES (?,?,?,?,?,?)',
                       (oid,e['endpoint'],e['label'],e['readout'],e['locator'],e['primary_source']))
    return set(seen)


def recount(db, baseline, new, partition):
    ids = set(baseline) | new
    source, seqs, parents = (defaultdict(set) for _ in range(3))
    for oid,src,pmid in db.execute('SELECT observation_id,source_key,assay_pmid FROM observations_030 WHERE cohort=1'):
        source[src.lower()].add(oid)
        if pmid:
            source['pmid:'+pmid].add(oid)
            if pmid in PAPERS:
                source[PAPERS[pmid][1].lower()].add(oid)
    for oid,src in db.execute('SELECT DISTINCT observation_id,source_id FROM source_groups_025_snapshot'):
        source[src.lower()].add(oid)
    for oid,h in db.execute('SELECT observation_id,sequence_sha256 FROM observation_sequences_030'):
        seqs[h].add(oid)
    for oid,p in db.execute('SELECT * FROM observation_parents_030'):
        parents[p].add(oid)
    layers = []
    for i,policy in enumerate(POLICIES):
        previous = defaultdict(set)
        for oid,r in baseline.items():
            previous[r[policy]].add(oid)
        indices = [previous,source] + ([seqs] if i>=2 else []) + ([parents] if i==3 else [])
        layer = partition(ids,indices)
        # No new assay in this migration bridges two previously distinct blocks.
        subset = defaultdict(set)
        for oid in baseline:
            subset[layer[oid]].add(oid)
        check(partition(set(baseline),[subset])=={oid:r[policy] for oid,r in baseline.items()},
              f'Changed grouping among pre-existing observations for {policy}')
        layers.append(layer)
    db.executemany('INSERT INTO split_blocks_030 VALUES (?,?,?,?,?)',
                   [(oid,*(layer[oid] for layer in layers)) for oid in sorted(ids)])
    return dict(zip(POLICIES,[len(set(layer.values())) for layer in layers]))


def result_rows(db, sql):
    cur = db.execute(sql)
    names = [c[0] for c in cur.description]
    return [dict(zip(names,row)) for row in cur]


def export(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def audit(db, baseline, new, s28, blocks):
    def scalar(sql):
        return db.execute(sql).fetchone()[0]
    check(db.execute('PRAGMA foreign_key_check').fetchall()==[], 'Foreign key violation')
    check(db.execute('PRAGMA integrity_check').fetchall()==[('ok',)], 'SQLite integrity check failed')
    cohort = {k for k, in db.execute('SELECT observation_id FROM observations_030 WHERE cohort=1')}
    check(set(baseline) | new == cohort and len(cohort)==199,'Unexpected cohort membership')
    check(cohort=={k for k, in db.execute('SELECT DISTINCT observation_id FROM observation_sequences_030')},
          'Sequence coverage and cohort differ')
    outcome_rows = result_rows(db,'SELECT * FROM endpoint_blocks_030 ORDER BY endpoint,label')
    old_end = {(r['endpoint'],r['label']):int(r['observations']) for r in read(s28/'endpoint_blocks.tsv')}
    new_end = defaultdict(int)
    for e,l in db.execute("SELECT endpoint,label FROM cohort_outcomes_030 JOIN observations_030 USING(observation_id) WHERE origin='029'"):
        new_end[e,l]+=1
    actual = {(r['endpoint'],r['label']):r['observations'] for r in outcome_rows}
    check(actual=={k:old_end.get(k,0)+new_end[k] for k in set(old_end)|set(new_end)},'Endpoint drift')
    joined = result_rows(db,"SELECT * FROM reviewed_assays_030 WHERE origin='029' ORDER BY observation_id,endpoint")
    check(len(joined)==4 and len({r['observation_id'] for r in joined})==3,'029 arm or endpoint duplication')
    check(all(r['related_structure'] for r in joined),'Missing structural links')
    counts = dict(observations=scalar('SELECT count(*) FROM observations_030'), cohort=len(cohort),
        outcomes=scalar('SELECT count(*) FROM assay_outcomes_030'),cohort_outcomes=sum(actual.values()),
        structures=scalar('SELECT count(*) FROM structures_030'), screened=scalar('SELECT count(*) FROM catalogue_screen_030'),
        reviewed=scalar('SELECT count(*) FROM catalogue_review_030'),structure_links=scalar('SELECT count(*) FROM record_structure_links_030'))
    check((counts['structures'],counts['screened'],counts['reviewed'],counts['structure_links'])==(36,3064,46,51),'Missing reviewed evidence')
    check(scalar("SELECT count(*) FROM catalogue_review_030 WHERE eligible_fibril_control=1")==2,'Control catalogue drift')
    check(scalar("SELECT count(*) FROM reviewed_assays_030")==counts['outcomes'],'View join duplicated an endpoint')
    check({(r['assay_pmid'],r['endpoint'],r['label']) for r in joined} == {
        ('16537488','amyloid_fibrils','conditional_negative'),('21131979','amyloid_fibrils','positive'),
        ('31043593','amyloid_fibrils','conditional_negative'),('31043593','hydrogel_formation','conditional_negative')
    },'Changed published outcomes')
    check(scalar("SELECT count(DISTINCT source_material_sequence) FROM split_blocks_030 WHERE observation_id LIKE '029:B2M54-%'")==1,
          'Paired B2M assays split across sequence blocks')
    before = {p:len({r[p] for r in baseline.values()}) for p in POLICIES}
    return dict(**counts,previous_cohort=len(baseline),added_arms=len(new),previous_blocks=before,blocks=blocks), outcome_rows, joined


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('db','stage025','stage028','stage029','split-script','out'):
        parser.add_argument('--'+key,type=Path,required=True)
    a = parser.parse_args()
    check(not a.out.exists(), 'Choose a new output directory')
    split_spec = importlib.util.spec_from_file_location('audit_split',a.split_script)
    split = importlib.util.module_from_spec(split_spec)
    split_spec.loader.exec_module(split)
    old = json.loads((a.stage028/'summary.json').read_text())['input_sha256']
    reviewed = json.loads((a.stage029/'summary.json').read_text())['input_sha256']
    case_input = a.stage025/'observation_groups.tsv'
    inputs = {'base_sqlite':a.db,'stage025_groups':case_input,'stage026_split':a.split_script,'schema':HERE/'schema.sql',
              'builder':Path(__file__),'bibliography':HERE/'publications.tsv'}
    for stage, folder, files in [('028',a.stage028,('summary.json','split_blocks.tsv','endpoint_blocks.tsv','negative_structures.tsv','form_sequences.tsv','assay_outcomes_028.tsv')),
                                 ('029',a.stage029,('summary.json','structures.tsv','priority_review.tsv','record_structure_links.tsv','paired_assay_outcomes.tsv','conditional_controls.tsv','source_crosscheck.tsv'))]:
        inputs.update({f'{stage}/{name}':folder/name for name in files})
    hashes = {k:digest(f) for k,f in inputs.items()}
    for key, name in [('base_sqlite','final-024.sqlite'),('stage025_groups','observation_groups.tsv'),('stage026_split','audit_split.py')]:
        check(hashes[key]==old[name],f'Wrong input for {key}')
    check(hashes['028/negative_structures.tsv']==reviewed['negative_structures.tsv'],'Mismatch between stage 028 and 029')
    with TemporaryDirectory(dir=a.out.parent) as tmp:
        result = Path(tmp)/'snapshot'
        result.mkdir()
        with closing(sqlite3.connect(a.db.resolve(strict=True).as_uri()+'?mode=ro',uri=True)) as src, closing(sqlite3.connect(result/'final-030.sqlite')) as db:
            src.backup(db)
            db.execute('PRAGMA foreign_keys=ON')
            db.executescript('BEGIN;\n'+(HERE/'schema.sql').read_text())
            catalogues(db,a.stage028,a.stage029)
            baseline = prior(db,a.stage025,a.stage028)
            new = import_reviewed_arms(db,a.stage029)
            blocks = recount(db,baseline,new,split.partition)
            db.executemany('INSERT INTO build_inputs_030 VALUES (?,?)',sorted(hashes.items()))
            report, totals, joined = audit(db,baseline,new,a.stage028,blocks)
            db.commit()
            export(result/'endpoint_blocks.tsv',totals)
            export(result/'integrated_assays.tsv',joined)
            export(result/'split_blocks.tsv',result_rows(db,'SELECT * FROM split_blocks_030 ORDER BY observation_id'))
            (result/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
        result.rename(a.out)
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
