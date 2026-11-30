"""Rebuild the stage-028 form links, split blocks and catalogue structure inventory."""
import argparse
import csv
import hashlib
import importlib.util
import json
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from structure_screen import screen

INPUT = Path(__file__).resolve().parent / 'inputs'
POLICIES = ('source', 'source_material', 'source_material_sequence', 'source_material_sequence_parent')
AA = dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
              'ACDEFGHIKLMNPQRSTVWY'))


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def sha_file(p):
    with p.open('rb') as f:
        digest = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def reference(accession, length):
    header, *lines = (INPUT / (accession+'.fasta')).read_text().splitlines()
    seq = ''.join(lines)
    if header.split('|')[1] != accession or len(seq) != length:
        raise ValueError(f'Invalid reference {accession}')
    return seq


def sma():
    # 1LVE uses Kabat numbering with six insertions after 27.
    residues = {}
    for line in (INPUT/'1LVE.pdb').read_text().splitlines():
        if line.startswith('ATOM') and line[12:16].strip() == 'CA' and line[21] == 'A':
            residues[line[22:27].strip()] = AA[line[17:20]]
    if len(residues) != 114:
        raise ValueError('Incomplete LEN template')
    for change in 'S29N K30R P40L Q89H T94H Y96Q S97T I106L'.split():
        original, site, replacement = change[0], change[1:-1], change[-1]
        if residues[site] != original:
            raise ValueError(f'LEN mismatch at {site}')
        residues[site] = replacement
    return ''.join(residues.values())


def sequences(evidence, out):
    lalba = reference('P00711', 142)[19:142]
    fus = reference('P35637', 526)
    ddx = reference('Q9NQI0', 724)
    forms = {
        'SMA': (sma(), 'germline:human:IGKV4-1', '1LVE:A + published SMA differences', '1-108 Kabat including 27A-F', 'reconstructed_domain', 'PMC5583243; PMID:7795526'),
        'LALBA': (lalba, 'uniprot:P00711', 'P00711', '20-142', 'mature_reference', 'PMID:12369846; UniProt:P00711'),
        'FUS-LC': (fus[:163], 'uniprot:P35637', 'P35637', '1-163', 'native_reference_segment', 'PMID:26455390; BMRB:26672'),
        'FUS-FL': (fus, 'uniprot:P35637', 'P35637', '1-526', 'native_reference_full', 'PMID:26455390'),
        'DDX4': (ddx[:236], 'uniprot:Q9NQI0', 'Q9NQI0', '1-236', 'native_reference_segment', 'PMID:25747659 Fig 3A (N1 with exon present)'),
        'Hsp70': ('', '', '', '', 'hold_clone_identity', 'PMID:35620440; 641 aa His-tagged protein, accession unresolved'),
        'SB': ('', '', '', '', 'hold_preparation', 'PMID:27259642; stem bromelain preparation'),
        'alpha-caseins': ('', '', '', '', 'hold_fraction', 'PMID:26112282; fraction'),
    }
    arms = {}
    for r in evidence:
        arm = r['arm_id']
        key, = [key for key in forms if arm.startswith(key+'-')]
        seq, parent, ref, span, status, basis = forms[key]
        arms[arm] = dict(arm_id=arm, observation_id='027:'+arm, pmid=r['pmid'], doi=r['doi'].lower(),
                         form_id=key, parent_key=parent, sequence_reference=ref, interval=span,
                         sequence_status=status, sequence_sha256=sha(seq) if seq else '',
                         length=len(seq) if seq else '', sequence=seq, sequence_basis=basis)
    write(out/'form_sequences.tsv', list(arms.values()))
    write(out/'assay_outcomes_028.tsv', [dict(**r, observation_id=arms[r['arm_id']]['observation_id'],
          sequence_sha256=arms[r['arm_id']]['sequence_sha256']) for r in evidence])
    with (out/'forms.fasta').open('w') as f:
        for key, (seq, *_) in forms.items():
            if seq:
                f.write(f'>{key} sha256={sha(seq)}\n{seq}\n')
    return arms


def blocks(db, baseline, outcomes, arms, evidence, partition, out):
    prior = {r['observation_id']: r for r in read(baseline)}
    source, sequence, parent = (defaultdict(set) for _ in range(3))
    old_ids = set(prior)
    for oid, seq in db.execute('SELECT observation_id,sequence FROM reviewed_observations_022'):
        sequence[sha(seq)].add(oid)
    if old_ids != set().union(*sequence.values()):
        raise ValueError('Wrong stage-026 baseline')
    for oid,r in prior.items():
        source[r['source_block_025'].lower()].add(oid)
        for key in r['parent_keys'].split('|'):
            parent[key].add(oid)
    arm_of = {}
    for arm in arms.values():
        if not arm['sequence_sha256']:
            continue
        oid = arm['observation_id']
        aliases = {arm['doi'], 'pmid:'+arm['pmid']}
        # Attach to prior sources even when stage 025 used a PMID key.
        for key in {arm['doi']} | (source.keys() & aliases):
            source[key].add(oid)
        parent[arm['parent_key']].add(oid)
        sequence[arm['sequence_sha256']].add(oid)
        arm_of[oid] = arm
    ids = old_ids | arm_of.keys()
    layers = {}
    for i, policy in enumerate(POLICIES):
        previous = defaultdict(set)
        for oid, r in prior.items():
            previous[r[policy]].add(oid)
        if partition(old_ids, [previous]) != {k:v[policy] for k,v in prior.items()}:
            raise ValueError('Stage-026 block IDs did not reproduce')
        indices = [previous, source]
        if i >= 2:
            indices.append(sequence)
        if i >= 3:
            indices.append(parent)
        layers[policy] = partition(ids, indices)
    write(out/'split_blocks.tsv', [dict(observation_id=i,
          parent_keys=prior[i]['parent_keys'] if i in prior else arm_of[i]['parent_key'],
          **{p:layers[p][i] for p in POLICIES}) for i in sorted(ids)])
    groups = defaultdict(set)
    for r in outcomes:
        groups[r['endpoint'],r['label']].add(r['observation_id'])
    if set.union(*groups.values()) != old_ids:
        raise ValueError('Wrong stage-025 endpoints')
    for r in evidence:
        oid = '027:'+r['arm_id']
        if oid in ids:
            groups[r['endpoint'],r['label']].add(oid)
    write(out/'endpoint_blocks.tsv', [dict(endpoint=e,label=l,observations=len(m),
          **{p:len({layers[p][i] for i in m}) for p in POLICIES}) for (e,l),m in sorted(groups.items())])
    return dict(baseline=len(prior), linked_arms=len(arm_of), observations=len(ids),
                distinct_new_form_sequences=len({r['sequence_sha256'] for r in arm_of.values()}),
                baseline_blocks={p:len({r[p] for r in prior.values()}) for p in POLICIES},
                combined_blocks={p:len(set(layers[p].values())) for p in POLICIES})


def inspect_exact(out, prior_outcomes):
    comparisons = []
    rows = read(out/'negative_structures.tsv')
    existing = defaultdict(set)
    for r in prior_outcomes:
        if r['pdb_id']:
            existing[r['pdb_id'].upper()].add(r['observation_id']+'='+r['endpoint']+'/'+r['label'])
    metadata = {r['pdb_id']: r for r in read(INPUT/'direct_depositions.tsv')}
    direct = [r for r in rows if r['direct_pdb']]
    if {r['direct_pdb'] for r in direct} != set(metadata):
        raise ValueError('CPAD deposition metadata coverage changed')
    write(out/'direct_deposition_review.tsv', [dict(record_id=r['record_id'], protein_name=r['protein_name'],
        source_pmid=r['source_pmid'], prior_deposition_outcomes='|'.join(sorted(existing[r['direct_pdb']])), **metadata[r['direct_pdb']]) for r in direct])
    pdb_files = {}
    for r in rows:
        for chain in filter(None, r['exact_chains'].split('|')):
            pdb, auth = chain.split('_', 1)
            if pdb not in pdb_files:
                pdb_files[pdb] = (INPUT/'exact_pdb'/(pdb+'.pdb')).read_text().splitlines()
            lines = pdb_files[pdb]
            observed = {}
            for line in lines:
                if line.startswith('ENDMDL'):
                    break
                if line.startswith(('ATOM  ', 'HETATM')) and line[12:16].strip() == 'CA' and line[21] == auth:
                    observed.setdefault(line[22:27], set()).add(line[17:20])
            coord_seq = ''.join(AA.get(next(iter(res)), 'X') if len(res)==1 else 'X' for res in observed.values())
            pmid = next((s[19:].strip() for s in lines if s.startswith('JRNL        PMID')), '')
            comparisons.append(dict(source_db=r['source_db'], record_id=r['record_id'], pdb_chain=chain,
                prior_deposition_outcomes='|'.join(sorted(existing[pdb])), full_standard_CA_match=int(coord_seq == r['sequence']), pdb_method=next(s[10:].strip() for s in lines if s.startswith('EXPDTA')),
                pdb_classification=lines[0][10:50].strip(), pdb_pmid=pmid, source_pmid=r['source_pmid'],
                shared_pmid=int(pmid in re.findall(r'\d+', r['source_pmid'])) if pmid and r['source_pmid'] else ''))
    write(out/'exact_chain_review.tsv', comparisons)
    return dict(exact_pdb_entries=len(pdb_files), exact_row_chain_pairs=len(comparisons),
                rows_with_full_CA_match=len({(r['source_db'],r['record_id']) for r in comparisons if r['full_standard_CA_match']}),
                rows_with_same_pmid=len({(r['source_db'],r['record_id']) for r in comparisons if r['shared_pmid']==1}))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ('db','stage025','stage026','split-script','curated','cache','out'):
        ap.add_argument('--'+arg, type=Path, required=True)
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location('audit_split', a.split_script)
    previous = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    if a.out.exists():
        raise SystemExit(f'Output path already exists: {a.out}')
    with TemporaryDirectory(dir=a.out.parent) as tmp, closing(sqlite3.connect(a.db.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        out = Path(tmp)/'results'
        out.mkdir()
        ev = read(INPUT/'evidence_027.tsv')
        arms = sequences(ev, out)
        prior = read(a.stage025/'observation_groups.tsv')
        summary = blocks(db, a.stage026/'split_blocks.tsv', prior, arms, ev, previous.partition, out)
        summary['negative_catalogue'] = screen(db, a.curated, a.cache, out, write)
        summary['exact_chain_review'] = inspect_exact(out, prior)
        files = [a.db, a.stage026/'split_blocks.tsv', a.stage025/'observation_groups.tsv', a.split_script,
                 *(a.cache / n for n in ('pdb_seqres.txt.gz','pdb_chain_uniprot.tsv.gz','uniprot_segments_observed.tsv.gz')),
                 *(a.curated / n for n in ('waltzdb.csv','AmyLoad.csv','CPAD/aggregating_peptides.xlsx','CPAD/amyloid_structure.xlsx')),
                 *sorted(p for p in INPUT.rglob('*') if p.is_file())]
        summary['input_sha256'] = {p.name:sha_file(p) for p in files}
        (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
        out.rename(a.out)
    print(a.out/'summary.json')


if __name__ == '__main__':
    main()
