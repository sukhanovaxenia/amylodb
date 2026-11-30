"""Export a literature-review tranche and its discovery queues from the stage-024 snapshot."""
import argparse
import csv
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory


def export(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, delimiter='\t', fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(dict(row) for row in rows)


def audit(db, evidence, out):
    reviewed = set()
    arms = {}
    for row in evidence:
        key = row['arm_id'], row['endpoint']
        if key in reviewed or not all(row.values()):
            raise ValueError(f'Duplicate or incomplete evidence: {key}')
        reviewed.add(key)
        context = tuple(row[k] for k in ('pmid','material','form','conditions','scope'))
        if arms.setdefault(key[0],context) != context:
            raise ValueError(f'Inconsistent assay arm: {key[0]}')
        paper = db.execute('SELECT doi FROM papers WHERE pmid=?', (row['pmid'],)).fetchone()
        if paper is None or (paper[0] or '').lower() != row['doi'].lower():
            raise ValueError(f'PMID/DOI mismatch: {key}')
        if (row['endpoint'] not in {'amyloid_fibrils','llps','aggregation'}
                or row['label'] not in {'conditional_negative','positive'}
                or row['scope'] not in {'form','material','fraction'}):
            raise ValueError(f'Unknown evidence category: {key}')
    export(out/'reviewed_evidence.tsv', evidence, list(evidence[0]))
    inventory = db.execute("""SELECT source_db, count(*) AS source_rows,
        sum(trim(coalesce(pmid,''))='' AND trim(coalesce(source_pmids,''))='') AS without_pmid_fields
        FROM source_records_021 WHERE experimental_label='non-amyloid'
        GROUP BY source_db ORDER BY source_db""").fetchall()
    export(out/'negative_source_inventory.tsv', inventory, inventory[0].keys())
    # Treat each PMID as one reading task. Labels from text mining are retrieval hints.
    llps = db.execute("""SELECT c.pmid, p.title, count(*) AS mining_claims
        FROM protein_claims c JOIN papers p ON p.pmid=c.pmid
        WHERE c.undergoes_llps='yes' GROUP BY c.pmid, p.title ORDER BY c.pmid""").fetchall()
    neg = db.execute("""SELECT pmid,title FROM papers WHERE
        lower(abstract) LIKE '%no fibrils%' OR lower(abstract) LIKE '%did not fibrillate%'
        OR lower(abstract) LIKE '%no fibril formation%' OR lower(abstract) LIKE '%no fibrillation%'
        OR lower(abstract) LIKE '%did not form fibrils%' OR lower(abstract) LIKE '%no amyloid fibrils%'
        ORDER BY pmid""").fetchall()
    for name, hits, endpoints in [('llps',llps,{'llps'}),('negative',neg,{'amyloid_fibrils'})]:
        covered = {r['pmid'] for r in evidence if r['endpoint'] in endpoints}
        queue = [dict(row, selected_in_batch=int(row['pmid'] in covered)) for row in hits]
        export(out/(name+'_paper_queue.tsv'),queue,[*hits[0].keys(),'selected_in_batch'])
    return dict(arms=len(arms),evidence_rows=len(evidence),papers=len({r['pmid'] for r in evidence}),
                counts=dict(Counter(r['endpoint']+'/'+r['label']+'/'+r['scope'] for r in evidence)),
                negative_catalog_rows=sum(row['source_rows'] for row in inventory),
                llps_mined_claims=sum(row['mining_claims'] for row in llps),
                llps_queue_papers=len(llps),negative_abstract_queue_papers=len(neg))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True,help='New output directory')
    a=p.parse_args()
    if a.out.exists():
        p.error('Output exists')
    with Path(__file__).with_name('evidence_027.tsv').open(encoding='utf-8',newline='') as f:
        evidence=list(csv.DictReader(f,delimiter='\t'))
    with TemporaryDirectory(dir=a.out.parent) as tmp:
        work=Path(tmp)/'results'
        work.mkdir()
        with closing(sqlite3.connect(a.db.resolve(strict=True).as_uri()+'?mode=ro',uri=True)) as db:
            db.row_factory=sqlite3.Row
            report=audit(db,evidence,work)
        summary=json.dumps(report,indent=2)+'\n'
        (work/'summary.json').write_text(summary,encoding='utf-8')
        work.rename(a.out)
    print(summary,end='')


if __name__=='__main__':
    main()
