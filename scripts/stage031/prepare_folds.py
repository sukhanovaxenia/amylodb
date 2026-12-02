"""Audit the stage-030 cohort and assign its parent-aware blocks to five folds."""

import argparse
import csv
import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

TARGET = "amyloid_fibrils"
NEG = "conditional_negative"
POS = "positive"
N_FOLDS = 5


def check(ok, message):
    if not ok:
        raise ValueError(message)


def tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def assign(groups, pos, neg):
    # The five distinct negative blocks determine which folds can test this outcome.
    negative = sorted(
        (b for b in groups if neg[b]), key=lambda b: (-neg[b], -pos[b], b)
    )
    check(
        len(negative) == N_FOLDS,
        "The five-fold design requires exactly five negative blocks; revisit the design.",
    )
    positive = sorted(
        (b for b in groups if pos[b] and not neg[b]),
        key=lambda b: (-pos[b], -len(groups[b]), b),
    )
    other = sorted(
        (b for b in groups if not (neg[b] or pos[b])),
        key=lambda b: (-len(groups[b]), b),
    )
    allocation = {}
    totals, positives = Counter(), Counter()
    for block in negative + positive + other:
        if neg[block]:
            fold = len(allocation) + 1
        else:
            fold = min(
                range(1, N_FOLDS + 1),
                key=lambda f: (positives[f] if pos[block] else 0, totals[f], f),
            )
        allocation[block] = fold
        positives[fold] += pos[block]
        totals[fold] += len(groups[block])
    return allocation


def check_overlap(db, fold):
    # A paper can have a DOI key on one record and a PMID on another.
    aliases = defaultdict(set)
    for pmid, doi in db.execute(
        "SELECT pmid,lower(trim(doi)) FROM papers WHERE nullif(trim(doi),'') IS NOT NULL"
    ):
        aliases[doi].add("pmid:" + pmid)
    queries = {
        "strict_block": "SELECT observation_id,source_material_sequence_parent FROM split_blocks_030",
        "source_material_block": "SELECT observation_id,source_material FROM split_blocks_030",
        "sequence_sha256": "SELECT observation_id,sequence_sha256 FROM observation_sequences_030",
        "parent_key": "SELECT observation_id,parent_key FROM observation_parents_030",
        "publication_or_source": """SELECT observation_id,source_key FROM observations_030 WHERE cohort=1
            UNION SELECT observation_id,source_id FROM source_groups_025_snapshot
            UNION SELECT observation_id,'pmid:'||assay_pmid FROM observations_030 WHERE cohort=1 AND assay_pmid IS NOT NULL""",
    }
    result = []
    for kind, query in queries.items():
        seen = defaultdict(set)
        for oid, key in db.execute(query):
            if oid not in fold:
                continue
            keys = {key}
            if kind == "publication_or_source":
                key = key.strip().lower()
                keys = {key} | aliases.get(key, set())
            for value in keys:
                seen[value].add(fold[oid])
        cross = sum(len(folds) > 1 for folds in seen.values())
        check(not cross, f"{kind} crosses folds ({cross} keys)")
        result.append(
            dict(grouping=kind, distinct_keys=len(seen), keys_in_multiple_folds=cross)
        )
    return result


def build(db, out, db_hash):
    blocks = dict(
        db.execute(
            "SELECT observation_id,source_material_sequence_parent FROM split_blocks_030"
        )
    )
    cohort = {
        oid
        for (oid,) in db.execute(
            "SELECT observation_id FROM observations_030 WHERE cohort=1"
        )
    }
    check(
        cohort == set(blocks) and len(cohort) == 199,
        "Expected all 199 stage-030 cohort members",
    )
    groups = defaultdict(list)
    for oid, b in blocks.items():
        groups[b].append(oid)
    check(len(groups) == 53, "Expected 53 parent-aware blocks")
    rows = list(
        db.execute("""SELECT observation_id,endpoint,label,origin,conditions
        FROM reviewed_assays_030 WHERE cohort=1 ORDER BY observation_id,endpoint,label""")
    )
    check(len(rows) == 214, "Expected 214 stage-030 outcomes")
    target = {}
    pos, neg = Counter(), Counter()
    for oid, endpoint, label, origin, cond in rows:
        if endpoint == TARGET:
            check(
                oid not in target and label in (POS, NEG), f"Ambiguous target for {oid}"
            )
            target[oid] = label
            (pos if label == POS else neg)[blocks[oid]] += 1
    allocated = assign(groups, pos, neg)
    fold = {oid: allocated[b] for oid, b in blocks.items()}
    audits = check_overlap(db, fold)
    manifest = [
        dict(
            observation_id=oid,
            strict_block=blocks[oid],
            fold=fold[oid],
            amyloid_fibrils_label=target.get(oid, ""),
        )
        for oid in sorted(cohort)
    ]
    tsv(out / "fold_assignments.tsv", manifest)
    tsv(out / "group_overlap.tsv", audits)
    fold_sizes = []
    for f in range(1, N_FOLDS + 1):
        ids = {oid for oid in cohort if fold[oid] == f}
        selected = {oid for oid in ids if oid in target}
        positive_ids = {oid for oid in selected if target[oid] == POS}
        negatives = selected - positive_ids
        check(
            len({blocks[i] for i in negatives}) == 1 and positive_ids,
            "Fold lacks the required groups",
        )
        fold_sizes.append(
            dict(
                fold=f,
                all_observations=len(ids),
                all_blocks=len({blocks[i] for i in ids}),
                test_positive=len(positive_ids),
                test_conditional_negative=len(negatives),
                test_positive_blocks=len({blocks[i] for i in positive_ids}),
                test_negative_blocks=1,
                train_positive=sum(pos.values()) - len(positive_ids),
                train_conditional_negative=sum(neg.values()) - len(negatives),
            )
        )
    tsv(out / "fold_counts.tsv", fold_sizes)
    by_endpoint = defaultdict(list)
    details = []
    for oid, endpoint, label, origin, cond in rows:
        by_endpoint[endpoint].append((oid, label))
        if endpoint == TARGET:
            details.append(
                dict(
                    observation_id=oid,
                    strict_block=blocks[oid],
                    fold=fold[oid],
                    label=label,
                    origin=origin,
                    has_condition_text=int(bool((cond or "").strip())),
                )
            )
    tsv(out / "fibril_assays.tsv", details)
    support = []
    for endpoint, items in sorted(by_endpoint.items()):
        positives = {blocks[i] for i, label in items if label == POS}
        negatives = {blocks[i] for i, label in items if label == NEG}
        support.append(
            dict(
                endpoint=endpoint,
                observations=len({i for i, _ in items}),
                positive=sum(label == POS for _, label in items),
                conditional_negative=sum(label == NEG for _, label in items),
                candidate=sum(label == "candidate" for _, label in items),
                positive_blocks=len(positives),
                negative_blocks=len(negatives),
                mixed_blocks=len(positives & negatives),
                folds_with_both_labels=sum(
                    {POS, NEG} <= {label for i, label in items if fold[i] == f}
                    for f in range(1, N_FOLDS + 1)
                ),
            )
        )
    tsv(out / "endpoint_support.tsv", support)
    # A multi-chain observation can share individual chains. Diagnose conflicting
    # sequence-only labels only for complete single-chain forms here.
    chains = defaultdict(list)
    for oid, seq, status in db.execute(
        "SELECT observation_id,sequence_sha256,sequence_status FROM observation_sequences_030"
    ):
        chains[oid].append((seq, status))
    seq_groups = defaultdict(list)
    for oid, label in target.items():
        if len(chains[oid]) == 1 and chains[oid][0][1] != "partial":
            seq_groups[chains[oid][0][0]].append((oid, label))
    mixed = [
        items
        for items in seq_groups.values()
        if {label for _, label in items} == {POS, NEG}
    ]
    mixed_ids = {oid for items in mixed for oid, _ in items}
    source_keys = dict(
        db.execute("SELECT observation_id,source_key FROM observations_030")
    )
    review = []
    for row in details:
        oid = row["observation_id"]
        flags = []
        if not row["has_condition_text"]:
            flags.append("missing_condition_text")
        if oid in mixed_ids:
            flags.append("same_sequence_both_labels")
        if flags:
            review.append(
                dict(
                    **row,
                    reason="|".join(flags),
                    source_key=source_keys[oid],
                    sequence_group=chains[oid][0][0] if oid in mixed_ids else "",
                )
            )
    tsv(out / "condition_review.tsv", review)
    summary = dict(
        input_sha256=db_hash,
        cohort=len(cohort),
        outcomes=len(rows),
        blocks=len(groups),
        target=TARGET,
        target_observations=len(target),
        target_blocks=len({blocks[i] for i in target}),
        positive=sum(pos.values()),
        conditional_negative=sum(neg.values()),
        complete_single_chain_target_observations=sum(map(len, seq_groups.values())),
        same_sequence_both_labels=len(mixed),
        observations_in_mixed_sequence_groups=sum(map(len, mixed)),
        missing_condition_text_by_label={
            k: sum(r["label"] == k and not r["has_condition_text"] for r in details)
            for k in (POS, NEG)
        },
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output directory")
    source = args.db.resolve(strict=True)
    with (
        TemporaryDirectory(dir=args.out.parent) as tmp,
        closing(sqlite3.connect(source.as_uri() + "?mode=ro", uri=True)) as db,
    ):
        work = Path(tmp) / "results"
        work.mkdir()
        build(db, work, sha256_file(source))
        work.rename(args.out)


if __name__ == "__main__":
    main()
