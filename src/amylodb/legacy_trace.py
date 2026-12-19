"""Optional legacy observer for the audited snapshot. No experimental key."""

from contextlib import closing
from pathlib import Path
import csv, hashlib, json, sqlite3, tempfile, io
from collections import defaultdict
from .stable_evidence import apply, key

ANCHOR_SHA = "83b955a195f3ba661147f5241fa7d22b665fb5e1221015df62fa60c19ec781a1"
RECORDS_SHA = "ffaa0f30d111f71f05e9a3e2f4ad6dca377a07f08ac03cd5424fef6c7f4ef45d"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def js(x):
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"), sort_keys=True)


def require(cond, reason):
    if not cond:
        raise ValueError(reason)


def insert(db, t, row):
    db.execute(
        f"INSERT INTO {t} ({','.join(row)}) VALUES ({','.join('?' for _ in row)})",
        list(row.values()),
    )


class Trace:
    def __init__(self, db, snapshot, anchor, mined):
        self.db = db
        self.snapshot = snapshot
        self.anchor = anchor
        self.mined = mined
        self.rev = "042.10:" + sha(Path(__file__).read_bytes())

    def capture(self, records, paths):

        digests = {sha(Path(v).read_bytes()) for v in paths.values()} | {
            sha(Path(self.mined).read_bytes())
        }
        require(
            {r._origin["source_file_sha256"] for r in records} == digests,
            "source digest",
        )
        self.legacy = {n: js(r.dedup_key()) for n, r in enumerate(records, 1)}
        self.meta = {}
        self.bridge = []
        names = ("AmyloidAtlas", "AmyloidExplorer")
        keys = {
            self.legacy[n] for n, r in enumerate(records, 1) if r.source_db in names
        }
        for n, r in enumerate(records, 1):
            p = r._origin
            insert(
                self.db,
                "parser_origins",
                dict(
                    p,
                    snapshot_id=self.snapshot,
                    input_ordinal=n,
                    parsed_segments=js(p["parsed_segments"]),
                ),
            )
            if self.legacy[n] not in keys:
                continue
            sid = p["segment_input_id"]
            a, b = r.region_start, r.region_end
            self.meta[n] = dict(
                segment_input_id=sid,
                source_name=r.source_db,
                source_record_id=r.record_id,
                pdb_id=(r.pdb_id or "").upper(),
                chain_scope=",".join(x["chain_scope"] for x in p["parsed_segments"])
                or "unspecified",
                raw_range=p["raw_range_text"],
                parsed_start=a,
                parsed_end=b,
                is_inverted="" if a is None or b is None else str(a > b).lower(),
                sequence_state=p["parse_sequence_state"],
                sequence_state_at_parse=p["parse_sequence_state"],
                source_sha256=p["source_file_sha256"],
                source_row_ordinal=p["source_row_ordinal"],
                segment_ordinal=p["source_element_ordinal"],
                curated_ordinal=n,
                variant_token=p["variant_token"],
                evidence_tier=int(r.evidence_tier),
                confidence=r.extraction_confidence,
            )
            if r.source_db in names:
                for x in p["parsed_segments"]:
                    part = dict(x, segment_input_id=sid)
                    part.pop("is_inverted")
                    self.bridge.append(part)

    def bind(self, consensus):
        for x in self.anchor.values():
            insert(self.db, "evidence_anchor", x)
        self.audit = apply(
            consensus, self.snapshot, list(self.anchor.values()), self.anchor
        )

    def finish(self, records, consensus):
        keys = self.legacy
        mode = "legacy_trace"
        run = sha(js([mode, self.rev, self.snapshot]).encode())
        db = self.db
        insert(
            db,
            "dedup_run_manifest",
            dict(
                run_id=run,
                mode=mode,
                code_rev=self.rev,
                snapshot_sha256=self.snapshot,
                input_count=len(records),
                consensus_count=len(consensus),
            ),
        )

        winners = {id(r) for r in consensus}
        gs = defaultdict(list)
        for n, x in sorted(self.meta.items()):
            gs[keys[n]].append(n)
            row = x.copy()
            row["sequence_state"] = (
                "present"
                if x["sequence_state_at_parse"] == "present"
                else "enriched_later"
                if records[n - 1].sequence
                else "empty_after_parse"
            )

            row["is_inverted"] = {"true": 1, "false": 0, "": None}[x["is_inverted"]]
            for k in ["parsed_start", "parsed_end"]:
                row[k] = row[k] if row[k] != "" else None
            insert(db, "dedup_segment_inputs", dict(run_id=run, **row))
        for k, ns in gs.items():
            (win,) = [n for n in ns if id(records[n - 1]) in winners]
            w = self.meta[win]
            assigned = records[win - 1].record_id
            gid = sha(js([run, k]).encode())
            cnt = len({self.meta[n]["pdb_id"] for n in ns} - {""})
            insert(
                db,
                "dedup_groups",
                dict(
                    run_id=run,
                    dedup_group_id=gid,
                    dedup_key_legacy=self.legacy[win],
                    effective_key=k,
                    member_count=len(ns),
                    distinct_pdb_count=cnt,
                    cross_pdb_collision_flag=cnt > 1,
                    selected_segment_input_id=w["segment_input_id"],
                    assigned_record_id=assigned,
                ),
            )
            basis = (
                "rank_tiebreak"
                if len(
                    {
                        (self.meta[n]["evidence_tier"], self.meta[n]["confidence"])
                        for n in ns
                    }
                )
                > 1
                else "first_in_group_order"
            )
            for rank, n in enumerate(ns, 1):
                x = self.meta[n]
                sid = x["segment_input_id"]
                ok = bool(
                    x["pdb_id"]
                    and x["is_inverted"] == "false"
                    and all(
                        x[t] == w[t]
                        for t in ["source_name", "pdb_id", "parsed_start", "parsed_end"]
                    )
                )
                insert(
                    db,
                    "dedup_group_members",
                    dict(
                        run_id=run,
                        dedup_group_id=gid,
                        segment_input_id=sid,
                        candidate_rank=rank,
                        is_selected_representative=n == win,
                        assigned_record_id=assigned,
                        coverage_eligible=ok,
                        selection_basis=basis,
                    ),
                )
        for x in self.bridge:
            insert(db, "source_segment_bridge", dict(run_id=run, **x))
        for x in self.audit:
            insert(
                db,
                "evidence_binding",
                dict(
                    run_id=run,
                    **{
                        k: x[k]
                        for k in [
                            "snapshot_id",
                            "segment_input_id",
                            "source_segment_ordinal",
                            "assigned_record_id",
                        ]
                    },
                ),
            )


def snapshot_id(paths, mined):
    return sha(
        js(
            [(k, sha(Path(v).read_bytes())) for k, v in paths.items()]
            + [("mined", sha(Path(mined).read_bytes()))]
        ).encode()
    )


def load_anchor(path, snapshot):
    raw = Path(path).read_bytes()
    require(
        sha(raw) == ANCHOR_SHA,
        "Untrusted anchor. A new snapshot requires a separate reviewed migration.",
    )
    rows = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
    for row in rows:
        for name in ("source_segment_ordinal", "start", "end", "evidence_row"):
            row[name] = int(row[name])
        require(row["snapshot_id"] == snapshot, "Snapshot mismatch")
    anchor = {key(x): x for x in rows}
    require(len(anchor) == len(rows) == 672, "Anchor count")
    return anchor


def validate(db):
    for query in (
        "PRAGMA foreign_key_check",
        "SELECT * FROM trace_errors",
        "SELECT * FROM evidence_errors",
        "SELECT * FROM snapshot_crosswalk",
    ):
        require(db.execute(query).fetchone() is None, query)
    require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "integrity")
    for table, n in dict(
        dedup_run_manifest=1,
        parser_origins=8364,
        dedup_segment_inputs=1454,
        dedup_groups=650,
        dedup_group_members=1454,
        source_segment_bridge=1449,
        evidence_anchor=672,
        evidence_binding=672,
    ).items():
        require(db.execute(f"SELECT count(*) FROM {table}").fetchone() == (n,), table)
    require(
        db.execute(
            "SELECT count(*) FROM evidence_anchor WHERE status='filled'"
        ).fetchone()
        == (496,),
        "filled",
    )

    for predicate, expected in [
        ("sequence_state='enriched_later'", 496),
        ("source_name='AmyloidExplorer' AND is_inverted=1", 17),
    ]:
        require(
            db.execute(
                f"SELECT count(*) FROM dedup_segment_inputs WHERE {predicate}"
            ).fetchone()
            == (expected,),
            predicate,
        )
    require(
        db.execute(
            "SELECT count(*) FROM evidence_anchor WHERE pdb_id='8A9L' AND status='entity_assignment_needed'"
        ).fetchone()
        == (2,),
        "8A9L",
    )
    check = io.StringIO()
    result = db.execute("SELECT * FROM evidence_anchor ORDER BY evidence_row")
    writer = csv.writer(check, delimiter="\t", lineterminator="\n")
    writer.writerow([c[0] for c in result.description])
    writer.writerows(result)
    require(sha(check.getvalue().encode()) == ANCHOR_SHA, "Evidence round trip")


def build(paths, mined, anchor_path, output, features=False):
    """Pinned legacy build. Publish only validated data in a new directory."""
    from .pipeline import run
    from .__main__ import _load_mined

    target = Path(output).absolute()
    require(
        not target.exists() and not target.is_symlink(), "New output directory required"
    )
    snapshot = snapshot_id(paths, mined)
    anchor = load_anchor(anchor_path, snapshot)
    mined_records, mods = _load_mined(mined)
    schema = (
        Path(__file__).with_name("resources").joinpath("legacy_trace.sql").read_text()
    )
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        stage = Path(tmp) / "build"
        stage.mkdir()
        with closing(sqlite3.connect(stage / "trace.sqlite")) as db:
            db.executescript(schema)
            db.execute("BEGIN IMMEDIATE")
            with db:
                observer = Trace(db, snapshot, anchor, mined)
                result = run(
                    paths,
                    str(stage),
                    mined=mined_records,
                    modifiers=mods,
                    compute_features=features,
                    membership_trace=observer,
                )
                validate(db)
                require(snapshot == snapshot_id(paths, mined), "Input drift")
                require(
                    result.stats["consensus"] == 6533
                    and result.stats["conflicts"] == 6,
                    "Legacy counts",
                )
                require(
                    sha((stage / "records.tsv").read_bytes()) == RECORDS_SHA,
                    "021 records parity",
                )
        require(not target.exists(), "Output appeared during build")
        stage.rename(target)
    return result.stats


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--anchor", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--features", action="store_true")
    args = parser.parse_args()
    cfg = json.loads(Path(args.config).read_text())
    print(js(build(cfg["sources"], cfg["mined"], args.anchor, args.out, args.features)))
