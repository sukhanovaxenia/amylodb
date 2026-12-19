"""Portable controls plus an opt-in replay against the local frozen inputs."""

from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
from types import SimpleNamespace
import pytest
from amylodb.lineage import origin
from amylodb.stable_evidence import apply, identity, key, crosswalk
from amylodb.legacy_trace import build, validate
from amylodb.mining.adapter import load_traced_mined


def candidate(i=1):
    r = SimpleNamespace(
        record_id="demo",
        source_db="AmyloidAtlas",
        region_start=2,
        region_end=4,
        pdb_id="1abc",
        sequence="",
        record_level=SimpleNamespace(value="region"),
        protein_name="demo",
        uniprot_id="",
    )
    origin(r, "f" * 64, i, text="2-4")
    row = dict(
        snapshot_id="s",
        segment_input_id=r._origin["segment_input_id"],
        source_segment_ordinal=1,
        **identity(r),
        sequence="ACD",
        proof_sha256="b" * 64,
        proof_url="https://example.org/1abc.cif.gz",
        entity_id="1",
        chains="A,B",
        status="filled",
    )
    return r, row


@pytest.mark.parametrize("field", list(candidate()[1]))
def test_reject_drift_before_any_fill(field):
    a, x = candidate()
    b, y = candidate(2)
    with pytest.raises(ValueError):
        apply([a, b], "s", [x, dict(y, **{field: "wrong"})], {key(x): x, key(y): y})
    assert not a.sequence and not b.sequence


@pytest.mark.parametrize("seq", ["AXD", "AC", "ACDE"])
def test_verify_sequence_even_with_matching_reference(seq):
    r, x = candidate()
    x["sequence"] = seq
    with pytest.raises(ValueError, match="sequence"):
        apply([r], "s", [x], {key(x): x})


def test_suffix_and_crosswalk():
    r, x = candidate()
    old = {key(x): x}
    r.record_id = "new#1"
    for rows in ([], [x, x]):
        with pytest.raises(ValueError):
            apply([r], "s", rows, old)
    assert apply([r], "s", [x], old)[0]["assigned_record_id"] == "new#1"
    assert r.sequence == "ACD"
    y = dict(x, snapshot_id="next", source_file_sha256="c" * 64, segment_input_id="new")
    new = {key(y): y}
    link = dict(
        old=key(x),
        new=key(y),
        reviewed=True,
        source_sha256=x["source_file_sha256"],
        target_sha256=y["source_file_sha256"],
    )
    assert crosswalk(old, new, [link]) == [y]
    for links in (
        [],
        [link, link],
        [dict(link, reviewed=False)],
        [dict(link, source_sha256="")],
    ):
        with pytest.raises(ValueError):
            crosswalk(old, new, links)
    for field in (
        "entity_id",
        "chains",
        "source_name",
        "pdb_id",
        "sequence",
        "proof_sha256",
        "start",
        "end",
    ):
        with pytest.raises(ValueError):
            crosswalk(old, {key(y): dict(y, **{field: "wrong"})}, [link])


def test_chain_parts_are_one_vote_and_inversions_are_raw():
    r, _ = candidate()
    r.region_start = r.region_end = None
    origin(r, "x", 1, text="A1-3,B7-9")
    assert [s["chain_scope"] for s in r._origin["parsed_segments"]] == ["A", "B"]
    r.source_db = "AmyloidExplorer"
    r.region_start, r.region_end = 282, 74
    origin(r, "x", 1, text="282-74")
    (part,) = r._origin["parsed_segments"]
    assert part["is_inverted"] and (part["source_start"], part["source_end"]) == (
        282,
        74,
    )


def test_mined_object_rejected(tmp_path):
    p = tmp_path / "mined.json"
    p.write_text("{}")
    with pytest.raises(SystemExit):
        load_traced_mined(p)


def test_reject_untrusted_anchor(tmp_path):
    path = tmp_path / "bad"
    path.write_text("bad")
    with pytest.raises(ValueError, match="Untrusted"):
        build({}, path, path, tmp_path / "out")
    assert not (tmp_path / "out").exists()


@pytest.mark.skipif(
    not os.getenv("AMYLODB_TRACE_ANCHOR"), reason="local pinned 021 replay"
)
def test_full_trace(tmp_path):
    config = json.loads(
        (Path(__file__).resolve().parents[1] / "configs/trace_021.json").read_text()
    )
    anchor = Path(os.environ["AMYLODB_TRACE_ANCHOR"])
    target = tmp_path / "trace"
    paths, mined = config["sources"], config["mined"]
    with pytest.raises(ValueError, match="Snapshot mismatch"):
        build(dict(reversed(list(paths.items()))), mined, anchor, target)
    build(paths, mined, anchor, target)
    with pytest.raises(ValueError, match="New output"):
        build(paths, mined, anchor, target)
    with closing(sqlite3.connect(target / "trace.sqlite")) as db:
        db.execute("pragma foreign_keys=on")
        validate(db)
        for sql in [
            "update dedup_group_members set is_selected_representative=1",
            "update dedup_group_members set is_selected_representative=0",
            "update dedup_group_members set coverage_eligible=1 where assigned_record_id='9for#1'",
            "update dedup_groups set member_count=member_count+1",
            "update dedup_run_manifest set decision_applied_to_041=1",
            "update dedup_run_manifest set mode='invalid_mode'",
            "delete from evidence_binding",
            "delete from source_segment_bridge where chain_scope='A'",
            "update parser_origins set source_file_sha256=printf('%064d',0)",
            "update evidence_binding set assigned_record_id='bad'",
            "update evidence_anchor set sequence='' where status='filled'",
        ]:
            db.execute("BEGIN IMMEDIATE")
            with pytest.raises((ValueError, sqlite3.IntegrityError)):
                db.execute(sql)
                validate(db)
            db.rollback()
            validate(db)
