"""Publish a new, local trace release from the pinned curation parent."""

import argparse
import csv
import hashlib
import json
from contextlib import closing
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from amylodb import legacy_trace
from amylodb.legacy_trace import build, require, validate, ANCHOR_SHA

RELEASE = "2026.12.19.trace1"
PARENT = "2026.12.18.curation1"
CHECKSUMS = "409f81f576ef6e349d7aa3525a3f86a4c46ade3835dc1e0f677d829149c00f62"


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
        return h.hexdigest()


def verify(root):
    for name in ("SHA256SUMS", "DATA_SHA256SUMS"):
        for line in (root / name).read_text().splitlines():
            sha, filename = line.split("  ", 1)
            require(
                Path(filename).name == filename and digest(root / filename) == sha,
                filename,
            )


def checksums(root, manifest, names):
    (root / manifest).write_text(
        "".join(f"{digest(root / n)}  {n}\n" for n in sorted(names))
    )


def export(trace, root):
    counts = {}
    with closing(
        sqlite3.connect(trace.resolve().as_uri() + "?mode=ro", uri=True)
    ) as db:
        validate(db)
        run, snapshot = db.execute(
            "SELECT run_id,snapshot_sha256 FROM dedup_run_manifest"
        ).fetchone()
        for (table,) in db.execute(
            "SELECT name FROM sqlite_schema WHERE type='table' ORDER BY name"
        ):
            pk = sorted(
                (r[5], r[1]) for r in db.execute(f"PRAGMA table_info({table})") if r[5]
            )
            order = (
                "evidence_row"
                if table == "evidence_anchor"
                else ",".join(k for _, k in pk)
            )
            rows = db.execute(f"SELECT * FROM {table} ORDER BY {order}")
            with (root / (table + ".tsv")).open(
                "x", newline="", encoding="utf-8"
            ) as fh:
                writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
                writer.writerow([c[0] for c in rows.description])
                writer.writerows(rows)
            counts[table] = db.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
    require(digest(root / "evidence_anchor.tsv") == ANCHOR_SHA, "anchor export")
    return counts, run, snapshot


def release(base, config, anchor, out):
    base, out = base.resolve(), out.absolute()
    require(
        not out.exists() and not out.is_symlink() and base not in out.resolve().parents,
        "new sibling directory required",
    )
    require(digest(base / "SHA256SUMS") == CHECKSUMS, "parent manifest")
    verify(base)
    cfg = json.loads(config.read_text())
    with TemporaryDirectory(dir=out.parent) as tmp:
        work = Path(tmp) / "work"
        root = Path(tmp) / "release"
        root.mkdir()
        for line in (base / "SHA256SUMS").read_text().splitlines():
            name = line.split("  ", 1)[1]
            shutil.copyfile(base / name, root / name)
        shutil.copyfile(base / "SHA256SUMS", root / "SHA256SUMS")
        require(digest(root / "SHA256SUMS") == CHECKSUMS, "copy manifest")
        verify(root)
        stats = build(cfg["sources"], cfg["mined"], anchor, work)
        for name in ("records.tsv", "conflicts.json", "reconcile_stats.json"):
            require(digest(root / name) == digest(work / name), name)
        (work / "trace.sqlite").rename(root / "trace.sqlite")
        counts, run, snapshot = export(root / "trace.sqlite", root)
        db_path = root / "amylodb.sqlite"
        parent_db = digest(db_path)
        with closing(sqlite3.connect(db_path)) as db:
            db.execute("PRAGMA foreign_keys=ON")
            db.execute("BEGIN IMMEDIATE")
            with db:
                require(
                    db.execute(
                        "SELECT version,schema_stage FROM release_version"
                    ).fetchall()
                    == [(PARENT, 41)],
                    "base version",
                )
                db.execute(
                    "UPDATE release_version SET version=?,schema_stage=42", (RELEASE,)
                )
                require(
                    db.execute(
                        "SELECT count(*),sum(decision_applied_to_040) FROM structural_curation_decisions WHERE reviewer_status='proposed'"
                    ).fetchone()
                    == (59, 0),
                    "decisions",
                )
                require(
                    db.execute(
                        "SELECT count(*) FROM structural_curation_followups"
                    ).fetchone()
                    == (83,),
                    "followups",
                )
                require(
                    db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                    and not db.execute("PRAGMA foreign_key_check").fetchall(),
                    "release integrity",
                )
        data = [
            line.split("  ", 1)[1]
            for line in (root / "DATA_SHA256SUMS").read_text().splitlines()
        ]
        checksums(root, "DATA_SHA256SUMS", data + [n + ".tsv" for n in counts])
        m = json.loads((root / "manifest.json").read_text())
        require(m["release"] == PARENT, "parent release")
        m.update(
            release=RELEASE,
            schema_stage=42,
            parent_release=PARENT,
            parent_checksums_sha256=CHECKSUMS,
            parent_database_sha256=parent_db,
            builder_sha256=digest(Path(__file__)),
            data_sha256sums_digest=digest(root / "DATA_SHA256SUMS"),
            trace_schema_sha256=digest(
                Path(legacy_trace.__file__).parent / "resources/legacy_trace.sql"
            ),
            trace_run_id=run,
            trace_snapshot_id=snapshot,
            trace_counts=counts,
            trace_mode="legacy_trace",
            evidence_anchor_sha256=ANCHOR_SHA,
            decision_applied_to_041=0,
            legacy_conflicts=stats["conflicts"],
        )
        (root / "manifest.json").write_text(
            json.dumps(m, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
        )
        shutil.copyfile(Path(__file__).with_name("README.md"), root / "README.md")
        checksums(
            root,
            "SHA256SUMS",
            [p.name for p in root.iterdir() if p.name != "SHA256SUMS"],
        )
        verify(root)
        require(digest(base / "SHA256SUMS") == CHECKSUMS, "parent drift")
        verify(base)
        require(not out.exists() and not out.is_symlink(), "output appeared")
        root.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base", "config", "anchor", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    release(**vars(parser.parse_args()))
