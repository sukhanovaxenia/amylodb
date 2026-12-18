"""Build release 041 from frozen 040 and the 041.7 curation packet."""

import tempfile
import csv
import io
import shutil
import argparse
import json
import hashlib
import os
import sqlite3
from pathlib import Path
from contextlib import closing

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = Path(os.environ.get("AMYLODB_RELEASES", ROOT / "data/releases")).resolve()
PACKETS = Path(os.environ.get("AMYLODB_PACKETS", ROOT / "data/curation")).resolve()
RELEASE = "2026.12.18.curation1"
PINS = {
    "2026.12.16.controls1": (
        "200f2dcc089533b2dbd24652a332012bf2f629c1d3609b735df7c9885804bb4e",
        "2637bb2a937ced89257918bb8d964d6e2d3b6f49bb8546b127f50b47401854c0",
    ),
    "2026.12.18.structures1": (
        "74571f7edd63dfff807355994252b6df03caa9f261960a814e7b45297c9e97bc",
        "d9b041ba5fd58a0d9e885fb3d7de2a8a8a42572ea836b47d8e1f23da94b90a0f",
    ),
}
VERSION = "2026.12.18.structures1"
DB = BASE / ("amylodb-" + VERSION) / "amylodb.sqlite"
ZIPS = [
    "482f3c2d699f807c9652fdb98112d20f855a18c1cfbecb86780a0371091c5e4a",
    "a343bc857e997a9e6122a357ebfc99e9e6396f1a41c387cb0580d021c43142a4",
    "0ce077775744dfcfe1c83a6fe619085f08bb243af6ee2f25967e26c1f8fb040a",
    "67584e6c6a9c74e9bca657eb25c4e6d46b2ed5a4a7f17341a322a4dd8283e9e5",
    "e84d22b5057e7fd8fc4190628f1e40fd3ef8c72e5ae2064110c029261eff6e41",
    "d91c851c2f70439cdcf3823f9ccf0d65eeef9e3a42c87ab7fbcc001324b49816",
]
BASE_HASH = PINS[VERSION][1]
PACKET = PACKETS / "amylodb-041-07"
DDL = HERE / "schema.sql"
SCHEMA_HASH = "75129ff9bcf3dd0ff9943c24bf09a0b187dfd3094d0f0ed3012c45521ec90df0"
SUM = "beea1b897b2980c8f4b6316fdc89bfc65f834989bce0be4d6004db9b09057ca2"
DIGEST = "c8a6cd52cc2f49ad4a2a57815c14cd6394bf465bd738ac85f2c4518b82cf0150"
TABLES = tuple(
    "structural_curation_" + n for n in ("decisions", "evidence", "followups")
)
MAN = "structural_curation_import_manifest"
META = ("041.7", "041.8", BASE_HASH, DIGEST, SCHEMA_HASH, 59, 11090, 83)
GUARDS = dict(
    reviewer_status="proposed",
    decision_applied_to_040="false",
    material_identity_verified="false",
    conditions_verified="false",
    blocks_041_7_consolidation="false",
)


class VersionPayloadConflictError(ValueError):
    pass


def require(test, where):
    if not test:
        raise VersionPayloadConflictError(str(where))


def sha(f):
    with open(f, "rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def digest(b):
    return hashlib.sha256(b).hexdigest()


def verify_inputs(packet=PACKET, *, base=DB.parent, packets=PACKETS):
    for f, pin in [
        (DDL, SCHEMA_HASH),
        *(
            (packets / f"amylodb-041-{i:02}" / f"packet_041_{i:02}.zip", h)
            for i, h in enumerate(ZIPS, 1)
        ),
    ]:
        require(sha(f) == pin, f)
    for version, (_, pin) in PINS.items():
        folder = base if version == VERSION else base.parent / f"amylodb-{version}"
        require(sha(folder / "SHA256SUMS") == PINS[version][0], folder)
        f = folder / "amylodb.sqlite"
        require(
            sha(f) == pin
            and not any(
                Path(str(f) + s).exists() for s in ("-wal", "-shm", "-journal")
            ),
            f,
        )
    data = {}
    for file, pin in (("SHA256SUMS", SUM), ("DATA_SHA256SUMS", DIGEST)):
        buf = (packet / file).read_bytes()
        require(digest(buf) == pin, file)
        for line in buf.decode().splitlines():
            h, name = line.split(None, 1)
            raw = (packet / name).read_bytes()
            require(digest(raw) == h, name)
            if file == "DATA_SHA256SUMS":
                data[name] = raw
    return data


def prepare(data):
    payload = {}
    ids = {}
    for name, count in zip(TABLES, META[5:], strict=True):
        rows = list(
            csv.DictReader(
                io.StringIO(data[name + ".tsv"].decode(), newline=""),
                delimiter="\t",
                strict=True,
            )
        )
        require(len(rows) == count, name)
        for i, r in enumerate(rows, 1):
            require(
                all(r[k] == v for k, v in GUARDS.items() if k in r), (name, i, "guard")
            )
            if name == TABLES[0]:
                require(
                    r["base_release_sha256"] == BASE_HASH
                    and r["source_packet_sha256"]
                    == ZIPS[int(r["source_packet"][-1]) - 1],
                    r["decision_id"],
                )
                ids[r["decision_id"]] = r["audit_structure_id"]
            else:
                r["audit_structure_id"] = ids[r["decision_id"]]
            r["source_ordinal"] = i
        payload[name] = rows
    return payload


def statements():
    data = DDL.read_bytes()
    require(digest(data) == SCHEMA_HASH, "DDL")
    buf = ""
    for line in data.decode().splitlines(True):
        buf += line
        if sqlite3.complete_statement(buf):
            if not buf.strip().startswith("PRAGMA"):
                yield buf
            buf = ""
    require(not buf.strip(), "partial DDL")


def schema(c):
    return [
        tuple(r)
        for r in c.execute(
            "select type,name,sql from sqlite_master where tbl_name glob 'structural_curation_*' and sql is not null order by type,name"
        )
    ]


def expected_schema():
    with closing(sqlite3.connect(":memory:")) as c:
        for stmt in statements():
            c.execute(stmt)
        return schema(c)


def insert(c, t, rows):
    cols = [k for k in rows[0] if k not in GUARDS]

    def typed(k, v):
        if k in ("entity_id", "conformational_class") and v == "NULL":
            return None
        return int(v) if k == "source_row_ref" else v

    sql = f"insert into {t} ({','.join(cols)}) values ({','.join('?' for _ in cols)})"
    c.executemany(sql, ([typed(k, r[k]) for k in cols] for r in rows))


def render(c, data):
    files = {}
    for name in TABLES:
        cols = data[name + ".tsv"].split(b"\n", 1)[0].decode().split("\t")
        out = io.StringIO(newline="")
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        lines = []
        for i, r in enumerate(
            c.execute(f"select * from {name} order by source_ordinal"), 1
        ):
            require(
                r["source_ordinal"] == i
                and all(
                    r[k] == ("proposed" if k == "reviewer_status" else 0)
                    for k in GUARDS
                    if k in r.keys()
                ),
                (name, i),
            )
            row = {
                k: (
                    "NULL"
                    if r[k] is None
                    else "false"
                    if k in GUARDS and k != "reviewer_status"
                    else str(r[k])
                )
                for k in cols
            }
            w.writerow(row.values())
            lines.append(
                json.dumps(
                    row, ensure_ascii=False, separators=(",", ":"), sort_keys=True
                )
                + "\n"
            )
        files[name + ".tsv"] = out.getvalue().encode()
        files[name + ".jsonl"] = "".join(lines).encode()
    for f in files:
        require(files[f] == data[f], f + " roundtrip")
    files["DATA_SHA256SUMS"] = "".join(
        f"{digest(b)}  {f}\n" for f, b in sorted(files.items())
    ).encode()
    require(digest(files["DATA_SHA256SUMS"]) == DIGEST, "export hash")
    return files


def validate(c, data):
    require(schema(c) == expected_schema(), "DDL drift")
    require(
        [
            tuple(r)
            for r in c.execute("select version,schema_stage from release_version")
        ]
        == [(RELEASE, 41)],
        "release marker",
    )
    manifests = list(c.execute(f"select * from {MAN}"))
    require(len(manifests) == 1 and tuple(manifests[0])[:-1] == META, "manifest")
    require([r[0] for r in c.execute("pragma integrity_check")] == ["ok"], "integrity")
    require(not c.execute("pragma foreign_key_check").fetchone(), "FK")
    d, e, f = TABLES
    require(
        tuple(
            c.execute(
                f"select count(*),count(distinct decision_id),count(distinct pdb_id),sum(pdb_id in ('2BEG','6GK3')) from {d}"
            ).fetchone()
        )
        == (59, 59, 50, 0),
        "coverage",
    )
    require(
        c.execute(
            f"select count(*) from {f} where pdb_id='8FNZ' and followup_type='cn_geometry_anomaly' and followup_status='open'"
        ).fetchone()[0]
        == 4,
        "8FNZ",
    )
    for t, count in zip(TABLES, META[5:], strict=True):
        require(c.execute(f"select count(*) from {t}").fetchone()[0] == count, t)
        if t != d:
            require(
                not c.execute(
                    f"select 1 from {t} a left join {d} b using(decision_id) where b.audit_structure_id is not a.audit_structure_id limit 1"
                ).fetchone(),
                t + " audit FK",
            )
    return render(c, data)


def safe_target(path, packet=PACKET, *, base=DB.parent, packets=PACKETS):
    require(not path.is_symlink(), "symlink")
    path = path.resolve()
    roots = [packet, base, PACKET, DB.parent, HERE]
    for folder in (BASE, base.parent):
        roots.extend(folder / ("amylodb-" + v) for v in PINS)
    protected = {
        f"amylodb-{stage}-{i:02}"
        for stage, last in (("040", 10), ("041", 8))
        for i in range(1, last + 1)
    }
    require(protected.isdisjoint(path.parts), "frozen packet path")
    for folder in (packets, PACKETS):
        roots.extend(
            folder / name for name in protected if (folder / name).is_symlink()
        )
    require(not any(path.is_relative_to(r.resolve()) for r in roots), path)
    if path.exists():
        require(
            path.is_file()
            and path.stat().st_nlink == 1
            and not path.samefile(base / "amylodb.sqlite"),
            path,
        )
    require(
        not any(Path(str(path) + s).exists() for s in ("-wal", "-shm", "-journal")),
        "sidecar",
    )
    return path


def migrate(target, packet=PACKET, *, base=DB.parent, packets=PACKETS):
    data = verify_inputs(packet, base=base, packets=packets)
    payload = prepare(data)
    path = safe_target(Path(target), packet, base=base, packets=packets)
    if not path.exists():
        with (base / "amylodb.sqlite").open("rb") as src, path.open("xb") as dest:
            shutil.copyfileobj(src, dest)
    before = sha(path)
    with closing(
        sqlite3.connect(
            path.as_uri() + "?mode=rw", uri=True, isolation_level=None, timeout=1
        )
    ) as c:
        c.row_factory = sqlite3.Row
        c.execute("pragma foreign_keys=on")
        require(c.execute("pragma foreign_keys").fetchone()[0] == 1, "FK disabled")
        c.execute("begin immediate")
        try:
            if schema(c):
                validate(c, data)
                require(
                    verify_inputs(packet, base=base, packets=packets) == data,
                    "source changed",
                )
                c.rollback()
                require(sha(path) == before, "noop hash")
                return "idempotent_noop"
            require(sha(path) == before == BASE_HASH, "target must be fresh 040")
            for stmt in statements():
                c.execute(stmt)
            for t in TABLES:
                insert(c, t, payload[t])
            c.execute(
                f"insert into {MAN} values (?,?,?,?,?,?,?,?,strftime('%Y-%m-%dT%H:%M:%fZ','now'))",
                META,
            )
            updated = c.execute(
                "update release_version set version=?,schema_stage=41 where version=? and schema_stage=40",
                (RELEASE, VERSION),
            )
            require(updated.rowcount == 1, "parent marker")
            validate(c, data)
            require(
                verify_inputs(packet, base=base, packets=packets) == data,
                "source changed",
            )
            c.commit()
            return "imported"
        except BaseException:
            c.rollback()
            raise


def export(target, dest, packet=PACKET, *, base=DB.parent, packets=PACKETS):
    data = verify_inputs(packet, base=base, packets=packets)
    path = safe_target(Path(target), packet, base=base, packets=packets)
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as c:
        c.row_factory = sqlite3.Row
        c.execute("begin")
        files = validate(c, data)
    require(verify_inputs(packet, base=base, packets=packets) == data, "source changed")
    dest = safe_target(Path(dest), packet, base=base, packets=packets)
    dest.mkdir(exist_ok=False)
    for name, buf in files.items():
        (dest / name).write_bytes(buf)


def build(base, review, out, *, packets=PACKETS):
    options = dict(packet=review, base=base, packets=packets)
    out = safe_target(out, **options)
    require(not out.exists(), "Use a fresh release directory")
    data = verify_inputs(**options)
    sums = (base / "SHA256SUMS").read_bytes()
    require(digest(sums) == PINS[VERSION][0], "parent checksums")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        for line in sums.decode().splitlines():
            h, name = line.split("  ", 1)
            shutil.copyfile(base / name, stage / name)
            require(sha(stage / name) == h, name)
        db = stage / "amylodb.sqlite"
        require(migrate(db, **options) == "imported", "unexpected existing layer")
        with closing(sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)) as c:
            c.row_factory = sqlite3.Row
            files = validate(c, data)
            stamp = c.execute(f"select imported_at_utc from {MAN}").fetchone()[0]
        for name, buf in files.items():
            with (stage / name).open("xb") as f:
                f.write(buf)
        meta = stage / "manifest.json"
        m = json.loads(meta.read_bytes())
        require((m["release"], m["schema_stage"]) == (VERSION, 40), "parent metadata")
        m.update(
            release=RELEASE,
            schema_stage=41,
            parent_release=VERSION,
            parent_database_sha256=BASE_HASH,
            parent_checksums_sha256=PINS[VERSION][0],
            builder_sha256=sha(__file__),
            curation_schema_sha256=SCHEMA_HASH,
            curation_packet="041.7",
            curation_schema_version="041.8",
            curation_inputs_sha256=SUM,
            data_sha256sums_digest=DIGEST,
            curation_counts=dict(zip((*TABLES, MAN), (*META[5:], 1), strict=True)),
            imported_at_utc=stamp,
            reviewer_status="proposed",
            decision_applied_to_040=0,
            applied_structural_decisions=0,
        )
        meta.write_text(
            json.dumps(m, sort_keys=True, indent=2) + "\n", encoding="utf-8"
        )
        notes = stage / "README.md"
        notes.write_bytes(
            (HERE / "README.md").read_bytes()
            + b"\n## Inherited release notes\n\n"
            + notes.read_bytes()
        )
        checks = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(stage.iterdir()))
        (stage / "SHA256SUMS").write_bytes(checks.encode())
        require(verify_inputs(**options) == data, "source changed")
        require(not out.exists(), "output appeared during build")
        stage.rename(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base",
        type=Path,
        default=DB.parent,
        help="040 release directory alongside 039",
    )
    parser.add_argument("--packets", type=Path, default=PACKETS)
    parser.add_argument(
        "--review", type=Path, help="041.7 directory with both checksum files"
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path, help="new release directory")
    mode.add_argument(
        "--target", type=Path, help="private SQLite copy for import or verification"
    )
    parser.add_argument(
        "--export", type=Path, help="fresh export directory for --target"
    )
    parser.add_argument("--export-only", action="store_true")
    args = parser.parse_args()
    review = args.review or args.packets / "amylodb-041-07"
    if args.out:
        if args.export_only or args.export:
            parser.error("--out already includes the export")
        build(args.base, review, args.out, packets=args.packets)
        print(RELEASE)
        return
    opts = dict(base=args.base, packet=review, packets=args.packets)
    if args.export_only and not args.export:
        parser.error("use --export DIR")
    if args.export:
        safe_target(args.export, **opts)
    if not args.export_only:
        print(migrate(args.target, **opts))
    if args.export:
        export(args.target, args.export, **opts)
        print("export verified")


if __name__ == "__main__":
    main()
