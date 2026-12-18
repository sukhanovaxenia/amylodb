"""Integration tests; all writes use isolated temporary files."""

from collections import Counter
from contextlib import closing
from pathlib import Path
import tempfile
import sqlite3
import shutil
import unittest
from unittest.mock import patch
import importlib.util
import json

SPEC = importlib.util.spec_from_file_location(
    "release041",
    Path(__file__).resolve().parents[1] / "scripts/stage041/build_release.py",
)
api = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(api)


def test_schema_contract():
    assert Counter(row[0] for row in api.expected_schema()) == {
        "table": 4,
        "index": 7,
        "trigger": 2,
    }


D, E, F = api.TABLES
Conflict = api.VersionPayloadConflictError


def read_only(f):
    return closing(sqlite3.connect(f.as_uri() + "?mode=ro&immutable=1", uri=True))


def snapshot(c, table):
    sql = 'select * from "' + table.replace('"', '""') + '"'
    return Counter(api.digest(repr(tuple(r)).encode()) for r in c.execute(sql))


@unittest.skipUnless(
    api.DB.exists() and api.PACKET.exists(), "Needs local releases and 041 packets"
)
class Rehearsal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.master = cls.root / "populated.db"
        if api.migrate(cls.master) != "imported":
            raise RuntimeError("initial import")

    def setUp(self):
        self.target = self.root / "scratch.db"
        shutil.copyfile(self.master, self.target)

    @classmethod
    def tearDownClass(cls):
        api.verify_inputs()

    def unchanged_error(self, error, **kwargs):
        h = api.sha(self.target)
        with self.assertRaises(error):
            api.migrate(self.target, **kwargs)
        self.assertEqual(api.sha(self.target), h)

    def test_existing_objects(self):
        with read_only(api.DB) as before, read_only(self.target) as after:
            sql = "select type,name,tbl_name,rootpage,sql from sqlite_master where tbl_name not glob 'structural_curation_*' order by type,name"
            old = before.execute(sql).fetchall()
            self.assertEqual(old, after.execute(sql).fetchall())
            counts = Counter()
            for kind, name, *_ in old:
                if kind in ("table", "view"):
                    if name == "release_version":
                        self.assertEqual(
                            before.execute("select * from release_version").fetchall(),
                            [(api.VERSION, 40)],
                        )
                        self.assertEqual(
                            after.execute("select * from release_version").fetchall(),
                            [(api.RELEASE, 41)],
                        )
                        counts[kind] += 1
                        continue
                    self.assertEqual(
                        snapshot(before, name), snapshot(after, name), name
                    )
                    counts[kind] += 1
            self.assertEqual(counts, {"table": 62, "view": 21})
            self.assertEqual(
                [
                    r[-1]
                    for r in after.execute("pragma table_list")
                    if r[1] in (*api.TABLES, api.MAN)
                ],
                [1] * 4,
            )

    def test_noop_export(self):
        h = api.sha(self.target)
        self.assertEqual(api.migrate(self.target), "idempotent_noop")
        for n in ("a", "b"):
            target = self.root / n
            api.export(self.target, target)
            self.assertEqual(len(list(target.iterdir())), 7)
            for path in target.iterdir():
                self.assertEqual(
                    path.read_bytes(), (api.PACKET / path.name).read_bytes()
                )
        self.assertEqual(api.sha(self.target), h)

    def test_one_byte(self):
        tmp = self.root / "packet"
        shutil.copytree(api.PACKET, tmp)
        for t in api.TABLES:
            path = tmp / (t + ".tsv")
            original = path.read_bytes()
            raw = bytearray(original)
            raw[-3] ^= 1
            path.write_bytes(raw)
            self.unchanged_error(Conflict, packet=tmp)
            path.write_bytes(original)

    def test_manifest_conflicts(self):
        for col, val in [
            ("schema_version", "041.9"),
            ("base_release_sha256", "0" * 64),
            ("data_sha256sums_digest", "1" * 64),
            ("schema_sha256", "2" * 64),
        ]:
            shutil.copyfile(self.master, self.target)
            with closing(sqlite3.connect(self.target)) as c:
                c.execute("pragma ignore_check_constraints=on")
                c.execute(f"update {api.MAN} set {col}=?", (val,))
                c.commit()
            self.unchanged_error(Conflict)

    def test_content_drift(self):
        for table, column in [
            (D, "raw_atlas_region"),
            (E, "source_file"),
            (F, "details_json"),
        ]:
            shutil.copyfile(self.master, self.target)
            with closing(sqlite3.connect(self.target)) as c:
                v = (
                    "json_set(details_json,'$.drift',1)"
                    if table == F
                    else "'changed.tsv'"
                )
                c.execute(f"update {table} set {column}={v} where source_ordinal=1")
                c.commit()
            self.unchanged_error(Conflict)

    def test_foreign_keys(self):
        with closing(sqlite3.connect(self.target)) as c:
            c.execute("pragma foreign_keys=on")
            for table in (E, F):
                with self.assertRaisesRegex(sqlite3.IntegrityError, "FOREIGN KEY"):
                    c.execute(
                        f"update {table} set decision_id=(select d.decision_id from {D} d where d.audit_structure_id<>{table}.audit_structure_id limit 1) where source_ordinal=1"
                    )
                c.rollback()
            # Remove dependent rows on the disposable test copy so only the parent pair can fail.
            for table in (E, F):
                c.execute(
                    f"delete from {table} where decision_id=(select decision_id from {D} where source_ordinal=1)"
                )
            with self.assertRaisesRegex(sqlite3.IntegrityError, "FOREIGN KEY"):
                c.execute(
                    f"update {D} set audit_structure_id='040:PDB:7L7H' where source_ordinal=1"
                )
            c.rollback()

    def test_partial_schema(self):
        with closing(sqlite3.connect(self.target)) as c:
            c.execute("drop index idx_scd_pdb")
        self.unchanged_error(Conflict)

    def test_source_guards(self):
        data = api.verify_inputs()
        for table in api.TABLES:
            file = table + ".tsv"
            altered = data.copy()
            rows = data[file].splitlines(keepends=True)
            index = rows[0].decode().strip().split("\t")
            for field in set(index) & api.GUARDS.keys():
                parts = rows[1].decode().rstrip("\n").split("\t")
                parts[index.index(field)] = "true"
                altered[file] = (
                    rows[0] + ("\t".join(parts) + "\n").encode() + b"".join(rows[2:])
                )
                with self.assertRaises(Conflict):
                    api.prepare(altered)

    def test_guards(self):
        with closing(sqlite3.connect(self.target)) as c:
            for t in api.TABLES:
                for k, v in api.GUARDS.items():
                    if k == "blocks_041_7_consolidation" and t != F:
                        continue
                    with self.assertRaisesRegex(sqlite3.IntegrityError, "CHECK"):
                        c.execute(
                            f"update {t} set {k}=? where source_ordinal=1",
                            ("approved" if v == "proposed" else 1,),
                        )
                    c.rollback()

    def test_json_and_enums(self):
        with closing(sqlite3.connect(self.target)) as c:
            for t, k, values in [
                (
                    D,
                    "resolved_segments_json",
                    ["{}", "[0]", "[]", '["9-2"]', '["0-2"]', '["1-1x"]', "oops"],
                ),
                (E, "verified_value_json", ["{}", "[]"]),
                (F, "details_json", ["{}", "[]"]),
                (D, "decision_category", ["bad"]),
                (E, "evidence_type", ["bad"]),
                (F, "followup_type", ["bad"]),
                (F, "followup_status", ["closed"]),
            ]:
                for v in values:
                    with self.assertRaises(sqlite3.IntegrityError):
                        c.execute(f"update {t} set {k}=? where source_ordinal=1", (v,))
                    c.rollback()

    def test_rollback_last_row(self):
        shutil.copyfile(api.DB, self.target)
        real = api.insert

        def damaged(c, t, rows):
            if t == F:
                real(c, t, rows[:-1])
                self.assertEqual(
                    c.execute(f"select count(*) from {F}").fetchone()[0], 82
                )
                return real(c, t, [{**rows[-1], "followup_status": "bad"}])
            real(c, t, rows)

        with patch.object(api, "insert", damaged):
            self.unchanged_error(sqlite3.IntegrityError)
        with read_only(self.target) as c:
            self.assertEqual(api.schema(c), [])
        self.assertEqual(api.sha(self.target), api.BASE_HASH)

    def test_recheck_before_commit(self):
        shutil.copyfile(api.DB, self.target)
        with patch.object(
            api, "verify_inputs", side_effect=[api.verify_inputs(), Conflict("changed")]
        ):
            self.unchanged_error(Conflict)

    def test_locked(self):
        with closing(sqlite3.connect(self.target)) as c:
            c.execute("begin immediate")
            self.unchanged_error(sqlite3.OperationalError)
            c.rollback()

    def test_backup_restore(self):
        backup = self.root / "pre.bak"
        shutil.copyfile(api.DB, backup)
        shutil.copyfile(backup, self.target)
        self.assertEqual(api.migrate(self.target), "imported")
        self.assertNotEqual(api.sha(self.target), api.BASE_HASH)
        shutil.copyfile(backup, self.target)
        self.assertEqual(api.sha(self.target), api.BASE_HASH)

    def test_protected_paths(self):
        for version in api.PINS:
            with self.assertRaises(Conflict):
                api.safe_target(api.BASE / f"amylodb-{version}" / "amylodb.sqlite")
        with self.assertRaises(Conflict):
            api.safe_target(api.PACKET / "test.db")

    def test_release(self):
        out = self.root / "release"
        api.build(api.DB.parent, api.PACKET, out)
        m = json.loads((out / "manifest.json").read_bytes())
        self.assertEqual(
            (m["release"], m["schema_stage"], m["applied_structural_decisions"]),
            (api.RELEASE, 41, 0),
        )
        self.assertEqual(api.migrate(out / "amylodb.sqlite"), "idempotent_noop")
        for filename in ("SHA256SUMS", "DATA_SHA256SUMS"):
            for line in (out / filename).read_text().splitlines():
                h, name = line.split("  ", 1)
                self.assertEqual(api.sha(out / name), h)
        with self.assertRaises(Conflict):
            api.build(api.DB.parent, api.PACKET, out)

    def test_aliases(self):
        alias = self.root / "alias"
        alias.symlink_to(api.DB.parent, target_is_directory=True)
        for path in [alias / "new.db", api.PACKETS / "amylodb-041-01" / "new.db"]:
            with self.assertRaises(Conflict):
                api.safe_target(path)
