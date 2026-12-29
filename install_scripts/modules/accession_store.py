#!/usr/bin/env python3

import csv
import hashlib
import json
import os
import sqlite3
import stat
import time
from contextlib import closing

PROTEIN_DB = "protein_accessions.db"
NUCLEOTIDE_DB = "nucleotide_accessions.db"
BUILD_DIR_NAME = ".accessions_build"

TABLES = {
    "protein": "protein_accessions",
    "nuc": "nucleotide_accessions",
}

STAGE_TABLES = {
    "protein": "protein_accessions_stage",
    "nuc": "nucleotide_accessions_stage",
}

COLUMNS = {
    "protein": ("dbs", "acc", "description", "acc_in_file", "taxid", "file"),
    "nuc": ("dbs", "acc", "acc_in_file", "taxid", "file"),
}

TABLE_SQL = {
    "protein": """
        CREATE TABLE IF NOT EXISTS protein_accessions (
            dbs TEXT,
            acc TEXT,
            description TEXT,
            acc_in_file TEXT,
            taxid INTEGER,
            file TEXT,
            PRIMARY KEY (dbs, acc)
        )
    """,
    "nuc": """
        CREATE TABLE IF NOT EXISTS nucleotide_accessions (
            dbs TEXT,
            acc TEXT,
            acc_in_file TEXT,
            taxid INTEGER,
            file TEXT,
            PRIMARY KEY (dbs, acc)
        )
    """,
}

STAGE_TABLE_SQL = {
    "protein": """
        CREATE TABLE IF NOT EXISTS protein_accessions_stage (
            dbs TEXT,
            acc TEXT,
            description TEXT,
            acc_in_file TEXT,
            taxid INTEGER,
            file TEXT
        )
    """,
    "nuc": """
        CREATE TABLE IF NOT EXISTS nucleotide_accessions_stage (
            dbs TEXT,
            acc TEXT,
            acc_in_file TEXT,
            taxid INTEGER,
            file TEXT
        )
    """,
}

INDEX_SQL = {
    "protein": (
        "CREATE INDEX IF NOT EXISTS idx_protein_acc ON protein_accessions(acc)",
        "CREATE INDEX IF NOT EXISTS idx_protein_dbs ON protein_accessions(dbs)",
        "CREATE INDEX IF NOT EXISTS idx_protein_desc ON protein_accessions(description)",
    ),
    "nuc": (
        "CREATE INDEX IF NOT EXISTS idx_nuc_acc ON nucleotide_accessions(acc)",
        "CREATE INDEX IF NOT EXISTS idx_nuc_dbs ON nucleotide_accessions(dbs)",
    ),
}

METADATA_SQL = """
    CREATE TABLE IF NOT EXISTS accession_metadata (
        db_key TEXT PRIMARY KEY,
        seq_type TEXT NOT NULL,
        fingerprint TEXT,
        version TEXT,
        source_url TEXT,
        state TEXT NOT NULL,
        row_count INTEGER DEFAULT 0,
        taxid_count INTEGER DEFAULT 0,
        created_at TEXT,
        updated_at TEXT
    )
"""

SOURCE_SQL = """
    CREATE TABLE IF NOT EXISTS accession_source_file (
        db_key TEXT,
        path TEXT,
        size INTEGER,
        mtime_ns INTEGER,
        PRIMARY KEY (db_key, path)
    )
"""

BATCH_SIZE = 100000


def _now():
    from datetime import datetime

    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


class AccessionStore:
    def __init__(self, metadir, batch_size=BATCH_SIZE, home=None):
        self.metadir = metadir
        self.batch_size = batch_size
        self.home = os.path.abspath(home or os.path.dirname(os.path.abspath(metadir)))
        self.db_paths = {
            "protein": os.path.join(metadir, PROTEIN_DB),
            "nuc": os.path.join(metadir, NUCLEOTIDE_DB),
        }
        self.build_dir = os.path.join(metadir, BUILD_DIR_NAME)
        self._active_builds = {}
        self._schema_ready = set()
        self.stage_sql = STAGE_TABLE_SQL

    def live_path(self, seq_type):
        return self.db_paths[seq_type]

    def _build_path(self, seq_type):
        return os.path.join(self.build_dir, os.path.basename(self.db_paths[seq_type]))

    def _build_state_path(self, seq_type):
        return f"{self._build_path(seq_type)}.state.json"

    def build_exists(self, seq_type):
        return os.path.isfile(self._build_path(seq_type))

    def path(self, seq_type):
        return self._active_builds.get(seq_type, self.db_paths[seq_type])

    def stage_table(self, seq_type):
        return STAGE_TABLES[seq_type]

    def table(self, seq_type):
        return TABLES[seq_type]

    @staticmethod
    def _remove_db_files(path):
        for suffix in ("", "-wal", "-shm", "-journal"):
            candidate = path + suffix
            if os.path.exists(candidate):
                try:
                    os.remove(candidate)
                except OSError:
                    pass

    @staticmethod
    def _stat_signature(path):
        try:
            info = os.stat(path)
            return {
                "exists": True,
                "size": info.st_size,
                "mtime_ns": info.st_mtime_ns,
                "ino": info.st_ino,
            }
        except OSError:
            return {"exists": False}

    @staticmethod
    def _is_locked_error(exc):
        message = str(exc).lower()
        return "locked" in message or "busy" in message

    def _run_with_retry(self, action, description, attempts=5):
        delay = 1.0
        for attempt in range(attempts):
            try:
                return action()
            except sqlite3.OperationalError as exc:
                if not self._is_locked_error(exc) or attempt == attempts - 1:
                    raise
                import logging

                logging.warning(
                    "%s locked (attempt %d/%d): %s; retrying in %.1fs",
                    description,
                    attempt + 1,
                    attempts,
                    exc,
                    delay,
                )
                time.sleep(delay)
                delay = min(delay * 2, 16.0)

    def _enable_wal(self, conn, description):
        try:
            mode = conn.execute("PRAGMA journal_mode=WAL").fetchone()
            if mode:
                return (mode[0] or "").lower()
        except sqlite3.OperationalError as exc:
            if not self._is_locked_error(exc):
                raise
            import logging

            logging.warning(f"Could not enable WAL for {description}: {exc}")
        return ""

    def _copy_live_to_build(self, seq_type, live_path, build_path):
        os.makedirs(self.build_dir, exist_ok=True)
        self._remove_db_files(build_path)

        def _backup():
            try:
                src = sqlite3.connect(
                    f"file:{live_path}?mode=ro", uri=True, timeout=30
                )
                src.execute("PRAGMA busy_timeout=30000")
            except sqlite3.OperationalError:
                src = sqlite3.connect(live_path, timeout=30)
                src.execute("PRAGMA busy_timeout=30000")
            try:
                dst = sqlite3.connect(build_path, timeout=30, isolation_level=None)
                try:
                    src.backup(dst)
                finally:
                    dst.close()
            finally:
                src.close()

        self._run_with_retry(_backup, f"backup of {live_path} to build db")
        if not os.path.isfile(build_path):
            # backup of an empty db may not create a file unless it had pages
            conn = sqlite3.connect(build_path, timeout=30, isolation_level=None)
            conn.close()

    def start_build(self, seq_type, force_reset=False):
        """
        intent: Activate a private working copy of the accession database for metadata writes.
        constraints: resumes an existing build only when the live database signature still matches; copies live data via SQLite backup otherwise.
        side-effects: creates .accessions_build files and records a state marker; does not touch the live database.
        """
        os.makedirs(self.build_dir, exist_ok=True)
        build_path = self._build_path(seq_type)
        state_path = self._build_state_path(seq_type)
        live_path = self.db_paths[seq_type]
        live_sig = self._stat_signature(live_path)

        can_resume = False
        if not force_reset and os.path.isfile(build_path) and os.path.isfile(state_path):
            try:
                with open(state_path) as handle:
                    state = json.load(handle)
                can_resume = state.get("live_signature") == live_sig
            except (OSError, ValueError):
                can_resume = False

        if not can_resume:
            self._remove_db_files(build_path)
            if live_sig.get("exists"):
                self._copy_live_to_build(seq_type, live_path, build_path)
            else:
                conn = sqlite3.connect(build_path, timeout=30, isolation_level=None)
                conn.close()
            tmp_state = f"{state_path}.tmp"
            os.makedirs(self.build_dir, exist_ok=True)
            with open(tmp_state, "w") as handle:
                json.dump(
                    {
                        "seq_type": seq_type,
                        "live_path": live_path,
                        "live_signature": live_sig,
                        "created_at": _now(),
                    },
                    handle,
                )
            os.replace(tmp_state, state_path)

        self._active_builds[seq_type] = build_path
        self._schema_ready = {
            key for key in self._schema_ready if key[0] != seq_type
        }
        return build_path

    def _to_single_file(self, path):
        if not os.path.isfile(path):
            return

        def _convert():
            conn = sqlite3.connect(path, timeout=30, isolation_level=None)
            try:
                conn.execute("PRAGMA busy_timeout=30000")
                mode = conn.execute("PRAGMA journal_mode").fetchone()
                current = (mode[0] if mode else "").lower()
                if current == "wal":
                    try:
                        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)").fetchone()
                    except sqlite3.OperationalError:
                        pass
                    conn.execute("PRAGMA journal_mode=DELETE").fetchone()
            finally:
                conn.close()

        self._run_with_retry(_convert, f"journal normalization for {path}")
        for suffix in ("-wal", "-shm"):
            candidate = path + suffix
            if os.path.exists(candidate):
                try:
                    os.remove(candidate)
                except OSError:
                    pass

    def publish_build(self, seq_type):
        """
        intent: Atomically replace the live accession database with the finished build copy.
        constraints: caller must have closed all build connections/threads; old live WAL state is normalized before replacement so stale sidecars cannot attach to the new file.
        side-effects: atomically replaces the live database, removes build state, and preserves the previous file permissions when available.
        """
        build_path = self._active_builds.get(seq_type)
        if not build_path or not os.path.isfile(build_path):
            return False
        live_path = self.db_paths[seq_type]
        state_path = self._build_state_path(seq_type)
        old_mode = None
        if os.path.isfile(live_path):
            try:
                old_mode = stat.S_IMODE(os.stat(live_path).st_mode)
            except OSError:
                old_mode = None
            self._to_single_file(live_path)
        self._to_single_file(build_path)
        for suffix in ("-wal", "-shm", "-journal"):
            candidate = live_path + suffix
            if os.path.exists(candidate):
                try:
                    os.remove(candidate)
                except OSError:
                    pass
        os.replace(build_path, live_path)
        if old_mode is not None:
            try:
                os.chmod(live_path, old_mode)
            except OSError:
                pass
        for suffix in ("", "-wal", "-shm", "-journal"):
            candidate = build_path + suffix
            if os.path.exists(candidate):
                try:
                    os.remove(candidate)
                except OSError:
                    pass
        if os.path.exists(state_path):
            os.remove(state_path)
        self._active_builds.pop(seq_type, None)
        self._schema_ready = {
            key for key in self._schema_ready if key[0] != seq_type
        }
        return True

    def connect(self, seq_type):
        conn = sqlite3.connect(self.path(seq_type), timeout=60, isolation_level=None)
        conn.execute("PRAGMA busy_timeout=60000")
        conn.execute("PRAGMA synchronous=NORMAL")
        return conn

    def _ensure_stage_table(self, conn, seq_type):
        """
        intent: Ensure a staging table exists without destructive schema migration.
        constraints: existing legacy staging tables are retained as-is; new databases receive append-only staging tables without primary keys.
        side-effects: creates the staging table when absent.
        """
        conn.execute(STAGE_TABLE_SQL[seq_type])

    def ensure_schema(self):
        os.makedirs(self.metadir, exist_ok=True)
        for seq_type in TABLES:
            db_path = self.path(seq_type)
            key = (seq_type, db_path)
            if key in self._schema_ready and os.path.exists(db_path):
                continue
            with closing(self.connect(seq_type)) as conn:
                self._enable_wal(conn, db_path)
                conn.execute(TABLE_SQL[seq_type])
                self._ensure_stage_table(conn, seq_type)
                for statement in INDEX_SQL[seq_type]:
                    conn.execute(statement)
                conn.execute(METADATA_SQL)
                conn.execute(SOURCE_SQL)
                conn.commit()
            self._schema_ready.add(key)

    def fingerprint(self, files, version=None):
        entries = []
        for path in files or []:
            absolute = os.path.abspath(path)
            try:
                relative = os.path.relpath(absolute, self.home)
            except ValueError:
                relative = absolute
            try:
                size = os.stat(absolute).st_size
            except OSError:
                size = None
            entries.append([relative, size])
        entries.sort(key=lambda entry: entry[0])
        payload = json.dumps({"files": entries, "version": version or ""}, sort_keys=True)
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:20]

    def begin_immediate(self, conn):
        """Start an immediate write transaction on conn, retrying transient locks."""
        self._run_with_retry(
            lambda: conn.execute("BEGIN IMMEDIATE"), "BEGIN IMMEDIATE"
        )

    def register_legacy(self, versions=None):
        versions = versions or {}
        self.ensure_schema()
        for seq_type, table in TABLES.items():
            with closing(self.connect(seq_type)) as conn:
                try:
                    self.begin_immediate(conn)
                    db_keys = [row[0] for row in conn.execute(f"SELECT DISTINCT dbs FROM {table}")]
                    for db_key in db_keys:
                        exists = conn.execute(
                            "SELECT 1 FROM accession_metadata WHERE db_key = ?", (db_key,)
                        ).fetchone()
                        if exists:
                            continue
                        files = [
                            row[0]
                            for row in conn.execute(
                                f"SELECT DISTINCT file FROM {table} WHERE dbs = ? AND file IS NOT NULL",
                                (db_key,),
                            )
                        ]
                        counts = conn.execute(
                            f"SELECT COUNT(*), SUM(CASE WHEN taxid IS NOT NULL THEN 1 ELSE 0 END) FROM {table} WHERE dbs = ?",
                            (db_key,),
                        ).fetchone()
                        version = versions.get(db_key, {}).get("version")
                        source_url = versions.get(db_key, {}).get("source_url")
                        conn.execute(
                            """
                            INSERT INTO accession_metadata
                                (db_key, seq_type, fingerprint, version, source_url, state,
                                 row_count, taxid_count, created_at, updated_at)
                            VALUES (?, ?, ?, ?, ?, 'imported', ?, ?, ?, ?)
                            """,
                            (
                                db_key,
                                seq_type,
                                self.fingerprint(files, version),
                                version,
                                source_url,
                                counts[0] or 0,
                                counts[1] or 0,
                                _now(),
                                _now(),
                            ),
                        )
                    conn.commit()
                except Exception:
                    conn.rollback()
                    raise

    def metadata(self):
        self.ensure_schema()
        rows = []
        for seq_type in TABLES:
            if not os.path.exists(self.path(seq_type)):
                continue
            with closing(self.connect(seq_type)) as conn:
                for row in conn.execute(
                    """
                    SELECT db_key, seq_type, fingerprint, version, source_url, state,
                           row_count, taxid_count, updated_at
                    FROM accession_metadata ORDER BY db_key
                    """
                ):
                    rows.append(dict(zip(
                        ("db_key", "seq_type", "fingerprint", "version", "source_url",
                         "state", "row_count", "taxid_count", "updated_at"),
                        row,
                    )))
        return rows

    def needs_rebuild(self, seq_type, db_key, files, version=None, force=False):
        if force:
            return True
        fingerprint = self.fingerprint(files, version)
        if not os.path.exists(self.path(seq_type)):
            return True
        with closing(self.connect(seq_type)) as conn:
            row = conn.execute(
                "SELECT state, fingerprint FROM accession_metadata WHERE db_key = ?",
                (db_key,),
            ).fetchone()
        if row is None:
            return True
        return row[0] != "complete" or row[1] != fingerprint

    def needs_parse(self, seq_type, db_key, files, version=None, force=False):
        """
        intent: Report whether a database needs a fresh FASTA parse/staging pass.
        constraints: returns False when state is parsed or complete and the source fingerprint matches; force always returns True.
        side-effects: reads the accession metadata database.
        """
        if force:
            return True
        fingerprint = self.fingerprint(files, version)
        if not os.path.exists(self.path(seq_type)):
            return True
        with closing(self.connect(seq_type)) as conn:
            row = conn.execute(
                "SELECT state, fingerprint FROM accession_metadata WHERE db_key = ?",
                (db_key,),
            ).fetchone()
        if row is None:
            return True
        return row[0] not in ("parsed", "complete") or row[1] != fingerprint

    def metadata_state(self, seq_type, db_key):
        """
        intent: Return the persisted metadata state for a database key.
        constraints: returns None when the database or metadata row does not exist.
        side-effects: reads the accession metadata database.
        """
        if not os.path.exists(self.path(seq_type)):
            return None
        with closing(self.connect(seq_type)) as conn:
            row = conn.execute(
                "SELECT state FROM accession_metadata WHERE db_key = ?",
                (db_key,),
            ).fetchone()
        return row[0] if row else None

    def mark_parsed(self, seq_type, db_key):
        """
        intent: Mark a database as parsed after its staging rows are committed.
        constraints: assumes begin_db has created the metadata row and staging continues to hold rows for db_key.
        side-effects: updates accession_metadata state and counts for db_key.
        """
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            try:
                self.begin_immediate(conn)
                counts = conn.execute(
                    f"SELECT COUNT(*), SUM(CASE WHEN taxid IS NOT NULL THEN 1 ELSE 0 END) "
                    f"FROM {stage} WHERE dbs = ?",
                    (db_key,),
                ).fetchone()
                conn.execute(
                    """
                    UPDATE accession_metadata
                    SET state = 'parsed', row_count = ?, taxid_count = ?, updated_at = ?
                    WHERE db_key = ?
                    """,
                    (counts[0] or 0, counts[1] or 0, _now(), db_key),
                )
                conn.commit()
            except Exception:
                conn.rollback()
                raise

    def begin_db(self, seq_type, db_key, files, version=None, source_url=None):
        self.ensure_schema()
        fingerprint = self.fingerprint(files, version)
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            try:
                self.begin_immediate(conn)
                conn.execute(self.stage_sql[seq_type])
                conn.execute(f"DELETE FROM {stage} WHERE dbs = ?", (db_key,))
                conn.execute("DELETE FROM accession_source_file WHERE db_key = ?", (db_key,))
                conn.executemany(
                    "INSERT INTO accession_source_file (db_key, path, size, mtime_ns) VALUES (?, ?, ?, ?)",
                    [
                        (db_key, str(path), *self._file_stats(path))
                        for path in files or []
                    ],
                )
                conn.execute("DELETE FROM accession_metadata WHERE db_key = ?", (db_key,))
                conn.execute(
                    """
                    INSERT INTO accession_metadata
                        (db_key, seq_type, fingerprint, version, source_url, state,
                         row_count, taxid_count, created_at, updated_at)
                    VALUES (?, ?, ?, ?, ?, 'staging', 0, 0, ?, ?)
                    """,
                    (db_key, seq_type, fingerprint, version, source_url, _now(), _now()),
                )
                conn.commit()
            except Exception:
                conn.rollback()
                raise
        return fingerprint

    def insert_batch(self, seq_type, records, conn=None):
        """
        intent: Insert records into the staging table for a sequence type.
        constraints: records may be any iterable; when conn is supplied the caller owns commit/rollback and connection lifecycle; when conn is None this method commits and closes its own connection.
        side-effects: writes staging rows; when owning the connection, commits and closes the connection.
        """
        if not isinstance(records, list):
            records = list(records)
        if not records:
            return
        stage = STAGE_TABLES[seq_type]
        columns = ", ".join(COLUMNS[seq_type])
        placeholders = ", ".join("?" for _ in COLUMNS[seq_type])
        owns_conn = conn is None
        if owns_conn:
            conn = self.connect(seq_type)
        try:
            if not conn.in_transaction:
                self.begin_immediate(conn)
            for start in range(0, len(records), self.batch_size):
                conn.executemany(
                    f"INSERT OR IGNORE INTO {stage} ({columns}) VALUES ({placeholders})",
                    records[start:start + self.batch_size],
                )
            if owns_conn:
                conn.commit()
        except Exception:
            if owns_conn:
                conn.rollback()
            raise
        finally:
            if owns_conn:
                conn.close()

    def stage_accessions(self, seq_type, db_key):
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            return {
                row[0]
                for row in conn.execute(
                    f"SELECT acc FROM {stage} WHERE dbs = ?", (db_key,)
                )
            }

    def stage_keys(self, seq_type):
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            return [row[0] for row in conn.execute(f"SELECT DISTINCT dbs FROM {stage}")]

    def update_taxids(self, seq_type, matches):
        matches = list(matches)
        if not matches:
            return
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            try:
                self.begin_immediate(conn)
                conn.executemany(
                    f"UPDATE {stage} SET taxid = ? WHERE dbs = ? AND acc = ?",
                    [(taxid, db_key, acc) for db_key, acc, taxid in matches],
                )
                conn.commit()
            except Exception:
                conn.rollback()
                raise

    def complete_db(self, seq_type, db_key):
        """
        intent: Move staged rows for a database into the final accession table and mark metadata complete.
        constraints: duplicates staged accessions are ignored during final insertion; final table schema and indexes remain authoritative.
        side-effects: replaces final rows for db_key, removes its staging rows, and updates accession_metadata state/counts.
        """
        table = TABLES[seq_type]
        stage = STAGE_TABLES[seq_type]
        columns = ", ".join(COLUMNS[seq_type])
        with closing(self.connect(seq_type)) as conn:
            try:
                self.begin_immediate(conn)
                conn.execute(f"DELETE FROM {table} WHERE dbs = ?", (db_key,))
                conn.execute(
                    f"INSERT OR IGNORE INTO {table} ({columns}) "
                    f"SELECT {columns} FROM {stage} WHERE dbs = ? ORDER BY rowid",
                    (db_key,),
                )
                counts = conn.execute(
                    f"SELECT COUNT(*), SUM(CASE WHEN taxid IS NOT NULL THEN 1 ELSE 0 END) "
                    f"FROM {table} WHERE dbs = ?",
                    (db_key,),
                ).fetchone()
                conn.execute(f"DELETE FROM {stage} WHERE dbs = ?", (db_key,))
                conn.execute(
                    """
                    UPDATE accession_metadata
                    SET state = 'complete', row_count = ?, taxid_count = ?, updated_at = ?
                    WHERE db_key = ?
                    """,
                    (counts[0] or 0, counts[1] or 0, _now(), db_key),
                )
                conn.commit()
            except Exception:
                conn.rollback()
                raise

    def abort_db(self, seq_type):
        stage = STAGE_TABLES[seq_type]
        with closing(self.connect(seq_type)) as conn:
            try:
                self.begin_immediate(conn)
                conn.execute(f"DROP TABLE IF EXISTS {stage}")
                conn.commit()
            except Exception:
                conn.rollback()
                raise

    def create_scratch(self, path):
        directory = os.path.dirname(os.path.abspath(path))
        os.makedirs(directory, exist_ok=True)
        conn = sqlite3.connect(path, timeout=30)
        conn.execute("DROP TABLE IF EXISTS matches")
        conn.execute("CREATE TABLE matches (dbs TEXT, acc TEXT, taxid INTEGER)")
        return conn

    def scratch_has_matches(self, path):
        if not os.path.exists(path):
            return False
        try:
            with closing(sqlite3.connect(path)) as conn:
                has_table = conn.execute(
                    "SELECT 1 FROM sqlite_master WHERE type='table' AND name='matches'"
                ).fetchone()
                if not has_table:
                    return False
                return conn.execute("SELECT COUNT(*) FROM matches").fetchone()[0] > 0
        except sqlite3.DatabaseError:
            return False

    def read_scratch_matches(self, path, db_key):
        with closing(sqlite3.connect(path)) as conn:
            return conn.execute(
                "SELECT acc, taxid FROM matches WHERE dbs = ?", (db_key,)
            ).fetchall()

    def remove_scratch(self, path):
        if os.path.exists(path):
            os.remove(path)

    def export_tsv(self, seq_type, outfile, force=False):
        """
        intent: Export accession-to-taxid rows as a tab-separated file.
        constraints: returns False when force is False and outfile exists, or when the sequence-type database does not exist; preserves existing column order and writes empty strings for NULL values.
        side-effects: streams query rows to a temporary file beside outfile and atomically replaces outfile on success; removes the temporary file on failure.
        """
        if not force and os.path.exists(outfile):
            return False
        if not os.path.exists(self.path(seq_type)):
            return False
        table = TABLES[seq_type]
        if seq_type == "protein":
            header = ("acc", "taxid")
            query = f"SELECT acc, taxid FROM {table} WHERE taxid IS NOT NULL"
        else:
            header = ("acc", "taxid", "file", "acc_in_file")
            query = f"SELECT acc, taxid, file, acc_in_file FROM {table}"
        os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
        tmp_outfile = f"{outfile}.tmp"
        try:
            with closing(self.connect(seq_type)) as conn:
                with open(tmp_outfile, "w", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                    writer.writerow(header)
                    for row in conn.execute(query):
                        writer.writerow([
                            "" if value is None else str(value) for value in row
                        ])
            os.replace(tmp_outfile, outfile)
        except Exception:
            if os.path.exists(tmp_outfile):
                os.remove(tmp_outfile)
            raise
        return True

    def counts(self):
        result = {
            "protein_total": 0,
            "protein_with_taxid": 0,
            "protein_size_mb": 0.0,
            "nuc_total": 0,
            "nuc_with_taxid": 0,
            "nuc_size_mb": 0.0,
            "metadata": self.metadata(),
        }
        for seq_type in TABLES:
            if not os.path.exists(self.path(seq_type)):
                continue
            with closing(self.connect(seq_type)) as conn:
                counts = conn.execute(
                    f"SELECT COUNT(*), SUM(CASE WHEN taxid IS NOT NULL THEN 1 ELSE 0 END) FROM {TABLES[seq_type]}"
                ).fetchone()
            result[f"{seq_type}_total"] = counts[0] or 0
            result[f"{seq_type}_with_taxid"] = counts[1] or 0
            result[f"{seq_type}_size_mb"] = os.path.getsize(self.path(seq_type)) / (1024 * 1024)
        return result

    def list_dbs(self, db_type="all"):
        results = []
        for seq_type, table in TABLES.items():
            if db_type not in ("all", seq_type):
                continue
            if not os.path.exists(self.path(seq_type)):
                continue
            with closing(self.connect(seq_type)) as conn:
                rows = conn.execute(
                    f"""
                    SELECT dbs, COUNT(*) AS total,
                           SUM(CASE WHEN taxid IS NOT NULL THEN 1 ELSE 0 END) AS with_taxid
                    FROM {table} GROUP BY dbs ORDER BY dbs
                    """
                ).fetchall()
            label = "protein" if seq_type == "protein" else "nuc"
            for db_key, total, with_taxid in rows:
                pct = (with_taxid / total * 100) if total else 0
                results.append([label, db_key, total, with_taxid, f"{pct:.1f}%"])
        return results

    def coverage(self, missing_only=False):
        if not missing_only:
            return self.list_dbs("all")
        results = []
        for seq_type, table in TABLES.items():
            if not os.path.exists(self.path(seq_type)):
                continue
            with closing(self.connect(seq_type)) as conn:
                rows = conn.execute(
                    f"""
                    SELECT dbs, COUNT(*) AS missing FROM {table}
                    WHERE taxid IS NULL GROUP BY dbs ORDER BY missing DESC
                    """
                ).fetchall()
            label = "protein" if seq_type == "protein" else "nuc"
            for db_key, missing in rows:
                results.append([label, db_key, missing, 0, 0])
        return results

    def search(self, accession=None, dbs=None, limit=50):
        results = []
        clauses = []
        params = []
        if accession:
            clauses.append("acc LIKE ?")
            params.append(f"%{accession}%")
        if dbs:
            clauses.append("dbs = ?")
            params.append(dbs)
        where = f" WHERE {' AND '.join(clauses)}" if clauses else ""
        for seq_type, table in TABLES.items():
            if not os.path.exists(self.path(seq_type)):
                continue
            if seq_type == "protein":
                columns = "dbs, acc, description, taxid, file"
            else:
                columns = "dbs, acc, acc_in_file, taxid, file"
            with closing(self.connect(seq_type)) as conn:
                rows = conn.execute(
                    f"SELECT {columns} FROM {table}{where} ORDER BY acc LIMIT ?",
                    (*params, limit),
                ).fetchall()
            label = "protein" if seq_type == "protein" else "nuc"
            for row in rows:
                results.append((label, *row[1:]))
        return results

    def export_records(self, seq_type, dbs=None):
        if not os.path.exists(self.path(seq_type)):
            return []
        query = f"SELECT acc, taxid FROM {TABLES[seq_type]} WHERE taxid IS NOT NULL"
        params = ()
        if dbs:
            query += " AND dbs = ?"
            params = (dbs,)
        with closing(self.connect(seq_type)) as conn:
            return conn.execute(query, params).fetchall()

    @staticmethod
    def _file_stats(path):
        try:
            stat = os.stat(path)
            return stat.st_size, stat.st_mtime_ns
        except OSError:
            return None, None
