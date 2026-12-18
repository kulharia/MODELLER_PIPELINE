"""Transactional per-target checkpoints validated by file checksums."""

from __future__ import annotations

import json
import sqlite3
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

from .constants import STAGES, stage_index
from .utils import sha256_file


def utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


class CheckpointManager:
    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self.path = path
        with self.connection() as db:
            db.executescript("""
            PRAGMA journal_mode=WAL;
            PRAGMA synchronous=FULL;
            PRAGMA foreign_keys=ON;
            CREATE TABLE IF NOT EXISTS targets (
              target_id TEXT PRIMARY KEY, original_header TEXT NOT NULL,
              sequence TEXT NOT NULL, sequence_sha256 TEXT NOT NULL,
              current_stage TEXT NOT NULL DEFAULT 'PENDING', status TEXT NOT NULL DEFAULT 'PENDING',
              output_directory TEXT NOT NULL, error_message TEXT, retry_count INTEGER NOT NULL DEFAULT 0,
              created_at TEXT NOT NULL, updated_at TEXT NOT NULL
            );
            CREATE TABLE IF NOT EXISTS checkpoints (
              target_id TEXT NOT NULL, stage TEXT NOT NULL, status TEXT NOT NULL,
              started_at TEXT NOT NULL, completed_at TEXT, input_checksums_json TEXT NOT NULL,
              output_checksums_json TEXT NOT NULL, config_hash TEXT NOT NULL,
              software_versions_json TEXT NOT NULL, log_file TEXT, error_message TEXT,
              retry_count INTEGER NOT NULL DEFAULT 0,
              PRIMARY KEY(target_id, stage), FOREIGN KEY(target_id) REFERENCES targets(target_id)
            );
            CREATE TABLE IF NOT EXISTS events (
              id INTEGER PRIMARY KEY, timestamp TEXT NOT NULL, target_id TEXT,
              stage TEXT, level TEXT NOT NULL, message TEXT NOT NULL
            );
            """)

    @contextmanager
    def connection(self) -> Iterator[sqlite3.Connection]:
        db = sqlite3.connect(self.path, timeout=30)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA busy_timeout=30000")
        try:
            yield db
            db.commit()
        except Exception:
            db.rollback()
            raise
        finally:
            db.close()

    def add_target(
        self,
        target_id: str,
        header: str,
        sequence: str,
        sequence_sha256: str,
        output_directory: Path,
    ) -> None:
        now = utcnow()
        with self.connection() as db:
            row = db.execute(
                "SELECT sequence_sha256 FROM targets WHERE target_id=?", (target_id,)
            ).fetchone()
            if row and row[0] != sequence_sha256:
                raise ValueError(
                    f"target ID {target_id} already represents a different sequence"
                )
            db.execute(
                """INSERT OR IGNORE INTO targets
                (target_id,original_header,sequence,sequence_sha256,output_directory,created_at,updated_at)
                VALUES(?,?,?,?,?,?,?)""",
                (
                    target_id,
                    header,
                    sequence,
                    sequence_sha256,
                    str(output_directory),
                    now,
                    now,
                ),
            )

    def targets(self, target_id: str | None = None) -> list[sqlite3.Row]:
        with self.connection() as db:
            if target_id:
                return db.execute(
                    "SELECT * FROM targets WHERE target_id=?", (target_id,)
                ).fetchall()
            return db.execute("SELECT * FROM targets ORDER BY target_id").fetchall()

    def checkpoints(self, target_id: str | None = None) -> list[sqlite3.Row]:
        """Return persisted stage records for live and reconstructed reports."""
        with self.connection() as db:
            if target_id:
                return db.execute(
                    "SELECT * FROM checkpoints WHERE target_id=? ORDER BY started_at",
                    (target_id,),
                ).fetchall()
            return db.execute(
                "SELECT * FROM checkpoints ORDER BY target_id, started_at"
            ).fetchall()

    def start(
        self,
        target_id: str,
        stage: str,
        config_hash: str,
        input_paths: list[Path],
        versions: dict,
        log_file: Path,
    ) -> None:
        checksums = {str(p): sha256_file(p) for p in input_paths if p.is_file()}
        with self.connection() as db:
            db.execute(
                """INSERT INTO checkpoints
                (target_id,stage,status,started_at,input_checksums_json,output_checksums_json,
                 config_hash,software_versions_json,log_file)
                VALUES(?,?, 'RUNNING', ?,?, '{}',?,?,?)
                ON CONFLICT(target_id,stage) DO UPDATE SET status='RUNNING',started_at=excluded.started_at,
                completed_at=NULL,input_checksums_json=excluded.input_checksums_json,
                output_checksums_json='{}',config_hash=excluded.config_hash,
                software_versions_json=excluded.software_versions_json,log_file=excluded.log_file,error_message=NULL""",
                (
                    target_id,
                    stage,
                    utcnow(),
                    json.dumps(checksums, sort_keys=True),
                    config_hash,
                    json.dumps(versions, sort_keys=True),
                    str(log_file),
                ),
            )
            db.execute(
                "UPDATE targets SET current_stage=?,status='RUNNING',error_message=NULL,updated_at=? WHERE target_id=?",
                (stage, utcnow(), target_id),
            )

    def complete(self, target_id: str, stage: str, output_paths: list[Path]) -> None:
        unique_paths = list(dict.fromkeys(output_paths))
        checksums = {str(p): sha256_file(p) for p in unique_paths if p.is_file()}
        if len(checksums) != len(unique_paths):
            missing = [str(p) for p in unique_paths if not p.is_file()]
            raise RuntimeError(
                f"stage {stage} did not create required outputs: {missing}"
            )
        with self.connection() as db:
            db.execute(
                "UPDATE checkpoints SET status='COMPLETED',completed_at=?,output_checksums_json=? WHERE target_id=? AND stage=?",
                (utcnow(), json.dumps(checksums, sort_keys=True), target_id, stage),
            )
            db.execute(
                "UPDATE targets SET current_stage=?,status=?,error_message=NULL,updated_at=? WHERE target_id=?",
                (
                    stage,
                    "COMPLETED" if stage == "COMPLETED" else "RUNNING",
                    utcnow(),
                    target_id,
                ),
            )
            db.execute(
                "INSERT INTO events(timestamp,target_id,stage,level,message) VALUES(?,?,?,?,?)",
                (utcnow(), target_id, stage, "INFO", "checkpoint completed"),
            )

    def fail(self, target_id: str, stage: str, error: str, *, retryable: bool) -> None:
        state = "FAILED_RETRYABLE" if retryable else "FAILED_PERMANENT"
        with self.connection() as db:
            db.execute(
                "UPDATE checkpoints SET status='FAILED',completed_at=?,error_message=? WHERE target_id=? AND stage=?",
                (utcnow(), error, target_id, stage),
            )
            db.execute(
                "UPDATE targets SET current_stage=?,status=?,error_message=?,retry_count=retry_count+1,updated_at=? WHERE target_id=?",
                (state, state, error, utcnow(), target_id),
            )
            db.execute(
                "INSERT INTO events(timestamp,target_id,stage,level,message) VALUES(?,?,?,?,?)",
                (utcnow(), target_id, stage, "ERROR", error),
            )

    def checkpoint_valid(
        self,
        target_id: str,
        stage: str,
        config_hash: str,
        *,
        allow_config_mismatch: bool = False,
    ) -> tuple[bool, str]:
        with self.connection() as db:
            row = db.execute(
                "SELECT * FROM checkpoints WHERE target_id=? AND stage=?",
                (target_id, stage),
            ).fetchone()
        if not row or row["status"] != "COMPLETED":
            return False, "not completed"
        config_changed = row["config_hash"] != config_hash
        if config_changed and not allow_config_mismatch:
            return False, "configuration hash changed"
        for payload_name in ("input_checksums_json", "output_checksums_json"):
            for name, checksum in json.loads(row[payload_name]).items():
                path = Path(name)
                if not path.is_file():
                    return False, f"missing file: {path}"
                if sha256_file(path) != checksum:
                    return False, f"checksum mismatch: {path}"
        if config_changed:
            return (
                True,
                "valid files/checksums (configuration changed; preserving completed stage)",
            )
        return True, "valid"

    def first_incomplete(
        self, target_id: str, config_hash: str
    ) -> tuple[str | None, list[tuple[str, str]]]:
        decisions = []
        for stage in STAGES:
            valid, reason = self.checkpoint_valid(
                target_id,
                stage,
                config_hash,
                allow_config_mismatch=True,
            )
            if valid:
                status = "COMPLETED" if reason == "valid" else f"COMPLETED ({reason})"
            else:
                status = f"INCOMPLETE ({reason})"
            decisions.append((stage, status))
            if not valid:
                return stage, decisions
        return None, decisions

    def invalidate_from(self, target_id: str, stage: str) -> None:
        index = stage_index(stage)
        affected = STAGES[index:]
        marks = ",".join("?" for _ in affected)
        with self.connection() as db:
            db.execute(
                f"DELETE FROM checkpoints WHERE target_id=? AND stage IN ({marks})",
                (target_id, *affected),
            )
            previous = STAGES[index - 1] if index else "PENDING"
            db.execute(
                "UPDATE targets SET current_stage=?,status='PENDING',error_message=NULL,updated_at=? WHERE target_id=?",
                (previous, utcnow(), target_id),
            )

    def retry_failed(self, target_id: str | None = None) -> int:
        with self.connection() as db:
            where = "status='FAILED_RETRYABLE'" + (
                " AND target_id=?" if target_id else ""
            )
            params = (target_id,) if target_id else ()
            rows = db.execute(
                f"SELECT target_id FROM targets WHERE {where}", params
            ).fetchall()
            for row in rows:
                db.execute(
                    "UPDATE targets SET status='PENDING',error_message=NULL,updated_at=? WHERE target_id=?",
                    (utcnow(), row[0]),
                )
            return len(rows)

    def set_permanent_failure(self, target_id: str, message: str) -> None:
        with self.connection() as db:
            db.execute(
                "UPDATE targets SET current_stage='FAILED_PERMANENT',status='FAILED_PERMANENT',error_message=?,updated_at=? WHERE target_id=?",
                (message, utcnow(), target_id),
            )
