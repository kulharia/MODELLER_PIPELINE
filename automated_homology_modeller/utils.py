"""Small, dependency-light filesystem and process helpers."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def atomic_write_json(path: Path, value: Any) -> None:
    atomic_write_text(
        path, json.dumps(value, indent=2, sort_keys=True, default=str) + "\n"
    )


def atomic_copy(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(
        prefix=f".{destination.name}.", dir=destination.parent
    )
    os.close(fd)
    try:
        shutil.copy2(source, temporary)
        os.replace(temporary, destination)
    except Exception:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


@contextmanager
def dssp_input(path: Path) -> Iterator[Path]:
    """Give mkdssp a PDB with a HEADER record without changing the model."""
    if path.suffix.lower() in {".cif", ".mmcif"}:
        yield path
        return
    with path.open("rb") as handle:
        has_header = handle.readline().startswith(b"HEADER")
    if has_header:
        yield path
        return
    fd, temporary_name = tempfile.mkstemp(prefix="dssp-", suffix=".pdb")
    temporary = Path(temporary_name)
    try:
        with os.fdopen(fd, "wb") as output, path.open("rb") as source:
            output.write(b"HEADER    GENERATED COMPARATIVE MODEL\n")
            shutil.copyfileobj(source, output)
        yield temporary
    finally:
        temporary.unlink(missing_ok=True)


def run_command(
    command: list[str],
    *,
    timeout: int,
    cwd: Path | None = None,
    stdout_path: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(
        command, cwd=cwd, text=True, capture_output=True, timeout=timeout, check=False
    )
    if stdout_path is not None:
        atomic_write_text(stdout_path, result.stdout)
    if result.returncode:
        raise RuntimeError(
            f"command failed ({result.returncode}): {' '.join(command)}\n"
            f"stdout:\n{result.stdout[-4000:]}\nstderr:\n{result.stderr[-4000:]}"
        )
    return result
