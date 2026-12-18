"""Multi-FASTA normalization, validation, deduplication, and manifests."""

from __future__ import annotations

import hashlib
import re
from dataclasses import asdict, dataclass
from pathlib import Path

from Bio import SeqIO

from .reporting import write_csv
from .utils import atomic_write_text

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS = set("XBZJ")


@dataclass(frozen=True)
class TargetSequence:
    target_id: str
    original_id: str
    original_header: str
    sequence: str
    sequence_sha256: str
    length: int
    source_file: str


def safe_identifier(value: str, ordinal: int) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._-")
    return (cleaned or f"target_{ordinal:04d}")[:80]


def parse_fasta(
    path: Path, ambiguous_policy: str = "reject"
) -> tuple[list[TargetSequence], list[dict]]:
    records = list(SeqIO.parse(str(path), "fasta"))
    if not records:
        raise ValueError(f"no FASTA records found in {path}")
    targets: list[TargetSequence] = []
    issues: list[dict] = []
    seen_digest: dict[str, str] = {}
    used: set[str] = set()
    for ordinal, raw in enumerate(records, 1):
        sequence = "".join(str(raw.seq).split()).upper().rstrip("*")
        invalid = sorted(set(sequence) - STANDARD - AMBIGUOUS)
        ambiguous = sorted(set(sequence) & AMBIGUOUS)
        status = "VALID"
        messages = []
        if not sequence:
            status = "INVALID"
            messages.append("empty sequence")
        if invalid:
            status = "INVALID"
            messages.append("invalid residues: " + ",".join(invalid))
        if ambiguous:
            messages.append("ambiguous residues: " + ",".join(ambiguous))
            if ambiguous_policy == "reject":
                status = "INVALID"
        if ambiguous_policy == "replace_with_x":
            sequence = "".join("X" if x in AMBIGUOUS else x for x in sequence)
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        duplicate = seen_digest.get(digest)
        if duplicate:
            status = "DUPLICATE"
            messages.append(f"duplicate of {duplicate}")
        target_id = safe_identifier(raw.id, ordinal)
        base = target_id
        suffix = 2
        while target_id in used:
            target_id = f"{base}_{suffix}"
            suffix += 1
        issues.append(
            {
                "record_number": ordinal,
                "original_id": raw.id,
                "target_id": target_id,
                "status": status,
                "messages": "; ".join(messages),
                "length": len(sequence),
                "sequence_sha256": digest,
            }
        )
        if status == "VALID":
            seen_digest[digest] = target_id
            used.add(target_id)
            targets.append(
                TargetSequence(
                    target_id,
                    raw.id,
                    raw.description,
                    sequence,
                    digest,
                    len(sequence),
                    str(path.resolve()),
                )
            )
    return targets, issues


def materialize_inputs(
    targets: list[TargetSequence], issues: list[dict], output_root: Path
) -> None:
    write_csv(output_root / "sequence_manifest.csv", [asdict(x) for x in targets])
    write_csv(output_root / "sequence_validation_report.csv", issues)
    normalized = output_root / "normalized_fastas"
    for target in targets:
        atomic_write_text(
            normalized / f"{target.target_id}.fasta",
            f">{target.target_id}\n{target.sequence}\n",
        )
