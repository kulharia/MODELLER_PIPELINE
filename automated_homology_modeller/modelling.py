"""MODELLER execution adapter with isolated interpreter support and complete logs."""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path

from Bio import SeqIO

from .reporting import write_csv
from .utils import atomic_copy, atomic_write_json, atomic_write_text, run_command


def _score(output: dict, key_fragment: str):
    for key, value in output.items():
        if key_fragment.lower() in str(key).lower():
            return value
    return None


def loop_ranges_from_alignment(alignment_file: Path, target_id: str) -> list[tuple[int, int]]:
    """Find target insertions with no coordinate support from any template."""
    records = {record.id: str(record.seq) for record in SeqIO.parse(alignment_file, "fasta")}
    target = records[target_id]
    templates = [sequence for name, sequence in records.items() if name != target_id]
    positions = []
    residue_number = 0
    for column, amino_acid in enumerate(target):
        if amino_acid == "-":
            continue
        residue_number += 1
        if all(sequence[column] == "-" for sequence in templates):
            positions.append(residue_number)
    ranges = []
    for position in positions:
        if ranges and position <= ranges[-1][1] + 1:
            ranges[-1] = (ranges[-1][0], position)
        else:
            ranges.append((position, position))
    length = residue_number
    return [(max(1, start - 2), min(length, end + 2)) for start, end in ranges]


def run_modeller(
    target_id: str,
    templates: list[dict],
    alignment_file: Path,
    directory: Path,
    config: dict,
    *,
    mode: str = "model",
    initial_model: Path | None = None,
    loop_ranges: list[tuple[int, int]] | None = None,
) -> list[dict]:
    logger = logging.getLogger("homology_modeller.modelling")
    directory.mkdir(parents=True, exist_ok=True)
    work = directory / "work"
    work.mkdir(parents=True, exist_ok=True)
    for template in templates:
        atomic_copy(
            Path(template["modeller_template_pdb"]),
            work / Path(template["modeller_template_pdb"]).name,
        )
    count = (
        config["loop_refinement"]["models_to_refine"]
        if mode == "loop"
        else config["modelling"]["models_per_target"]
    )
    result_file = work / "modeller_results.json"
    job = {
        "mode": mode,
        "target_id": target_id,
        "template_codes": [Path(x["modeller_template_pdb"]).stem for x in templates],
        "template_paths": [
            str(work / Path(x["modeller_template_pdb"]).name) for x in templates
        ],
        "alignment_file": str(alignment_file),
        "work_directory": str(work),
        "result_file": str(result_file),
        "count": count,
        "assess_methods": config["modelling"]["assess_methods"],
        "optimization_level": config["modelling"]["optimization_level"],
        "loop_refinement_level": config["loop_refinement"]["refinement_level"],
        "random_seed": config["modelling"]["random_seed"],
    }
    if mode == "loop":
        if initial_model is None or not loop_ranges:
            raise ValueError("loop refinement requires an existing model and loop ranges")
        starting = work / initial_model.name
        atomic_copy(initial_model, starting)
        job["initial_model"] = str(starting)
        job["loop_ranges"] = loop_ranges
    job_file = directory / "modeller_job.json"
    atomic_write_json(job_file, job)
    worker = Path(__file__).with_name("modeller_worker.py")
    command = [
        str(config["tools"]["modeller"]["python_executable"]),
        str(worker),
        str(job_file),
    ]
    logger.info("MODELLER %s starting: %d candidates in %s", mode, count, directory)
    result = run_command(command, timeout=config["execution"]["timeout"], cwd=work)
    atomic_write_text(directory / "modeller.stdout.log", result.stdout)
    atomic_write_text(directory / "modeller.stderr.log", result.stderr)
    payload = json.loads(result_file.read_text())
    rows = []
    successful = [x for x in payload["outputs"] if not x.get("failure")]
    if not successful:
        raise RuntimeError(
            "MODELLER produced no successful model; inspect modeller logs"
        )
    for index, output in enumerate(successful, 1):
        source = work / str(output["name"])
        if not source.is_file():
            raise RuntimeError(f"MODELLER reported missing model {source}")
        prefix = f"{initial_model.stem}_loop_" if mode == "loop" else "model_"
        destination = directory / f"{prefix}{index:03d}.pdb"
        atomic_copy(source, destination)
        rows.append(
            {
                "model_id": destination.stem,
                "pdb_path": str(destination),
                "dope_score": _score(output, "dope"),
                "loop_dope_score": _score(output, "dope") if mode == "loop" else None,
                "initial_model": str(initial_model) if initial_model else None,
                "loop_ranges": loop_ranges if mode == "loop" else None,
                "ga341_score": _score(output, "ga341"),
                # Loop-model output does not provide DOPE/GA341 by default, but
                # its MODELLER objective function is available and must not be
                # silently discarded. It is kept under its correct name.
                "molpdf": output.get("molpdf"),
                "failure": output.get("failure"),
                "modeller_output_name": output.get("name"),
                "modeller_version": payload.get("modeller_version"),
                "random_seed": config["modelling"]["random_seed"],
            }
        )
    write_csv(directory / "model_scores.csv", rows)
    atomic_write_json(directory / "model_scores.json", rows)
    logger.info("MODELLER %s finished: %d candidates in %s", mode, len(rows), directory)
    return rows


def sidechain_stage(models: list[dict], directory: Path, config: dict) -> list[dict]:
    """Rebuild and optimize side chains with ProMod3's rotamer library."""
    directory.mkdir(parents=True, exist_ok=True)
    enabled = config.get("sidechain_refinement", {}).get("enabled", True)
    executable = config["tools"]["promod3"]["executable"]
    if enabled and not shutil.which(executable):
        raise RuntimeError(f"ProMod3 executable unavailable: {executable}")
    rows = []
    logger = logging.getLogger("homology_modeller.modelling")
    for index, row in enumerate(models, 1):
        logger.info("ProMod3 side chains: candidate %d/%d (%s)", index, len(models), row["model_id"])
        destination = directory / Path(row["pdb_path"]).name
        if enabled:
            result = run_command(
                [executable, "build-sidechains", "-p", str(row["pdb_path"]), "-o", str(destination)],
                timeout=config["execution"]["timeout"],
            )
            atomic_write_text(directory / f"{destination.stem}.promod3.log", result.stdout + result.stderr)
        else:
            atomic_copy(Path(row["pdb_path"]), destination)
        if not destination.is_file():
            raise RuntimeError(f"ProMod3 did not create {destination}")
        rows.append(
            {
                **row,
                "pdb_path": str(destination),
                "sidechain_method": "ProMod3 flexible backbone-dependent rotamer reconstruction" if enabled else "SKIPPED_DISABLED",
            }
        )
    atomic_write_json(directory / "sidechain_refinement.json", rows)
    return rows
