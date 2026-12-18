"""YAML loading, normalization, comprehensive validation, and capability audit."""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
from copy import deepcopy
from pathlib import Path
from typing import Any

import yaml

from .utils import sha256_text


class ConfigurationError(ValueError):
    def __init__(self, errors: list[str]):
        self.errors = errors
        super().__init__("invalid configuration:\n- " + "\n- ".join(errors))


def _merge(base: dict, overlay: dict) -> dict:
    result = deepcopy(base)
    for key, value in overlay.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = _merge(result[key], value)
        else:
            result[key] = value
    return result


DEFAULTS: dict[str, Any] = {
    "project": {
        "name": "automated_homology_modelling",
        "input_fasta": None,
        "output_directory": "results",
        "work_directory": "work",
        "cache_directory": "cache",
        "log_directory": "logs",
        "database": "database/pipeline_state.sqlite",
    },
    "execution": {
        "threads": 4,
        "parallel_targets": 1,
        "resume": True,
        "force_restart": False,
        "retry_failed": False,
        "dry_run": False,
        "verbose": True,
        "log_level": "INFO",
        "max_retries": 2,
        "retry_delay": 5,
        "timeout": 86400,
    },
    "sequence": {"ambiguous_residues": "reject"},
    "protein_type": "TM",
    "tools": {
        "blastp": {
            "enabled": True,
            "mode": "local",
            "remote_method": "url_api",
            "executable": "blastp",
            "database": None,
            "url_api": "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
            "tool": "automated_homology_modeller",
            "email": None,
            "poll_interval_seconds": 60,
        },
        "mmseqs": {"enabled": False, "executable": "mmseqs", "database": None},
        "hhsearch": {"enabled": False, "executable": "hhsearch", "database": None},
        "mafft": {
            "enabled": True,
            "executable": "mafft",
            "threads": 4,
            "strategy": "auto",
        },
        "modeller": {
            "enabled": True,
            "python_executable": None,
            "license_key_env": "KEY_MODELLER",
        },
        "promod3": {"executable": "pm"},
        "pdb": {
            "download_directory": "cache/pdb_templates",
            "preferred_format": "mmcif",
            "retain_original": True,
        },
        "pdbfixer": {"enabled": True},
        "openmm": {
            "enabled": True,
            "platform": "auto",
            "platform_priority": ["CUDA", "OpenCL", "CPU"],
            "device_index": "0",
            "precision": "mixed",
            "force_field": "amber14-all.xml",
            "water_model": None,
        },
        "validation": {
            "dssp": "mkdssp",
            "tmalign": None,
            "usalign": None,
            "molprobity": None,
            "phenix_molprobity": None,
            "molprobity_docker": {
                "enabled": False,
                "runtime": "docker",
                "image": "francecosta/molprobity:v0.0.1",
                "timeout_seconds": 3600,
            },
        },
    },
    "template_search": {
        "methods": ["blastp"],
        "evalue_threshold": 0.001,
        "minimum_sequence_identity": 20.0,
        "minimum_coverage": 50.0,
        "maximum_templates": 20,
        "allow_multiple_templates": True,
        "preferred_resolution_angstrom": 3.5,
        "maximum_resolution_angstrom": 5.0,
    },
    "alignment": {
        "minimum_coverage": 50.0,
        "mafft_strategy": "auto",
        "remove_terminal_gaps": False,
        "preserve_internal_gaps": True,
        "maximum_internal_gap": 50,
    },
    "modelling": {
        "models_per_target": 30,
        "use_multiple_templates": True,
        "assess_methods": ["DOPE", "GA341"],
        "optimization_level": "normal",
        "random_seed": -8123,
    },
    "loop_refinement": {
        "enabled": True,
        "models_to_refine": 25,
        "refinement_level": "very_slow",
    },
    "sidechain_refinement": {"enabled": True},
    "refinement": {
        "enabled": True,
        "pdbfixer": {
            "enabled": True,
            "add_missing_atoms": True,
            "add_missing_residues": False,
            "add_hydrogens": True,
        },
        "openmm": {
            "enabled": True,
            "minimize_energy": True,
            "maximum_iterations": 1000,
            "restraint_strength": 10.0,
            "force_tolerance_kj_mol_nm": 10.0,
        },
    },
    "validation": {
        "minimum_sequence_coverage": 70.0,
        "minimum_sequence_identity": 95.0,
        "maximum_severe_clashes": 20,
        "check_missing_residues": True,
        "check_missing_atoms": True,
        "check_steric_clashes": True,
        "check_ramachandran": True,
        "check_secondary_structure": True,
    },
    "selection": {
        "retain_top_models": 3,
        "require_sequence_match": True,
        "ranking_method": "multi_criteria",
        "template_weights": {
            "coverage": 0.30,
            "identity": 0.25,
            "coordinate_completeness": 0.15,
            "resolution": 0.15,
            "profile_evidence": 0.10,
            "numbering_continuity": 0.05,
        },
        "model_weights": {
            "coverage": 0.10,
            "identity": 0.10,
            "clashes": 0.10,
            "sidechain_completeness": 0.05,
            "dope_within_run": 0.15,
            "ga341_within_run": 0.0,
            "ramachandran_favored": 0.20,
            "ramachandran_outliers": 0.15,
            "rotamer_outliers": 0.10,
            "molprobity_score": 0.05,
        },
    },
    "reporting": {
        "generate_csv": True,
        "generate_json": True,
        "generate_html": True,
        "generate_publication_images": True,
        "publication_image_dpi": 500,
        "publication_image_format": "png",
        "save_alignment": True,
        "save_template_metadata": True,
        "save_intermediate_models": True,
    },
}


def load_config(
    path: Path,
    *,
    input_override: str | None = None,
    output_override: str | None = None,
    dry_run: bool | None = None,
) -> dict:
    if not path.is_file():
        raise ConfigurationError([f"configuration file does not exist: {path}"])
    raw = yaml.safe_load(path.read_text()) or {}
    if not isinstance(raw, dict):
        raise ConfigurationError(["configuration root must be a mapping"])
    cfg = _merge(DEFAULTS, raw)
    cfg["_config_file"] = str(path.resolve())
    cfg["_base_directory"] = str(path.resolve().parent)
    if input_override is not None:
        cfg["project"]["input_fasta"] = input_override
    if output_override is not None:
        # A CLI-selected output is a self-contained run root. Keeping its state,
        # logs, cache, and work files together prevents checkpoint collisions
        # between runs that use different result locations.
        root = Path(output_override).expanduser().resolve()
        cfg["project"].update(
            {
                "output_directory": str(root),
                "work_directory": str(root / "work"),
                "cache_directory": str(root / "cache"),
                "log_directory": str(root / "logs"),
                "database": str(root / "database" / "pipeline_state.sqlite"),
            }
        )
        cfg["tools"]["pdb"]["download_directory"] = str(
            root / "cache" / "pdb_templates"
        )
    if dry_run is not None:
        cfg["execution"]["dry_run"] = dry_run
    for key in (
        "input_fasta",
        "output_directory",
        "work_directory",
        "cache_directory",
        "log_directory",
        "database",
    ):
        value = cfg["project"].get(key)
        if value:
            candidate = Path(value).expanduser()
            if not candidate.is_absolute():
                candidate = path.resolve().parent / candidate
            cfg["project"][key] = str(candidate.resolve())
    pdb_dir = Path(cfg["tools"]["pdb"]["download_directory"]).expanduser()
    if not pdb_dir.is_absolute():
        pdb_dir = path.resolve().parent / pdb_dir
    cfg["tools"]["pdb"]["download_directory"] = str(pdb_dir.resolve())
    canonical = {k: v for k, v in cfg.items() if not k.startswith("_")}
    cfg["_config_hash"] = sha256_text(
        json.dumps(canonical, sort_keys=True, default=str)
    )
    return cfg


def _resolve_executable(value: str | None) -> str | None:
    if not value:
        return None
    candidate = Path(value).expanduser()
    if candidate.is_file() and os.access(candidate, os.X_OK):
        return str(candidate.resolve())
    return shutil.which(value)


def _database_exists(method: str, value: str | None) -> bool:
    if not value:
        return False
    prefix = Path(value).expanduser()
    if prefix.exists():
        return True
    suffixes = {
        "blastp": (".pin", ".pal", ".00.pin"),
        "mmseqs": (".dbtype",),
        "hhsearch": ("_hhm.ffindex", "_a3m.ffindex", ".ffindex"),
    }
    return any(Path(str(prefix) + suffix).is_file() for suffix in suffixes[method])


def validate_config(
    cfg: dict, *, require_input: bool = True, require_runtime: bool = True
) -> list[str]:
    errors: list[str] = []
    project, execution = cfg["project"], cfg["execution"]
    if require_input:
        if not project.get("input_fasta"):
            errors.append("project.input_fasta is required (or supply --input)")
        elif not Path(project["input_fasta"]).is_file():
            errors.append(f"input FASTA does not exist: {project['input_fasta']}")
        elif not os.access(project["input_fasta"], os.R_OK):
            errors.append(f"input FASTA is not readable: {project['input_fasta']}")
    numeric = [
        ("execution.threads", execution.get("threads"), 1, None),
        ("execution.parallel_targets", execution.get("parallel_targets"), 1, None),
        ("execution.max_retries", execution.get("max_retries"), 1, None),
        ("execution.timeout", execution.get("timeout"), 1, None),
        (
            "template_search.maximum_templates",
            cfg["template_search"].get("maximum_templates"),
            1,
            None,
        ),
        (
            "template_search.minimum_sequence_identity",
            cfg["template_search"].get("minimum_sequence_identity"),
            0,
            100,
        ),
        (
            "template_search.minimum_coverage",
            cfg["template_search"].get("minimum_coverage"),
            0,
            100,
        ),
        (
            "modelling.models_per_target",
            cfg["modelling"].get("models_per_target"),
            1,
            None,
        ),
        (
            "selection.retain_top_models",
            cfg["selection"].get("retain_top_models"),
            1,
            None,
        ),
        (
            "reporting.publication_image_dpi",
            cfg["reporting"].get("publication_image_dpi"),
            72,
            1200,
        ),
    ]
    for name, value, minimum, maximum in numeric:
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            errors.append(f"{name} must be numeric")
        elif value < minimum or (maximum is not None and value > maximum):
            errors.append(
                f"{name} must be between {minimum} and {maximum or 'infinity'}"
            )
    integer_fields = {
        "execution.threads": execution.get("threads"),
        "execution.parallel_targets": execution.get("parallel_targets"),
        "execution.max_retries": execution.get("max_retries"),
        "template_search.maximum_templates": cfg["template_search"].get(
            "maximum_templates"
        ),
        "modelling.models_per_target": cfg["modelling"].get("models_per_target"),
        "selection.retain_top_models": cfg["selection"].get("retain_top_models"),
        "reporting.publication_image_dpi": cfg["reporting"].get(
            "publication_image_dpi"
        ),
    }
    for name, value in integer_fields.items():
        if not isinstance(value, int) or isinstance(value, bool):
            errors.append(f"{name} must be an integer")
    boolean_fields = {
        "execution.resume": execution.get("resume"),
        "execution.force_restart": execution.get("force_restart"),
        "tools.modeller.enabled": cfg["tools"]["modeller"].get("enabled"),
        "loop_refinement.enabled": cfg["loop_refinement"].get("enabled"),
        "refinement.enabled": cfg["refinement"].get("enabled"),
        "reporting.generate_publication_images": cfg["reporting"].get(
            "generate_publication_images"
        ),
    }
    for name, value in boolean_fields.items():
        if not isinstance(value, bool):
            errors.append(f"{name} must be boolean")
    if execution.get("log_level") not in {
        "DEBUG",
        "INFO",
        "WARNING",
        "ERROR",
        "CRITICAL",
    }:
        errors.append(
            "execution.log_level must be DEBUG, INFO, WARNING, ERROR, or CRITICAL"
        )
    if cfg["modelling"].get("optimization_level") not in {"fast", "normal", "slow"}:
        errors.append("modelling.optimization_level must be fast, normal, or slow")
    if cfg["alignment"].get("mafft_strategy") not in {
        "auto",
        "localpair",
        "genafpair",
        "globalpair",
    }:
        errors.append(
            "alignment.mafft_strategy must be auto, localpair, genafpair, or globalpair"
        )
    if cfg["loop_refinement"].get("refinement_level") not in {
        "very_fast",
        "fast",
        "slow",
        "very_slow",
        "slow_large",
    }:
        errors.append(
            "loop_refinement.refinement_level is not a supported MODELLER refine level"
        )
    if cfg["tools"]["pdb"].get("preferred_format") not in {"mmcif", "pdb"}:
        errors.append("tools.pdb.preferred_format must be mmcif or pdb")
    if cfg["reporting"].get("publication_image_format") != "png":
        errors.append("reporting.publication_image_format currently supports only png")
    for group in ("template_weights", "model_weights"):
        weights = cfg["selection"].get(group)
        if not isinstance(weights, dict) or not weights:
            errors.append(f"selection.{group} must be a non-empty mapping")
        elif (
            any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or value < 0
                for value in weights.values()
            )
            or sum(weights.values()) <= 0
        ):
            errors.append(
                f"selection.{group} weights must be non-negative and sum above zero"
            )
    methods = cfg["template_search"].get("methods", [])
    if not methods or any(x not in {"blastp", "mmseqs", "hhsearch"} for x in methods):
        errors.append(
            "template_search.methods must contain blastp, mmseqs, and/or hhsearch"
        )
    if cfg["sequence"].get("ambiguous_residues") not in {
        "reject",
        "allow",
        "replace_with_x",
    }:
        errors.append(
            "sequence.ambiguous_residues must be reject, allow, or replace_with_x"
        )
    if cfg.get("protein_type") not in {"TM", "enzyme"}:
        errors.append("protein_type must be TM or enzyme")
    if require_runtime and cfg.get("sidechain_refinement", {}).get("enabled"):
        if not _resolve_executable(cfg["tools"]["promod3"].get("executable")):
            errors.append("ProMod3 pm executable was not found")
    for method in methods:
        tool = cfg["tools"][method]
        if not tool.get("enabled"):
            errors.append(
                f"template search method {method} is listed but tools.{method}.enabled is false"
            )
        exe = _resolve_executable(tool.get("executable"))
        if require_runtime and not exe:
            errors.append(
                f"tools.{method}.executable is not executable: {tool.get('executable')}"
            )
        if require_runtime and not tool.get("database"):
            errors.append(f"tools.{method}.database is required")
        mode = tool.get("mode", "local")
        if method == "blastp" and mode not in {"local", "remote"}:
            errors.append("tools.blastp.mode must be local or remote")
        if (
            method == "blastp"
            and mode == "remote"
            and tool.get("remote_method", "url_api") not in {"url_api", "cli"}
        ):
            errors.append("tools.blastp.remote_method must be url_api or cli")
        if method == "blastp" and mode == "remote":
            interval = tool.get("poll_interval_seconds", 60)
            if (
                not isinstance(interval, (int, float))
                or isinstance(interval, bool)
                or interval < 60
            ):
                errors.append(
                    "tools.blastp.poll_interval_seconds must be at least 60 for the NCBI service"
                )
        if method != "blastp" and mode != "local":
            errors.append(f"tools.{method}.mode only supports local execution")
        if (
            require_runtime
            and mode == "local"
            and tool.get("database")
            and not _database_exists(method, tool.get("database"))
        ):
            errors.append(
                f"tools.{method}.database was not found as a supported database prefix: {tool.get('database')}"
            )
    if (
        "blastp" in methods
        and cfg["tools"]["blastp"].get("mode", "local") == "remote"
        and execution.get("parallel_targets", 1) != 1
    ):
        errors.append(
            "execution.parallel_targets must be 1 for NCBI remote BLAST searches"
        )
    if cfg["tools"]["mafft"].get("enabled") and require_runtime:
        if not _resolve_executable(cfg["tools"]["mafft"].get("executable")):
            errors.append("MAFFT is enabled but its executable was not found")
    if require_runtime and cfg["validation"].get("check_secondary_structure"):
        dssp = cfg["tools"]["validation"].get("dssp")
        if dssp and not _resolve_executable(dssp):
            errors.append(f"DSSP executable was not found: {dssp}")
    docker_validation = cfg["tools"]["validation"].get("molprobity_docker", {})
    if require_runtime and docker_validation.get("enabled"):
        runtime = _resolve_executable(docker_validation.get("runtime", "docker"))
        image = docker_validation.get("image")
        if not runtime:
            errors.append("MolProbity Docker validation is enabled but Docker was not found")
        elif not image:
            errors.append("MolProbity Docker validation is enabled but no image is configured")
        else:
            try:
                probe = subprocess.run(
                    [runtime, "image", "inspect", str(image)],
                    text=True,
                    capture_output=True,
                    check=False,
                    timeout=30,
                )
                if probe.returncode:
                    errors.append(f"MolProbity Docker image was not found: {image}")
            except (OSError, subprocess.TimeoutExpired) as exc:
                errors.append(f"MolProbity Docker image probe failed: {exc}")
    if require_runtime and cfg["refinement"].get("enabled"):
        if (
            cfg["refinement"]["pdbfixer"].get("enabled")
            and importlib.util.find_spec("pdbfixer") is None
        ):
            errors.append(
                "PDBFixer refinement is enabled but pdbfixer is not importable"
            )
        if cfg["refinement"]["openmm"].get("enabled"):
            if not cfg["tools"]["openmm"].get("enabled"):
                errors.append(
                    "OpenMM refinement is enabled but tools.openmm.enabled is false"
                )
            elif importlib.util.find_spec("openmm") is None:
                errors.append(
                    "OpenMM refinement is enabled but openmm is not importable"
                )
    modeller = cfg["tools"]["modeller"]
    if not modeller.get("enabled"):
        errors.append(
            "MODELLER must be enabled; no alternative modelling engine is substituted"
        )
    elif require_runtime:
        python = _resolve_executable(modeller.get("python_executable"))
        if not python:
            errors.append("tools.modeller.python_executable was not found")
        key_name = modeller.get("license_key_env")
        key_is_set = not key_name or bool(os.environ.get(key_name))
        if key_name and not key_is_set:
            errors.append(
                f"MODELLER license environment variable {key_name} is not set"
            )
        if python and key_is_set:
            probe = subprocess.run(
                [
                    python,
                    "-c",
                    "import modeller; from modeller import info; print(info.version)",
                ],
                text=True,
                capture_output=True,
                check=False,
            )
            if probe.returncode:
                errors.append(
                    f"MODELLER is not importable by {python}: {probe.stderr.strip() or probe.stdout.strip()}"
                )
    return errors


def capability_report(cfg: dict) -> list[dict]:
    probes = {
        "blastp": (cfg["tools"]["blastp"].get("executable"), ["-version"]),
        "mmseqs": (cfg["tools"]["mmseqs"].get("executable"), ["version"]),
        "hhsearch": (cfg["tools"]["hhsearch"].get("executable"), ["-h"]),
        "mafft": (cfg["tools"]["mafft"].get("executable"), ["--version"]),
        "dssp": (cfg["tools"]["validation"].get("dssp"), ["--version"]),
        "tmalign": (cfg["tools"]["validation"].get("tmalign"), ["-h"]),
        "usalign": (cfg["tools"]["validation"].get("usalign"), ["-h"]),
        "molprobity": (
            cfg["tools"]["validation"].get("molprobity") or "molprobity",
            ["--help"],
        ),
        "phenix_molprobity": (
            cfg["tools"]["validation"].get("phenix_molprobity") or "phenix.molprobity",
            ["--help"],
        ),
    }
    rows = []
    for name, (configured, args) in probes.items():
        executable = _resolve_executable(configured)
        version = None
        if executable:
            try:
                result = subprocess.run(
                    [executable, *args],
                    text=True,
                    capture_output=True,
                    timeout=15,
                    check=False,
                )
                version = (
                    (result.stdout or result.stderr).strip().splitlines()[0][:300]
                    if (result.stdout or result.stderr)
                    else "available"
                )
            except Exception as exc:
                version = f"probe failed: {exc}"
        rows.append(
            {
                "capability": name,
                "available": bool(executable),
                "executable": executable,
                "version": version,
            }
        )
    docker_cfg = cfg["tools"]["validation"].get("molprobity_docker", {})
    runtime = _resolve_executable(docker_cfg.get("runtime", "docker"))
    image_name = docker_cfg.get("image")
    image_id = None
    if runtime and image_name:
        try:
            probe = subprocess.run(
                [runtime, "image", "inspect", image_name, "--format", "{{.Id}}"],
                text=True,
                capture_output=True,
                check=False,
                timeout=30,
            )
            if probe.returncode == 0:
                image_id = probe.stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            pass
    rows.append(
        {
            "capability": "molprobity:docker",
            "available": bool(runtime and image_id),
            "executable": runtime,
            "version": f"{image_name} ({image_id})" if image_id else None,
        }
    )
    for module in ("Bio", "pdbfixer", "openmm"):
        rows.append(
            {
                "capability": f"python:{module}",
                "available": importlib.util.find_spec(module) is not None,
                "executable": None,
                "version": None,
            }
        )
    modeller_python = _resolve_executable(
        cfg["tools"]["modeller"].get("python_executable")
    )
    modeller_version = None
    modeller_available = False
    key_name = cfg["tools"]["modeller"].get("license_key_env")
    if modeller_python and key_name and not os.environ.get(key_name):
        modeller_version = f"installed; set {key_name} to activate the personal license"
    elif modeller_python:
        try:
            result = subprocess.run(
                [
                    modeller_python,
                    "-c",
                    "import modeller; from modeller import info; print(info.version)",
                ],
                text=True,
                capture_output=True,
                timeout=30,
                check=False,
            )
            modeller_available = result.returncode == 0
            output = (result.stdout or result.stderr).strip().splitlines()
            modeller_version = output[-1][:300] if output else None
        except Exception as exc:
            modeller_version = f"probe failed: {exc}"
    rows.append(
        {
            "capability": "python:modeller",
            "available": modeller_available,
            "executable": modeller_python,
            "version": modeller_version,
        }
    )
    return rows
