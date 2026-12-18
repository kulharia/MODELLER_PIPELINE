"""Publication-ready, restart-safe scientific graphics for completed models."""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import DSSP, PDBParser, PPBuilder
from matplotlib.patches import Rectangle

from .reporting import write_csv
from .utils import atomic_write_json, atomic_write_text, dssp_input


COLORS = {
    "blue": "#2563EB",
    "green": "#16A34A",
    "amber": "#D97706",
    "red": "#DC2626",
    "purple": "#7C3AED",
    "slate": "#64748B",
    "light": "#E2E8F0",
}


def _load(path: Path) -> Any:
    return json.loads(path.read_text())


def _target_label(target_id: str) -> str:
    parts = target_id.split("_")
    if len(parts) >= 4 and parts[0] in {"sp", "tr"}:
        return f"{'_'.join(parts[2:])} ({parts[1]})"
    return target_id


def _save(fig, destination: Path, dpi: int) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.stem}.tmp{destination.suffix}")
    fig.savefig(
        temporary,
        dpi=dpi,
        bbox_inches="tight",
        facecolor="white",
        metadata={"Software": "automated_homology_modeller"},
    )
    plt.close(fig)
    temporary.replace(destination)


def _figure(title: str, subtitle: str, figsize=(10, 6)):
    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)
    fig.suptitle(title, fontsize=15, fontweight="bold")
    ax.set_title(subtitle, fontsize=9, color="#475569", pad=12)
    return fig, ax


def _rama_class(phi: float, psi: float) -> str:
    allowed = (-180 <= phi <= -30 and -100 <= psi <= 180) or (
        20 <= phi <= 120 and -20 <= psi <= 120
    )
    return "Broad allowed region" if allowed else "Gross heuristic outlier"


def _ramachandran_plot(
    model: Path, target_id: str, destination: Path, data_path: Path, dpi: int
) -> None:
    structure = PDBParser(QUIET=True).get_structure(target_id, str(model))
    rows = []
    for peptide in PPBuilder().build_peptides(structure):
        for residue, (phi, psi) in zip(peptide, peptide.get_phi_psi_list()):
            if phi is None or psi is None:
                continue
            phi_deg, psi_deg = math.degrees(phi), math.degrees(psi)
            rows.append(
                {
                    "chain": residue.parent.id,
                    "residue_number": residue.id[1],
                    "residue_name": residue.resname,
                    "phi_degrees": phi_deg,
                    "psi_degrees": psi_deg,
                    "classification": _rama_class(phi_deg, psi_deg),
                }
            )
    write_csv(data_path, rows)
    fig, ax = _figure(
        f"Ramachandran geometry — {_target_label(target_id)}",
        "Diagnostic broad regions; this is not a calibrated MolProbity/Phenix classification",
        (8, 7),
    )
    regions = [
        (-180, 45, 150, 135, "β / extended", "#DBEAFE"),
        (-160, -100, 130, 145, "right-handed α", "#DCFCE7"),
        (20, -20, 100, 140, "left-handed α", "#FEF3C7"),
    ]
    for x, y, width, height, label, color in regions:
        ax.add_patch(
            Rectangle((x, y), width, height, color=color, alpha=0.75, zorder=0)
        )
        ax.text(x + 5, y + height - 14, label, fontsize=8, color="#475569")
    for classification, color, marker in (
        ("Broad allowed region", COLORS["blue"], "o"),
        ("Gross heuristic outlier", COLORS["red"], "X"),
    ):
        chosen = [row for row in rows if row["classification"] == classification]
        ax.scatter(
            [row["phi_degrees"] for row in chosen],
            [row["psi_degrees"] for row in chosen],
            s=22 if marker == "o" else 42,
            marker=marker,
            c=color,
            edgecolors="white",
            linewidths=0.4,
            alpha=0.8,
            label=f"{classification} (n={len(chosen)})",
        )
    outliers = [row for row in rows if "outlier" in row["classification"]]
    label_step = max(1, math.ceil(len(outliers) / 8))
    offsets = [(5, 6), (5, -12), (-48, 6), (-48, -12)]
    for index, row in enumerate(outliers[::label_step][:8]):
        x_offset, y_offset = offsets[index % len(offsets)]
        ax.annotate(
            f"{row['chain']}:{row['residue_name']}{row['residue_number']}",
            (row["phi_degrees"], row["psi_degrees"]),
            xytext=(x_offset, y_offset),
            textcoords="offset points",
            fontsize=6,
            color="#7F1D1D",
        )
    ax.set(
        xlim=(-180, 180), ylim=(-180, 180), xlabel="φ (degrees)", ylabel="ψ (degrees)"
    )
    ax.set_xticks(np.arange(-180, 181, 60))
    ax.set_yticks(np.arange(-180, 181, 60))
    ax.grid(color="#CBD5E1", linewidth=0.5, alpha=0.6)
    ax.axhline(0, color="#94A3B8", linewidth=0.6)
    ax.axvline(0, color="#94A3B8", linewidth=0.6)
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    _save(fig, destination, dpi)


def _dssp_plot(
    model: Path,
    target_id: str,
    destination: Path,
    data_path: Path,
    dpi: int,
    dssp_executable: str | None,
) -> None:
    structure = PDBParser(QUIET=True).get_structure(target_id, str(model))
    model_object = next(structure.get_models())
    with dssp_input(model) as dssp_path:
        assignment = DSSP(
            model_object,
            str(dssp_path),
            dssp=dssp_executable or "mkdssp",
            file_type=(
                "MMCIF"
                if dssp_path.suffix.lower() in {".cif", ".mmcif"}
                else "PDB"
            ),
        )
    rows = []
    for key in assignment.keys():
        item = assignment[key]
        symbol = item[2] if item[2] != "-" else "C"
        rows.append(
            {
                "dssp_index": item[0],
                "chain": key[0],
                "residue_number": key[1][1],
                "amino_acid": item[1],
                "secondary_structure": symbol,
            }
        )
    write_csv(data_path, rows)
    groups = {
        "Helix (H/G/I/P)": {"H", "G", "I", "P"},
        "Sheet (E/B)": {"E", "B"},
        "Turn/bend (T/S)": {"T", "S"},
        "Coil": {"C"},
    }
    palette = {
        "Helix (H/G/I/P)": COLORS["red"],
        "Sheet (E/B)": COLORS["blue"],
        "Turn/bend (T/S)": COLORS["amber"],
        "Coil": COLORS["slate"],
    }
    labels = list(groups)
    counts = [
        sum(row["secondary_structure"] in groups[label] for row in rows)
        for label in labels
    ]
    fig, (track, pie) = plt.subplots(
        1,
        2,
        figsize=(12, 5.5),
        gridspec_kw={"width_ratios": [2.2, 1]},
        constrained_layout=True,
    )
    fig.suptitle(
        f"DSSP secondary structure — {_target_label(target_id)}", fontsize=15, fontweight="bold"
    )
    for index, row in enumerate(rows):
        group = next(
            label
            for label, codes in groups.items()
            if row["secondary_structure"] in codes
        )
        track.add_patch(Rectangle((index + 1, 0), 1, 1, color=palette[group]))
    track.set(xlim=(1, len(rows) + 1), ylim=(0, 1), xlabel="Residue index")
    track.set_yticks([])
    track.set_title("Residue-level DSSP assignment", fontsize=9, color="#475569")
    wedges, _, _ = pie.pie(
        counts,
        labels=None,
        autopct=lambda pct: f"{pct:.1f}%" if pct >= 3 else "",
        colors=[palette[label] for label in labels],
        startangle=90,
        wedgeprops={"edgecolor": "white", "linewidth": 1},
        textprops={"fontsize": 8},
    )
    pie.legend(
        wedges,
        [f"{label}: {count}" for label, count in zip(labels, counts)],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.18),
        fontsize=8,
        frameon=False,
    )
    pie.set_title("Secondary-structure composition", fontsize=10)
    _save(fig, destination, dpi)


def _template_plot(
    rows: list[dict], target_id: str, destination: Path, dpi: int
) -> None:
    labels = [f"{row.get('pdb_id')}:{row.get('chain_id')}" for row in rows]
    identity = [float(row.get("sequence_identity") or 0) for row in rows]
    coverage = [float(row.get("query_coverage") or 0) for row in rows]
    x = np.arange(len(rows))
    fig, ax = _figure(
        f"Template evidence — {_target_label(target_id)}",
        "Sequence identity and query coverage of selected structural templates",
        (9, 5.5),
    )
    width = 0.36
    ax.bar(
        x - width / 2,
        identity,
        width,
        label="Sequence identity",
        color=COLORS["purple"],
    )
    ax.bar(x + width / 2, coverage, width, label="Query coverage", color=COLORS["blue"])
    ax.set(xticks=x, xticklabels=labels, ylabel="Percent", ylim=(0, 105))
    ax.grid(axis="y", color="#CBD5E1", linewidth=0.5)
    ax.legend(frameon=False)
    for position, value in zip(x - width / 2, identity):
        ax.text(position, value + 1.5, f"{value:.1f}", ha="center", fontsize=8)
    for position, value in zip(x + width / 2, coverage):
        ax.text(position, value + 1.5, f"{value:.1f}", ha="center", fontsize=8)
    _save(fig, destination, dpi)


def _energy_plot(rows: list[dict], target_id: str, destination: Path, dpi: int) -> None:
    labels = [
        row.get("model_id", f"model {index + 1}") for index, row in enumerate(rows)
    ]
    initial = [float(row["refinement"]["initial_energy_kj_mol"]) for row in rows]
    final = [float(row["refinement"]["final_energy_kj_mol"]) for row in rows]
    y = np.arange(len(rows))
    fig, ax = _figure(
        f"OpenMM energy minimization — {_target_label(target_id)}",
        "Energies compare states of the same model only; lower energy is not proof of structural accuracy",
        (10, 6),
    )
    for index in y:
        ax.plot(
            [initial[index], final[index]],
            [index, index],
            color="#94A3B8",
            linewidth=1.4,
        )
    ax.scatter(
        initial, y, color=COLORS["amber"], s=55, label="Before minimization", zorder=3
    )
    ax.scatter(
        final, y, color=COLORS["green"], s=55, label="After minimization", zorder=3
    )
    ax.axvline(0, color="#64748B", linewidth=0.7)
    ax.set(yticks=y, yticklabels=labels, xlabel="Potential energy (kJ/mol)")
    ax.grid(axis="x", color="#CBD5E1", linewidth=0.5)
    ax.legend(frameon=False)
    _save(fig, destination, dpi)


def _heatmap(
    matrix: np.ndarray,
    annotations: np.ndarray,
    row_labels: list[str],
    column_labels: list[str],
    title: str,
    subtitle: str,
    destination: Path,
    dpi: int,
) -> None:
    fig, ax = _figure(
        title,
        subtitle,
        (max(9, len(column_labels) * 1.25), max(5, len(row_labels) * 0.5)),
    )
    image = ax.imshow(matrix, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(
        np.arange(len(column_labels)), labels=column_labels, rotation=30, ha="right"
    )
    ax.set_yticks(np.arange(len(row_labels)), labels=row_labels)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            color = "white" if matrix[i, j] < 0.42 or matrix[i, j] > 0.78 else "black"
            ax.text(
                j,
                i,
                annotations[i, j],
                ha="center",
                va="center",
                fontsize=7,
                color=color,
            )
    colorbar = fig.colorbar(image, ax=ax, shrink=0.8)
    colorbar.set_label("Within-column normalized value")
    _save(fig, destination, dpi)


def _validation_heatmap(
    rows: list[dict], target_id: str, destination: Path, dpi: int
) -> None:
    fields = [
        ("sequence_coverage_pct", "Coverage % ↑", False),
        ("sequence_identity_pct", "Identity % ↑", False),
        ("severe_clash_count", "Clashes ↓", True),
        ("ramachandran_gross_outliers", "Rama outliers ↓", True),
        ("missing_sidechain_atom_count", "Missing sidechains ↓", True),
    ]
    raw = np.asarray(
        [[float(row.get(key) or 0) for key, _, _ in fields] for row in rows]
    )
    informative = [
        column for column in range(raw.shape[1]) if np.ptp(raw[:, column]) > 1e-12
    ]
    if informative:
        raw = raw[:, informative]
        fields = [fields[column] for column in informative]
    normalized = np.zeros_like(raw)
    for column in range(raw.shape[1]):
        low, high = raw[:, column].min(), raw[:, column].max()
        scaled = (
            0.5 if high == low else (raw[:, column] - low) / (high - low)
        )
        normalized[:, column] = 1 - scaled if fields[column][2] else scaled
    annotations = np.asarray([[f"{value:.1f}" for value in row] for row in raw])
    _heatmap(
        normalized,
        annotations,
        [f"M{index + 1:02d}" for index in range(len(rows))],
        [label for _, label, _ in fields],
        f"Structural validation comparison — {_target_label(target_id)}",
        "Only differing metrics are shown; text is raw and color is direction-normalized (yellow = better)",
        destination,
        dpi,
    )


def _ranking_heatmap(
    rows: list[dict],
    validation: list[dict],
    refinement: list[dict],
    loop_results: list[dict],
    target_id: str,
    destination: Path,
    dpi: int,
) -> None:
    components = list(rows[0].get("ranking_components", {}))
    values = np.asarray(
        [[float(row["ranking_components"][key]) for key in components] for row in rows]
    )
    informative = [
        index for index in range(values.shape[1]) if np.ptp(values[:, index]) > 1e-12
    ]
    if informative:
        values = values[:, informative]
        components = [components[index] for index in informative]
        annotations = np.asarray([[f"{value:.2f}" for value in row] for row in values])
        subtitle = (
            "Only ranking components that vary across candidates are shown; "
            "higher values contribute more strongly"
        )
    else:
        # A constant 0.5 matrix communicates no evidence. Fall back to genuinely
        # varying, correctly named candidate measurements without altering rank.
        loop_by_name = {str(x.get("name")): x for x in loop_results}
        refinement_by_id = {str(x.get("model_id")): x for x in refinement}
        validation_by_id = {str(x.get("model_id")): x for x in validation}
        raw_columns: list[tuple[str, list[float], bool]] = []
        molpdf = []
        rama = []
        final_energy = []
        for row in rows:
            base_id = str(row["model_id"]).removesuffix("_minimized")
            output_name = row.get("modeller_output_name")
            loop = loop_by_name.get(str(output_name), {})
            ref = refinement_by_id.get(base_id, row)
            val = validation_by_id.get(str(row["model_id"]), row)
            molpdf.append(float(loop.get("molpdf", row.get("molpdf", 0)) or 0))
            rama.append(float(val.get("ramachandran_gross_outliers", 0) or 0))
            final_energy.append(
                float((ref.get("refinement") or {}).get("final_energy_kj_mol", 0) or 0)
            )
        raw_columns.extend(
            [
                ("Loop objective (molpdf) ↓", molpdf, True),
                ("Heuristic Rama outliers ↓", rama, True),
                ("Final OpenMM energy ↓", final_energy, True),
            ]
        )
        raw_columns = [column for column in raw_columns if np.ptp(column[1]) > 1e-12]
        raw = np.asarray([column[1] for column in raw_columns], dtype=float).T
        normalized = np.zeros_like(raw)
        for index, (_, column, lower_is_better) in enumerate(raw_columns):
            low, high = min(column), max(column)
            scaled = (np.asarray(column) - low) / (high - low)
            normalized[:, index] = 1 - scaled if lower_is_better else scaled
        values = normalized
        components = [column[0] for column in raw_columns]
        annotations = np.asarray(
            [
                [
                    f"{raw[i, j]:.0f}" if abs(raw[i, j]) >= 100 else f"{raw[i, j]:.2f}"
                    for j in range(raw.shape[1])
                ]
                for i in range(raw.shape[0])
            ]
        )
        subtitle = (
            "Configured ranking components were invariant; this panel instead shows "
            "varying raw evidence (text), direction-normalized for color only"
        )
    _heatmap(
        values,
        annotations,
        [f"#{row['rank']} M{index + 1:02d}" for index, row in enumerate(rows)],
        [key.replace("_", " ") for key in components],
        f"Candidate-model evidence — {_target_label(target_id)}",
        subtitle,
        destination,
        dpi,
    )


def _status_plot(rows: list[dict], target_id: str, destination: Path, dpi: int) -> None:
    counts = Counter(row.get("validation_status", "UNKNOWN") for row in rows)
    palette = {
        "VALIDATED": COLORS["green"],
        "VALIDATED_WITH_CAUTION": COLORS["amber"],
        "FAILED_VALIDATION": COLORS["red"],
        "UNKNOWN": COLORS["slate"],
    }
    labels = list(counts)
    values = [counts[label] for label in labels]
    if len(labels) > 1:
        fig, ax = _figure(
            f"Validation outcome — {_target_label(target_id)}",
            "Candidate counts by validation class",
            (8, 5.5),
        )
        display = [label.replace("_", " ").title() for label in labels]
        bars = ax.barh(
            display,
            values,
            color=[palette.get(label, COLORS["slate"]) for label in labels],
        )
        ax.bar_label(bars, labels=[f"{x} model(s)" for x in values], padding=4)
        ax.set_xlabel("Number of candidate models")
        ax.set_xlim(0, max(values) * 1.25)
    else:
        # A one-slice pie is a colored circle, not an informative comparison.
        # Show per-model issue burden while stating the common status explicitly.
        labels_by_model = [str(row["model_id"]).replace("_minimized", "") for row in rows]
        rama = [int(row.get("ramachandran_gross_outliers", 0) or 0) for row in rows]
        clashes = [int(row.get("severe_clash_count", 0) or 0) for row in rows]
        y = np.arange(len(rows))
        fig, ax = _figure(
            f"Validation issue burden — {_target_label(target_id)}",
            f"All {len(rows)} candidates: {labels[0].replace('_', ' ').title()}; bars expose model-to-model differences",
            (10, max(5.5, len(rows) * 0.55)),
        )
        bars = ax.barh(y, rama, color=COLORS["amber"], label="Heuristic Ramachandran outliers")
        if any(clashes):
            ax.barh(y, clashes, left=rama, color=COLORS["red"], label="Severe clashes")
        ax.bar_label(bars, padding=3, fontsize=8)
        ax.set(yticks=y, yticklabels=labels_by_model, xlabel="Issue count")
        ax.invert_yaxis()
        ax.grid(axis="x", color="#CBD5E1", linewidth=0.5)
    _save(fig, destination, dpi)


def parse_molprobity_output(text: str) -> dict[str, float]:
    """Parse the stable human-readable summary emitted by phenix.molprobity."""
    patterns = {
        "clashscore": r"(?mi)^\s*(?:All-atom\s+)?Clashscore\s*(?:=|:)\s*([0-9.]+)",
        "ramachandran_outliers_pct": r"(?mi)^\s*Ramachandran outliers\s*(?:=|:)\s*([0-9.]+)\s*%?",
        "ramachandran_favored_pct": r"(?mi)^\s*(?:Ramachandran\s+)?favored\s*(?:=|:)\s*([0-9.]+)\s*%?",
        "rotamer_outliers_pct": r"(?mi)^\s*Rotamer outliers\s*(?:=|:)\s*([0-9.]+)\s*%?",
        "c_beta_deviations_pct": r"(?mi)^\s*C[- ]?beta Deviations\s*:\s*([0-9.]+)\s*%",
        "c_beta_deviation_count": r"(?mi)^\s*C[- ]?beta deviations\s*=\s*([0-9.]+)\s*$",
        "rms_bonds_angstrom": r"(?mi)^\s*RMS\(bonds\)\s*(?:=|:)\s*([0-9.]+)",
        "rms_angles_degrees": r"(?mi)^\s*RMS\(angles\)\s*(?:=|:)\s*([0-9.]+)",
        "molprobity_score": r"(?mi)^\s*MolProbity score\s*(?:=|:)\s*([0-9.]+)",
    }
    return {
        key: float(match.group(1))
        for key, pattern in patterns.items()
        if (match := re.search(pattern, text))
    }


def _docker_image_id(runtime: str, image: str) -> str | None:
    try:
        result = subprocess.run(
            [runtime, "image", "inspect", image, "--format", "{{.Id}}"],
            text=True,
            capture_output=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    return result.stdout.strip() if result.returncode == 0 else None


def _phenix_metrics(
    model: Path, directory: Path, config: dict
) -> tuple[dict, list[Path]]:
    validation_tools = config["tools"]["validation"]
    candidates = [
        (
            "phenix.molprobity",
            validation_tools.get("phenix_molprobity") or "phenix.molprobity",
        ),
        ("molprobity", validation_tools.get("molprobity") or "molprobity"),
    ]
    engine = None
    executable = None
    for candidate_engine, candidate in candidates:
        if resolved := shutil.which(candidate):
            engine, executable = candidate_engine, resolved
            break
    if not executable:
        docker_cfg = validation_tools.get("molprobity_docker", {})
        runtime = shutil.which(str(docker_cfg.get("runtime", "docker")))
        image = str(docker_cfg.get("image", ""))
        image_id = _docker_image_id(runtime, image) if runtime and image else None
        if not docker_cfg.get("enabled") or not runtime or not image_id:
            return {
                "status": "UNAVAILABLE",
                "reason": "no local MolProbity command or enabled, installed Docker image was found",
            }, []
        engine = "phenix.molprobity (Docker)"
        command = [
            runtime,
            "run",
            "--rm",
            "--user",
            f"{os.getuid()}:{os.getgid()}",
            "-v",
            f"{model.parent.resolve()}:/input:ro",
            "-v",
            f"{directory.resolve()}:/output",
            "-w",
            "/output",
            "--entrypoint",
            "/opt/molprobity/build/bin/phenix.molprobity",
            image,
            f"/input/{model.name}",
        ]
        executable = runtime
        provenance = {
            "execution": "docker",
            "runtime": runtime,
            "image": image,
            "image_id": image_id,
            "command": command,
        }
        timeout = int(
            docker_cfg.get("timeout_seconds", config["execution"]["timeout"])
        )
    else:
        command = [executable, str(model)]
        provenance = {
            "execution": "local",
            "executable": executable,
            "command": command,
        }
        timeout = int(config["execution"]["timeout"])
    try:
        result = subprocess.run(
            command,
            cwd=directory,
            text=True,
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raw = directory / "phenix_molprobity_output.txt"
        atomic_write_text(raw, (exc.stdout or "") + "\n" + (exc.stderr or ""))
        return {
            "status": "FAILED",
            "engine": engine,
            "reason": f"timed out after {timeout} seconds",
            "raw_output": str(raw),
            "provenance": provenance,
        }, [raw]
    raw = directory / "phenix_molprobity_output.txt"
    atomic_write_text(raw, result.stdout + "\n" + result.stderr)
    generated = [raw]
    for name in ("molprobity.out", "molprobity_coot.py"):
        path = directory / name
        if path.is_file():
            generated.append(path)
    if result.returncode:
        return {
            "status": "FAILED",
            "engine": engine,
            "returncode": result.returncode,
            "raw_output": str(raw),
            "provenance": provenance,
        }, generated
    text = result.stdout + "\n" + result.stderr
    metrics = parse_molprobity_output(text)
    return {
        "status": "COMPLETED",
        "engine": engine,
        "metrics": metrics,
        "raw_output": str(raw),
        "provenance": provenance,
    }, generated


def _phenix_plot(metrics: dict, target_id: str, destination: Path, dpi: int) -> None:
    values = metrics["metrics"]
    cards = [
        ("MolProbity score", "molprobity_score", "lower is better", ""),
        ("Clashscore", "clashscore", "clashes per 1,000 atoms", ""),
        ("Ramachandran favored", "ramachandran_favored_pct", "higher is better", "%"),
        ("Ramachandran outliers", "ramachandran_outliers_pct", "lower is better", "%"),
        ("Rotamer outliers", "rotamer_outliers_pct", "lower is better", "%"),
        ("Cβ deviations", "c_beta_deviations_pct", "lower is better", "%"),
    ]
    cards = [card for card in cards if card[1] in values]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.5), constrained_layout=True)
    fig.suptitle(
        f"MolProbity structural validation — {_target_label(target_id)}",
        fontsize=15,
        fontweight="bold",
    )
    fig.text(
        0.5,
        0.935,
        "Calibrated by phenix.molprobity; inspect the raw report for residue-level outliers. No diffraction data supplied.",
        ha="center",
        fontsize=8,
        color="#475569",
    )
    for ax, (label, key, note, suffix) in zip(axes.flat, cards):
        ax.set_facecolor("#F8FAFC")
        ax.text(0.5, 0.68, label, transform=ax.transAxes, ha="center", fontsize=10, color="#334155")
        ax.text(0.5, 0.42, f"{values[key]:.2f}{suffix}", transform=ax.transAxes, ha="center", fontsize=23, fontweight="bold", color=COLORS["purple"])
        ax.text(0.5, 0.17, note, transform=ax.transAxes, ha="center", fontsize=8, color="#64748B")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color("#CBD5E1")
    for ax in axes.flat[len(cards):]:
        ax.axis("off")
    _save(fig, destination, dpi)


def generate_publication_graphics(
    target_id: str,
    target_root: Path,
    directory: Path,
    config: dict,
) -> list[Path]:
    """Generate figures and a machine-readable manifest; return required outputs."""
    directory.mkdir(parents=True, exist_ok=True)
    dpi = int(config["reporting"].get("publication_image_dpi", 500))
    extension = str(config["reporting"].get("publication_image_format", "png")).lower()
    best_model = target_root / "final" / "best_model.pdb"
    selected = _load(target_root / "templates" / "selected_templates.json")
    refinement = _load(
        target_root / "refinement" / "energy_minimized" / "refinement_report.json"
    )
    validation = _load(target_root / "validation" / "validation_report.json")
    ranking = _load(target_root / "validation" / "model_ranking.json")
    loop_result_path = (
        target_root / "refinement" / "loop_refined" / "work" / "modeller_results.json"
    )
    loop_results = (
        _load(loop_result_path).get("outputs", []) if loop_result_path.is_file() else []
    )
    figures: list[dict] = []
    outputs: list[Path] = []

    def add(identifier: str, title: str, description: str, producer) -> None:
        path = directory / f"{identifier}.{extension}"
        producer(path)
        figures.append(
            {
                "id": identifier,
                "title": title,
                "description": description,
                "path": str(path),
                "dpi": dpi,
            }
        )
        outputs.append(path)

    rama_csv = directory / "ramachandran_points.csv"
    add(
        "01_ramachandran_plot",
        "Ramachandran geometry",
        "Backbone φ/ψ distribution using explicitly labelled broad diagnostic regions; not MolProbity calibrated.",
        lambda path: _ramachandran_plot(best_model, target_id, path, rama_csv, dpi),
    )
    outputs.append(rama_csv)
    dssp_csv = directory / "dssp_residue_assignments.csv"
    add(
        "02_dssp_secondary_structure",
        "DSSP secondary structure",
        "Residue-level DSSP track and secondary-structure composition.",
        lambda path: _dssp_plot(
            best_model,
            target_id,
            path,
            dssp_csv,
            dpi,
            config["tools"]["validation"].get("dssp"),
        ),
    )
    outputs.append(dssp_csv)
    add(
        "03_template_evidence",
        "Template evidence",
        "Identity and coverage for selected templates.",
        lambda path: _template_plot(selected, target_id, path, dpi),
    )
    add(
        "04_openmm_energy",
        "OpenMM minimization",
        "Potential energy before and after minimization for each candidate.",
        lambda path: _energy_plot(refinement, target_id, path, dpi),
    )
    add(
        "05_validation_heatmap",
        "Validation heatmap",
        "Cross-model comparison of raw validation metrics.",
        lambda path: _validation_heatmap(validation, target_id, path, dpi),
    )
    add(
        "06_ranking_heatmap",
        "Candidate-model evidence",
        "Informative ranking components, or varying raw evidence when configured components are invariant.",
        lambda path: _ranking_heatmap(
            ranking, validation, refinement, loop_results, target_id, path, dpi
        ),
    )
    add(
        "07_validation_status",
        "Validation status",
        "Validation outcome distribution across candidate models.",
        lambda path: _status_plot(validation, target_id, path, dpi),
    )

    phenix, phenix_outputs = _phenix_metrics(best_model, directory, config)
    outputs.extend(phenix_outputs)
    if phenix.get("status") == "COMPLETED" and phenix.get("metrics"):
        add(
            "08_molprobity_phenix_summary",
            "MolProbity/Phenix summary",
            "Calibrated structural validation metrics parsed from phenix.molprobity.",
            lambda path: _phenix_plot(phenix, target_id, path, dpi),
        )
    external_status = directory / "external_validation_status.json"
    atomic_write_json(external_status, {"phenix_molprobity": phenix})
    outputs.append(external_status)
    manifest = directory / "publication_graphics_manifest.json"
    atomic_write_json(
        manifest,
        {
            "target_id": target_id,
            "status": "COMPLETED",
            "image_format": extension,
            "dpi": dpi,
            "figures": figures,
            "external_validation": {"phenix_molprobity": phenix},
            "scientific_caution": "Graphics summarize predictions; they are not experimental validation. The diagnostic Ramachandran plot is not a MolProbity substitute.",
        },
    )
    return [manifest, *outputs]
