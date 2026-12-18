"""Sequence/structure, atom-completeness, clash, backbone, and DSSP metrics."""

from __future__ import annotations

import hashlib
import logging
import math
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.PDB import DSSP, PDBParser, PPBuilder
from Bio.PDB.Polypeptide import protein_letters_3to1
from scipy.spatial import cKDTree

from .reporting import write_csv
from .publication_graphics import _phenix_metrics
from .utils import atomic_write_json, dssp_input

BACKBONE = {"N", "CA", "C", "O"}
SIDECHAIN_HEAVY = {
    "ALA": {"CB"},
    "ARG": {"CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"CB", "CG", "OD1", "ND2"},
    "ASP": {"CB", "CG", "OD1", "OD2"},
    "CYS": {"CB", "SG"},
    "GLN": {"CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"CB", "CG", "CD", "OE1", "OE2"},
    "GLY": set(),
    "HIS": {"CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"},
    "LEU": {"CB", "CG", "CD1", "CD2"},
    "LYS": {"CB", "CG", "CD", "CE", "NZ"},
    "MET": {"CB", "CG", "SD", "CE"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"CB", "CG", "CD"},
    "SER": {"CB", "OG"},
    "THR": {"CB", "OG1", "CG2"},
    "TRP": {"CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"CB", "CG1", "CG2"},
}


def structure_sequence(structure) -> tuple[str, list]:
    sequence, residues = [], []
    for residue in structure.get_residues():
        if residue.id[0] != " ":
            continue
        code = protein_letters_3to1.get(residue.resname.upper())
        if code:
            sequence.append(code)
            residues.append(residue)
    return "".join(sequence), residues


def correspondence(target: str, model: str) -> dict:
    aligner = Align.PairwiseAligner(
        mode="global",
        match_score=2,
        mismatch_score=-1,
        open_gap_score=-6,
        extend_gap_score=-0.5,
    )
    alignment = aligner.align(target, model)[0]
    mapped = set()
    identities = 0
    aligned = 0
    for (ta, tb), (ma, mb) in zip(alignment.aligned[0], alignment.aligned[1]):
        length = min(tb - ta, mb - ma)
        for offset in range(length):
            mapped.add(int(ta + offset))
            aligned += 1
            identities += int(target[ta + offset] == model[ma + offset])
    return {
        "target_length": len(target),
        "model_sequence_length": len(model),
        "aligned_residues": aligned,
        "sequence_coverage_pct": 100 * aligned / len(target) if target else 0,
        "sequence_identity_pct": 100 * identities / aligned if aligned else 0,
        "missing_target_positions": [
            i + 1 for i in range(len(target)) if i not in mapped
        ],
        "alignment_score": float(alignment.score),
    }


def _rama_metrics(structure) -> dict:
    values = [
        (phi, psi)
        for peptide in PPBuilder().build_peptides(structure)
        for phi, psi in peptide.get_phi_psi_list()
        if phi is not None and psi is not None
    ]
    if not values:
        return {"ramachandran_evaluable": 0, "ramachandran_gross_outliers": None}
    outliers = 0
    for phi, psi in values:
        degrees = (math.degrees(phi), math.degrees(psi))
        allowed = (-180 <= degrees[0] <= -30 and -100 <= degrees[1] <= 180) or (
            20 <= degrees[0] <= 120 and -20 <= degrees[1] <= 120
        )
        outliers += int(not allowed)
    return {
        "ramachandran_evaluable": len(values),
        "ramachandran_gross_outliers": outliers,
        "ramachandran_method": "broad heuristic regions; use MolProbity for calibrated favored/outlier percentages",
    }


def assess_model(path: Path, target: str, dssp_executable: str | None = None) -> dict:
    structure = PDBParser(QUIET=True).get_structure(path.stem, str(path))
    sequence, residues = structure_sequence(structure)
    missing_backbone = []
    missing_sidechain = []
    coords = []
    keys = []
    for residue in residues:
        chain = residue.parent.id
        number = residue.id[1]
        atoms = {atom.name for atom in residue}
        absent_backbone = sorted(BACKBONE - atoms)
        absent_sidechain = sorted(SIDECHAIN_HEAVY.get(residue.resname, set()) - atoms)
        if absent_backbone:
            missing_backbone.append(f"{chain}:{number}:{'/'.join(absent_backbone)}")
        if absent_sidechain:
            missing_sidechain.append(f"{chain}:{number}:{'/'.join(absent_sidechain)}")
        for atom in residue:
            if atom.element != "H":
                coords.append(atom.coord)
                keys.append((chain, number, atom.name))
    clashes = 0
    if coords:
        for first, second in cKDTree(np.asarray(coords)).query_pairs(1.6):
            a, b = keys[first], keys[second]
            if a[:2] == b[:2]:
                continue
            if a[0] == b[0] and abs(a[1] - b[1]) <= 1:
                continue
            clashes += 1
    dssp_status = "NOT_CONFIGURED"
    secondary = {}
    if dssp_executable:
        try:
            model = next(structure.get_models())
            with dssp_input(path) as dssp_path:
                assignment = DSSP(
                    model,
                    str(dssp_path),
                    dssp=dssp_executable,
                    file_type=(
                        "MMCIF"
                        if dssp_path.suffix.lower() in {".cif", ".mmcif"}
                        else "PDB"
                    ),
                )
            for item in assignment:
                symbol = item[2] if item[2] != "-" else "coil"
                secondary[symbol] = secondary.get(symbol, 0) + 1
            dssp_status = "COMPLETED"
        except Exception as exc:
            dssp_status = f"FAILED: {exc}"
    return {
        "model_id": path.stem,
        "pdb_path": str(path),
        "structure_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "chain_count": len(list(structure.get_chains())),
        "coordinate_residue_count": len(residues),
        "missing_backbone_atom_count": len(missing_backbone),
        "missing_backbone_atoms": missing_backbone,
        "missing_sidechain_atom_count": len(missing_sidechain),
        "missing_sidechain_atoms": missing_sidechain,
        "severe_clash_count": clashes,
        "dssp_status": dssp_status,
        "secondary_structure_counts": secondary,
        **_rama_metrics(structure),
        **correspondence(target, sequence),
    }


def validate_models(
    models: list[dict], target: str, directory: Path, config: dict
) -> list[dict]:
    rows = []
    logger = logging.getLogger("homology_modeller.validation")
    dssp = (
        config["tools"]["validation"].get("dssp")
        if config["validation"]["check_secondary_structure"]
        else None
    )
    for index, model in enumerate(models, 1):
        logger.info("Validation and MolProbity: candidate %d/%d (%s)", index, len(models), model["model_id"])
        metrics = assess_model(Path(model["pdb_path"]), target, dssp)
        molprobity_dir = directory / "molprobity" / model["model_id"]
        molprobity_dir.mkdir(parents=True, exist_ok=True)
        molprobity, _ = _phenix_metrics(Path(model["pdb_path"]), molprobity_dir, config)
        metrics["molprobity"] = molprobity
        critical = []
        if (
            metrics["sequence_coverage_pct"]
            < config["validation"]["minimum_sequence_coverage"]
        ):
            critical.append("insufficient sequence coverage")
        if (
            config["selection"]["require_sequence_match"]
            and metrics["sequence_identity_pct"]
            < config["validation"]["minimum_sequence_identity"]
        ):
            critical.append("sequence mismatch")
        if metrics["missing_backbone_atom_count"]:
            critical.append("missing backbone atoms")
        if (
            metrics["severe_clash_count"]
            > config["validation"]["maximum_severe_clashes"]
        ):
            critical.append("excess severe clashes")
        caution = []
        if metrics["missing_sidechain_atom_count"]:
            caution.append("missing side-chain atoms")
        if metrics["ramachandran_gross_outliers"]:
            caution.append("gross backbone outliers")
        status = (
            "FAILED_VALIDATION"
            if critical
            else ("VALIDATED_WITH_CAUTION" if caution else "VALIDATED")
        )
        rows.append(
            {
                **model,
                **metrics,
                "validation_status": status,
                "critical_issues": critical,
                "cautions": caution,
            }
        )
    atomic_write_json(directory / "validation_report.json", rows)
    write_csv(
        directory / "geometry_report.csv",
        [
            {k: v for k, v in row.items() if not isinstance(v, (dict, list))}
            for row in rows
        ],
    )
    return rows
