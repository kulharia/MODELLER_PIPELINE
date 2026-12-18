"""RCSB retrieval, coordinate-chain assessment, and transparent selection."""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import protein_letters_3to1

from .reporting import write_csv
from .utils import atomic_write_json


class ChainSelect(Select):
    def __init__(self, chain_id: str):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return int(chain.id == self.chain_id)


def _first(data: dict, key: str):
    value = data.get(key)
    if isinstance(value, list):
        return value[0] if value else None
    return value


def _values(data: dict, key: str) -> list:
    value = data.get(key, [])
    return value if isinstance(value, list) else [value]


def _number(value):
    try:
        return float(value) if value not in (None, "?", ".") else None
    except (ValueError, TypeError):
        return None


def download_cif(pdb_id: str, destination: Path, timeout: int = 120) -> Path:
    if destination.is_file() and destination.stat().st_size > 100:
        return destination
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
    request = urllib.request.Request(
        url, headers={"User-Agent": "automated-homology-modeller/0.1"}
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            content = response.read()
    except (urllib.error.URLError, TimeoutError) as exc:
        raise RuntimeError(f"RCSB download failed for {pdb_id}: {exc}") from exc
    if len(content) < 100 or not content.lstrip().startswith(b"data_"):
        raise RuntimeError(f"RCSB returned an invalid mmCIF file for {pdb_id}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(".cif.partial")
    temporary.write_bytes(content)
    temporary.replace(destination)
    return destination


def download_pdb(pdb_id: str, destination: Path, timeout: int = 120) -> Path:
    """Download the legacy PDB representation when explicitly requested."""
    if destination.is_file() and destination.stat().st_size > 100:
        return destination
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    request = urllib.request.Request(
        url, headers={"User-Agent": "automated-homology-modeller/0.1"}
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            content = response.read()
    except (urllib.error.URLError, TimeoutError) as exc:
        raise RuntimeError(f"RCSB PDB download failed for {pdb_id}: {exc}") from exc
    if len(content) < 100 or not any(
        line.startswith((b"ATOM  ", b"HETATM")) for line in content.splitlines()
    ):
        raise RuntimeError(f"RCSB returned an invalid PDB file for {pdb_id}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(".pdb.partial")
    temporary.write_bytes(content)
    temporary.replace(destination)
    return destination


def chain_sequence(
    structure, requested_chain: str | None
) -> tuple[str, str, list[dict]]:
    model = next(structure.get_models())
    chains = (
        [requested_chain]
        if requested_chain and requested_chain in model
        else [c.id for c in model]
    )
    best = ("", "", [])
    for chain_id in chains:
        sequence = []
        mapping = []
        for residue in model[chain_id]:
            if residue.id[0] != " ":
                continue
            one = protein_letters_3to1.get(residue.resname.upper())
            if not one:
                continue
            sequence.append(one)
            mapping.append(
                {
                    "sequence_position": len(sequence),
                    "chain_id": chain_id,
                    "residue_number": int(residue.id[1]),
                    "insertion_code": str(residue.id[2]).strip(),
                    "residue_name": residue.resname,
                }
            )
        if len(sequence) > len(best[0]):
            best = ("".join(sequence), chain_id, mapping)
    return best


def assess_template(cif_path: Path, candidate: dict, structures_dir: Path) -> dict:
    structures_dir.mkdir(parents=True, exist_ok=True)
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(candidate["pdb_id"], str(cif_path))
    sequence, chain, mapping = chain_sequence(structure, candidate.get("chain_id"))
    if not sequence:
        raise ValueError(
            f"no standard protein coordinates in {candidate['pdb_id']} chain {candidate.get('chain_id')}"
        )
    data = MMCIF2Dict(str(cif_path))
    resolution = _number(_first(data, "_refine.ls_d_res_high"))
    if resolution is None:
        resolution = _number(_first(data, "_em_3d_reconstruction.resolution"))
    method = _first(data, "_exptl.method")
    title = _first(data, "_struct.title")
    organism = _first(data, "_entity_src_nat.pdbx_organism_scientific") or _first(
        data, "_entity_src_gen.pdbx_gene_src_scientific_name"
    )
    polymer_sequences = [
        "".join(str(value).replace("\n", "").split())
        for value in _values(data, "_entity_poly.pdbx_seq_one_letter_code_can")
        if value not in (None, "?", ".")
    ]
    ligand_ids = sorted(
        {
            str(value)
            for value in _values(data, "_pdbx_entity_nonpoly.comp_id")
            if value not in (None, "?", ".")
        }
    )
    assembly_ids = [
        str(value)
        for value in _values(data, "_pdbx_struct_assembly.id")
        if value not in (None, "?", ".")
    ]
    assembly_details = [
        str(value)
        for value in _values(data, "_pdbx_struct_assembly.details")
        if value not in (None, "?", ".")
    ]
    unobserved_residue_count = len(
        [
            value
            for value in _values(data, "_pdbx_unobs_or_zero_occ_residues.auth_seq_id")
            if value not in (None, "?", ".")
        ]
    )
    pdb_path = structures_dir / f"{candidate['pdb_id']}_{chain}.pdb"
    io = PDBIO()
    io.set_structure(structure)
    temporary_pdb = pdb_path.with_suffix(".pdb.tmp")
    io.save(str(temporary_pdb), ChainSelect(chain))
    temporary_pdb.replace(pdb_path)
    missing_internal = sum(
        1
        for a, b in zip(mapping, mapping[1:])
        if b["residue_number"] - a["residue_number"] > 1
    )
    return {
        **candidate,
        "chain_id": chain,
        "coordinate_sequence": sequence,
        "coordinate_residue_count": len(sequence),
        "resolution_angstrom": resolution,
        "experimental_method": method,
        "structure_title": title,
        "organism": organism,
        "deposited_polymer_sequences": polymer_sequences,
        "ligand_ids": ligand_ids,
        "biological_assembly_ids": assembly_ids,
        "biological_assembly_details": assembly_details,
        "reported_unobserved_residue_count": unobserved_residue_count,
        "internal_numbering_gaps": missing_internal,
        "chain_completeness": min(
            100.0,
            100.0
            * len(sequence)
            / max(1, candidate.get("subject_length") or len(sequence)),
        ),
        "original_cif": str(cif_path),
        "modeller_template_pdb": str(pdb_path),
        "residue_mapping": mapping,
        "biological_assembly_note": "MODELLER input is one asymmetric-unit chain; do not infer oligomeric validity from it",
        "ligand_note": "ligands are identified and retained in original mmCIF; chain-only MODELLER input excludes non-chain entities",
    }


def retrieve_and_assess(
    candidates: list[dict], directory: Path, config: dict
) -> list[dict]:
    structures = directory / "structures"
    structures.mkdir(parents=True, exist_ok=True)
    cache = Path(config["tools"]["pdb"]["download_directory"])
    rows = []
    for candidate in candidates:
        cif = download_cif(candidate["pdb_id"], cache / f"{candidate['pdb_id']}.cif")
        rows.append(assess_template(cif, candidate, structures))
    serializable = [
        {**r, "residue_mapping": json.dumps(r["residue_mapping"])} for r in rows
    ]
    write_csv(directory / "template_quality_report.csv", serializable)
    atomic_write_json(directory / "template_quality_report.json", rows)
    return rows


def select_templates(
    templates: list[dict], directory: Path, config: dict
) -> list[dict]:
    if not templates:
        raise ValueError("no structurally assessable template candidates")
    max_resolution = config["template_search"]["maximum_resolution_angstrom"]
    preferred_resolution = config["template_search"]["preferred_resolution_angstrom"]
    weights = config["selection"]["template_weights"]
    weight_total = sum(weights.values())
    for row in templates:
        identity = (row.get("sequence_identity") or 0) / 100.0
        coverage = (row.get("query_coverage") or 0) / 100.0
        completeness = (row.get("chain_completeness") or 0) / 100.0
        resolution = row.get("resolution_angstrom")
        if resolution is None:
            resolution_score = 0.5
        elif resolution <= preferred_resolution:
            resolution_score = 1.0
        else:
            denominator = max(0.001, max_resolution - preferred_resolution)
            resolution_score = max(0.0, (max_resolution - resolution) / denominator)
        profile = (row.get("hh_probability") or 0) / 100.0
        gap_penalty = min(1.0, (row.get("internal_numbering_gaps") or 0) / 10.0)
        row["score_components"] = {
            "coverage": coverage,
            "identity": identity,
            "coordinate_completeness": completeness,
            "resolution": resolution_score,
            "profile_evidence": profile,
            "numbering_continuity": 1.0 - gap_penalty,
        }
        row["template_score"] = round(
            sum(weights[name] * row["score_components"][name] for name in weights)
            / weight_total,
            6,
        )
    eligible = [
        r
        for r in templates
        if r.get("resolution_angstrom") is None
        or r["resolution_angstrom"] <= max_resolution
    ]
    if not eligible:
        eligible = templates
    ranked = sorted(eligible, key=lambda x: x["template_score"], reverse=True)
    multiple = (
        config["modelling"]["use_multiple_templates"]
        and config["template_search"]["allow_multiple_templates"]
    )
    count = min(3 if multiple else 1, len(ranked))
    selected = [ranked[0]]
    selected[0]["selection_reason"] = "highest normalized multi-criteria score"
    covered = set(
        range(
            int(ranked[0].get("query_start") or 1),
            int(ranked[0].get("query_end") or 0) + 1,
        )
    )
    for candidate in ranked[1:]:
        if len(selected) >= count:
            break
        interval = set(
            range(
                int(candidate.get("query_start") or 1),
                int(candidate.get("query_end") or 0) + 1,
            )
        )
        novel = len(interval - covered)
        if novel >= 10:
            candidate["selection_reason"] = (
                f"complementary coverage: {novel} additional target positions"
            )
        elif candidate["template_score"] >= 0.9 * ranked[0]["template_score"]:
            candidate["selection_reason"] = (
                "independent high-quality template with comparable coverage"
            )
        else:
            continue
        selected.append(candidate)
        covered.update(interval)
    for rank, row in enumerate(selected, 1):
        row["selection_rank"] = rank
    write_csv(
        directory / "selected_templates.csv",
        [
            {
                **r,
                "residue_mapping": json.dumps(r["residue_mapping"]),
                "score_components": json.dumps(r["score_components"]),
            }
            for r in selected
        ],
    )
    atomic_write_json(directory / "selected_templates.json", selected)
    return selected
