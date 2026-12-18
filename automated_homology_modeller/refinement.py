"""PDBFixer preparation and harmonically restrained OpenMM minimization."""

from __future__ import annotations

import logging
from pathlib import Path

from .utils import atomic_copy, atomic_write_json


def _openmm_platform_candidates(config: dict) -> list[str]:
    """Return the requested OpenMM platforms in preference order."""
    openmm_tools = config["tools"]["openmm"]
    requested = str(openmm_tools.get("platform", "auto"))
    if requested.lower() != "auto":
        return [requested]
    candidates = openmm_tools.get("platform_priority", ["CUDA", "OpenCL", "CPU"])
    # Preserve order while avoiding duplicate attempts.
    return list(dict.fromkeys(str(name) for name in candidates))


def _openmm_platform_properties(name: str, config: dict) -> dict[str, str]:
    """Build only properties supported by the selected OpenMM backend."""
    openmm_tools = config["tools"]["openmm"]
    properties: dict[str, str] = {}
    if name == "CUDA":
        properties["DeviceIndex"] = str(openmm_tools.get("device_index", "0"))
        properties["Precision"] = str(openmm_tools.get("precision", "mixed"))
    elif name == "OpenCL":
        properties["Precision"] = str(openmm_tools.get("precision", "mixed"))
        # OpenMM needs both indices when multiple OpenCL platforms are present.
        # Without an explicit OpenCL platform, allow it to choose the first GPU.
        if openmm_tools.get("opencl_platform_index") is not None:
            properties["OpenCLPlatformIndex"] = str(
                openmm_tools["opencl_platform_index"]
            )
            properties["DeviceIndex"] = str(openmm_tools.get("device_index", "0"))
    elif name == "CPU" and openmm_tools.get("cpu_threads") is not None:
        properties["Threads"] = str(openmm_tools["cpu_threads"])
    return properties


def refine_model(source: Path, destination: Path, config: dict, loop_ranges=None) -> dict:
    if not config["refinement"]["enabled"]:
        atomic_copy(source, destination)
        return {
            "status": "SKIPPED_DISABLED",
            "source": str(source),
            "output": str(destination),
        }
    from openmm.app import PDBFile

    pdbfix_cfg = config["refinement"]["pdbfixer"]
    fixed_input = source
    if pdbfix_cfg.get("enabled"):
        from pdbfixer import PDBFixer

        fixer = PDBFixer(filename=str(source))
        fixer.findMissingResidues()
        if not pdbfix_cfg.get("add_missing_residues", False):
            fixer.missingResidues = {}
        fixer.findMissingAtoms()
        if pdbfix_cfg.get("add_missing_atoms"):
            fixer.addMissingAtoms()
        if pdbfix_cfg.get("add_hydrogens"):
            fixer.addMissingHydrogens(7.0)
        fixed_input = destination.with_suffix(".fixed.pdb")
        fixed_input.parent.mkdir(parents=True, exist_ok=True)
        fixed_temporary = fixed_input.with_suffix(fixed_input.suffix + ".tmp")
        with fixed_temporary.open("w") as handle:
            PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
        fixed_temporary.replace(fixed_input)
    openmm_cfg = config["refinement"]["openmm"]
    if not openmm_cfg.get("enabled") or not openmm_cfg.get("minimize_energy"):
        atomic_copy(fixed_input, destination)
        return {
            "status": "PREPARED_WITHOUT_MINIMIZATION",
            "source": str(source),
            "output": str(destination),
        }
    from openmm import CustomExternalForce, Platform, unit
    from openmm.app import ForceField, Modeller, Simulation, NoCutoff

    pdb = PDBFile(str(fixed_input))
    modeller = Modeller(pdb.topology, pdb.positions)
    ff = ForceField(config["tools"]["openmm"]["force_field"])
    system = ff.createSystem(
        modeller.topology, nonbondedMethod=NoCutoff, constraints=None
    )
    strength = float(openmm_cfg["restraint_strength"])
    restraint = CustomExternalForce("k*weight*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter(
        "k", strength * unit.kilojoule_per_mole / unit.nanometer**2
    )
    for parameter in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(parameter)
    restraint.addPerParticleParameter("weight")
    heavy = 0
    protein_type = config.get("protein_type", "TM")
    loop_ranges = loop_ranges or []
    for atom, position in zip(modeller.topology.atoms(), modeller.positions):
        if atom.element is not None and atom.element.symbol != "H":
            weight = 1.0
            if protein_type == "TM":
                number = int(atom.residue.id)
                in_loop = any(start <= number <= end for start, end in loop_ranges)
                weight = 0.1 if in_loop else (1.0 if atom.name in {"N", "CA", "C", "O"} else 0.25)
            restraint.addParticle(
                atom.index, [*position.value_in_unit(unit.nanometer), weight]
            )
            heavy += 1
    system.addForce(restraint)
    from openmm import LangevinMiddleIntegrator

    failures = []
    simulation = None
    selected_platform = None
    selected_properties = {}
    for platform_name in _openmm_platform_candidates(config):
        try:
            platform = Platform.getPlatformByName(platform_name)
            properties = _openmm_platform_properties(platform_name, config)
            integrator = LangevinMiddleIntegrator(
                300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds
            )
            simulation = Simulation(
                modeller.topology, system, integrator, platform, properties
            )
            selected_platform = platform_name
            selected_properties = properties
            break
        except Exception as exc:
            failures.append(f"{platform_name}: {type(exc).__name__}: {exc}")
    if simulation is None or selected_platform is None:
        raise RuntimeError(
            "no requested OpenMM platform could create a simulation context; "
            + "; ".join(failures)
        )
    simulation.context.setPositions(modeller.positions)
    initial = (
        simulation.context.getState(getEnergy=True)
        .getPotentialEnergy()
        .value_in_unit(unit.kilojoule_per_mole)
    )
    # OpenMM defines minimizer tolerance as a force (energy/distance). Accept
    # the old key for existing configs, but interpret its numeric value using
    # the physically correct units.
    force_tolerance = float(
        openmm_cfg.get(
            "force_tolerance_kj_mol_nm",
            openmm_cfg.get("energy_tolerance_kj_mol", 10.0),
        )
    )
    simulation.minimizeEnergy(
        tolerance=force_tolerance * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=int(openmm_cfg["maximum_iterations"]),
    )
    if protein_type == "TM":
        simulation.context.setParameter("k", strength * 0.2)
        simulation.minimizeEnergy(
            tolerance=force_tolerance * unit.kilojoule_per_mole / unit.nanometer,
            maxIterations=int(openmm_cfg["maximum_iterations"]),
        )
    state = simulation.context.getState(getPositions=True, getEnergy=True)
    final = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    with temporary.open("w") as handle:
        PDBFile.writeFile(modeller.topology, state.getPositions(), handle, keepIds=True)
    temporary.replace(destination)
    return {
        "status": "COMPLETED",
        "source": str(source),
        "output": str(destination),
        "initial_energy_kj_mol": initial,
        "final_energy_kj_mol": final,
        "restraint_strength_kj_mol_nm2": strength,
        "restrained_heavy_atoms": heavy,
        "protein_type": protein_type,
        "restraint_stages": [strength, strength * 0.2] if protein_type == "TM" else [strength],
        "maximum_iterations": openmm_cfg["maximum_iterations"],
        "force_tolerance_kj_mol_nm": force_tolerance,
        "openmm_platform": selected_platform,
        "openmm_platform_properties": selected_properties,
        "openmm_platform_failures": failures,
        "scientific_caution": "lower force-field energy is not evidence of greater structural accuracy",
    }


def refine_models(models: list[dict], directory: Path, config: dict) -> list[dict]:
    rows = []
    logger = logging.getLogger("homology_modeller.refinement")
    for index, row in enumerate(models, 1):
        logger.info("OpenMM refinement: candidate %d/%d (%s)", index, len(models), row["model_id"])
        destination = directory / f"{Path(row['pdb_path']).stem}_minimized.pdb"
        metadata = refine_model(Path(row["pdb_path"]), destination, config, row.get("loop_ranges"))
        rows.append({**row, "pdb_path": str(destination), "refinement": metadata})
    atomic_write_json(directory / "refinement_report.json", rows)
    return rows
