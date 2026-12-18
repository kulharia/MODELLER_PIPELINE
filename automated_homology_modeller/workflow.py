"""Stage orchestration, recovery decisions, provenance, and project summaries."""

from __future__ import annotations

import json
import logging
import signal
import threading
import traceback
from pathlib import Path

from Bio.PDB import MMCIFIO, PDBParser

from .alignment import align_target
from .checkpoints import CheckpointManager
from .config import capability_report
from .constants import STAGES
from .logging_setup import STAGE, TARGET, attach_target_log
from .modelling import loop_ranges_from_alignment, run_modeller, sidechain_stage
from .publication_graphics import generate_publication_graphics
from .ranking import rank_models
from .refinement import refine_models
from .reporting import execution_html, write_csv
from .sequence import TargetSequence, materialize_inputs, parse_fasta
from .template_search import search_templates
from .templates import assess_template, download_cif, download_pdb, select_templates
from .utils import atomic_copy, atomic_write_json, atomic_write_text, sha256_file
from .validation import validate_models

LOG = logging.getLogger("homology_modeller.workflow")


class PipelineInterrupted(RuntimeError):
    pass


class Workflow:
    def __init__(self, config: dict, logger: logging.Logger):
        self.config = config
        self.logger = logger
        project = config["project"]
        self.output = Path(project["output_directory"])
        self.work = Path(project["work_directory"])
        self.cache = Path(project["cache_directory"])
        self.log_dir = Path(project["log_directory"])
        for directory in (self.output, self.work, self.cache, self.log_dir):
            directory.mkdir(parents=True, exist_ok=True)
        self.state = CheckpointManager(Path(project["database"]))
        self._report_lock = threading.Lock()
        self.capabilities = capability_report(config)
        self.versions = {
            x["capability"]: x.get("version")
            or ("available" if x["available"] else "unavailable")
            for x in self.capabilities
        }
        atomic_write_json(self.output / "software_capabilities.json", self.capabilities)
        self.interrupted = False
        self._install_signal_handlers()
        # Reconstruct the HTML immediately when opening a completed, failed, or
        # interrupted run, even if no scientific stage is executed this time.
        self.write_live_report()

    def write_live_report(self) -> None:
        """Best-effort atomic dashboard update; reporting never breaks science."""
        if not self.config.get("reporting", {}).get("generate_html", True):
            return
        try:
            with self._report_lock:
                execution_html(
                    self.output / "execution_report.html",
                    [dict(row) for row in self.state.targets()],
                    checkpoints=[dict(row) for row in self.state.checkpoints()],
                    config=self.config,
                    output_root=self.output,
                    capabilities=self.capabilities,
                )
        except Exception:
            self.logger.warning("Could not update live HTML report", exc_info=True)

    def _install_signal_handlers(self) -> None:
        def handler(signum, _frame):
            self.interrupted = True
            raise PipelineInterrupted(f"received signal {signum}")

        try:  # registration is legal only in the main thread
            signal.signal(signal.SIGINT, handler)
            signal.signal(signal.SIGTERM, handler)
        except ValueError:
            pass

    def initialize_targets(self) -> list[TargetSequence]:
        targets, issues = parse_fasta(
            Path(self.config["project"]["input_fasta"]),
            self.config["sequence"]["ambiguous_residues"],
        )
        if not targets:
            raise ValueError("input contains no unique, valid target sequences")
        materialize_inputs(targets, issues, self.output)
        for target in targets:
            directory = self.output / target.target_id
            self.state.add_target(
                target.target_id,
                target.original_header,
                target.sequence,
                target.sequence_sha256,
                directory,
            )
        self.write_live_report()
        return targets

    def recovery_plan(self, target_id: str) -> tuple[str | None, list[tuple[str, str]]]:
        return self.state.first_incomplete(target_id, self.config["_config_hash"])

    def _checkpoint_stage(
        self, target: TargetSequence, stage: str, inputs: list[Path], action, outputs
    ) -> None:
        TARGET.set(target.target_id)
        STAGE.set(stage)
        stage_log = self.output / target.target_id / "logs" / f"{stage.lower()}.log"
        handler = attach_target_log(
            self.logger, stage_log, target=target.target_id, stage=stage
        )
        try:
            self.state.start(
                target.target_id,
                stage,
                self.config["_config_hash"],
                inputs,
                self.versions,
                stage_log,
            )
            self.write_live_report()
            self.logger.info("Starting stage; inputs=%s", [str(x) for x in inputs])
            action()
            paths = outputs() if callable(outputs) else outputs
            self.state.complete(target.target_id, stage, paths)
            self.write_live_report()
            self.logger.info("Completed stage; outputs=%s", [str(x) for x in paths])
        except PipelineInterrupted as exc:
            self.state.fail(target.target_id, stage, str(exc), retryable=True)
            self.write_live_report()
            raise
        except Exception as exc:
            trace = traceback.format_exc()
            atomic_write_text(stage_log.with_suffix(".error.log"), trace)
            retryable = isinstance(
                exc, (TimeoutError, ConnectionError, OSError)
            ) or isinstance(exc.__cause__, (TimeoutError, ConnectionError, OSError))
            current = self.state.targets(target.target_id)[0]
            if (
                retryable
                and current["retry_count"] + 1
                >= self.config["execution"]["max_retries"]
            ):
                retryable = False
            self.state.fail(
                target.target_id,
                stage,
                f"{type(exc).__name__}: {exc}",
                retryable=retryable,
            )
            self.write_live_report()
            self.logger.exception("Stage failed")
            raise
        finally:
            self.logger.removeHandler(handler)
            handler.close()

    def run_target(
        self,
        target: TargetSequence,
        *,
        from_stage: str | None = None,
        force_restart: bool = False,
    ) -> None:
        base = self.output / target.target_id
        target_handler = attach_target_log(
            self.logger, base / "logs" / "target.log", target=target.target_id
        )
        try:
            if force_restart:
                self.state.invalidate_from(target.target_id, "INPUT_VALIDATED")
            if from_stage:
                self.state.invalidate_from(target.target_id, from_stage)
            first, decisions = self.recovery_plan(target.target_id)
            for stage, status in decisions:
                self.logger.info("[RESUME] %s: %s", stage, status)
            if first is None:
                self.logger.info("Target already complete; no work required")
                self.write_live_report()
                return
            self.logger.info("[ACTION] Resuming from %s", first)
            start_index = STAGES.index(first)
            normalized = base / "input" / "normalized.fasta"
            original = base / "input" / "original.fasta"
            templates_dir = base / "templates"
            alignment_dir = base / "alignment"
            modelling_dir = base / "modelling"
            refinement_dir = base / "refinement"
            validation_dir = base / "validation"
            final_dir = base / "final"

            def should(stage):
                return STAGES.index(stage) >= start_index

            if should("INPUT_VALIDATED"):

                def input_action():
                    atomic_write_text(
                        original, f">{target.original_header}\n{target.sequence}\n"
                    )
                    atomic_write_text(
                        normalized, f">{target.target_id}\n{target.sequence}\n"
                    )

                self._checkpoint_stage(
                    target,
                    "INPUT_VALIDATED",
                    [Path(target.source_file)],
                    input_action,
                    [original, normalized],
                )

            search_json = templates_dir / "search_results.json"
            if should("TEMPLATE_SEARCH_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "TEMPLATE_SEARCH_COMPLETED",
                    [normalized],
                    lambda: search_templates(normalized, templates_dir, self.config),
                    [templates_dir / "search_results.csv", search_json],
                )
            candidates = json.loads(search_json.read_text())
            retrieved_json = templates_dir / "retrieved_templates.json"
            if should("TEMPLATES_RETRIEVED"):

                def retrieve():
                    rows = []
                    for candidate in candidates:
                        cif = download_cif(
                            candidate["pdb_id"],
                            Path(self.config["tools"]["pdb"]["download_directory"])
                            / f"{candidate['pdb_id']}.cif",
                        )
                        local = (
                            templates_dir / "structures" / f"{candidate['pdb_id']}.cif"
                        )
                        atomic_copy(cif, local)
                        row = {**candidate, "original_cif": str(local)}
                        if self.config["tools"]["pdb"]["preferred_format"] == "pdb":
                            pdb = download_pdb(
                                candidate["pdb_id"],
                                Path(self.config["tools"]["pdb"]["download_directory"])
                                / f"{candidate['pdb_id']}.pdb",
                            )
                            original_pdb = (
                                templates_dir
                                / "structures"
                                / f"{candidate['pdb_id']}.original.pdb"
                            )
                            atomic_copy(pdb, original_pdb)
                            row["original_pdb"] = str(original_pdb)
                        rows.append(row)
                    if not rows:
                        raise ValueError(
                            "template search returned no PDB-chain candidates"
                        )
                    atomic_write_json(retrieved_json, rows)

                self._checkpoint_stage(
                    target,
                    "TEMPLATES_RETRIEVED",
                    [search_json],
                    retrieve,
                    lambda: [
                        retrieved_json,
                        *[
                            Path(x["original_cif"])
                            for x in json.loads(retrieved_json.read_text())
                        ],
                        *[
                            Path(x["original_pdb"])
                            for x in json.loads(retrieved_json.read_text())
                            if x.get("original_pdb")
                        ],
                    ],
                )
            retrieved = json.loads(retrieved_json.read_text())
            quality_json = templates_dir / "template_quality_report.json"
            if should("TEMPLATES_ASSESSED"):

                def assess():
                    rows = [
                        assess_template(
                            Path(x["original_cif"]), x, templates_dir / "structures"
                        )
                        for x in retrieved
                    ]
                    atomic_write_json(quality_json, rows)
                    write_csv(
                        templates_dir / "template_quality_report.csv",
                        [
                            {
                                k: v
                                for k, v in row.items()
                                if not isinstance(v, (dict, list))
                            }
                            for row in rows
                        ],
                    )

                self._checkpoint_stage(
                    target,
                    "TEMPLATES_ASSESSED",
                    [retrieved_json, *[Path(x["original_cif"]) for x in retrieved]],
                    assess,
                    lambda: [
                        quality_json,
                        templates_dir / "template_quality_report.csv",
                        *[
                            Path(x["modeller_template_pdb"])
                            for x in json.loads(quality_json.read_text())
                        ],
                    ],
                )
            quality = json.loads(quality_json.read_text())
            selected_json = templates_dir / "selected_templates.json"
            if should("TEMPLATES_SELECTED"):
                self._checkpoint_stage(
                    target,
                    "TEMPLATES_SELECTED",
                    [quality_json],
                    lambda: select_templates(quality, templates_dir, self.config),
                    [selected_json, templates_dir / "selected_templates.csv"],
                )
            selected = json.loads(selected_json.read_text())
            pir = alignment_dir / "modeller_alignment.pir"
            alignment_report = alignment_dir / "alignment_report.json"
            if should("ALIGNMENT_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "ALIGNMENT_COMPLETED",
                    [
                        selected_json,
                        *[Path(x["modeller_template_pdb"]) for x in selected],
                    ],
                    lambda: align_target(
                        target.target_id,
                        target.sequence,
                        selected,
                        alignment_dir,
                        self.config,
                    ),
                    [
                        pir,
                        alignment_dir / "mafft_alignment.fasta",
                        alignment_dir / "residue_mapping.csv",
                        alignment_report,
                    ],
                )
            if should("ALIGNMENT_VALIDATED"):

                def alignment_validate():
                    report = json.loads(alignment_report.read_text())
                    if not report.get("valid"):
                        raise ValueError("alignment validation report is not valid")
                    atomic_write_json(
                        alignment_dir / "alignment_validated.json",
                        {"valid": True, "report_sha256": sha256_file(alignment_report)},
                    )

                self._checkpoint_stage(
                    target,
                    "ALIGNMENT_VALIDATED",
                    [pir, alignment_report],
                    alignment_validate,
                    [alignment_dir / "alignment_validated.json"],
                )
            model_json = modelling_dir / "model_scores.json"
            if should("MODELLING_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "MODELLING_COMPLETED",
                    [
                        pir,
                        selected_json,
                        *[Path(x["modeller_template_pdb"]) for x in selected],
                    ],
                    lambda: run_modeller(
                        target.target_id, selected, pir, modelling_dir, self.config
                    ),
                    lambda: [
                        model_json,
                        modelling_dir / "model_scores.csv",
                        *[
                            Path(x["pdb_path"])
                            for x in json.loads(model_json.read_text())
                        ],
                    ],
                )
            models = json.loads(model_json.read_text())
            loop_dir = refinement_dir / "loop_refined"
            loop_json = loop_dir / "model_scores.json"
            if should("LOOP_REFINEMENT_COMPLETED"):

                def loop_action():
                    if self.config["loop_refinement"]["enabled"]:
                        ranges = loop_ranges_from_alignment(
                            pir.with_name("mafft_alignment.fasta"), target.target_id
                        )
                        if not ranges:
                            raise RuntimeError(
                                "No target-specific insertions were found in the alignment; "
                                "cannot select loop residues automatically. Disable loop "
                                "refinement for this target or supply an alignment with "
                                "target-specific insertions."
                            )
                        ranked_starts = sorted(
                            models,
                            key=lambda row: row["dope_score"]
                            if isinstance(row.get("dope_score"), (int, float))
                            else float("inf"),
                        )[:3]
                        refined = []
                        for starting_model in ranked_starts:
                            self.logger.info(
                                "Loop refinement: starting model %s; making %d candidates",
                                starting_model["model_id"],
                                self.config["loop_refinement"]["models_to_refine"],
                            )
                            rows = run_modeller(
                                target.target_id,
                                selected,
                                pir,
                                loop_dir / starting_model["model_id"],
                                self.config,
                                mode="loop",
                                initial_model=Path(starting_model["pdb_path"]),
                                loop_ranges=ranges,
                            )
                            for row in rows:
                                row["initial_dope_score"] = starting_model["dope_score"]
                            refined.extend(rows)
                        atomic_write_json(loop_json, refined)
                        write_csv(loop_dir / "model_scores.csv", refined)
                    else:
                        copied = []
                        for row in models:
                            dest = loop_dir / Path(row["pdb_path"]).name
                            atomic_copy(Path(row["pdb_path"]), dest)
                            copied.append(
                                {
                                    **row,
                                    "pdb_path": str(dest),
                                    "loop_refinement": "SKIPPED_DISABLED",
                                }
                            )
                        atomic_write_json(loop_json, copied)
                        write_csv(loop_dir / "model_scores.csv", copied)

                self._checkpoint_stage(
                    target,
                    "LOOP_REFINEMENT_COMPLETED",
                    [model_json, pir],
                    loop_action,
                    lambda: [
                        loop_json,
                        loop_dir / "model_scores.csv",
                        *[
                            Path(x["pdb_path"])
                            for x in json.loads(loop_json.read_text())
                        ],
                    ],
                )
            loop_models = json.loads(loop_json.read_text())
            side_dir = refinement_dir / "sidechain_refined"
            side_json = side_dir / "sidechain_refinement.json"
            if should("SIDECHAIN_REFINEMENT_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "SIDECHAIN_REFINEMENT_COMPLETED",
                    [loop_json, *[Path(x["pdb_path"]) for x in loop_models]],
                    lambda: sidechain_stage(loop_models, side_dir, self.config),
                    lambda: [
                        side_json,
                        *[
                            Path(x["pdb_path"])
                            for x in json.loads(side_json.read_text())
                        ],
                    ],
                )
            side_models = json.loads(side_json.read_text())
            energy_dir = refinement_dir / "energy_minimized"
            refine_json = energy_dir / "refinement_report.json"
            if should("STRUCTURAL_REFINEMENT_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "STRUCTURAL_REFINEMENT_COMPLETED",
                    [side_json, *[Path(x["pdb_path"]) for x in side_models]],
                    lambda: refine_models(side_models, energy_dir, self.config),
                    lambda: [
                        refine_json,
                        *[
                            Path(x["pdb_path"])
                            for x in json.loads(refine_json.read_text())
                        ],
                    ],
                )
            refined = json.loads(refine_json.read_text())
            validation_json = validation_dir / "validation_report.json"
            if should("VALIDATION_COMPLETED"):
                self._checkpoint_stage(
                    target,
                    "VALIDATION_COMPLETED",
                    [refine_json, *[Path(x["pdb_path"]) for x in refined]],
                    lambda: validate_models(
                        refined, target.sequence, validation_dir, self.config
                    ),
                    [validation_json, validation_dir / "geometry_report.csv"],
                )
            validated = json.loads(validation_json.read_text())
            ranking_json = validation_dir / "model_ranking.json"
            if should("MODEL_RANKED"):
                self._checkpoint_stage(
                    target,
                    "MODEL_RANKED",
                    [validation_json],
                    lambda: rank_models(validated, validation_dir, self.config),
                    [ranking_json, validation_dir / "model_ranking.csv"],
                )
            ranking = json.loads(ranking_json.read_text())
            metadata = final_dir / "best_model_metadata.json"
            if should("FINAL_STRUCTURE_GENERATED"):

                def final_action():
                    best = next(x for x in ranking if x["eligible"])
                    final_dir.mkdir(parents=True, exist_ok=True)
                    atomic_copy(Path(best["pdb_path"]), final_dir / "best_model.pdb")
                    retained = []
                    eligible = [x for x in ranking if x["eligible"]]
                    for row in eligible[
                        : self.config["selection"]["retain_top_models"]
                    ]:
                        retained_path = (
                            final_dir / f"retained_rank_{row['rank']:03d}.pdb"
                        )
                        atomic_copy(Path(row["pdb_path"]), retained_path)
                        retained.append(str(retained_path))
                    structure = PDBParser(QUIET=True).get_structure(
                        target.target_id, str(final_dir / "best_model.pdb")
                    )
                    temporary = final_dir / ".best_model.cif.tmp"
                    io = MMCIFIO()
                    io.set_structure(structure)
                    io.save(str(temporary))
                    temporary.replace(final_dir / "best_model.cif")
                    atomic_write_json(
                        metadata,
                        {
                            "target_id": target.target_id,
                            "sequence_sha256": target.sequence_sha256,
                            "validation_status": best["validation_status"],
                            "model": best,
                            "retained_models": retained,
                            "templates": selected,
                            "alignment": str(pir),
                            "config_hash": self.config["_config_hash"],
                            "warning": "Predicted comparative model; not experimentally validated.",
                        },
                    )

                best_input = Path(next(x for x in ranking if x["eligible"])["pdb_path"])
                self._checkpoint_stage(
                    target,
                    "FINAL_STRUCTURE_GENERATED",
                    [ranking_json, best_input],
                    final_action,
                    [
                        final_dir / "best_model.pdb",
                        final_dir / "best_model.cif",
                        metadata,
                        *[
                            final_dir / f"retained_rank_{row['rank']:03d}.pdb"
                            for row in [x for x in ranking if x["eligible"]][
                                : self.config["selection"]["retain_top_models"]
                            ]
                        ],
                    ],
                )
            publication_dir = (
                self.output / "publication_ready_images" / target.target_id
            )
            publication_manifest = (
                publication_dir / "publication_graphics_manifest.json"
            )
            if should("PUBLICATION_GRAPHICS_COMPLETED"):
                publication_outputs: list[Path] = []

                def publication_action():
                    if self.config["reporting"].get(
                        "generate_publication_images", True
                    ):
                        publication_outputs.extend(
                            generate_publication_graphics(
                                target.target_id,
                                base,
                                publication_dir,
                                self.config,
                            )
                        )
                    else:
                        atomic_write_json(
                            publication_manifest,
                            {
                                "target_id": target.target_id,
                                "status": "SKIPPED_DISABLED",
                                "figures": [],
                            },
                        )
                        publication_outputs.append(publication_manifest)

                self._checkpoint_stage(
                    target,
                    "PUBLICATION_GRAPHICS_COMPLETED",
                    [
                        final_dir / "best_model.pdb",
                        metadata,
                        selected_json,
                        refine_json,
                        validation_json,
                        ranking_json,
                    ],
                    publication_action,
                    lambda: publication_outputs,
                )
            if should("COMPLETED"):
                completion = final_dir / "completion.json"
                self._checkpoint_stage(
                    target,
                    "COMPLETED",
                    [metadata, publication_manifest],
                    lambda: atomic_write_json(
                        completion,
                        {"target_id": target.target_id, "status": "COMPLETED"},
                    ),
                    [completion],
                )
        finally:
            self.logger.removeHandler(target_handler)
            target_handler.close()
            TARGET.set("-")
            STAGE.set("-")
            self.write_live_report()

    def write_project_reports(self) -> None:
        targets = [dict(x) for x in self.state.targets()]
        write_csv(
            self.output / "final_structure_manifest.csv",
            [
                {
                    "target_id": x["target_id"],
                    "status": x["status"],
                    "best_model": str(
                        self.output / x["target_id"] / "final" / "best_model.pdb"
                    )
                    if x["status"] == "COMPLETED"
                    else None,
                }
                for x in targets
            ],
        )
        failed = [x for x in targets if x["status"].startswith("FAILED")]
        write_csv(self.output / "failed_targets.csv", failed)
        rankings = []
        for target in targets:
            path = (
                self.output / target["target_id"] / "validation" / "model_ranking.json"
            )
            if path.is_file():
                rankings.extend(
                    {"target_id": target["target_id"], **row}
                    for row in json.loads(path.read_text())
                )
        write_csv(
            self.output / "all_models_ranking.csv",
            [
                {k: v for k, v in x.items() if not isinstance(v, (dict, list))}
                for x in rankings
            ],
        )
        summary = {
            "targets": targets,
            "completed": sum(x["status"] == "COMPLETED" for x in targets),
            "failed": len(failed),
            "config_hash": self.config["_config_hash"],
            "scientific_caution": "Model quality is template- and alignment-dependent; validation is not experimental confirmation.",
        }
        atomic_write_json(self.output / "pipeline_summary.json", summary)
        image_manifests = []
        for target in targets:
            manifest = (
                self.output
                / "publication_ready_images"
                / target["target_id"]
                / "publication_graphics_manifest.json"
            )
            if manifest.is_file():
                image_manifests.append(json.loads(manifest.read_text()))
        atomic_write_json(
            self.output / "publication_ready_images" / "image_index.json",
            {"targets": image_manifests},
        )
        self.write_live_report()
