from pathlib import Path

import yaml

from automated_homology_modeller.config import load_config
from automated_homology_modeller.logging_setup import configure_logging
from automated_homology_modeller.reporting import write_csv
from automated_homology_modeller.utils import (
    atomic_copy,
    atomic_write_json,
    atomic_write_text,
)
from automated_homology_modeller import workflow as workflow_module


PDB = """ATOM      1  N   ALA A   1      11.104  13.207   9.111  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.000  12.100   9.000  1.00 20.00           C
ATOM      3  C   ALA A   1      13.200  12.500   8.200  1.00 20.00           C
ATOM      4  O   ALA A   1      14.100  11.700   8.000  1.00 20.00           O
ATOM      5  CB  ALA A   1      11.300  10.900   8.400  1.00 20.00           C
TER
END
"""


def test_mocked_end_to_end_and_checksum_resume(monkeypatch, tmp_path):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">T1 target\nA\n")
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        yaml.safe_dump(
            {
                "project": {
                    "input_fasta": str(fasta),
                    "output_directory": str(tmp_path / "results"),
                    "work_directory": str(tmp_path / "work"),
                    "cache_directory": str(tmp_path / "cache"),
                    "log_directory": str(tmp_path / "logs"),
                    "database": str(tmp_path / "state.sqlite"),
                },
                "loop_refinement": {"enabled": False},
                    "sidechain_refinement": {"enabled": False},
                "refinement": {"enabled": False},
            }
        )
    )
    config = load_config(config_path)
    calls = {"search": 0, "align": 0, "model": 0}
    monkeypatch.setattr(workflow_module, "capability_report", lambda _cfg: [])

    def fake_search(_fasta, directory, _config):
        calls["search"] += 1
        rows = [
            {
                "pdb_id": "1ABC",
                "chain_id": "A",
                "sequence_identity": 100.0,
                "query_coverage": 100.0,
                "subject_length": 1,
                "method": "blastp",
            }
        ]
        write_csv(directory / "search_results.csv", rows)
        atomic_write_json(directory / "search_results.json", rows)
        return rows

    def fake_download(_pdb_id, destination):
        atomic_write_text(destination, "data_1ABC\n#\n" + ("x" * 120))
        return destination

    def fake_assess(cif, candidate, structures):
        pdb = structures / "1ABC_A.pdb"
        atomic_write_text(pdb, PDB)
        return {
            **candidate,
            "original_cif": str(cif),
            "modeller_template_pdb": str(pdb),
            "coordinate_sequence": "A",
            "resolution_angstrom": 2.0,
            "coordinate_residue_count": 1,
            "chain_completeness": 100.0,
            "internal_numbering_gaps": 0,
            "residue_mapping": [
                {
                    "sequence_position": 1,
                    "chain_id": "A",
                    "residue_number": 1,
                    "insertion_code": "",
                    "residue_name": "ALA",
                }
            ],
        }

    def fake_select(rows, directory, _config):
        selected = [
            {
                **rows[0],
                "selection_rank": 1,
                "template_score": 1.0,
                "score_components": {"coverage": 1.0},
            }
        ]
        atomic_write_json(directory / "selected_templates.json", selected)
        write_csv(
            directory / "selected_templates.csv", [{"pdb_id": "1ABC", "chain_id": "A"}]
        )
        return selected

    def fake_align(target_id, _sequence, _templates, directory, _config):
        calls["align"] += 1
        atomic_write_text(
            directory / "modeller_alignment.pir",
            f">P1;{target_id}\nsequence:{target_id}::::::::\nA*\n",
        )
        atomic_write_text(directory / "mafft_alignment.fasta", f">{target_id}\nA\n")
        write_csv(directory / "residue_mapping.csv", [{"alignment_column": 1}])
        report = {"valid": True, "target_coverage_pct": 100.0}
        atomic_write_json(directory / "alignment_report.json", report)
        return report

    def fake_model(_target_id, _templates, _pir, directory, _config, mode="model"):
        calls["model"] += 1
        pdb = directory / "model_001.pdb"
        atomic_write_text(pdb, PDB)
        rows = [
            {
                "model_id": "model_001",
                "pdb_path": str(pdb),
                "dope_score": -10.0,
                "ga341_score": [1.0],
                "modeller_version": "mock",
            }
        ]
        atomic_write_json(directory / "model_scores.json", rows)
        write_csv(directory / "model_scores.csv", rows)
        return rows

    def fake_refine(models, directory, _config):
        rows = []
        for row in models:
            pdb = directory / "model_001_minimized.pdb"
            atomic_copy(Path(row["pdb_path"]), pdb)
            rows.append({**row, "pdb_path": str(pdb), "refinement": {"status": "MOCK"}})
        atomic_write_json(directory / "refinement_report.json", rows)
        return rows

    def fake_validate(models, _target, directory, _config):
        rows = [
            {
                **models[0],
                "validation_status": "VALIDATED",
                "sequence_coverage_pct": 100.0,
                "sequence_identity_pct": 100.0,
                "severe_clash_count": 0,
                "missing_sidechain_atom_count": 0,
            }
        ]
        atomic_write_json(directory / "validation_report.json", rows)
        write_csv(directory / "geometry_report.csv", rows)
        return rows

    def fake_rank(models, directory, _config):
        rows = [{**models[0], "eligible": True, "rank": 1, "ranking_score": 1.0}]
        atomic_write_json(directory / "model_ranking.json", rows)
        write_csv(directory / "model_ranking.csv", rows)
        return rows

    def fake_graphics(target_id, _target_root, directory, _config):
        image = directory / "01_test.png"
        manifest = directory / "publication_graphics_manifest.json"
        atomic_write_text(image, "mock image")
        atomic_write_json(
            manifest,
            {
                "target_id": target_id,
                "status": "COMPLETED",
                "figures": [{"title": "Test", "path": str(image)}],
            },
        )
        return [manifest, image]

    monkeypatch.setattr(workflow_module, "search_templates", fake_search)
    monkeypatch.setattr(workflow_module, "download_cif", fake_download)
    monkeypatch.setattr(workflow_module, "assess_template", fake_assess)
    monkeypatch.setattr(workflow_module, "select_templates", fake_select)
    monkeypatch.setattr(workflow_module, "align_target", fake_align)
    monkeypatch.setattr(workflow_module, "run_modeller", fake_model)
    monkeypatch.setattr(workflow_module, "refine_models", fake_refine)
    monkeypatch.setattr(workflow_module, "validate_models", fake_validate)
    monkeypatch.setattr(workflow_module, "rank_models", fake_rank)
    monkeypatch.setattr(workflow_module, "generate_publication_graphics", fake_graphics)

    pipeline = workflow_module.Workflow(
        config, configure_logging(tmp_path / "logs", verbose=False)
    )
    target = pipeline.initialize_targets()[0]
    pipeline.run_target(target)
    assert pipeline.state.targets()[0]["status"] == "COMPLETED"
    assert (tmp_path / "results" / "T1" / "final" / "best_model.cif").is_file()
    assert calls == {"search": 1, "align": 1, "model": 1}

    alignment_output = (
        tmp_path / "results" / "T1" / "alignment" / "mafft_alignment.fasta"
    )
    alignment_output.write_text("corrupted")
    pipeline.run_target(target)
    assert calls == {"search": 1, "align": 2, "model": 2}

    # A fully processed sequence is a no-op on ordinary reruns.
    pipeline.run_target(target)
    assert calls == {"search": 1, "align": 2, "model": 2}
