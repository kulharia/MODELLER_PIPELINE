from pathlib import Path
from types import SimpleNamespace

from automated_homology_modeller import alignment


def test_alignment_writes_pir_and_mapping(monkeypatch, tmp_path):
    def fake_run(command, timeout, stdout_path):
        source = Path(command[-1])
        stdout_path.write_text(source.read_text())
        return SimpleNamespace(stderr="")

    monkeypatch.setattr(alignment, "run_command", fake_run)
    pdb = tmp_path / "2RH1_A.pdb"
    pdb.write_text("placeholder")
    template = {
        "modeller_template_pdb": str(pdb),
        "coordinate_sequence": "ACDE",
        "chain_id": "A",
        "residue_mapping": [
            {
                "sequence_position": i,
                "chain_id": "A",
                "residue_number": i + 9,
                "insertion_code": "",
                "residue_name": "ALA",
            }
            for i in range(1, 5)
        ],
    }
    cfg = {
        "alignment": {
            "mafft_strategy": "auto",
            "minimum_coverage": 50,
            "maximum_internal_gap": 20,
        },
        "tools": {"mafft": {"executable": "mafft", "threads": 1}},
        "execution": {"threads": 1, "timeout": 30},
    }
    report = alignment.align_target(
        "T1", "ACDE", [template], tmp_path / "alignment", cfg
    )
    assert report["valid"] and report["target_coverage_pct"] == 100
    pir = (tmp_path / "alignment" / "modeller_alignment.pir").read_text()
    assert "structureX:2RH1_A:10:A:13:A" in pir
    assert ">P1;T1" in pir
