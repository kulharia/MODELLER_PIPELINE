import pytest

from automated_homology_modeller import modelling


def test_modeller_failure_is_not_substituted(monkeypatch, tmp_path):
    template = tmp_path / "1ABC_A.pdb"
    template.write_text("ATOM\n")
    alignment = tmp_path / "a.pir"
    alignment.write_text(">P1;T\nsequence:T::::::::\nA*\n")

    def fail(*args, **kwargs):
        raise RuntimeError("MODELLER crashed")

    monkeypatch.setattr(modelling, "run_command", fail)
    cfg = {
        "loop_refinement": {"models_to_refine": 2, "refinement_level": "slow"},
        "modelling": {
            "models_per_target": 2,
            "assess_methods": ["DOPE"],
            "optimization_level": "normal",
            "random_seed": -1,
        },
        "tools": {"modeller": {"python_executable": "python"}},
        "execution": {"timeout": 30},
    }
    with pytest.raises(RuntimeError, match="MODELLER crashed"):
        modelling.run_modeller(
            "T",
            [{"modeller_template_pdb": str(template)}],
            alignment,
            tmp_path / "models",
            cfg,
        )
    assert (tmp_path / "models" / "modeller_job.json").is_file()
    assert not list((tmp_path / "models").glob("model_*.pdb"))
