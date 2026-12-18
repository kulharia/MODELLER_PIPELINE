import yaml

from automated_homology_modeller.config import load_config, validate_config


def test_cli_input_override_and_all_errors(tmp_path):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">x\nACDE\n")
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "project": {"input_fasta": "missing.fa"},
                "tools": {
                    "blastp": {"database": None},
                    "modeller": {"python_executable": "missing-python"},
                },
            }
        )
    )
    cfg = load_config(config, input_override=str(fasta))
    errors = validate_config(cfg, require_runtime=True)
    assert any("tools.blastp.database" in x for x in errors)
    assert any("MODELLER" in x or "modeller" in x for x in errors)


def test_range_validation_collects_errors(tmp_path):
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {"execution": {"threads": 0}, "template_search": {"minimum_coverage": 101}}
        )
    )
    cfg = load_config(config)
    errors = validate_config(cfg, require_input=False, require_runtime=False)
    assert len(errors) >= 2


def test_output_override_creates_isolated_run_root(tmp_path):
    config = tmp_path / "config.yaml"
    config.write_text("{}\n")
    root = tmp_path / "chosen-output"
    cfg = load_config(config, output_override=str(root))
    project = cfg["project"]
    assert project["output_directory"] == str(root)
    assert project["work_directory"] == str(root / "work")
    assert project["cache_directory"] == str(root / "cache")
    assert project["log_directory"] == str(root / "logs")
    assert project["database"] == str(root / "database" / "pipeline_state.sqlite")
    assert cfg["tools"]["pdb"]["download_directory"] == str(
        root / "cache" / "pdb_templates"
    )
