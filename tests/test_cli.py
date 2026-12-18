import logging
from types import SimpleNamespace

from automated_homology_modeller import cli


def test_failed_target_is_resumed_automatically(monkeypatch, tmp_path):
    config = {
        "project": {
            "log_directory": str(tmp_path / "logs"),
            "output_directory": str(tmp_path / "results"),
        },
        "execution": {
            "log_level": "INFO",
            "verbose": False,
            "force_restart": False,
            "parallel_targets": 1,
            "fail_fast": False,
        },
    }
    calls = []

    class FakeState:
        status = "FAILED_PERMANENT"

        def targets(self, _target=None):
            return [{"target_id": "T1", "status": self.status}]

    class FakeWorkflow:
        def __init__(self):
            self.output = tmp_path / "results"
            self.state = FakeState()

        def initialize_targets(self):
            return [SimpleNamespace(target_id="T1")]

        def run_target(self, target, **kwargs):
            calls.append((target.target_id, kwargs))
            self.state.status = "COMPLETED"

        def write_project_reports(self):
            pass

    workflow = FakeWorkflow()
    monkeypatch.setattr(cli, "load_config", lambda *args, **kwargs: config)
    monkeypatch.setattr(cli, "validate_config", lambda *args, **kwargs: [])
    monkeypatch.setattr(
        cli, "configure_logging", lambda *args, **kwargs: logging.getLogger("test")
    )
    monkeypatch.setattr(cli, "Workflow", lambda *args, **kwargs: workflow)

    result = cli.main(["--config", "config.yaml", "--input", "input.fasta"])

    assert result == 0
    assert calls == [("T1", {"from_stage": None, "force_restart": False})]
