from concurrent.futures import ThreadPoolExecutor

from automated_homology_modeller.checkpoints import CheckpointManager


def create_manager(tmp_path):
    manager = CheckpointManager(tmp_path / "state.sqlite")
    manager.add_target("T1", "header", "ACDE", "digest", tmp_path / "results" / "T1")
    return manager


def test_checkpoint_resume_and_corruption(tmp_path):
    manager = create_manager(tmp_path)
    source = tmp_path / "in"
    output = tmp_path / "out"
    source.write_text("input")
    output.write_text("output")
    manager.start("T1", "INPUT_VALIDATED", "cfg", [source], {}, tmp_path / "log")
    assert manager.targets()[0]["status"] == "RUNNING"
    assert manager.targets()[0]["current_stage"] == "INPUT_VALIDATED"
    manager.complete("T1", "INPUT_VALIDATED", [output])
    assert manager.checkpoint_valid("T1", "INPUT_VALIDATED", "cfg") == (True, "valid")
    output.write_text("corrupt")
    valid, reason = manager.checkpoint_valid("T1", "INPUT_VALIDATED", "cfg")
    assert not valid and "checksum mismatch" in reason


def test_missing_output_and_config_change_invalidate(tmp_path):
    manager = create_manager(tmp_path)
    item = tmp_path / "item"
    item.write_text("x")
    manager.start("T1", "INPUT_VALIDATED", "cfg", [], {}, tmp_path / "log")
    manager.complete("T1", "INPUT_VALIDATED", [item])
    assert not manager.checkpoint_valid("T1", "INPUT_VALIDATED", "other")[0]
    item.unlink()
    assert "missing file" in manager.checkpoint_valid("T1", "INPUT_VALIDATED", "cfg")[1]


def test_automatic_recovery_preserves_completed_stage_after_config_change(tmp_path):
    manager = create_manager(tmp_path)
    item = tmp_path / "item"
    item.write_text("x")
    manager.start("T1", "INPUT_VALIDATED", "old-config", [], {}, tmp_path / "log")
    manager.complete("T1", "INPUT_VALIDATED", [item])

    first, decisions = manager.first_incomplete("T1", "new-config")

    assert first == "TEMPLATE_SEARCH_COMPLETED"
    assert "configuration changed" in decisions[0][1]


def test_invalidate_from_preserves_upstream(tmp_path):
    manager = create_manager(tmp_path)
    for stage in (
        "INPUT_VALIDATED",
        "TEMPLATE_SEARCH_COMPLETED",
        "TEMPLATES_RETRIEVED",
    ):
        output = tmp_path / stage
        output.write_text(stage)
        manager.start("T1", stage, "cfg", [], {}, tmp_path / "log")
        manager.complete("T1", stage, [output])
    manager.invalidate_from("T1", "TEMPLATE_SEARCH_COMPLETED")
    assert manager.checkpoint_valid("T1", "INPUT_VALIDATED", "cfg")[0]
    assert not manager.checkpoint_valid("T1", "TEMPLATE_SEARCH_COMPLETED", "cfg")[0]


def test_failed_retry_reset(tmp_path):
    manager = create_manager(tmp_path)
    manager.start("T1", "INPUT_VALIDATED", "cfg", [], {}, tmp_path / "log")
    manager.fail("T1", "INPUT_VALIDATED", "network", retryable=True)
    assert manager.retry_failed() == 1
    assert manager.targets()[0]["status"] == "PENDING"


def test_parallel_target_state_writes(tmp_path):
    manager = CheckpointManager(tmp_path / "parallel.sqlite")

    def add(index):
        manager.add_target(
            f"T{index}",
            f"header {index}",
            "ACDE",
            f"digest-{index}",
            tmp_path / f"T{index}",
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(add, range(12)))
    assert len(manager.targets()) == 12
