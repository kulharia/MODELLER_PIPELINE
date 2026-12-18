from pathlib import Path

import pytest

from automated_homology_modeller.sequence import materialize_inputs, parse_fasta


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_single_and_header_sanitization(tmp_path):
    targets, issues = parse_fasta(
        write(tmp_path / "one.fa", ">bad/id has context\nACDEFGHIK\n")
    )
    assert targets[0].target_id == "bad_id"
    assert targets[0].original_header == "bad/id has context"
    assert issues[0]["status"] == "VALID"


def test_multifasta_duplicate_is_reported_not_reprocessed(tmp_path):
    targets, issues = parse_fasta(
        write(tmp_path / "many.fa", ">a\nACDE\n>b\nVVVV\n>copy\nACDE\n")
    )
    assert [x.target_id for x in targets] == ["a", "b"]
    assert issues[2]["status"] == "DUPLICATE"


def test_invalid_and_ambiguous_sequence_policies(tmp_path):
    path = write(tmp_path / "bad.fa", ">bad\nACD?\n>amb\nABZJ\n")
    targets, issues = parse_fasta(path, "reject")
    assert not targets
    assert [x["status"] for x in issues] == ["INVALID", "INVALID"]
    targets, _ = parse_fasta(
        write(tmp_path / "amb.fa", ">amb\nABZJ\n"), "replace_with_x"
    )
    assert targets[0].sequence == "AXXX"


def test_empty_fasta_fails(tmp_path):
    with pytest.raises(ValueError, match="no FASTA records"):
        parse_fasta(write(tmp_path / "empty.fa", ""))


def test_manifest_materialization_does_not_touch_checkpointed_target_input(tmp_path):
    targets, issues = parse_fasta(write(tmp_path / "one.fa", ">a\nACDE\n"))
    target_input = tmp_path / "results" / "a" / "input" / "normalized.fasta"
    target_input.parent.mkdir(parents=True)
    target_input.write_text("corrupted checkpoint output")
    materialize_inputs(targets, issues, tmp_path / "results")
    assert target_input.read_text() == "corrupted checkpoint output"
