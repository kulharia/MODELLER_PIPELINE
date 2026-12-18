import json

from automated_homology_modeller.reporting import execution_html


def test_live_html_contains_progress_parameters_results_and_escaped_errors(tmp_path):
    output = tmp_path / "results"
    target_root = output / "T1"
    result_file = target_root / "templates" / "selected_templates.json"
    result_file.parent.mkdir(parents=True)
    result_file.write_text(
        json.dumps(
            [
                {
                    "pdb_id": "1ABC",
                    "chain_id": "A",
                    "sequence_identity": 55.5,
                    "query_coverage": 90.0,
                    "resolution_angstrom": 2.1,
                }
            ]
        )
    )
    targets = [
        {
            "target_id": "T1",
            "original_header": "target <one>",
            "status": "RUNNING",
            "error_message": None,
        }
    ]
    checkpoints = [
        {
            "target_id": "T1",
            "stage": "INPUT_VALIDATED",
            "status": "COMPLETED",
            "started_at": "2026-01-01T00:00:00+00:00",
            "completed_at": "2026-01-01T00:00:02+00:00",
            "input_checksums_json": "{}",
            "output_checksums_json": json.dumps({str(result_file): "abc123"}),
            "error_message": None,
            "log_file": None,
        },
        {
            "target_id": "T1",
            "stage": "TEMPLATE_SEARCH_COMPLETED",
            "status": "FAILED",
            "started_at": "2026-01-01T00:00:03+00:00",
            "completed_at": "2026-01-01T00:00:04+00:00",
            "input_checksums_json": "{}",
            "output_checksums_json": "{}",
            "error_message": "bad <database>",
            "log_file": None,
        },
    ]
    config = {
        "sequence": {"ambiguous_residues": "reject"},
        "template_search": {"maximum_templates": 20},
        "tools": {"blastp": {"mode": "local"}},
    }
    report = output / "execution_report.html"

    execution_html(
        report,
        targets,
        checkpoints=checkpoints,
        config=config,
        output_root=output,
        capabilities=[{"capability": "blastp", "available": True}],
    )

    page = report.read_text()
    assert "http-equiv='refresh'" in page
    assert "1 of 16 stages complete" in page
    assert "Selected templates" in page and "1ABC" in page
    assert "maximum_templates" in page
    assert "bad &lt;database&gt;" in page
    assert "target &lt;one&gt;" in page
    assert "selected_templates.json" in page
