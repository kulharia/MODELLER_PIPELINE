from types import SimpleNamespace

from automated_homology_modeller import template_search
from automated_homology_modeller.template_search import (
    consolidate,
    structure_identifier,
)


def config():
    return {
        "template_search": {
            "minimum_sequence_identity": 20,
            "minimum_coverage": 50,
            "maximum_templates": 20,
        }
    }


def test_structure_identifier_variants():
    assert structure_identifier("pdb|2RH1|A") == ("2RH1", "A")
    assert structure_identifier("4COF_B") == ("4COF", "B")


def test_no_hits_and_deduplication():
    assert consolidate([], config()) == []
    rows = [
        {
            "method": "blastp",
            "pdb_id": "2RH1",
            "chain_id": "A",
            "sequence_identity": 30,
            "query_coverage": 80,
            "bit_score": 100,
        },
        {
            "method": "mmseqs",
            "pdb_id": "2RH1",
            "chain_id": "A",
            "sequence_identity": 31,
            "query_coverage": 81,
            "bit_score": 101,
        },
    ]
    result = consolidate(rows, config())
    assert len(result) == 1
    assert result[0]["supporting_methods"] == ["blastp", "mmseqs"]


def test_low_identity_hhsearch_not_mislabelled_or_dropped():
    rows = [
        {
            "method": "hhsearch",
            "pdb_id": "1ABC",
            "chain_id": "A",
            "sequence_identity": None,
            "query_coverage": None,
            "hh_probability": 95,
        }
    ]
    assert consolidate(rows, config())[0]["hh_probability"] == 95


def test_remote_blast_omits_num_threads(monkeypatch, tmp_path):
    fasta = tmp_path / "query.fasta"
    fasta.write_text(">target\nACDE\n")
    captured = {}

    def fake_run(command, timeout, stdout_path):
        captured["command"] = command
        stdout_path.write_text(
            "target\tpdb|2RH1|A\t100\t4\t0\t0\t1\t4\t1\t4\t1e-20\t50\t4\t4\t100\ttest structure\n"
        )
        return SimpleNamespace(stderr="")

    monkeypatch.setattr(template_search, "run_command", fake_run)
    cfg = {
        "tools": {
            "blastp": {
                "executable": "blastp",
                "database": "pdb",
                "mode": "remote",
                "remote_method": "cli",
            }
        },
        "execution": {"threads": 16},
        "template_search": {"evalue_threshold": 0.001, "maximum_templates": 20},
    }
    rows = template_search.run_blastp(fasta, tmp_path / "raw_blastp", cfg, 60)
    assert "-remote" in captured["command"]
    assert "-num_threads" not in captured["command"]
    assert rows[0]["pdb_id"] == "2RH1"


def test_remote_blast_url_api(monkeypatch, tmp_path):
    fasta = tmp_path / "query.fasta"
    fasta.write_text(">target\nACDE\n")
    calls = []

    def fake_request(url, parameters, timeout):
        calls.append((url, parameters, timeout))
        if parameters["CMD"] == "Put":
            return "RID = TEST123\nRTOE = 0\n"
        if parameters.get("FORMAT_OBJECT") == "SearchInfo":
            return "Status=READY\nThereAreHits=yes\n"
        return "# BLASTP\ntarget\tpdb|2RH1|A\t100\t4\t0\t0\t1\t4\t1\t4\t1e-20\t50\n"

    monkeypatch.setattr(template_search, "_blast_url_request", fake_request)
    monkeypatch.setattr(template_search.time, "sleep", lambda _seconds: None)
    cfg = {
        "tools": {
            "blastp": {
                "database": "pdb",
                "mode": "remote",
                "remote_method": "url_api",
                "url_api": "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
                "tool": "test_pipeline",
                "poll_interval_seconds": 60,
            }
        },
        "execution": {"threads": 16},
        "template_search": {"evalue_threshold": 0.001, "maximum_templates": 20},
    }
    rows = template_search.run_blastp(fasta, tmp_path / "raw_blastp", cfg, 600)
    assert [call[1]["CMD"] for call in calls] == ["Put", "Get", "Get"]
    assert rows[0]["pdb_id"] == "2RH1"
    assert rows[0]["query_coverage"] == 100.0
    assert rows[0]["subject_length"] is None


def test_local_blast_keeps_num_threads(monkeypatch, tmp_path):
    fasta = tmp_path / "query.fasta"
    fasta.write_text(">target\nACDE\n")
    captured = {}

    def fake_run(command, timeout, stdout_path):
        captured["command"] = command
        stdout_path.write_text("")
        return SimpleNamespace(stderr="")

    monkeypatch.setattr(template_search, "run_command", fake_run)
    cfg = {
        "tools": {
            "blastp": {
                "executable": "blastp",
                "database": "/db/pdb",
                "mode": "local",
            }
        },
        "execution": {"threads": 8},
        "template_search": {"evalue_threshold": 0.001, "maximum_templates": 20},
    }
    template_search.run_blastp(fasta, tmp_path / "raw_blastp", cfg, 60)
    assert "-remote" not in captured["command"]
    position = captured["command"].index("-num_threads")
    assert captured["command"][position + 1] == "8"
