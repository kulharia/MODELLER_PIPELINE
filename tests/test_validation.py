from automated_homology_modeller.validation import correspondence


def test_sequence_correspondence_insertions_and_deletions():
    result = correspondence("ACDEFG", "ACDFG")
    assert result["aligned_residues"] == 5
    assert result["sequence_coverage_pct"] < 100
    assert result["sequence_identity_pct"] == 100
