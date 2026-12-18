from automated_homology_modeller.publication_graphics import parse_molprobity_output


def test_parse_molprobity_summary():
    report = """
    Molprobity Statistics.
      All-atom Clashscore : 0.63
    Summary
      Ramachandran outliers =   5.15 %
                    favored =  79.59 %
      Rotamer outliers      =  10.05 %
      Cbeta Deviations : 2.38 %
      C-beta deviations     =    11
      Clashscore            =   0.63
      RMS(bonds)            =   0.0147
      RMS(angles)           =   2.28
      MolProbity score      =   2.21
    """

    assert parse_molprobity_output(report) == {
        "clashscore": 0.63,
        "ramachandran_outliers_pct": 5.15,
        "ramachandran_favored_pct": 79.59,
        "rotamer_outliers_pct": 10.05,
        "c_beta_deviations_pct": 2.38,
        "c_beta_deviation_count": 11.0,
        "rms_bonds_angstrom": 0.0147,
        "rms_angles_degrees": 2.28,
        "molprobity_score": 2.21,
    }
