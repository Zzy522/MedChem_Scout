from medchem_scout.core.mass_utils import neutral_mass_from_mz


def test_neutral_mass_m_plus_h():
    mass = neutral_mass_from_mz(585.46, "[M+2H]2+")
    assert round(mass, 2) == 1168.91


def test_neutral_mass_positive_adducts_extended():
    assert round(neutral_mass_from_mz(500.0, "[M+K]+"), 6) == 461.036842
    assert round(neutral_mass_from_mz(500.0, "[M+NH4]+"), 6) == 481.966177
    assert round(neutral_mass_from_mz(500.0, "[M+Li]+"), 6) == 492.984545


def test_neutral_mass_solvent_and_dimer_adducts():
    assert round(neutral_mass_from_mz(542.033823, "[M+ACN+H]+"), 6) == 500.0
    assert round(neutral_mass_from_mz(533.033489, "[M+MeOH+H]+"), 6) == 500.0
    assert round(neutral_mass_from_mz(601.007276, "[2M+H]+"), 6) == 300.0


def test_neutral_mass_negative_adducts_extended():
    assert round(neutral_mass_from_mz(498.992724, "[M-H]-"), 6) == 500.0
    assert round(neutral_mass_from_mz(544.997654, "[M+HCOO]-"), 6) == 500.0
    assert round(neutral_mass_from_mz(559.013304, "[M+CH3COO]-"), 6) == 500.0
    assert round(neutral_mass_from_mz(534.969402, "[M+Cl]-"), 6) == 500.0
