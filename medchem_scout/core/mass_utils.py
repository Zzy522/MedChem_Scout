from __future__ import annotations

from typing import Tuple

PROTON = 1.007276
SODIUM = 22.989218
POTASSIUM = 38.963158
AMMONIUM = 18.033823
LITHIUM = 7.015455
ACN_PLUS_H = 42.033823
MEOH_PLUS_H = 33.033489
FORMATE = 44.997654
ACETATE = 59.013304
CHLORIDE = 34.969402

# shift, charge, multiplier (for nM adduct like [2M+H]+)
ADDUCT_TABLE: dict[str, tuple[float, int, int]] = {
    "[M+H]+": (PROTON, 1, 1),
    "[M+Na]+": (SODIUM, 1, 1),
    "[M+K]+": (POTASSIUM, 1, 1),
    "[M+NH4]+": (AMMONIUM, 1, 1),
    "[M+Li]+": (LITHIUM, 1, 1),
    "[M+ACN+H]+": (ACN_PLUS_H, 1, 1),
    "[M+MeOH+H]+": (MEOH_PLUS_H, 1, 1),
    "[M+2H]2+": (2 * PROTON, 2, 1),
    "[2M+H]+": (PROTON, 1, 2),
    "[M-H]-": (-PROTON, 1, 1),
    "[M+HCOO]-": (FORMATE, 1, 1),
    "[M+CH3COO]-": (ACETATE, 1, 1),
    "[M+Cl]-": (CHLORIDE, 1, 1),
    "[M]+": (0.0, 1, 1),
    "[M]-": (0.0, 1, 1),
}


def neutral_mass_from_mz(found_mz: float, adduct: str) -> float:
    if adduct not in ADDUCT_TABLE:
        raise ValueError(f"Unsupported adduct: {adduct}")
    shift, charge, multiplier = ADDUCT_TABLE[adduct]
    return (found_mz * abs(charge) - shift) / max(1, multiplier)


def ppm_error(found_mz: float, theoretical_mz: float) -> float:
    if theoretical_mz == 0:
        return 0.0
    return (found_mz - theoretical_mz) / theoretical_mz * 1e6


def mass_check(found_mz: float, adduct: str, expected_neutral_mass: float) -> Tuple[float, float]:
    calc_m = neutral_mass_from_mz(found_mz, adduct)
    shift, charge, multiplier = ADDUCT_TABLE[adduct]
    theoretical_mz = (expected_neutral_mass * max(1, multiplier) + shift) / abs(charge)
    return calc_m, ppm_error(found_mz, theoretical_mz)
