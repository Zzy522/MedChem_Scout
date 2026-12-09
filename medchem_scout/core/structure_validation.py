from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

from medchem_scout.core.mass_utils import ADDUCT_TABLE, neutral_mass_from_mz

# Supports the adducts currently used by mass_utils.
ADDUCT_FORMULA_DELTA: dict[str, dict[str, int]] = {
    "[M+H]+": {"H": 1},
    "[M+Na]+": {"Na": 1},
    "[M+K]+": {"K": 1},
    "[M+NH4]+": {"N": 1, "H": 4},
    "[M+Li]+": {"Li": 1},
    "[M+ACN+H]+": {"C": 2, "H": 4, "N": 1},
    "[M+MeOH+H]+": {"C": 1, "H": 5, "O": 1},
    "[M+2H]2+": {"H": 2},
    "[2M+H]+": {},
    "[M-H]-": {"H": -1},
    "[M+HCOO]-": {"C": 1, "H": 1, "O": 2},
    "[M+CH3COO]-": {"C": 2, "H": 3, "O": 2},
    "[M+Cl]-": {"Cl": 1},
    "[M]+": {},
    "[M]-": {},
}

_ADDUCT_FROM_COMPACT: dict[str, str] = {
    "H": "[M+H]+",
    "+H": "[M+H]+",
    "NA": "[M+Na]+",
    "+NA": "[M+Na]+",
    "K": "[M+K]+",
    "+K": "[M+K]+",
    "NH4": "[M+NH4]+",
    "+NH4": "[M+NH4]+",
    "LI": "[M+Li]+",
    "+LI": "[M+Li]+",
    "ACN+H": "[M+ACN+H]+",
    "+ACN+H": "[M+ACN+H]+",
    "MEOH+H": "[M+MeOH+H]+",
    "+MEOH+H": "[M+MeOH+H]+",
    "2H": "[M+2H]2+",
    "+2H": "[M+2H]2+",
    "2M+H": "[2M+H]+",
    "+2M+H": "[2M+H]+",
    "-H": "[M-H]-",
    "H-": "[M-H]-",
    "HCOO": "[M+HCOO]-",
    "+HCOO": "[M+HCOO]-",
    "CH3COO": "[M+CH3COO]-",
    "+CH3COO": "[M+CH3COO]-",
    "CL": "[M+Cl]-",
    "+CL": "[M+Cl]-",
    "M": "[M]+",
    "0": "[M]+",
    "NONE": "[M]+",
    "NEUTRAL": "[M]+",
}


@dataclass
class SmilesProperties:
    canonical_smiles: str
    formula: str
    exact_mass: float


def parse_formula(formula: str) -> dict[str, int]:
    formula = (formula or "").strip()
    if not formula:
        return {}

    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if not tokens:
        return {}

    out: dict[str, int] = {}
    for symbol, count_text in tokens:
        out[symbol] = out.get(symbol, 0) + (int(count_text) if count_text else 1)
    return out


def formula_to_string(counts: dict[str, int]) -> str:
    if not counts:
        return ""

    # Hill order: C, H, then alphabetical.
    symbols = list(counts.keys())
    ordered: list[str] = []
    if "C" in symbols:
        ordered.append("C")
    if "H" in symbols:
        ordered.append("H")

    for s in sorted(symbols):
        if s in {"C", "H"}:
            continue
        ordered.append(s)

    parts: list[str] = []
    for s in ordered:
        c = counts.get(s, 0)
        if c <= 0:
            continue
        parts.append(s if c == 1 else f"{s}{c}")
    return "".join(parts)


def sanitize_formula(raw: str) -> str:
    text = (raw or "").strip()
    if not text:
        return ""

    # Normalize OCR/latex like C $ _{22} $H $ _{19} $ClN $ _{4} $O.
    text = text.replace("$", "")
    text = text.replace("{", "").replace("}", "")
    text = text.replace("_", "").replace("^", "")
    text = text.replace("\\", "")
    text = re.sub(r"\s+", "", text)
    text = re.sub(r"[^A-Za-z0-9]", "", text)

    counts = parse_formula(text)
    return formula_to_string(counts)


def normalize_mz_name(mz_name: str, adduct: str) -> str:
    mz_name = (mz_name or "").replace("⁺", "+").replace("⁻", "-").replace("•", "")
    mz_name = re.sub(r"\s+", "", mz_name)
    mz_upper = mz_name.upper()

    # Normalize common variants for EI/MS notations.
    if mz_name in {"[M]++", "[M]+"}:
        mz_name = "[M]+"
    elif mz_name in {"[M]--", "[M]-"}:
        mz_name = "[M]-"

    if mz_name in ADDUCT_TABLE:
        return mz_name

    if mz_upper.startswith("[M+H]"):
        return "[M+H]+"
    if mz_upper.startswith("[M+NA]"):
        return "[M+Na]+"
    if mz_upper.startswith("[M+K]"):
        return "[M+K]+"
    if mz_upper.startswith("[M+NH4]"):
        return "[M+NH4]+"
    if mz_upper.startswith("[M+LI]"):
        return "[M+Li]+"
    if mz_upper.startswith("[M+ACN+H]"):
        return "[M+ACN+H]+"
    if mz_upper.startswith("[M+MEOH+H]"):
        return "[M+MeOH+H]+"
    if mz_upper.startswith("[M+2H]"):
        return "[M+2H]2+"
    if mz_upper.startswith("[2M+H]"):
        return "[2M+H]+"
    if mz_upper.startswith("[M-H]"):
        return "[M-H]-"
    if mz_upper.startswith("[M+HCOO]"):
        return "[M+HCOO]-"
    if mz_upper.startswith("[M+CH3COO]"):
        return "[M+CH3COO]-"
    if mz_upper.startswith("[M+CL]"):
        return "[M+Cl]-"

    # Fallback from compact adduct field.
    adduct = (adduct or "").strip().replace("⁺", "+").replace("⁻", "-")
    adduct_clean = adduct.replace(" ", "")
    if adduct_clean in ADDUCT_TABLE:
        return adduct_clean

    adduct_norm = adduct_clean.upper()
    full_map = {
        "[M+H]+": "[M+H]+",
        "[M+NA]+": "[M+Na]+",
        "[M+K]+": "[M+K]+",
        "[M+NH4]+": "[M+NH4]+",
        "[M+LI]+": "[M+Li]+",
        "[M+ACN+H]+": "[M+ACN+H]+",
        "[M+MEOH+H]+": "[M+MeOH+H]+",
        "[M+2H]2+": "[M+2H]2+",
        "[2M+H]+": "[2M+H]+",
        "[M-H]-": "[M-H]-",
        "[M+HCOO]-": "[M+HCOO]-",
        "[M+CH3COO]-": "[M+CH3COO]-",
        "[M+CL]-": "[M+Cl]-",
        "[M]+": "[M]+",
        "[M]-": "[M]-",
    }
    if adduct_norm in full_map:
        return full_map[adduct_norm]

    direct = _ADDUCT_FROM_COMPACT.get(adduct_norm)
    if direct:
        return direct

    return ""


def neutralize_formula_from_adduct(reported_formula: str, mz_name: str) -> str:
    counts = parse_formula(sanitize_formula(reported_formula))
    if not counts:
        return ""

    delta = ADDUCT_FORMULA_DELTA.get(mz_name)
    if not delta:
        return formula_to_string(counts)

    # Remove adduct contribution from reported formula if present.
    adjusted = dict(counts)
    for el, n in delta.items():
        adjusted[el] = adjusted.get(el, 0) - n
        if adjusted[el] <= 0:
            adjusted.pop(el, None)

    # If subtraction produced invalid formula, keep original.
    if not adjusted:
        return formula_to_string(counts)
    return formula_to_string(adjusted)


def smiles_properties(smiles: str) -> SmilesProperties:
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
    except Exception as exc:
        raise RuntimeError("RDKit is required for SMILES validation. Please install rdkit.") from exc

    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        raise ValueError("Invalid SMILES")

    canonical = Chem.MolToSmiles(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    exact_mass = float(rdMolDescriptors.CalcExactMolWt(mol))
    return SmilesProperties(canonical_smiles=canonical, formula=formula, exact_mass=exact_mass)


def mz_tolerance_limit(neutral_mass: float) -> float:
    return 1.5 if neutral_mass <= 1000 else 2.0


def mass_error_metrics(neutral_from_smiles: float, neutral_from_text: float) -> tuple[float, float]:
    abs_err = abs(neutral_from_smiles - neutral_from_text)
    rel_pct = (abs_err / neutral_from_text * 100.0) if neutral_from_text else 100.0
    return abs_err, rel_pct


def mz_pass(neutral_from_smiles: float, neutral_from_text: float) -> tuple[bool, float, float, float]:
    abs_err, rel_pct = mass_error_metrics(neutral_from_smiles, neutral_from_text)
    limit = mz_tolerance_limit(neutral_from_text)
    ok = abs_err <= limit and rel_pct <= 0.5
    return ok, abs_err, rel_pct, limit


def neutral_mass_from_record(record: dict[str, Any]) -> tuple[float | None, str]:
    mz_value = record.get("mz")
    if mz_value is None:
        return None, ""
    try:
        mz = float(mz_value)
    except Exception:
        return None, ""

    mz_name = normalize_mz_name(str(record.get("mz_name", "")), str(record.get("adduct", "")))
    if not mz_name:
        return None, ""

    if mz_name not in ADDUCT_TABLE:
        return None, mz_name

    return float(neutral_mass_from_mz(mz, mz_name)), mz_name


def canonical_smiles_or_empty(smiles: str) -> str:
    try:
        props = smiles_properties(smiles)
    except Exception:
        return ""
    return props.canonical_smiles
