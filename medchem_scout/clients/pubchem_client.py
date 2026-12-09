from __future__ import annotations

import requests


class PubChemClient:
    """Resolve IUPAC name to isomeric SMILES via PubChem PUG REST."""

    def __init__(self, timeout: int = 20) -> None:
        self.timeout = timeout
        self.base_url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

    def iupac_to_smiles(self, iupac_name: str) -> str:
        props = self.iupac_to_properties(iupac_name)
        return str(props.get("smiles", ""))

    def iupac_to_properties(self, iupac_name: str) -> dict[str, str | float]:
        name = (iupac_name or "").strip()
        if not name:
            return {}

        # Pull key fields directly from PubChem. Note mz/adduct still needs local conversion.
        url = (
            f"{self.base_url}/compound/name/{requests.utils.quote(name)}/property/"
            "IsomericSMILES,CanonicalSMILES,ConnectivitySMILES,MolecularFormula,MonoisotopicMass,ExactMass/JSON"
        )
        try:
            resp = requests.get(url, timeout=self.timeout)
            if resp.status_code != 200:
                return {}
            payload = resp.json()
            props = payload.get("PropertyTable", {}).get("Properties", [])
            if not props:
                return {}
            p = props[0]
            isomeric = str(p.get("IsomericSMILES", "") or "")
            canonical = str(p.get("CanonicalSMILES", "") or "")
            connectivity = str(p.get("ConnectivitySMILES", "") or "")
            return {
                "isomeric_smiles": isomeric,
                "canonical_smiles": canonical,
                "connectivity_smiles": connectivity,
                "smiles": isomeric or canonical or connectivity,
                "molecular_formula": str(p.get("MolecularFormula", "") or ""),
                "monoisotopic_mass": float(p.get("MonoisotopicMass")) if p.get("MonoisotopicMass") is not None else "",
                "exact_mass": float(p.get("ExactMass")) if p.get("ExactMass") is not None else "",
            }
        except Exception:
            return {}
