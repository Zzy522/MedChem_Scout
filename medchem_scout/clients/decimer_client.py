from __future__ import annotations

from pathlib import Path


class DecimerClient:
    @staticmethod
    def _extract_conf_values(token_confs: object) -> list[float]:
        values: list[float] = []
        if isinstance(token_confs, list) and token_confs:
            if isinstance(token_confs[0], tuple):
                for item in token_confs:
                    if isinstance(item, tuple) and len(item) >= 2:
                        try:
                            values.append(float(item[1]))
                        except Exception:
                            continue
            else:
                for item in token_confs:
                    try:
                        values.append(float(item))
                    except Exception:
                        continue
        return values

    def predict_smiles_with_details(self, image_path: Path) -> dict[str, object]:
        result: dict[str, object] = {
            "smiles": "",
            "avg_confidence": 0.0,
            "min_confidence": 0.0,
            "token_confidences": [],
            "source": "DECIMER",
            "error": "",
        }

        try:
            from DECIMER import predict_SMILES
        except Exception:
            result["error"] = "DECIMER import failed"
            return result

        try:
            output = predict_SMILES(str(image_path), confidence=True)
            if isinstance(output, tuple) and len(output) == 2:
                smiles, token_confs = output
                if isinstance(smiles, tuple):
                    smiles = smiles[0]
                values = self._extract_conf_values(token_confs)
                if values:
                    result["avg_confidence"] = float(sum(values) / len(values))
                    result["min_confidence"] = float(min(values))
                    result["token_confidences"] = values
                else:
                    result["avg_confidence"] = 0.5
                    result["min_confidence"] = 0.5
                result["smiles"] = str(smiles)
                return result

            result["smiles"] = str(output)
            result["avg_confidence"] = 0.5
            result["min_confidence"] = 0.5
            return result
        except Exception as exc:
            result["error"] = f"DECIMER inference failed: {exc}"
            return result

    def predict_smiles(self, image_path: Path) -> tuple[str, float, str]:
        details = self.predict_smiles_with_details(image_path)
        smiles = str(details.get("smiles", "") or "")
        avg_conf = float(details.get("avg_confidence", 0.0) or 0.0)
        err = str(details.get("error", "") or "")
        if err and not smiles:
            return "", 0.0, err
        return smiles, avg_conf, "DECIMER"
