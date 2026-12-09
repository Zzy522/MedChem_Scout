from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import requests


class OpsinClient:
    """Resolve IUPAC name to SMILES using OPSIN public service."""

    def __init__(self, timeout: int = 20, jar_path: str = "", allow_remote: bool = True) -> None:
        self.timeout = timeout
        self.base_url = "https://opsin.ch.cam.ac.uk/opsin"
        self.jar_path = (jar_path or "").strip()
        self.allow_remote = allow_remote

    @staticmethod
    def _resolve_java_cmd(java_cmd: str = "") -> str:
        cmd = (java_cmd or "").strip()
        if cmd:
            return cmd
        found = shutil.which("java")
        if found:
            return found
        for candidate in (Path(sys.prefix) / 'Library' / 'bin' / 'java.exe', Path(sys.prefix) / 'bin' / 'java'):
            if candidate.is_file():
                return str(candidate)
        return "java"

    def run_batch_local(self, input_txt: Path, output_txt: Path, java_cmd: str = "") -> tuple[int, str]:
        jar = self.jar_path
        if not jar:
            return 2, "opsin_jar_missing"

        jar_path = Path(jar)
        if not jar_path.exists():
            return 2, f"opsin_jar_not_found:{jar_path}"

        if not input_txt.exists():
            return 2, f"opsin_input_not_found:{input_txt}"

        cmd = [self._resolve_java_cmd(java_cmd), "-jar", str(jar_path), "-osmi", str(input_txt), str(output_txt)]
        try:
            completed = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=self.timeout,
                check=False,
            )
        except FileNotFoundError:
            return 127, "java_not_found"
        except Exception as exc:
            return 3, f"opsin_batch_exception:{exc}"

        stderr = (completed.stderr or "").strip()
        return int(completed.returncode), stderr

    def _iupac_to_smiles_local(self, iupac_name: str) -> str:
        jar = self.jar_path
        if not jar:
            return ""
        jar_path = Path(jar)
        if not jar_path.exists():
            return ""

        # opsin-cli accepts input/output files; one name per line.
        with tempfile.TemporaryDirectory(prefix="opsin_") as td:
            in_file = Path(td) / "in.txt"
            out_file = Path(td) / "out.smi"
            in_file.write_text((iupac_name or "").strip() + "\n", encoding="utf-8")
            cmd = [self._resolve_java_cmd(), "-jar", str(jar_path), "-osmi", str(in_file), str(out_file)]
            try:
                completed = subprocess.run(
                    cmd,
                    capture_output=True,
                    text=True,
                    timeout=self.timeout,
                    check=False,
                )
            except Exception:
                return ""

            if completed.returncode != 0:
                return ""
            if not out_file.exists():
                return ""

            for line in out_file.read_text(encoding="utf-8", errors="ignore").splitlines():
                val = line.strip()
                if val:
                    return val
        return ""

    def iupac_to_smiles(self, iupac_name: str) -> str:
        name = (iupac_name or "").strip()
        if not name:
            return ""

        # Prefer local OPSIN when jar path is configured.
        local = self._iupac_to_smiles_local(name)
        if local:
            return local
        if not self.allow_remote:
            return ""

        # OPSIN supports endpoint: /<name>.smi
        url = f"{self.base_url}/{requests.utils.quote(name)}.smi"
        try:
            resp = requests.get(url, timeout=self.timeout)
            if resp.status_code != 200:
                return ""
            smi = (resp.text or "").strip()
            return smi
        except Exception:
            return ""
