from __future__ import annotations

from pathlib import Path
from typing import Any, Dict

import yaml


class PromptLoader:
    def __init__(self, prompt_file: Path):
        self.prompt_file = Path(prompt_file)
        self._prompts: Dict[str, Any] = {}
        self.reload()

    def reload(self) -> None:
        if not self.prompt_file.exists():
            self._prompts = {}
            return
        self._prompts = yaml.safe_load(self.prompt_file.read_text(encoding="utf-8")) or {}

    def get(self, key: str, default: str = "") -> str:
        value = self._prompts.get(key, default)
        return str(value)
