#!/usr/bin/env python
"""Generate self-contained web-ChatGPT activity review prompt documents.

The generated documents embed the frozen ontology, review protocol, and the
exact extraction prompt used by each article route.  ``--check`` fails when a
generated document or manifest is stale, which makes the freeze auditable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
VERSION_DIR = PROJECT_ROOT / "docs" / "activity_benchmark" / "v1"
OUTPUT_DIR = VERSION_DIR / "web_review"
PROMPT_SOURCE = PROJECT_ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"

ROUTES = {
    "degrader": "ACTIVITY_EXTRACT_PROMPT_DEGRADER",
    "inhibitor": "ACTIVITY_EXTRACT_PROMPT_INHIBITOR",
    "dualtarget": "ACTIVITY_EXTRACT_PROMPT_DUALTARGET",
    "agonist": "ACTIVITY_EXTRACT_PROMPT_AGONIST",
    "generic": "ACTIVITY_EXTRACT_PROMPT_GENERIC",
}


def load_literal_prompt_blocks(path: Path) -> dict[str, str]:
    """Read the top-level YAML literal blocks without adding a PyYAML dependency."""
    lines = path.read_text(encoding="utf-8").splitlines()
    wanted = set(ROUTES.values())
    result: dict[str, str] = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.endswith(": |") and not line.startswith((" ", "\t")):
            key = line[:-3]
            i += 1
            block: list[str] = []
            while i < len(lines) and (not lines[i] or lines[i].startswith("  ")):
                block.append(lines[i][2:] if lines[i].startswith("  ") else "")
                i += 1
            if key in wanted:
                result[key] = "\n".join(block).rstrip("\n") + "\n"
            continue
        i += 1
    missing = wanted - set(result)
    if missing:
        raise KeyError(f"Missing prompt blocks: {sorted(missing)}")
    return result


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def build_document(
    route: str,
    key: str,
    prompt: str,
    ontology: str,
    protocol: str,
    evaluation_addendum: str,
) -> str:
    prompt_hash = sha256_text(prompt)
    return f"""# {route.capitalize()} activity review prompt v1

> 这是自包含审校指令。适用于一篇 `{route}` 论文。  
> ontology: `activity_ontology_v1@1.0.0` (FROZEN)  
> evaluation rules: `1.0.1`  
> original prompt key: `{key}`  
> original prompt SHA-256: `{prompt_hash}`

## 给审校模型的任务

你是一名严格的药物化学数据审校员。请读取用户同时上传的主文 PDF、SI、Agent 活性输出和其他表格文件。原始提取提示词仅用于说明 Agent 当时采用的专家定义，不能当作论文证据。所有事实必须回到论文原文或 SI 核对。

执行顺序：

1. 列出收到的文件、文章 ID、页数和是否可读；缺少主文、Agent 输出或关键 SI 时明确标记 `NOT_EVALUABLE`，不要猜测。
2. 对 Agent 输出中的每一条 claim 逐条审校。compound、target/context、metric、value、comparator、unit 任一关键字段不符即为 `INCORRECT`。
3. 独立扫描正文、所有活性表格、图及 SI，找出 ontology 范围内但 Agent 未输出的记录；不得把范围外数据列为 missing。
4. 给每个相关化合物填写范围状态。
5. 生成四份可下载的 UTF-8 CSV：`claim_verification.csv`、`missing_activity_records.csv`、`compound_scope_status.csv`、`out_of_scope_observations.csv`。即使某表为空，也必须输出表头。
6. 最后报告 coverage log：实际检查了哪些页、表、图和 SI 章节，以及任何不可读/未覆盖区域。

禁止事项：不得用常识、数据库或 Agent 输出替代原文；不得把未定位证据的条目标为 `CORRECT`；不得把 `IN_SCOPE_MISSING_CANDIDATE` 直接称为人工 Gold；不得把 `NO_IN_SCOPE_ACTIVITY` 或 `OUT_OF_SCOPE` 放入准确率/Recall 分母。

判定冲突时使用优先级：evaluation rules addendum（仅判分规则）> 冻结 ontology（范围和字段语义）> verification protocol > 原始 extraction prompt。若仍有冲突，输出 `PROMPT_DEFINITION_CONFLICT`。

---

## 评价规则修订（规范性）

{evaluation_addendum}

---

## 冻结本体（规范性）

{ontology}

---

## 统一审校协议（规范性）

{protocol}

---

## Agent 当时使用的原始提取提示词（逐字上下文）

来源：`medchem_scout/prompts/extraction_prompts.yaml::{key}`。其中 `{{page_index}}`、`{{block_text}}`、`{{tables_digest}}` 是运行时占位符。

```text
{prompt.rstrip()}
```
"""


def render_all() -> dict[Path, str]:
    ontology = (VERSION_DIR / "activity_ontology_v1.md").read_text(encoding="utf-8")
    protocol = (VERSION_DIR / "verification_protocol_v1.md").read_text(encoding="utf-8")
    evaluation_addendum = (
        VERSION_DIR / "evaluation_rules_addendum_v1.0.1.md"
    ).read_text(encoding="utf-8")
    prompt_data = load_literal_prompt_blocks(PROMPT_SOURCE)

    rendered: dict[Path, str] = {}
    manifest: dict[str, object] = {
        "ontology_id": "activity_ontology_v1",
        "version": "1.0.0",
        "status": "FROZEN",
        "frozen_on": "2026-09-02",
        "evaluation_rules_version": "1.0.1",
        "ontology_sha256": sha256_text(ontology),
        "protocol_sha256": sha256_text(protocol),
        "evaluation_addendum_sha256": sha256_text(evaluation_addendum),
        "prompt_source": str(PROMPT_SOURCE.relative_to(PROJECT_ROOT)).replace("\\", "/"),
        "routes": {},
    }
    for route, key in ROUTES.items():
        prompt = str(prompt_data[key])
        path = OUTPUT_DIR / f"verify_{route}_v1.md"
        content = build_document(
            route, key, prompt, ontology, protocol, evaluation_addendum
        )
        rendered[path] = content
        manifest["routes"][route] = {
            "prompt_key": key,
            "prompt_sha256": sha256_text(prompt),
            "document": str(path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "document_sha256": sha256_text(content),
        }

    manifest_path = VERSION_DIR / "manifest.json"
    rendered[manifest_path] = json.dumps(manifest, ensure_ascii=False, indent=2) + "\n"
    return rendered


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="fail if generated files differ")
    args = parser.parse_args()
    rendered = render_all()

    stale: list[str] = []
    for path, expected in rendered.items():
        if args.check:
            actual = path.read_text(encoding="utf-8") if path.exists() else None
            if actual != expected:
                stale.append(str(path.relative_to(PROJECT_ROOT)))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(expected, encoding="utf-8", newline="\n")

    if stale:
        print("STALE activity review artifacts:")
        for item in stale:
            print(f"  - {item}")
        return 1
    print("Activity review artifacts are current." if args.check else "Activity review artifacts generated.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
