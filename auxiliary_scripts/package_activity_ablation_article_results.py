from __future__ import annotations

import csv
import hashlib
import shutil
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "activity_ablation_article_package_20260909"

FILES = {
    "figures/Fig1_four_model_overall_metrics.png": "outputs/activity_ablation_four_models_20260909/fig1_four_model_overall_metrics.png",
    "figures/Fig1_four_model_overall_metrics.pdf": "outputs/activity_ablation_four_models_20260909/fig1_four_model_overall_metrics.pdf",
    "figures/Fig2_four_model_paired_effects.png": "outputs/activity_ablation_four_models_20260909/fig2_four_model_paired_effects.png",
    "figures/Fig2_four_model_paired_effects.pdf": "outputs/activity_ablation_four_models_20260909/fig2_four_model_paired_effects.pdf",
    "figures/FigS1_deepseek_only_ablation.png": "outputs/activity_ablation/evaluation/figures/activity_ablation_48_papers.png",
    "figures/FigS1_deepseek_only_ablation.pdf": "outputs/activity_ablation/evaluation/figures/activity_ablation_48_papers.pdf",
    "tables/Table1_four_model_overall_metrics.csv": "outputs/activity_ablation_four_models_20260909/metrics_by_model_arm.csv",
    "tables/Table2_four_model_paired_bootstrap.csv": "outputs/activity_ablation_four_models_20260909/paired_effects_bootstrap.csv",
    "tables/TableS1_four_model_article_metrics.csv": "outputs/activity_ablation_four_models_20260909/article_metrics_long.csv",
    "tables/TableS2_three_model_formal_metrics.csv": "outputs/activity_ablation_cross_model_full/evaluation_summary/metrics_by_model_arm.csv",
    "tables/TableS3_three_model_formal_bootstrap.csv": "outputs/activity_ablation_cross_model_full/evaluation_summary/paired_effects_bootstrap.csv",
    "tables/TableS4_deepseek_historical_ablation.csv": "outputs/activity_ablation/evaluation/activity_ablation_metrics_comparison.csv",
    "tables/TableS5_extraction_run_audit.csv": "outputs/activity_ablation_cross_model_full/run_audit.csv",
    "documents/four_model_analysis.md": "outputs/activity_ablation_four_models_20260909/四模型活性提取消融分析.md",
    "documents/three_model_formal_report.md": "outputs/activity_ablation_cross_model_full/evaluation_summary/cross_model_metrics_report.md",
    "documents/deepseek_historical_report.md": "outputs/activity_ablation/evaluation/活性提取消融结果_48篇.md",
    "documents/cross_model_activity_ablation_plan.md": "docs/cross_model_activity_ablation_plan_20260909.md",
    "documents/json_retry_audit.md": "outputs/activity_ablation_cross_model_full/repair_audit_temperature0_20260909/README.md",
    "methods/semantic_policy.json": "docs/activity_benchmark/cross_model_semantic_policy_20260909.json",
    "audit/four_model_validation.json": "outputs/activity_ablation_four_models_20260909/validation.json",
    "audit/three_model_validation.json": "outputs/activity_ablation_cross_model_full/evaluation_summary/validation.json",
    "audit/json_retry_manifest.json": "outputs/activity_ablation_cross_model_full/repair_audit_temperature0_20260909/repair_manifest.json",
    "audit/json_retry_run_audit.csv": "outputs/activity_ablation_cross_model_full/repair_audit_temperature0_20260909/retry_run_audit.csv",
    "audit/json_retry_run_audit.json": "outputs/activity_ablation_cross_model_full/repair_audit_temperature0_20260909/retry_run_audit.json",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


README = """# 活性提取消融文章结果包（2026-09-09）

## 结果状态

本结果包汇总当前已经完成并通过校验的活性提取消融结果，不包含IUPAC或结构提取实验。

- 正式跨模型矩阵：HY3、Qwen3.5 Plus、Qwen3.5 Flash；3个配置×48篇论文，JSON解析失败统一重试后无空预测文章。
- 历史扩展矩阵：在上述三模型基础上加入先前完成的DeepSeek V4 Flash三组结果。
- DeepSeek严格二次复核已按用户最新决定暂停；没有成功发起新的裁决调用，现有DeepSeek指标未改变。
- 四模型每个单元均为48篇测试论文，Gold为2,807条活性词条和1,205个化合物。
- 统计采用论文级配对bootstrap，2,000次，seed=20260909。

## 推荐阅读顺序

1. `documents/four_model_analysis.md`：四模型总表、效应表、主要结论与限制。
2. `figures/Fig1_four_model_overall_metrics.*`：Precision、Recall、F1、化合物完整正确率。
3. `figures/Fig2_four_model_paired_effects.*`：专家Prompt和Table Boost的配对ΔF1及95% CI。
4. `tables/Table1_four_model_overall_metrics.csv`：可直接用于论文主表。
5. `tables/Table2_four_model_paired_bootstrap.csv`：总体及AGONIST/DEGRADER/INHIBITOR分层区间。
6. `documents/json_retry_audit.md`：4个JSON解析失败的恢复、重裁决与修复前后变化。

## 核心结果

| 模型 | Full F1 | 无专家Prompt F1 | 关闭Table Boost F1 | Full化合物完整正确率 |
|---|---:|---:|---:|---:|
| DeepSeek V4 Flash | 96.72% | 59.59% | 85.49% | 92.86% |
| HY3 | 78.94% | 51.72% | 83.98% | 73.44% |
| Qwen3.5 Plus | 78.18% | 50.42% | 76.74% | 65.81% |
| Qwen3.5 Flash | 75.39% | 39.42% | 73.14% | 60.25% |

| 模型 | 专家Prompt ΔF1（95% CI） | Table Boost ΔF1（95% CI） |
|---|---:|---:|
| DeepSeek V4 Flash | +37.13 pp [+26.39, +48.37] | +11.23 pp [+6.30, +17.26] |
| HY3 | +27.21 pp [+14.51, +39.69] | -5.04 pp [-9.95, +0.24] |
| Qwen3.5 Plus | +27.76 pp [+16.22, +40.81] | +1.44 pp [-5.92, +10.31] |
| Qwen3.5 Flash | +35.97 pp [+23.81, +47.61] | +2.25 pp [-4.91, +9.65] |

## 解释与文章使用边界

专家Prompt是目前证据最稳定的模块：四个模型端点的总体ΔF1均大幅为正，95% CI均不跨0。可以作为论文核心消融结论。

Table Boost具有明显模型依赖性。DeepSeek表现为显著正向，HY3为不显著负向趋势，两个Qwen为不显著小幅正向。因此不能声称Table Boost具有跨模型普适增益；应报告模型×模块交互。

DeepSeek应标注为“历史扩展结果”，而非与后三个模型完全等价的正式独立端点：DeepSeek full来自较早冻结的benchmark release，而且DeepSeek也曾作为语义裁决器，对自身结果不满足裁决器独立性。如果将四模型作为论文主比较，需要使用盲法人工或第五个模型对四组语义候选统一复核。

HY3 full原有1篇JSON解析失败；统一零温度重试后F1从77.75%变为78.94%，Table Boost效应从显著负向变为-5.04 pp且区间跨0。Qwen3.5 Plus的3个失败单元也已统一恢复。原始结果及SHA-256仍保存在源审计目录。

## 文件说明

- `figures/`：PNG供快速查看，PDF供论文排版。
- `tables/`：主表、配对区间、逐论文数据、三模型正式结果与DeepSeek历史结果。
- `documents/`：分析报告、实验计划、DeepSeek旧报告与JSON修复说明。
- `methods/`：冻结语义政策。
- `audit/`：完整性验证、修复manifest和本结果包的SHA-256清单。

详细预测、Gold逐条审计和语义裁决checkpoint体积较大，继续保留在原始`outputs/activity_ablation*`目录中，未重复复制进文章结果包。
"""


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    records = []
    for relative_target, relative_source in FILES.items():
        source = ROOT / relative_source
        if not source.is_file():
            raise FileNotFoundError(source)
        target = OUT / relative_target
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        records.append({
            "packaged_path": relative_target,
            "source_path": relative_source,
            "bytes": target.stat().st_size,
            "sha256": sha256(target),
        })

    readme = OUT / "README.md"
    readme.write_text(README, encoding="utf-8")
    records.append({
        "packaged_path": "README.md",
        "source_path": "generated by auxiliary_scripts/package_activity_ablation_article_results.py",
        "bytes": readme.stat().st_size,
        "sha256": sha256(readme),
    })
    manifest = OUT / "audit" / "artifact_manifest.csv"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with manifest.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    print({
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "output": str(OUT),
        "files_excluding_manifest": len(records),
        "manifest": str(manifest),
    })
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
