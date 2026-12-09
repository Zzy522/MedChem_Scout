from __future__ import annotations

import argparse
import csv
import html
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Draw, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize


DEFAULT_SOURCE = Path(
    "outputs/GOLD_FINAL_60_v2/review/compounds_merged_all_annotated.csv"
)
DEFAULT_OUTPUT = Path("outputs/gspt1_network")


def clean(value: Any) -> str:
    return str(value or "").strip()


def normalize_structure(smiles: str) -> tuple[str, Any] | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
    except Exception:
        pass
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True), mol


DC50_RE = re.compile(
    r"(?P<qualifier><=|>=|<|>|~|≈)?\s*(?P<value>\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)"
    r"\s*(?P<unit>pM|nM|[uµμ]M|mM|M)?",
    re.IGNORECASE,
)
UNIT_TO_NM = {"pm": 1e-3, "nm": 1.0, "um": 1e3, "mm": 1e6, "m": 1e9}


def parse_dc50(value: str, separate_unit: str = "") -> dict[str, Any] | None:
    text = f"{clean(value)} {clean(separate_unit)}".strip()
    match = DC50_RE.search(text.replace("μ", "u").replace("µ", "u"))
    if not match:
        return None
    unit = (match.group("unit") or clean(separate_unit) or "nM").replace("μ", "u").replace("µ", "u")
    factor = UNIT_TO_NM.get(unit.lower())
    if factor is None:
        return None
    nm = float(match.group("value")) * factor
    if nm <= 0:
        return None
    return {
        "raw": clean(value),
        "qualifier": match.group("qualifier") or "=",
        "nm": nm,
        "pdc50": 9.0 - math.log10(nm),
    }


def activity_key(row: dict[str, str]) -> tuple[str, ...] | None:
    target = clean(row.get("target"))
    metric = clean(row.get("metric_name"))
    value = clean(row.get("extracted_value"))
    if not (target or metric or value):
        return None
    return tuple(
        clean(row.get(key)).casefold()
        for key in (
            "article_uid",
            "target",
            "metric_name",
            "extracted_value",
            "unit",
            "cell_type",
            "recruiting_protein",
            "page_index",
        )
    )


def article_uid(row: dict[str, str]) -> str:
    """Prefer the explicit article id and support downstream files keyed by sample_id."""
    return clean(row.get("article_uid")) or clean(row.get("sample_id"))


def mol_svg(mol: Any) -> str:
    drawer = Draw.rdMolDraw2D.MolDraw2DSVG(300, 210)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.padding = 0.08
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText().replace("svg:", "")
    svg = re.sub(r"<\?xml.*?\?>", "", svg, flags=re.DOTALL)
    return svg.strip()


def classical_mds(distances: np.ndarray) -> np.ndarray:
    n = distances.shape[0]
    if n == 1:
        return np.array([[0.0, 0.0]])
    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ (distances**2) @ centering
    values, vectors = np.linalg.eigh(gram)
    order = np.argsort(values)[::-1][:2]
    values = np.maximum(values[order], 0)
    return vectors[:, order] * np.sqrt(values)


def embed(distances: np.ndarray, layout: str = "auto") -> tuple[np.ndarray, str]:
    n = distances.shape[0]
    if n <= 2:
        return classical_mds(distances), "classical MDS"
    if layout == "mds":
        return classical_mds(distances), "classical MDS (Tanimoto distance)"
    try:
        import umap

        model = umap.UMAP(
            n_components=2,
            n_neighbors=max(2, min(15, n - 1)),
            min_dist=0.15,
            metric="precomputed",
            random_state=42,
        )
        return model.fit_transform(distances), "UMAP (Tanimoto distance)"
    except Exception as exc:
        print(f"UMAP unavailable ({type(exc).__name__}: {exc}); using classical MDS")
        return classical_mds(distances), "classical MDS (Tanimoto distance)"


def scale_coordinates(coords: np.ndarray) -> np.ndarray:
    result = np.zeros_like(coords, dtype=float)
    for axis in range(2):
        low = float(coords[:, axis].min())
        high = float(coords[:, axis].max())
        if math.isclose(low, high):
            result[:, axis] = 0.5
        else:
            result[:, axis] = (coords[:, axis] - low) / (high - low)
    return result


def relax_collisions(coords: np.ndarray, radii: np.ndarray, iterations: int = 70) -> np.ndarray:
    """Reduce overlap while keeping nodes anchored near the chemical embedding."""
    from scipy.spatial import cKDTree

    width, height = 856.0, 576.0
    points = coords * np.array([width, height])
    anchors = points.copy()
    max_distance = float(radii.max() * 2 + 2) if len(radii) else 0.0
    for step in range(iterations):
        shifts = np.zeros_like(points)
        for i, j in cKDTree(points).query_pairs(max_distance):
            delta = points[j] - points[i]
            distance = float(np.linalg.norm(delta))
            minimum = float(radii[i] + radii[j] + 0.8)
            if distance >= minimum:
                continue
            if distance < 1e-8:
                angle = ((i * 131 + j * 17) % 360) * math.pi / 180.0
                direction = np.array([math.cos(angle), math.sin(angle)])
                distance = 0.01
            else:
                direction = delta / distance
            push = (minimum - distance) * 0.28
            shifts[i] -= direction * push
            shifts[j] += direction * push
        cooling = 0.55 * (1.0 - 0.45 * step / max(1, iterations - 1))
        points += shifts * cooling
        points += (anchors - points) * 0.045
        points[:, 0] = np.clip(points[:, 0], radii + 1, width - radii - 1)
        points[:, 1] = np.clip(points[:, 1], radii + 1, height - radii - 1)
    return points / np.array([width, height])


def decide_protagonist(
    article_id: str,
    node_ids: set[str],
    nodes_by_id: dict[str, dict[str, Any]],
    curated_decisions: dict[str, Any],
) -> dict[str, Any]:
    max_count = max(nodes_by_id[node_id]["article_activity_counts"].get(article_id, 0) for node_id in node_ids)
    candidates = sorted(
        node_id
        for node_id in node_ids
        if nodes_by_id[node_id]["article_activity_counts"].get(article_id, 0) == max_count
    )
    if len(candidates) == 1:
        selected = candidates[0]
        method = "unique_max_activity_count"
        rationale = "该分子的独立活性词条数为文中唯一最高值。"
        confidence = "high"
    else:
        curated = curated_decisions.get(article_id, {})
        selected_name = clean(curated.get("selected_compound"))
        selected = next(
            (
                node_id
                for node_id in candidates
                if selected_name in {nodes_by_id[node_id]["compound_id"], nodes_by_id[node_id]["name"]}
            ),
            "",
        )
        if not selected:
            # Reproducible fallback for unreviewed articles. The audit marks it clearly.
            selected = min(
                candidates,
                key=lambda node_id: (
                    nodes_by_id[node_id]["article_best_dc50_nm"].get(article_id)
                    if nodes_by_id[node_id]["article_best_dc50_nm"].get(article_id) is not None
                    else math.inf,
                    nodes_by_id[node_id]["name"],
                ),
            )
            method = "pending_llm_dc50_fallback"
            rationale = "并列候选尚无LLM审定记录，暂按最低可解析DC50选择；需补充LLM审计。"
            confidence = "low"
        else:
            method = "llm_tie_adjudication"
            rationale = clean(curated.get("rationale")) or "LLM在并列候选中按最低DC50进行选择。"
            confidence = clean(curated.get("confidence")) or "medium"
    return {
        "article_uid": article_id,
        "selected_node_id": selected,
        "selected_compound": nodes_by_id[selected]["name"],
        "max_activity_count": max_count,
        "selected_article_dc50_nm": nodes_by_id[selected]["article_best_dc50_nm"].get(article_id),
        "candidate_compounds": [nodes_by_id[node_id]["name"] for node_id in candidates],
        "method": method,
        "confidence": confidence,
        "rationale": rationale,
    }


def build(
    source: Path,
    output_dir: Path,
    decisions_path: Path,
    template_path: Path,
    layout: str,
    include_all_articles: bool,
) -> None:
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))

    for source_row_number, row in enumerate(rows, start=2):
        row["article_uid"] = article_uid(row)
        row["_source_row_number"] = str(source_row_number)
        row["_source_file"] = str(source.resolve())

    gspt1_articles = {
        article_uid(row)
        for row in rows
        if clean(row.get("target")).casefold() == "gspt1"
    }
    included = rows if include_all_articles else [row for row in rows if article_uid(row) in gspt1_articles]

    curated_decisions: dict[str, Any] = {}
    if decisions_path.exists():
        curated_decisions = json.loads(decisions_path.read_text(encoding="utf-8"))

    grouped: dict[str, list[tuple[dict[str, str], Any]]] = defaultdict(list)
    exclusions: list[dict[str, str]] = []
    for row in included:
        raw_smiles = clean(row.get("effective_gold_smiles")) or clean(row.get("smiles"))
        normalized = normalize_structure(raw_smiles)
        if normalized is None:
            exclusions.append({**row, "reason": "missing_or_invalid_smiles"})
            continue
        canonical, mol = normalized
        grouped[canonical].append((row, mol))

    nodes: list[dict[str, Any]] = []
    article_nodes: dict[str, set[str]] = defaultdict(set)
    for index, (canonical, members) in enumerate(sorted(grouped.items()), start=1):
        rows_for_node = [item[0] for item in members]
        mol = members[0][1]
        node_id = f"mol-{index:04d}"
        names = [clean(row.get("compound_name")) or clean(row.get("compound_id")) for row in rows_for_node]
        name = next((value for value in names if value), node_id)
        compound_id = next((clean(row.get("compound_id")) for row in rows_for_node if clean(row.get("compound_id"))), name)
        article_ids = sorted({article_uid(row) for row in rows_for_node})
        for article_id in article_ids:
            article_nodes[article_id].add(node_id)

        seen_activities: set[tuple[str, ...]] = set()
        activities: list[dict[str, Any]] = []
        article_activity_counts: dict[str, int] = defaultdict(int)
        dc50_values: list[dict[str, Any]] = []
        for row in rows_for_node:
            key = activity_key(row)
            if key is None or key in seen_activities:
                continue
            seen_activities.add(key)
            article_id = article_uid(row)
            article_activity_counts[article_id] += 1
            record = {
                "article_uid": article_id,
                "target": clean(row.get("target")),
                "metric": clean(row.get("metric_name")),
                "value": clean(row.get("extracted_value")),
                "unit": clean(row.get("unit")),
                "cell_type": clean(row.get("cell_type")),
                "recruiting_protein": clean(row.get("recruiting_protein")),
                "page_index": clean(row.get("page_index")),
                "smiles_source": clean(row.get("smiles_source")),
                "verification_status": clean(row.get("verification_status")),
                "source_row_number": clean(row.get("_source_row_number")),
            }
            activities.append(record)
            if record["target"].casefold() == "gspt1" and record["metric"].casefold() == "dc50":
                parsed = parse_dc50(record["value"], record["unit"])
                if parsed:
                    dc50_values.append({**parsed, **record})

        best_dc50 = min(dc50_values, key=lambda value: value["nm"]) if dc50_values else None
        article_best_dc50_nm: dict[str, float] = {}
        for dc50 in dc50_values:
            article_id = dc50["article_uid"]
            article_best_dc50_nm[article_id] = min(article_best_dc50_nm.get(article_id, math.inf), dc50["nm"])
        nodes.append(
            {
                "id": node_id,
                "name": name,
                "compound_id": compound_id,
                "compound_ids": sorted({clean(row.get("compound_id")) for row in rows_for_node if clean(row.get("compound_id"))}),
                "compound_names": sorted({clean(row.get("compound_name")) for row in rows_for_node if clean(row.get("compound_name"))}),
                "smiles": canonical,
                "articles": article_ids,
                "activity_count": len(activities),
                "article_activity_counts": dict(article_activity_counts),
                "activities": activities,
                "best_dc50_nm": best_dc50["nm"] if best_dc50 else None,
                "best_dc50_raw": best_dc50["raw"] if best_dc50 else "",
                "pdc50": best_dc50["pdc50"] if best_dc50 else None,
                "article_best_dc50_nm": article_best_dc50_nm,
                "dc50_count": len(dc50_values),
                "structure_svg": mol_svg(mol),
                "source_records": rows_for_node,
                "mol": mol,
            }
        )

    max_activity = max((node["activity_count"] for node in nodes), default=0)
    radii = np.array(
        [2.0 + (6.0 * math.sqrt(node["activity_count"] / max_activity) if max_activity else 0.0) for node in nodes],
        dtype=float,
    )
    fingerprints = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprints(
        [node["mol"] for node in nodes]
    )
    distances = np.zeros((len(nodes), len(nodes)), dtype=float)
    for i, fp in enumerate(fingerprints):
        similarities = DataStructs.BulkTanimotoSimilarity(fp, fingerprints)
        distances[i, :] = [1.0 - value for value in similarities]
    coords, layout_method = embed(distances, layout)
    overlap_coords = scale_coordinates(coords)
    repulsion_coords = relax_collisions(overlap_coords.copy(), radii)

    nodes_by_id = {node["id"]: node for node in nodes}
    decisions = [
        decide_protagonist(article_id, node_ids, nodes_by_id, curated_decisions)
        for article_id, node_ids in sorted(article_nodes.items())
    ]
    protagonist_articles: dict[str, list[str]] = defaultdict(list)
    edges: list[dict[str, str]] = []
    for decision in decisions:
        article_id = decision["article_uid"]
        source_id = decision["selected_node_id"]
        protagonist_articles[source_id].append(article_id)
        for target_id in sorted(article_nodes[article_id] - {source_id}):
            edges.append({"source": source_id, "target": target_id, "article_uid": article_id})

    for index, node in enumerate(nodes):
        node["x"] = round(float(repulsion_coords[index, 0]), 6)
        node["y"] = round(float(repulsion_coords[index, 1]), 6)
        node["x_repulsion"] = node["x"]
        node["y_repulsion"] = node["y"]
        node["x_overlap"] = round(float(overlap_coords[index, 0]), 6)
        node["y_overlap"] = round(float(overlap_coords[index, 1]), 6)
        node["radius"] = round(float(radii[index]), 3)
        node["opacity"] = 0.38 if node["activity_count"] == 0 else 0.92
        node["protagonist_articles"] = protagonist_articles.get(node["id"], [])
        del node["mol"]

    graph = {
        "meta": {
            "target": "GSPT1",
            "source": str(source.resolve()),
            "layout_method": layout_method,
            "fingerprint": "Morgan radius=2, 2048 bits",
            "distance": "1 - Tanimoto similarity",
            "overlap_handling": "switchable weak anchor-preserving repulsion / original overlapping projection",
            "node_count": len(nodes),
            "edge_count": len(edges),
            "article_count": len(article_nodes),
            "source_row_count": len(rows),
            "included_source_row_count": len(included),
            "unresolved_source_row_count": len(exclusions),
            "max_activity_count": max_activity,
            "radius_range_px": [2, 8],
            "dc50_color_domain_pdc50": [4, 10],
        },
        "nodes": nodes,
        "edges": edges,
        "decisions": decisions,
        "unresolved_records": exclusions,
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "graph_data.json").write_text(json.dumps(graph, ensure_ascii=False, indent=2), encoding="utf-8")
    with (output_dir / "nodes.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        fields = ["id", "name", "compound_id", "smiles", "articles", "activity_count", "best_dc50_nm", "pdc50", "radius", "x", "y", "protagonist_articles"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for node in nodes:
            writer.writerow({key: ";".join(node[key]) if isinstance(node.get(key), list) else node.get(key, "") for key in fields})
    with (output_dir / "edges.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["source", "target", "article_uid"])
        writer.writeheader()
        writer.writerows(edges)
    with (output_dir / "protagonist_decisions.jsonl").open("w", encoding="utf-8") as handle:
        for decision in decisions:
            handle.write(json.dumps(decision, ensure_ascii=False) + "\n")
    with (output_dir / "excluded_records.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        fields = list(dict.fromkeys([key for row in exclusions for key in row.keys()])) or ["reason"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(exclusions)

    template = template_path.read_text(encoding="utf-8")
    payload = json.dumps(graph, ensure_ascii=False).replace("</", "<\\/")
    document = template.replace("/*__GRAPH_DATA__*/", payload)
    (output_dir / "index.html").write_text(document, encoding="utf-8")
    print(json.dumps(graph["meta"], ensure_ascii=False, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description="Build the interactive GSPT1 structure/activity network.")
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--decisions", type=Path, default=Path("auxiliary_scripts/gspt1_protagonist_decisions.json"))
    parser.add_argument("--template", type=Path, default=Path("auxiliary_scripts/gspt1_network_template.html"))
    parser.add_argument("--layout", choices=("auto", "umap", "mds"), default="auto")
    parser.add_argument(
        "--include-all-articles",
        action="store_true",
        help="Include every article/sample in a target-specific input file, even when target is blank.",
    )
    args = parser.parse_args()
    build(args.source, args.output, args.decisions, args.template, args.layout, args.include_all_articles)


if __name__ == "__main__":
    main()
