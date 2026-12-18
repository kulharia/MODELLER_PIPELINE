"""Multi-dimensional ranking without mixing unnormalized raw metrics."""

from __future__ import annotations

from pathlib import Path

from .reporting import write_csv
from .utils import atomic_write_json


def _scale(values: list[float | None], reverse: bool = False) -> list[float]:
    present = [float(x) for x in values if x is not None]
    if not present:
        return [0.5 for _ in values]
    low, high = min(present), max(present)
    scaled = [
        0.5 if x is None or high == low else (float(x) - low) / (high - low)
        for x in values
    ]
    return [1 - x for x in scaled] if reverse else scaled


def rank_models(models: list[dict], directory: Path, config: dict) -> list[dict]:
    if not models:
        raise ValueError("no models available for ranking")
    dope = _scale(
        [
            m.get("loop_dope_score")
            if isinstance(m.get("loop_dope_score"), (int, float))
            else None
            for m in models
        ],
        reverse=True,
    )
    ga341_values = []
    for model in models:
        value = model.get("ga341_score")
        if isinstance(value, list) and value:
            value = value[0]
        ga341_values.append(value if isinstance(value, (int, float)) else None)
    ga341 = _scale(ga341_values)
    coverage = _scale([m.get("sequence_coverage_pct") for m in models])
    identity = _scale([m.get("sequence_identity_pct") for m in models])
    clashes = _scale([m.get("severe_clash_count") for m in models], reverse=True)
    missing = _scale(
        [m.get("missing_sidechain_atom_count") for m in models], reverse=True
    )
    metrics = [m.get("molprobity", {}).get("metrics", {}) for m in models]
    favored = _scale([m.get("ramachandran_favored_pct") for m in metrics])
    outliers = _scale([m.get("ramachandran_outliers_pct") for m in metrics], reverse=True)
    rotamers = _scale([m.get("rotamer_outliers_pct") for m in metrics], reverse=True)
    molprobity = _scale([m.get("molprobity_score") for m in metrics], reverse=True)
    rows = []
    weights = config["selection"]["model_weights"]
    weight_total = sum(weights.values())
    for index, model in enumerate(models):
        components = {
            "coverage": coverage[index],
            "identity": identity[index],
            "clashes": clashes[index],
            "sidechain_completeness": missing[index],
            "dope_within_run": dope[index],
            "ga341_within_run": ga341[index],
            "ramachandran_favored": favored[index],
            "ramachandran_outliers": outliers[index],
            "rotamer_outliers": rotamers[index],
            "molprobity_score": molprobity[index],
        }
        score = sum(weights[name] * components[name] for name in weights) / weight_total
        eligible = (
            model["validation_status"] != "FAILED_VALIDATION"
            and model.get("molprobity", {}).get("status") == "COMPLETED"
        )
        rows.append(
            {
                **model,
                "ranking_score": round(score, 6),
                "eligible": eligible,
                "ranking_components": components,
            }
        )
    rows.sort(key=lambda x: (x["eligible"], x["ranking_score"]), reverse=True)
    for rank, row in enumerate(rows, 1):
        row["rank"] = rank
    write_csv(
        directory / "model_ranking.csv",
        [
            {k: v for k, v in row.items() if not isinstance(v, (dict, list))}
            for row in rows
        ],
    )
    atomic_write_json(directory / "model_ranking.json", rows)
    if not any(x["eligible"] for x in rows):
        raise ValueError("all generated models failed configured validation criteria")
    return rows
