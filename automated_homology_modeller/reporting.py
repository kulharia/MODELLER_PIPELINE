"""Atomic CSV and self-contained live HTML report writers."""

from __future__ import annotations

import csv
import html
import io
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .constants import STAGES
from .utils import atomic_write_text


STAGE_DETAILS: dict[str, tuple[str, tuple[str, ...]]] = {
    "INPUT_VALIDATED": (
        "Validate, normalize, and uniquely identify each FASTA sequence.",
        ("sequence",),
    ),
    "TEMPLATE_SEARCH_COMPLETED": (
        "Search sequence databases for experimentally determined templates.",
        ("template_search", "tools.blastp", "tools.mmseqs", "tools.hhsearch"),
    ),
    "TEMPLATES_RETRIEVED": (
        "Retrieve coordinate files for candidate PDB structures.",
        ("tools.pdb",),
    ),
    "TEMPLATES_ASSESSED": (
        "Assess chain completeness, resolution, coverage, and coordinate quality.",
        ("template_search", "selection.template_weights"),
    ),
    "TEMPLATES_SELECTED": (
        "Rank candidate templates and select structures for modelling.",
        ("template_search", "selection.template_weights"),
    ),
    "ALIGNMENT_COMPLETED": (
        "Build the target-template alignment used by MODELLER.",
        ("alignment", "tools.mafft"),
    ),
    "ALIGNMENT_VALIDATED": (
        "Check alignment coverage, gaps, and consistency.",
        ("alignment",),
    ),
    "MODELLING_COMPLETED": (
        "Generate comparative models and calculate assessment scores.",
        ("modelling", "tools.modeller"),
    ),
    "LOOP_REFINEMENT_COMPLETED": (
        "Refine variable loop regions in candidate models.",
        ("loop_refinement",),
    ),
    "SIDECHAIN_REFINEMENT_COMPLETED": (
        "Prepare sidechains and standardize structures for physical refinement.",
        ("sidechain_refinement",),
    ),
    "STRUCTURAL_REFINEMENT_COMPLETED": (
        "Add missing atoms and minimize restrained force-field energy with OpenMM.",
        ("refinement", "tools.pdbfixer", "tools.openmm"),
    ),
    "VALIDATION_COMPLETED": (
        "Measure sequence agreement, geometry, clashes, completeness, and secondary structure.",
        ("validation", "tools.validation"),
    ),
    "MODEL_RANKED": (
        "Combine validation and modelling evidence to rank eligible models.",
        ("selection.model_weights", "selection.require_sequence_match"),
    ),
    "FINAL_STRUCTURE_GENERATED": (
        "Export the best model and retain ranked alternatives.",
        ("selection.retain_top_models", "reporting"),
    ),
    "PUBLICATION_GRAPHICS_COMPLETED": (
        "Create 500-DPI, presentation-ready scientific figures and record external validation availability.",
        ("reporting", "tools.validation"),
    ),
    "COMPLETED": (
        "Record successful completion after all outputs are verified.",
        ("reporting",),
    ),
}


def write_csv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    output = io.StringIO()
    names = fields or (list(rows[0]) if rows else [])
    if names:
        writer = csv.DictWriter(output, fieldnames=names, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    atomic_write_text(path, output.getvalue())


def _escape(value: Any) -> str:
    return html.escape("" if value is None else str(value))


def _read_json(path: Path) -> Any | None:
    try:
        return json.loads(path.read_text()) if path.is_file() else None
    except (OSError, ValueError):
        return None


def _nested(config: dict, dotted: str) -> Any:
    value: Any = config
    for part in dotted.split("."):
        if not isinstance(value, dict) or part not in value:
            return None
        value = value[part]
    return value


def _stage_parameters(config: dict, stage: str) -> dict[str, Any]:
    paths = STAGE_DETAILS.get(stage, ("", ()))[1]
    return {
        dotted: value
        for dotted in paths
        if (value := _nested(config, dotted)) is not None
    }


def _duration(started: str | None, completed: str | None) -> str:
    if not started:
        return "—"
    try:
        begin = datetime.fromisoformat(started)
        end = (
            datetime.fromisoformat(completed)
            if completed
            else datetime.now(timezone.utc)
        )
        seconds = max(0, int((end - begin).total_seconds()))
    except (TypeError, ValueError):
        return "—"
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    if hours:
        return f"{hours}h {minutes}m {seconds}s"
    return f"{minutes}m {seconds}s" if minutes else f"{seconds}s"


def _href(file_name: str, report_path: Path, output_root: Path) -> str | None:
    try:
        candidate = Path(file_name).resolve()
        candidate.relative_to(output_root.resolve())
        return candidate.relative_to(report_path.parent.resolve()).as_posix()
    except (OSError, ValueError):
        return None


def _artifact_list(payload: str | None, report_path: Path, output_root: Path) -> str:
    try:
        artifacts = json.loads(payload or "{}")
    except ValueError:
        artifacts = {}
    if not artifacts:
        return "<span class='muted'>None recorded</span>"
    items = []
    for name, checksum in artifacts.items():
        link = _href(name, report_path, output_root)
        label = _escape(Path(name).name)
        rendered = f"<a href='{_escape(link)}'>{label}</a>" if link else label
        items.append(
            f"<li>{rendered}<small>{_escape(name)} · SHA256 {_escape(str(checksum)[:12])}…</small></li>"
        )
    return "<ul class='artifacts'>" + "".join(items) + "</ul>"


def _json_block(value: Any) -> str:
    rendered = json.dumps(value, indent=2, sort_keys=True, default=str)
    return f"<pre>{_escape(rendered)}</pre>"


def _result_table(
    title: str,
    source: Path,
    rows: list[dict],
    fields: list[tuple[str, str]],
    report_path: Path,
    output_root: Path,
) -> str:
    headers = "".join(f"<th>{_escape(label)}</th>" for _, label in fields)
    body = []
    for row in rows[:10]:
        cells = []
        for dotted, _label in fields:
            value: Any = row
            for part in dotted.split("."):
                value = value.get(part) if isinstance(value, dict) else None
            if isinstance(value, float):
                value = f"{value:.3f}"
            elif isinstance(value, (dict, list)):
                value = json.dumps(value, separators=(",", ":"), default=str)
                if len(value) > 72:
                    value = value[:69] + "…"
            cells.append(f"<td>{_escape(value if value is not None else '—')}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    link = _href(str(source), report_path, output_root)
    full_data = (
        f" <a class='source' href='{_escape(link)}'>full data</a>" if link else ""
    )
    return (
        f"<div class='result-block'><h4>{_escape(title)}{full_data}</h4>"
        f"<div class='table-wrap'><table><thead><tr>{headers}</tr></thead>"
        f"<tbody>{''.join(body)}</tbody></table></div></div>"
    )


def _target_results(target_root: Path, report_path: Path, output_root: Path) -> str:
    specifications = [
        (
            "Selected templates",
            target_root / "templates" / "selected_templates.json",
            [
                ("pdb_id", "PDB"),
                ("chain_id", "Chain"),
                ("sequence_identity", "Identity %"),
                ("query_coverage", "Coverage %"),
                ("resolution_angstrom", "Resolution Å"),
            ],
        ),
        (
            "Generated models",
            target_root / "modelling" / "model_scores.json",
            [("model_id", "Model"), ("dope_score", "DOPE"), ("ga341_score", "GA341")],
        ),
        (
            "OpenMM refinement",
            target_root / "refinement" / "energy_minimized" / "refinement_report.json",
            [
                ("model_id", "Model"),
                ("refinement.openmm_platform", "Platform"),
                ("refinement.initial_energy_kj_mol", "Initial kJ/mol"),
                ("refinement.final_energy_kj_mol", "Final kJ/mol"),
            ],
        ),
        (
            "Model ranking",
            target_root / "validation" / "model_ranking.json",
            [
                ("rank", "Rank"),
                ("model_id", "Model"),
                ("ranking_score", "Score"),
                ("validation_status", "Validation"),
                ("eligible", "Eligible"),
            ],
        ),
    ]
    blocks = []
    for title, source, fields in specifications:
        data = _read_json(source)
        if isinstance(data, list) and data:
            blocks.append(
                _result_table(title, source, data, fields, report_path, output_root)
            )
    manifest_path = (
        output_root
        / "publication_ready_images"
        / target_root.name
        / "publication_graphics_manifest.json"
    )
    manifest = _read_json(manifest_path)
    if isinstance(manifest, dict) and manifest.get("figures"):
        cards = []
        for figure in manifest["figures"]:
            link = _href(figure["path"], report_path, output_root)
            if link:
                cards.append(
                    f"<a class='figure-card' href='{_escape(link)}'><img src='{_escape(link)}' alt='{_escape(figure['title'])}'>"
                    f"<strong>{_escape(figure['title'])}</strong><span>{_escape(figure['description'])}</span></a>"
                )
        manifest_link = _href(str(manifest_path), report_path, output_root)
        blocks.append(
            "<div class='result-block'><h4>Publication-ready figures "
            f"<a class='source' href='{_escape(manifest_link)}'>manifest</a></h4>"
            f"<div class='figure-gallery'>{''.join(cards)}</div></div>"
        )
    return (
        "".join(blocks)
        or "<p class='muted'>Results will appear here as stages finish.</p>"
    )


def execution_html(
    path: Path,
    targets: list[dict],
    *,
    checkpoints: list[dict] | None = None,
    config: dict | None = None,
    output_root: Path | None = None,
    capabilities: list[dict] | None = None,
) -> None:
    """Write a readable report that remains complete at every pipeline stage."""
    checkpoints = checkpoints or []
    config = config or {}
    output_root = (output_root or path.parent).resolve()
    checkpoint_map = {(row["target_id"], row["stage"]): row for row in checkpoints}
    active = any(row.get("status") == "RUNNING" for row in checkpoints) or any(
        row.get("status") in {"PENDING", "RUNNING"} for row in targets
    )
    completed_targets = sum(row.get("status") == "COMPLETED" for row in targets)
    failed_targets = sum(
        str(row.get("status", "")).startswith("FAILED") for row in targets
    )
    generated = datetime.now().astimezone().strftime("%d %b %Y, %H:%M:%S %Z")
    target_sections = []
    for target in targets:
        target_id = str(target["target_id"])
        stage_rows = []
        completed_stages = 0
        for number, stage in enumerate(STAGES, 1):
            checkpoint = checkpoint_map.get((target_id, stage))
            status = (
                str(checkpoint.get("status", "PENDING")) if checkpoint else "PENDING"
            )
            completed_stages += status == "COMPLETED"
            description = STAGE_DETAILS.get(stage, ("Pipeline operation.", ()))[0]
            started = checkpoint.get("started_at") if checkpoint else None
            completed = checkpoint.get("completed_at") if checkpoint else None
            error = checkpoint.get("error_message") if checkpoint else None
            log_file = checkpoint.get("log_file") if checkpoint else None
            log_link = _href(log_file, path, output_root) if log_file else None
            params = _stage_parameters(config, stage)
            details = (
                "<div class='detail-grid'>"
                f"<div><h5>Inputs</h5>{_artifact_list(checkpoint.get('input_checksums_json') if checkpoint else None, path, output_root)}</div>"
                f"<div><h5>Outputs</h5>{_artifact_list(checkpoint.get('output_checksums_json') if checkpoint else None, path, output_root)}</div>"
                "</div>"
            )
            if params:
                details += f"<details><summary>Parameters used for this step</summary>{_json_block(params)}</details>"
            if error:
                details += (
                    f"<div class='error'><strong>Error:</strong> {_escape(error)}</div>"
                )
            if log_link:
                details += f"<p><a href='{_escape(log_link)}'>Open stage log</a></p>"
            stage_rows.append(
                f"<article class='stage {status.lower()}'><div class='stage-number'>{number}</div>"
                f"<div class='stage-main'><div class='stage-heading'><h4>{_escape(stage.replace('_', ' ').title())}</h4>"
                f"<span class='badge'>{_escape(status)}</span></div><p>{_escape(description)}</p>"
                f"<div class='meta'>Started: {_escape(started or '—')} · Duration: "
                f"<span class='duration{' live-duration' if status == 'RUNNING' else ''}' data-started='{_escape(started or '')}'>{_escape(_duration(started, completed))}</span></div>"
                f"<details><summary>Files and details</summary>{details}</details></div></article>"
            )
        progress = round(100 * completed_stages / len(STAGES))
        target_error = target.get("error_message")
        target_sections.append(
            f"<section class='target' id='{_escape(target_id)}'><div class='target-title'><div><h2>{_escape(target_id)}</h2>"
            f"<p>{_escape(target.get('original_header', ''))}</p></div><span class='target-status {_escape(str(target.get('status', '')).lower())}'>{_escape(target.get('status', 'UNKNOWN'))}</span></div>"
            f"<div class='progress-label'><span>{completed_stages} of {len(STAGES)} stages complete</span><strong>{progress}%</strong></div>"
            f"<div class='progress'><span style='width:{progress}%'></span></div>"
            + (
                f"<div class='error'><strong>Latest error:</strong> {_escape(target_error)}</div>"
                if target_error
                else ""
            )
            + "<h3>Result highlights</h3>"
            + _target_results(output_root / target_id, path, output_root)
            + "<h3>Pipeline steps</h3>"
            + "".join(stage_rows)
            + "</section>"
        )
    capability_rows = "".join(
        "<tr>"
        f"<td>{_escape(row.get('capability'))}</td><td>{'Available' if row.get('available') else 'Unavailable'}</td>"
        f"<td>{_escape(row.get('version') or row.get('executable') or '—')}</td></tr>"
        for row in (capabilities or [])
    )
    public_config = {
        key: value for key, value in config.items() if not key.startswith("_")
    }
    refresh = "<meta http-equiv='refresh' content='15'>" if active else ""
    body = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">{refresh}<title>Homology modelling pipeline report</title>
<style>
:root{{--bg:#f4f7fb;--card:#fff;--ink:#172033;--muted:#667085;--line:#dfe5ef;--blue:#2563eb;--green:#15803d;--red:#b42318}}*{{box-sizing:border-box}}body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,-apple-system,Segoe UI,sans-serif}}main{{max-width:1180px;margin:auto;padding:28px 18px 80px}}h1,h2,h3,h4,h5{{line-height:1.2;margin-top:0}}a{{color:var(--blue);text-decoration:none}}a:hover{{text-decoration:underline}}.hero,.target,.panel{{background:var(--card);border:1px solid var(--line);border-radius:16px;box-shadow:0 5px 20px #1720330a}}.hero{{padding:26px;margin-bottom:20px;background:linear-gradient(135deg,#fff,#eef4ff)}}.hero p{{color:var(--muted);max-width:850px}}.summary{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-top:20px}}.metric{{padding:14px;background:#fff;border:1px solid var(--line);border-radius:12px}}.metric strong{{display:block;font-size:22px}}.metric span,.muted,.meta{{color:var(--muted);font-size:13px}}.target{{padding:24px;margin:20px 0}}.target-title,.stage-heading,.progress-label{{display:flex;justify-content:space-between;gap:16px;align-items:center}}.target-title p{{color:var(--muted);margin:4px 0}}.target-status,.badge{{font-size:12px;font-weight:700;padding:5px 9px;border-radius:999px;background:#eef2f6;white-space:nowrap}}.target-status.completed,.completed .badge{{color:var(--green);background:#eaf8ef}}.target-status.failed_permanent,.target-status.failed_retryable,.failed .badge{{color:var(--red);background:#fff0ee}}.running .badge{{color:var(--blue);background:#eaf1ff}}.progress-label{{margin-top:18px;font-size:13px}}.progress{{height:10px;background:#e8edf5;border-radius:999px;overflow:hidden;margin:7px 0 24px}}.progress span{{display:block;height:100%;background:linear-gradient(90deg,#2563eb,#16a34a)}}.stage{{display:flex;gap:14px;border-top:1px solid var(--line);padding:18px 0}}.stage-number{{width:30px;height:30px;flex:none;border-radius:50%;display:grid;place-items:center;background:#eef2f6;font-weight:700}}.completed .stage-number{{background:#dcfce7;color:var(--green)}}.running .stage-number{{background:#dbeafe;color:var(--blue)}}.failed .stage-number{{background:#fee2e2;color:var(--red)}}.stage-main{{min-width:0;flex:1}}.stage-main h4{{margin:0}}.stage-main>p{{margin:7px 0;color:#475467}}details{{margin-top:10px}}summary{{cursor:pointer;font-weight:600;color:#344054}}.detail-grid{{display:grid;grid-template-columns:1fr 1fr;gap:18px;margin-top:12px}}pre{{white-space:pre-wrap;word-break:break-word;background:#101828;color:#e6edf7;padding:14px;border-radius:10px;max-height:420px;overflow:auto;font-size:12px}}.artifacts{{padding-left:18px;margin:8px 0}}.artifacts li{{margin:7px 0;word-break:break-all}}.artifacts small{{display:block;color:var(--muted)}}.error{{padding:12px 14px;background:#fff1f0;color:var(--red);border-left:4px solid var(--red);border-radius:8px;margin:12px 0}}.result-block{{margin:15px 0}}.result-block h4{{margin-bottom:7px}}.source{{font-size:12px;font-weight:400;margin-left:8px}}.table-wrap{{overflow:auto;border:1px solid var(--line);border-radius:10px}}table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{text-align:left;padding:9px 11px;border-bottom:1px solid var(--line);white-space:nowrap}}th{{background:#f8fafc}}tr:last-child td{{border-bottom:0}}.figure-gallery{{display:grid;grid-template-columns:repeat(3,1fr);gap:12px}}.figure-card{{display:flex;flex-direction:column;gap:6px;border:1px solid var(--line);padding:9px;border-radius:10px;color:var(--ink)}}.figure-card img{{width:100%;aspect-ratio:16/10;object-fit:contain;background:white;border-radius:6px}}.figure-card span{{font-size:11px;color:var(--muted)}}.panel{{padding:20px;margin:20px 0}}footer{{color:var(--muted);text-align:center;margin-top:30px}}@media(max-width:760px){{.summary{{grid-template-columns:1fr 1fr}}.detail-grid{{grid-template-columns:1fr}}.figure-gallery{{grid-template-columns:1fr}}.target-title,.stage-heading{{align-items:flex-start;flex-direction:column}}}}
</style></head><body><main><section class="hero"><h1>Homology modelling pipeline</h1><p>A live, restart-safe record of processing steps, parameters, generated files, results, and errors. This page is regenerated from persistent checkpoints and refreshes every 15 seconds while work is active.</p><div class="summary"><div class="metric"><strong>{len(targets)}</strong><span>Targets</span></div><div class="metric"><strong>{completed_targets}</strong><span>Completed</span></div><div class="metric"><strong>{failed_targets}</strong><span>Failed</span></div><div class="metric"><strong>{_escape(generated)}</strong><span>Last updated</span></div></div></section>
{"".join(target_sections) if target_sections else '<section class="panel"><p>No targets have been initialized yet.</p></section>'}
<section class="panel"><details><summary>Complete normalized configuration</summary>{_json_block(public_config)}</details></section><section class="panel"><details><summary>Software capabilities</summary><div class="table-wrap"><table><thead><tr><th>Capability</th><th>Status</th><th>Version or path</th></tr></thead><tbody>{capability_rows}</tbody></table></div></details></section><footer>Predicted comparative models are not experimentally validated. Quality depends on templates, alignment, force-field assumptions, and validation thresholds.</footer></main>
<script>function updateDurations(){{document.querySelectorAll('.live-duration').forEach(function(node){{const start=Date.parse(node.dataset.started);if(!Number.isFinite(start))return;let seconds=Math.max(0,Math.floor((Date.now()-start)/1000));const hours=Math.floor(seconds/3600);seconds%=3600;const minutes=Math.floor(seconds/60);seconds%=60;node.textContent=hours?hours+'h '+minutes+'m '+seconds+'s':minutes?minutes+'m '+seconds+'s':seconds+'s';}});}}updateDurations();setInterval(updateDurations,1000);</script></body></html>\n"""
    atomic_write_text(path, body)
