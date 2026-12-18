"""Command-line interface for execution, status, recovery, and dry-run audit."""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .config import ConfigurationError, capability_report, load_config, validate_config
from .constants import STAGES
from .logging_setup import configure_logging
from .workflow import PipelineInterrupted, Workflow


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description="Restartable MODELLER comparative protein modelling pipeline"
    )
    result.add_argument("--config", required=True, help="YAML configuration file")
    result.add_argument("--input", help="FASTA input; overrides project.input_fasta")
    result.add_argument(
        "--output-dir",
        help=(
            "self-contained run directory; stores results, work, cache, logs, "
            "and checkpoint database beneath this path"
        ),
    )
    result.add_argument(
        "--resume",
        action="store_true",
        help="compatibility flag; verified checkpoint resume is always the default",
    )
    result.add_argument(
        "--status", action="store_true", help="show persistent target status and exit"
    )
    result.add_argument(
        "--retry-failed",
        action="store_true",
        help="compatibility flag; failed stages are retried automatically",
    )
    result.add_argument(
        "--target", help="limit execution/status to one persistent target ID"
    )
    result.add_argument(
        "--from-stage",
        choices=STAGES,
        help="manually invalidate this completed stage and all downstream stages",
    )
    result.add_argument(
        "--dry-run",
        action="store_true",
        help="audit config/capabilities without computation",
    )
    result.add_argument(
        "--force-restart",
        action="store_true",
        help="explicitly invalidate every stage for selected targets",
    )
    return result


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        cfg = load_config(
            Path(args.config),
            input_override=args.input,
            output_override=args.output_dir,
            dry_run=True if args.dry_run else None,
        )
        log_dir = Path(cfg["project"]["log_directory"])
        logger = configure_logging(
            log_dir, cfg["execution"]["log_level"], cfg["execution"]["verbose"]
        )
        core_errors = validate_config(
            cfg, require_input=not args.status, require_runtime=False
        )
        if core_errors:
            raise ConfigurationError(core_errors)
        if args.dry_run:
            rows = capability_report(cfg)
            runtime_errors = validate_config(
                cfg, require_input=True, require_runtime=True
            )
            print(
                json.dumps(
                    {
                        "configuration_valid": not runtime_errors,
                        "errors": runtime_errors,
                        "capabilities": rows,
                    },
                    indent=2,
                )
            )
            return 2 if runtime_errors else 0
        if not args.status:
            runtime_errors = validate_config(
                cfg, require_input=True, require_runtime=True
            )
            if runtime_errors:
                raise ConfigurationError(runtime_errors)
        workflow = Workflow(cfg, logger)
        if args.status:
            rows = [dict(x) for x in workflow.state.targets(args.target)]
            print(json.dumps(rows, indent=2))
            return 0
        if args.resume or args.retry_failed:
            logger.info(
                "Resume is automatic; compatibility flag(s) do not change execution"
            )
        targets = workflow.initialize_targets()
        if args.target:
            targets = [x for x in targets if x.target_id == args.target]
            if not targets:
                raise ValueError(f"target not found in input: {args.target}")
        # Every invocation is a resume operation unless force_restart or an
        # explicit from_stage rollback is requested. run_target validates the
        # checkpoint status, files, and checksums (and reports config changes),
        # then begins at the first incomplete stage. This also retries the stage that last
        # failed, regardless of whether its previous error was classified as
        # retryable or permanent.
        runnable = targets
        failures = 0
        print(
            f"Pipeline starting: {len(runnable)} target(s); results: {workflow.output}",
            flush=True,
        )

        def run_one(target):
            workflow.run_target(
                target,
                from_stage=args.from_stage,
                force_restart=args.force_restart or cfg["execution"]["force_restart"],
            )

        parallel = int(cfg["execution"].get("parallel_targets", 1))
        if parallel > 1 and len(runnable) > 1:
            with ThreadPoolExecutor(max_workers=parallel) as pool:
                futures = {pool.submit(run_one, target): target for target in runnable}
                for future in as_completed(futures):
                    try:
                        future.result()
                    except PipelineInterrupted:
                        workflow.write_project_reports()
                        return 130
                    except Exception:
                        failures += 1
                        if cfg["execution"].get("fail_fast", False):
                            for pending in futures:
                                pending.cancel()
                            break
        else:
            for target in runnable:
                try:
                    run_one(target)
                except PipelineInterrupted:
                    workflow.write_project_reports()
                    return 130
                except Exception:
                    failures += 1
                    if cfg["execution"].get("fail_fast", False):
                        break
        workflow.write_project_reports()
        final_states = {
            row["target_id"]: row for row in workflow.state.targets(args.target)
        }
        selected_states = [
            final_states[target.target_id]
            for target in targets
            if target.target_id in final_states
        ]
        completed = sum(row["status"] == "COMPLETED" for row in selected_states)
        failed = sum(str(row["status"]).startswith("FAILED") for row in selected_states)
        print(
            f"Pipeline finished: {completed} completed, {failed} failed; "
            f"results: {workflow.output}",
            flush=True,
        )
        print(
            f"Summary: {workflow.output / 'pipeline_summary.json'}",
            flush=True,
        )
        if failed:
            print(
                f"Error log: {Path(cfg['project']['log_directory']) / 'errors.log'}",
                file=sys.stderr,
                flush=True,
            )
        return 1 if failures or failed else 0
    except (ConfigurationError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
