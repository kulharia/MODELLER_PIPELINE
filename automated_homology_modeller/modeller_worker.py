"""Executed by the configured MODELLER Python, which may differ from the orchestrator."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: modeller_worker.py JOB.json", file=sys.stderr)
        return 2
    job = json.loads(Path(sys.argv[1]).read_text())
    from modeller import environ, log, selection
    from modeller.automodel import assess, automodel, autosched, loopmodel, refine

    log.verbose()
    work = Path(job["work_directory"])
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    env = environ(rand_seed=int(job["random_seed"]))
    env.io.atom_files_directory = [
        str(Path(x).resolve().parent) for x in job["template_paths"]
    ] + [str(work)]
    methods = []
    if "DOPE" in job["assess_methods"]:
        methods.append(assess.DOPE)
    if "GA341" in job["assess_methods"]:
        methods.append(assess.GA341)
    if job["mode"] == "loop":
        ranges = job["loop_ranges"]

        class TargetedLoopModel(loopmodel):
            def select_loop_atoms(self):
                return selection(
                    *(
                        self.residue_range(f"{start}:A", f"{end}:A")
                        for start, end in ranges
                    )
                )

        model = TargetedLoopModel(
            env,
            inimodel=job["initial_model"],
            sequence=job["target_id"],
            loop_assess_methods=(assess.DOPE,),
        )
        model.starting_model = 1
        model.ending_model = 1
    else:
        model = automodel(
            env,
            alnfile=str(Path(job["alignment_file"]).resolve()),
            knowns=tuple(job["template_codes"]),
            sequence=job["target_id"],
            assess_methods=tuple(methods),
        )
        model.starting_model = 1
        model.ending_model = int(job["count"])
    level = job.get("optimization_level", "normal")
    if level == "fast":
        model.library_schedule = autosched.fast
    elif level == "slow":
        model.library_schedule = autosched.slow
    if job["mode"] == "loop":
        model.loop.starting_model = 1
        model.loop.ending_model = int(job["count"])
        model.loop.md_level = getattr(
            refine, job.get("loop_refinement_level", "slow"), refine.slow
        )
    model.make()
    outputs = []
    source = model.loop.outputs if job["mode"] == "loop" else model.outputs
    for item in source:
        serial = {}
        for key, value in item.items():
            if isinstance(value, (str, int, float, bool)) or value is None:
                serial[str(key)] = value
            elif isinstance(value, tuple):
                serial[str(key)] = list(value)
            else:
                serial[str(key)] = str(value)
        outputs.append(serial)
    Path(job["result_file"]).write_text(
        json.dumps(
            {
                "modeller_version": getattr(
                    sys.modules["modeller"], "__version__", "unknown"
                ),
                "outputs": outputs,
            },
            indent=2,
            default=str,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
