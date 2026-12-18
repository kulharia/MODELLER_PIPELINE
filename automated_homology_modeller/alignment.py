"""MAFFT alignment, coordinate residue mapping, PIR writing, and validation."""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO

from .reporting import write_csv
from .utils import atomic_write_json, atomic_write_text, run_command


def _wrap(sequence: str, width: int = 75) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def align_target(
    target_id: str,
    target_sequence: str,
    templates: list[dict],
    directory: Path,
    config: dict,
) -> dict:
    directory.mkdir(parents=True, exist_ok=True)
    records = [(target_id, target_sequence)]
    for template in templates:
        records.append(
            (
                Path(template["modeller_template_pdb"]).stem,
                template["coordinate_sequence"],
            )
        )
    input_path = directory / "alignment_input.fasta"
    atomic_write_text(
        input_path, "".join(f">{name}\n{_wrap(seq)}\n" for name, seq in records)
    )
    output_path = directory / "mafft_alignment.fasta"
    strategy = config["alignment"].get("mafft_strategy", "auto")
    strategy_options = (
        ["--auto"] if strategy == "auto" else [f"--{strategy}", "--maxiterate", "1000"]
    )
    command = [
        str(config["tools"]["mafft"]["executable"]),
        *strategy_options,
        "--thread",
        str(config["tools"]["mafft"].get("threads", config["execution"]["threads"])),
        str(input_path),
    ]
    result = run_command(
        command, timeout=config["execution"]["timeout"], stdout_path=output_path
    )
    atomic_write_text(directory / "mafft.stderr.txt", result.stderr)
    aligned = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(str(output_path), "fasta")
    }
    if set(aligned) != {name for name, _ in records}:
        raise ValueError("MAFFT output identifiers do not match its inputs")
    columns = {len(value) for value in aligned.values()}
    if len(columns) != 1:
        raise ValueError("MAFFT output sequences have inconsistent lengths")
    mappings = []
    for template in templates:
        code = Path(template["modeller_template_pdb"]).stem
        residue_iter = iter(template["residue_mapping"])
        for column, residue in enumerate(aligned[code], 1):
            if residue != "-":
                mapped = next(residue_iter)
                mappings.append(
                    {"template_code": code, "alignment_column": column, **mapped}
                )
        try:
            next(residue_iter)
            raise ValueError(f"alignment lost coordinate residues for {code}")
        except StopIteration:
            pass
    write_csv(directory / "residue_mapping.csv", mappings)
    pir = []
    for template in templates:
        code = Path(template["modeller_template_pdb"]).stem
        mapping = template["residue_mapping"]
        first, last = mapping[0], mapping[-1]
        first_id = f"{first['residue_number']}{first['insertion_code']}"
        last_id = f"{last['residue_number']}{last['insertion_code']}"
        pir.extend(
            [
                f">P1;{code}",
                f"structureX:{code}:{first_id}:{template['chain_id']}:{last_id}:{template['chain_id']}::::",
                _wrap(aligned[code] + "*"),
            ]
        )
    pir.extend(
        [
            f">P1;{target_id}",
            f"sequence:{target_id}::::::::",
            _wrap(aligned[target_id] + "*"),
        ]
    )
    pir_path = directory / "modeller_alignment.pir"
    atomic_write_text(pir_path, "\n".join(pir) + "\n")
    target_aligned = aligned[target_id]
    covered = sum(
        1
        for idx, aa in enumerate(target_aligned)
        if aa != "-"
        and any(
            aligned[Path(t["modeller_template_pdb"]).stem][idx] != "-"
            for t in templates
        )
    )
    coverage = 100.0 * covered / len(target_sequence)
    longest_insertion = 0
    run = 0
    for idx, aa in enumerate(target_aligned):
        insertion = aa != "-" and all(
            aligned[Path(t["modeller_template_pdb"]).stem][idx] == "-"
            for t in templates
        )
        run = run + 1 if insertion else 0
        longest_insertion = max(longest_insertion, run)
    report = {
        "target_id": target_id,
        "alignment_columns": columns.pop(),
        "target_length": len(target_sequence),
        "template_count": len(templates),
        "template_covered_residues": covered,
        "target_coverage_pct": coverage,
        "longest_untemplated_insertion": longest_insertion,
        "warnings": (
            [f"long untemplated insertion: {longest_insertion} residues"]
            if longest_insertion > config["alignment"]["maximum_internal_gap"]
            else []
        ),
        "valid": coverage >= config["alignment"]["minimum_coverage"],
    }
    atomic_write_json(directory / "alignment_report.json", report)
    if not report["valid"]:
        raise ValueError(
            f"alignment target coverage {coverage:.2f}% is below configured minimum"
        )
    return report
