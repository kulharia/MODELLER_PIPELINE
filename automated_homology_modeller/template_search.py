"""Local BLASTP/MMseqs2/HHsearch adapters and search-result consolidation."""

from __future__ import annotations

import csv
import logging
import re
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from .reporting import write_csv
from .utils import atomic_write_json, atomic_write_text, run_command

FIELDS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovs",
    "stitle",
]

STANDARD_BLAST_FIELDS = FIELDS[:12]
LOGGER = logging.getLogger("homology_modeller")


def structure_identifier(
    subject: str, title: str = ""
) -> tuple[str | None, str | None]:
    candidates = [
        re.search(r"pdb[|:]([0-9A-Za-z]{4})[|:]([A-Za-z0-9]+)", subject, re.I),
        re.search(r"^([0-9][A-Za-z0-9]{3})[_:]([A-Za-z0-9]+)(?:\b|$)", subject),
        re.search(
            r"\b([0-9][A-Za-z0-9]{3})[_ ](?:chain[ _])?([A-Za-z0-9]+)\b", title, re.I
        ),
    ]
    for match in candidates:
        if match:
            return match.group(1).upper(), match.group(2)
    match = re.search(r"\b([0-9][A-Za-z0-9]{3})\b", subject)
    return (match.group(1).upper(), None) if match else (None, None)


def _float(value: str | None) -> float | None:
    try:
        return float(value) if value not in (None, "", "NA", "nan") else None
    except ValueError:
        return None


def _fasta_query_length(fasta: Path) -> int:
    return sum(
        len(line.strip())
        for line in fasta.read_text().splitlines()
        if line.strip() and not line.startswith(">")
    )


def _blast_url_request(url: str, parameters: dict, timeout: float) -> str:
    last_error: Exception | None = None
    for attempt in range(1, 4):
        request = Request(
            url,
            data=urlencode(parameters).encode("utf-8"),
            headers={
                "User-Agent": f"{parameters.get('TOOL', 'automated_homology_modeller')}/1.0",
                "Content-Type": "application/x-www-form-urlencoded",
            },
        )
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.read().decode("utf-8", "replace")
        except (HTTPError, URLError, TimeoutError, OSError) as exc:
            last_error = exc
            if attempt < 3:
                LOGGER.warning(
                    "NCBI BLAST HTTPS request failed (%s); retrying in 10 seconds (%d/3)",
                    exc,
                    attempt + 1,
                )
                time.sleep(10)
    raise ConnectionError(
        f"NCBI BLAST HTTPS request failed: {last_error}"
    ) from last_error


def _run_blast_url_api(
    fasta: Path, raw: Path, metadata: Path, config: dict, timeout: int
) -> None:
    tool = config["tools"]["blastp"]
    maximum_hits = config["template_search"]["maximum_templates"] * 5
    common = {
        "TOOL": tool.get("tool", "automated_homology_modeller"),
    }
    if tool.get("email"):
        common["EMAIL"] = tool["email"]
    started = time.monotonic()
    response = _blast_url_request(
        tool.get("url_api", "https://blast.ncbi.nlm.nih.gov/Blast.cgi"),
        {
            **common,
            "CMD": "Put",
            "PROGRAM": "blastp",
            "DATABASE": str(tool["database"]),
            "QUERY": fasta.read_text(),
            "EXPECT": str(config["template_search"]["evalue_threshold"]),
            "HITLIST_SIZE": str(maximum_hits),
        },
        timeout=min(60, timeout),
    )
    rid_match = re.search(r"^\s*RID\s*=\s*(\S+)", response, re.MULTILINE)
    rtoe_match = re.search(r"^\s*RTOE\s*=\s*(\d+)", response, re.MULTILINE)
    if not rid_match:
        atomic_write_text(metadata, response)
        raise ConnectionError("NCBI BLAST HTTPS submission did not return an RID")
    rid = rid_match.group(1)
    estimated = int(rtoe_match.group(1)) if rtoe_match else 0
    poll_interval = float(tool.get("poll_interval_seconds", 60))
    LOGGER.info(
        "Submitted NCBI BLAST HTTPS search RID=%s; first status check in %.0f seconds",
        rid,
        max(poll_interval, estimated),
    )
    wait = max(poll_interval, estimated)
    status = "WAITING"
    status_response = ""
    while status == "WAITING":
        remaining = timeout - (time.monotonic() - started)
        if remaining <= wait:
            raise TimeoutError(f"NCBI BLAST RID={rid} exceeded timeout {timeout}s")
        time.sleep(wait)
        status_response = _blast_url_request(
            tool.get("url_api", "https://blast.ncbi.nlm.nih.gov/Blast.cgi"),
            {
                **common,
                "CMD": "Get",
                "RID": rid,
                "FORMAT_OBJECT": "SearchInfo",
            },
            timeout=min(60, remaining),
        )
        status_match = re.search(r"Status=(\w+)", status_response, re.I)
        status = status_match.group(1).upper() if status_match else "UNKNOWN"
        if status == "WAITING":
            LOGGER.info("NCBI BLAST RID=%s is still running", rid)
            wait = poll_interval
        elif status != "READY":
            atomic_write_text(metadata, status_response)
            raise ConnectionError(f"NCBI BLAST RID={rid} returned status {status}")
    has_hits = re.search(r"ThereAreHits=yes", status_response, re.I) is not None
    if not has_hits:
        atomic_write_text(raw, "")
        atomic_write_text(metadata, f"RID={rid}\nStatus=READY\nThereAreHits=no\n")
        LOGGER.info("NCBI BLAST RID=%s completed with no hits", rid)
        return
    # NCBI asks API clients not to make requests more often than once every
    # 10 seconds, even after a result becomes ready.
    time.sleep(10)
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
        raise TimeoutError(f"NCBI BLAST RID={rid} exceeded timeout {timeout}s")
    result_text = _blast_url_request(
        tool.get("url_api", "https://blast.ncbi.nlm.nih.gov/Blast.cgi"),
        {
            **common,
            "CMD": "Get",
            "RID": rid,
            "FORMAT_TYPE": "Text",
            "ALIGNMENT_VIEW": "Tabular",
            "DESCRIPTIONS": str(maximum_hits),
            "ALIGNMENTS": str(maximum_hits),
        },
        timeout=min(60, remaining),
    )
    atomic_write_text(raw, result_text)
    atomic_write_text(metadata, f"RID={rid}\nStatus=READY\nThereAreHits=yes\n")
    LOGGER.info("Downloaded NCBI BLAST results for RID=%s", rid)


def _parse_blast_rows(text: str, query_length: int) -> list[dict]:
    rows = []
    lines = (line for line in text.splitlines() if line and not line.startswith("#"))
    for values in csv.reader(lines, delimiter="\t"):
        if len(values) not in {len(STANDARD_BLAST_FIELDS), len(FIELDS)}:
            continue
        names = FIELDS if len(values) == len(FIELDS) else STANDARD_BLAST_FIELDS
        item = dict(zip(names, values))
        title = item.get("stitle", "")
        pdb_id, chain = structure_identifier(item["sseqid"], title)
        qlen = float(item.get("qlen") or query_length)
        slen = _float(item.get("slen"))
        length = float(item["length"])
        qstart, qend = int(item["qstart"]), int(item["qend"])
        query_coverage = _float(item.get("qcovs"))
        if query_coverage is None and qlen:
            query_coverage = 100.0 * (abs(qend - qstart) + 1) / qlen
        rows.append(
            {
                "method": "blastp",
                "subject_accession": item["sseqid"],
                "pdb_id": pdb_id,
                "chain_id": chain,
                "evalue": float(item["evalue"]),
                "bit_score": float(item["bitscore"]),
                "sequence_identity": float(item["pident"]),
                "alignment_length": int(float(item["length"])),
                "query_coverage": query_coverage,
                "subject_coverage": 100.0 * length / slen if slen else None,
                "gaps": int(item["gapopen"]),
                "query_start": qstart,
                "query_end": qend,
                "subject_start": int(item["sstart"]),
                "subject_end": int(item["send"]),
                "query_length": int(qlen),
                "subject_length": int(slen) if slen else None,
                "title": title,
            }
        )
    return rows


def run_blastp(fasta: Path, output: Path, config: dict, timeout: int) -> list[dict]:
    tool = config["tools"]["blastp"]
    mode = tool.get("mode", "local")
    remote_method = tool.get("remote_method", "url_api")
    raw = output.with_suffix(".tsv")
    metadata = output.with_suffix(".stderr.txt")
    if mode == "remote" and remote_method == "url_api":
        _run_blast_url_api(fasta, raw, metadata, config, timeout)
    else:
        command = [
            str(tool["executable"]),
            "-query",
            str(fasta),
            "-db",
            str(tool["database"]),
            "-evalue",
            str(config["template_search"]["evalue_threshold"]),
            "-max_target_seqs",
            str(config["template_search"]["maximum_templates"] * 5),
            "-outfmt",
            "6 " + " ".join(FIELDS),
        ]
        if mode == "remote":
            command.append("-remote")
        else:
            command.extend(["-num_threads", str(config["execution"]["threads"])])
        try:
            result = run_command(command, timeout=timeout, stdout_path=raw)
        except RuntimeError as exc:
            message = str(exc)
            network_markers = (
                "command failed (5)",
                "Service not found",
                "Failed to open connection",
            )
            if mode == "remote" and any(x in message for x in network_markers):
                raise ConnectionError(
                    f"NCBI remote BLAST network failure: {exc}"
                ) from exc
            raise
        atomic_write_text(metadata, result.stderr)
    return _parse_blast_rows(
        raw.read_text(errors="replace"), _fasta_query_length(fasta)
    )


def run_mmseqs(fasta: Path, output: Path, config: dict, timeout: int) -> list[dict]:
    tool = config["tools"]["mmseqs"]
    raw = output.with_suffix(".tsv")
    tmp = output.parent / "mmseqs_tmp"
    fields = "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qcov,tcov,theader"
    command = [
        str(tool["executable"]),
        "easy-search",
        str(fasta),
        str(tool["database"]),
        str(raw),
        str(tmp),
        "--threads",
        str(config["execution"]["threads"]),
        "--format-output",
        fields,
        "-e",
        str(config["template_search"]["evalue_threshold"]),
        "--max-seqs",
        str(config["template_search"]["maximum_templates"] * 5),
    ]
    result = run_command(command, timeout=timeout)
    atomic_write_text(output.with_suffix(".stdout.txt"), result.stdout)
    atomic_write_text(output.with_suffix(".stderr.txt"), result.stderr)
    names = fields.split(",")
    rows = []
    for values in csv.reader(raw.read_text().splitlines(), delimiter="\t"):
        if len(values) != len(names):
            continue
        item = dict(zip(names, values))
        pdb_id, chain = structure_identifier(item["target"], item["theader"])
        rows.append(
            {
                "method": "mmseqs",
                "subject_accession": item["target"],
                "pdb_id": pdb_id,
                "chain_id": chain,
                "evalue": float(item["evalue"]),
                "bit_score": float(item["bits"]),
                "sequence_identity": float(item["pident"]),
                "alignment_length": int(item["alnlen"]),
                "query_coverage": 100 * float(item["qcov"]),
                "subject_coverage": 100 * float(item["tcov"]),
                "gaps": int(item["gapopen"]),
                "query_start": int(item["qstart"]),
                "query_end": int(item["qend"]),
                "subject_start": int(item["tstart"]),
                "subject_end": int(item["tend"]),
                "query_length": int(item["qlen"]),
                "subject_length": int(item["tlen"]),
                "title": item["theader"],
            }
        )
    return rows


def parse_hhr(text: str) -> list[dict]:
    """Parse the stable HH-suite hit summary table; probability is not identity."""
    rows = []
    query_length_match = re.search(r"^Match_columns\s+(\d+)", text, re.MULTILINE)
    query_length = int(query_length_match.group(1)) if query_length_match else None
    pattern = re.compile(
        r"^\s*\d+\s+(\S+)\s+(.+?)\s+(\d+(?:\.\d+)?)\s+([\deE.+-]+)\s+([\deE.+-]+)\s+([\d.]+)\s+([\d.]+)\s+(\d+)\s+(\d+)-(\d+)\s+(\d+)-(\d+)\s*\((\d+)\)"
    )
    for line in text.splitlines():
        match = pattern.match(line)
        if not match:
            continue
        (
            hit,
            title,
            probability,
            evalue,
            pvalue,
            score,
            ss,
            cols,
            qs,
            qe,
            ts,
            te,
            tlen,
        ) = match.groups()
        pdb_id, chain = structure_identifier(hit, title)
        qspan = int(qe) - int(qs) + 1
        tspan = int(te) - int(ts) + 1
        rows.append(
            {
                "method": "hhsearch",
                "subject_accession": hit,
                "pdb_id": pdb_id,
                "chain_id": chain,
                "hh_probability": float(probability),
                "evalue": float(evalue),
                "hh_pvalue": float(pvalue),
                "hh_score": float(score),
                "hh_ss_score": float(ss),
                "alignment_length": int(cols),
                "query_coverage": 100.0 * qspan / query_length
                if query_length
                else None,
                "subject_coverage": 100.0 * tspan / int(tlen),
                "query_start": int(qs),
                "query_end": int(qe),
                "subject_start": int(ts),
                "subject_end": int(te),
                "subject_length": int(tlen),
                "title": title.strip(),
                "sequence_identity": None,
                "bit_score": None,
                "gaps": None,
            }
        )
    return rows


def run_hhsearch(fasta: Path, output: Path, config: dict, timeout: int) -> list[dict]:
    tool = config["tools"]["hhsearch"]
    raw = output.with_suffix(".hhr")
    command = [
        str(tool["executable"]),
        "-i",
        str(fasta),
        "-d",
        str(tool["database"]),
        "-o",
        str(raw),
        "-cpu",
        str(config["execution"]["threads"]),
    ]
    result = run_command(command, timeout=timeout)
    atomic_write_text(output.with_suffix(".stdout.txt"), result.stdout)
    atomic_write_text(output.with_suffix(".stderr.txt"), result.stderr)
    return parse_hhr(raw.read_text(errors="replace"))


def consolidate(rows: list[dict], config: dict) -> list[dict]:
    accepted = []
    for row in rows:
        if not row.get("pdb_id"):
            continue
        identity, coverage = row.get("sequence_identity"), row.get("query_coverage")
        if row["method"] != "hhsearch":
            if (
                identity is not None
                and identity < config["template_search"]["minimum_sequence_identity"]
            ):
                continue
            if (
                coverage is not None
                and coverage < config["template_search"]["minimum_coverage"]
            ):
                continue
        accepted.append(row)
    best: dict[tuple[str, str | None], dict] = {}
    for row in accepted:
        key = (row["pdb_id"], row.get("chain_id"))
        existing = best.get(key)
        if not existing:
            row["supporting_methods"] = [row["method"]]
            best[key] = row
        else:
            existing["supporting_methods"] = sorted(
                set(existing["supporting_methods"] + [row["method"]])
            )
            current_score = (
                row.get("query_coverage") or 0,
                row.get("bit_score") or row.get("hh_probability") or 0,
            )
            old_score = (
                existing.get("query_coverage") or 0,
                existing.get("bit_score") or existing.get("hh_probability") or 0,
            )
            if current_score > old_score:
                methods = existing["supporting_methods"]
                best[key] = row
                best[key]["supporting_methods"] = methods
    return sorted(
        best.values(),
        key=lambda x: (
            x.get("query_coverage") or 0,
            x.get("bit_score") or x.get("hh_probability") or 0,
        ),
        reverse=True,
    )[: config["template_search"]["maximum_templates"]]


def search_templates(fasta: Path, directory: Path, config: dict) -> list[dict]:
    directory.mkdir(parents=True, exist_ok=True)
    rows = []
    runners = {"blastp": run_blastp, "mmseqs": run_mmseqs, "hhsearch": run_hhsearch}
    for method in config["template_search"]["methods"]:
        rows.extend(
            runners[method](
                fasta,
                directory / f"raw_{method}",
                config,
                config["execution"]["timeout"],
            )
        )
    merged = consolidate(rows, config)
    write_csv(
        directory / "search_results.csv",
        [
            {**r, "supporting_methods": ";".join(r.get("supporting_methods", []))}
            for r in merged
        ],
    )
    atomic_write_json(directory / "search_results.json", merged)
    return merged
