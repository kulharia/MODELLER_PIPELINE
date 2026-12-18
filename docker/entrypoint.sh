#!/usr/bin/env bash
set -euo pipefail

export MPLCONFIGDIR="$(mktemp -d /tmp/modeller-matplotlib.XXXXXX)"

echo '[RUN 1/4] Container started; persistent run directory and input are mounted.'
echo '[RUN 2/4] Checking pipeline configuration, tools, database, and licence.'

if [[ $# -eq 0 || "${1:-}" == "--help" ]]; then
    exec python /pipeline/main.py --help
fi

echo '[RUN 3/4] Preflight complete when the pipeline begins reporting stages below.'
echo '[RUN 4/4] Running with automatic SQLite/checksum resume. Re-run the same command after interruption.'
exec python /pipeline/main.py "$@"
