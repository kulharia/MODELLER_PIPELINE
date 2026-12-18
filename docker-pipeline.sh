#!/usr/bin/env bash
set -euo pipefail

pipeline_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
command_name="${1:-help}"
if [[ $# -gt 0 ]]; then
    shift
fi

case "${command_name}" in
    help|-h|--help)
        printf '%s\n' \
            'Usage:' \
            '  ./docker-pipeline.sh build [COMPOSE_BUILD_OPTIONS...]' \
            '  ./docker-pipeline.sh dry-run INPUT_FASTA [RUN_NAME]' \
            '  ./docker-pipeline.sh run INPUT_FASTA [RUN_NAME] [PIPELINE_OPTIONS...]' \
            '  ./docker-pipeline.sh status [RUN_NAME]' \
            '  ./docker-pipeline.sh shell'
        exit 0
        ;;
    dry-run|run)
        input="$(realpath -e -- "${1:?Provide a protein FASTA file}")"
        if [[ ! -f "${input}" ]]; then
            printf 'Input must be a file: %s\n' "${input}" >&2
            exit 2
        fi
        run_name="${2:-default}"
        shift $(( $# >= 2 ? 2 : 1 ))
        ;;
    status)
        run_name="${1:-default}"
        ;;
    build|shell)
        ;;
    *)
        printf 'Unknown command: %s\n' "${command_name}" >&2
        exit 2
        ;;
esac

cd "${pipeline_dir}"
export LOCAL_UID="$(id -u)"
export LOCAL_GID="$(id -g)"
export DOCKER_GID="$(stat -c '%g' /var/run/docker.sock)"
export PIPELINE_RUNS_DIR="${pipeline_dir}/docker-runs"

if [[ -v run_name ]]; then
    if [[ ! "${run_name}" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then
        printf 'Invalid run name: %s\n' "${run_name}" >&2
        exit 2
    fi
    output="${PIPELINE_RUNS_DIR}/${run_name}"
fi

case "${command_name}" in
    build)
        exec docker compose --progress=plain build "$@"
        ;;
    dry-run|run)
        mkdir -p "${output}"
        if [[ "${command_name}" == dry-run ]]; then
            set -- --dry-run "$@"
        fi
        exec docker compose run --rm -v "${input}:/input.fasta:ro" modeller-pipeline \
            --config /pipeline/config.docker.yaml --input /input.fasta \
            --output-dir "${output}" "$@"
        ;;
    status)
        exec docker compose run --rm modeller-pipeline \
            --config /pipeline/config.docker.yaml --output-dir "${output}" --status
        ;;
    shell)
        exec docker compose run --rm --entrypoint /bin/bash modeller-pipeline
        ;;
esac
