# Run the pipeline with Docker

The container installs the pipeline's Python packages, BLAST+, MAFFT, and DSSP. The build uses your existing Linux x86-64 MODELLER 10.8 installation and ProMod3 environment. The local BLAST database is mounted at runtime.

## Prepare and build

Use Docker with Docker Compose and BuildKit on a Linux host. From the repository root, set the three paths below to your own installations.

```bash
export MODELLER_ROOT=/path/to/modeller/usr
export PROMOD3_ENV=/path/to/conda/envs/promod3
export BLAST_DB_DIR=/path/to/formatted/blast-database
docker pull francecosta/molprobity:v0.0.1
./docker-pipeline.sh build
```

- `MODELLER_ROOT` should contain `lib/modeller10.8` and `lib/libmodeller.so.14`.
- `PROMOD3_ENV` should contain an executable `bin/pm`. Use the environment's original absolute prefix so its installed tools can find their dependencies.
- Set `tools.blastp.database` in [config.docker.yaml](config.docker.yaml) to `/blastdb/<database-prefix>` using the prefix in the mounted database directory. The default is `/blastdb/pdbc`.
- The wrapper passes the host Docker socket into the pipeline container so it can launch MolProbity in a sibling container. Use this setup only with a Docker daemon you control.

## Check and run

```bash
read -rsp 'MODELLER licence key: ' KEY_MODELLER; printf '\n'
export KEY_MODELLER

./docker-pipeline.sh dry-run /path/to/proteins.fasta my-run
./docker-pipeline.sh run /path/to/proteins.fasta my-run
./docker-pipeline.sh status my-run
```

Your files are written to `docker-runs/my-run/`. The input FASTA and BLAST database are mounted read-only. Repeat the same run command to resume after an interruption. Use a different run name for an independent run.

Changes to `config.docker.yaml` are picked up on the next launch. To recompute from a completed stage, append `--from-stage STAGE_NAME` to the run command. Rebuild the image after changing Python code or dependencies.

See the [main README](README.md#find-your-results) for the result files.
