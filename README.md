# MODELLER homology-modelling pipeline

This pipeline takes one or more protein sequences in a FASTA file and predicts a 3D structure for each sequence by comparing it with known structures. It searches for templates with BLASTP, aligns sequences with MAFFT, builds models with MODELLER, and refines, validates, and ranks the resulting structures.

Each target has its own checkpoints. If a run is interrupted, repeat the same command with the same input and run directory to resume from the verified steps.

## Example output

These figures come from a sample run on the human histamine H1 receptor (UniProt P35367). Click any panel to open the original 500-DPI PNG.

<table>
  <tr>
    <td width="50%" valign="top"><a href="docs/images/h1r/03_template_evidence.png"><img src="docs/images/h1r/03_template_evidence.png" alt="Sequence identity and query coverage for three selected templates" width="420"></a><br><strong>Template identity and coverage</strong></td>
    <td width="50%" valign="top"><a href="docs/images/h1r/02_dssp_secondary_structure.png"><img src="docs/images/h1r/02_dssp_secondary_structure.png" alt="Residue-level secondary structure assignments and composition from DSSP" width="420"></a><br><strong>DSSP secondary structure</strong></td>
  </tr>
  <tr>
    <td width="50%" valign="top"><a href="docs/images/h1r/01_ramachandran_plot.png"><img src="docs/images/h1r/01_ramachandran_plot.png" alt="Ramachandran plot showing backbone angles in the selected model" width="420"></a><br><strong>Ramachandran geometry</strong></td>
    <td width="50%" valign="top"><a href="docs/images/h1r/08_molprobity_phenix_summary.png"><img src="docs/images/h1r/08_molprobity_phenix_summary.png" alt="MolProbity metrics for the selected model, including clashscore and geometry outliers" width="420"></a><br><strong>MolProbity / Phenix summary</strong></td>
  </tr>
</table>

In this example, all nine candidates were flagged **Validated With Caution** by the pipeline.

<details>
<summary>See four more figures from this run</summary>

<table>
  <tr>
    <td width="50%" valign="top"><a href="docs/images/h1r/04_openmm_energy.png"><img src="docs/images/h1r/04_openmm_energy.png" alt="Model energies before and after OpenMM minimization" width="420"></a><br><strong>OpenMM minimization</strong></td>
    <td width="50%" valign="top"><a href="docs/images/h1r/05_validation_heatmap.png"><img src="docs/images/h1r/05_validation_heatmap.png" alt="Heuristic Ramachandran outlier counts across nine models" width="420"></a><br><strong>Validation heatmap</strong></td>
  </tr>
  <tr>
    <td width="50%" valign="top"><a href="docs/images/h1r/06_ranking_heatmap.png"><img src="docs/images/h1r/06_ranking_heatmap.png" alt="Heatmap of varying raw metrics across ranked models" width="420"></a><br><strong>Candidate-model evidence</strong></td>
    <td width="50%" valign="top"><a href="docs/images/h1r/07_validation_status.png"><img src="docs/images/h1r/07_validation_status.png" alt="Validation issue counts across nine models, all flagged Validated With Caution" width="420"></a><br><strong>Validation status and issue counts</strong></td>
  </tr>
</table>

</details>

## What you need

- Python 3.10–3.12 and the packages in [requirements.txt](requirements.txt).
- BLAST+ with a formatted, PDB-derived protein BLAST database, and MAFFT.
- A licensed [MODELLER installation](https://salilab.org/modeller/) and a Python executable that can import it.
- ProMod3 (`pm`) for side-chain refinement, DSSP (`mkdssp`) for secondary-structure checks, and Docker with the MolProbity image for the default validation configuration.

See [Docker setup](DOCKER_README.md) for the container workflow.

## Run locally

Clone the repository, activate your Python environment, and install the Python packages.

```bash
git clone https://github.com/kulharia/MODELLER_PIPELINE.git
cd MODELLER_PIPELINE
python -m pip install -r requirements.txt
cp config.yaml config.local.yaml
```

Update these settings in `config.local.yaml`.

| Setting | Value |
| --- | --- |
| `tools.blastp.database` | Absolute path to the formatted BLAST database prefix |
| `tools.modeller.python_executable` | Path to the Python executable that can import MODELLER |
| `tools.promod3.executable` and `tools.validation.dssp` | Paths to `pm` and `mkdssp` if they are outside your `PATH` |
| `protein_type` | `TM` for the transmembrane refinement settings or `enzyme` for the enzyme settings |

Provide your [MODELLER licence key](https://salilab.org/modeller/registration.html) at the prompt. Prepare a protein FASTA with a distinct header and an amino-acid sequence for each target. Replace the input path below with your own file.

```bash
read -rsp 'MODELLER licence key: ' KEY_MODELLER; printf '\n'
export KEY_MODELLER
docker pull francecosta/molprobity:v0.0.1

python main.py --config config.local.yaml --input /path/to/proteins.fasta --output-dir runs/my-run --dry-run
python main.py --config config.local.yaml --input /path/to/proteins.fasta --output-dir runs/my-run
python main.py --config config.local.yaml --output-dir runs/my-run --status
```

The dry run checks paths and tools without building models. If you use a local MolProbity installation, set `tools.validation.phenix_molprobity` to its executable and disable `tools.validation.molprobity_docker.enabled` before running the checks.

## Find your results

| Path inside the run directory | What it contains |
| --- | --- |
| `TARGET_ID/final/best_model.pdb` and `best_model.cif` | Top-ranked predicted structure |
| `final_structure_manifest.csv` | Paths to final structures across targets |
| `all_models_ranking.csv` | Candidate rankings and scores |
| `execution_report.html` | Run report and target status |
| `publication_ready_images/` | Validation and ranking figures |
| `logs/` | Details for troubleshooting |

Final structures are computational predictions. Review template coverage, alignment quality, and the validation report before using a model in downstream analysis. If you change a setting and want to recompute a completed stage, use `--from-stage STAGE_NAME`. Run `python main.py --help` to list the stages and other options.

## Run the tests

```bash
python -m pytest -q
```

## Project credits

- [Ankit (@ankitCUHP)](https://github.com/ankitCUHP) developed the pipeline.
- [@kulharia](https://github.com/kulharia) provided project guidance.
