# 2026_scCut_and_tag_signature

Choi Lab, Korea University College of Medicine.
Reference-guided cell-type annotation of scCUT&Tag data using bulk histone
ChIP-seq peak atlases (PBMC and liver). Current scope: PBMC, H3K4me3.

## Pipeline

| Stage | Folder | Input → Output | Run unit |
|---|---|---|---|
| 1 | `scripts/chipseq_peaks/` | FASTQ → BAM + peaks | per sample |
| 2 | `scripts/peak_count_matrix/` | stage 1 BAMs + peaks → region × sample read count table | all samples of one tissue × mark |

### Stage 1: `chipseq_peaks`

Bash reimplementation of ENCODE chip-seq-pipeline2 v2.2.2 (histone).
Runs locally (`chip_run_local.sh`) or with Slurm (`chip_run.sh`).
Reproduces ENCODE results file-for-file (md5) for single-end and paired-end
test samples; see `server_test/README_server_test.md`.

- Environment setup: `env/README_env.md`
- Defaults are in `config.sh`; on another server, override them with
  environment variables, e.g.
  `CONDA_ENV=/path/to/env REF=/path/to/hg38 bash chip_run_local.sh samples.txt -o OUTDIR -t 16`

### Stage 2: `peak_count_matrix`

DiffBind builds consensus regions from all samples' peaks and counts reads
from each sample's BAM. Own conda environment (`environment.yml`).
Full instructions, including the sample sheet format: `scripts/peak_count_matrix/README.md`.

## Other folders

| Folder | What it is |
|---|---|
| `scripts/pilot/` | One-off pilot: lineage (Mono/B/NK/T) H3K4me3 region sets from a 13-sample count matrix. Not a pipeline stage. |
| `scripts/marker_regions/` | In progress: conda environment only, no code yet. |

## Status (2026-12-19)

- **Stages 1 and 2** are done and were run by the Ryu lab.
- **Pilot** (13 samples, one per cell type, no replicates): lineage region sets
  made with `scripts/pilot/` and sent to the Ryu lab on 2026-11-24.
- **Main study design**: ENCODE Mint-ChIP PBMC H3K4me3, 52 ChIP samples with
  matched inputs, 6 donors x 9 cell types, donor-paired (CD14 monocyte and
  IgD-negative memory B have 5 donors; the others have 6). The NK group is ENCODE
  "immature natural killer cell", not mature NK. The sample list went to the
  Ryu lab on 2026-11-26.
- **Count matrices received from the Ryu lab on 2026-12-14**
  (`PBMC_H3K4me3_Final_results_20261214_144324.zip`, kept outside this repository).
  All 52 samples passed; fragment FRiP 62-94% (median 82%). It contains:
  - raw read count matrices for union regions (474,848) and consensus regions
    (169,462; supported by >= 2 samples), DiffBind 3.16.0, no normalization or
    input subtraction (input was used as the MACS2 control)
  - sample metadata with a `Donor` column, total mapped reads and usable fragments
  - peak BEDs, per-sample binary occupancy, and per-cell-type sample and donor support
  - QC tables, analysis parameters and R session info
- **Not done yet**: normalization, differential binding and cell-type marker
  selection on the 52-sample matrices. `scripts/marker_regions/` holds only the
  environment for that step.

## What is in this repository

Code, environment files, and documentation only. Data, intermediates, logs,
and results stay on each server and are excluded by `.gitignore`.

## Contributing

1. `git pull` before you start.
2. Add files by name (`git add <file>`), not `git add .`. Check
   `git status` and `git diff --staged` before committing.
3. To change a file someone else maintains, or this README, push a branch
   and open a pull request.
4. This repository is public: no data, personal paths, account names, or credentials.
5. Never `git push --force`.
6. A new stage gets its own folder `scripts/<stage>/` with a README and an `environment.yml`.
