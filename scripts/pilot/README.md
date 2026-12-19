# Pilot: lineage H3K4me3 region sets

One-off pilot analysis, not a pipeline stage. Run 2026-11-24 on the 13-sample
PBMC H3K4me3 count matrix from the Ryu lab (stage 2 output, input control applied).
The region sets were sent to the Ryu lab on 2026-11-24.

## What it does

For each lineage (Mono, B, NK, T), it keeps the regions where every sample of
that lineage is at least 2x above every other sample (log2 CPM gap >= 1).

- The pilot has one sample per cell type and no biological replicates, so the
  sets come from a fixed rule. There are no p-values and no ranking.
- chrY is dropped. Regions are filtered with edgeR `filterByExpr` and scaled by
  library size only (TMM factors are reported in QC but not applied; see the
  script comments for why).
- Regions are annotated with ChIPseeker (hg38, TSS +/- 3 kb).
- `markers.tsv` lists known PBMC marker genes (Garnett hsPBMC). They are used
  only to check whether the sets recover known markers.

## Input (not in this repository)

`data/raw/ryu_lab_pilot/20261117_pbmc_h3k4me3/`
- `H3K4me3_RAWReadCountMatrix.tsv`: CHR, START, END, then one column per sample
- `H3K4me3_13sample_SRX_metadata.tsv`: `ChIP_SRX` (matches the matrix columns),
  `Cell_Type`, `GEO_Study`

Cell type to lineage is mapped in `lineage_map` in the script, because lineage
is not a metadata column yet. The script stops on any unmapped cell type.

## Run

From the project root:

```bash
conda env create -f scripts/pilot/environment.yml   # env name: pilot_region_sets
conda activate pilot_region_sets
Rscript scripts/pilot/select_region_sets.R
```

It is small: it ran as a single-CPU job with 8 GB requested.

## Output

Written to `work/pilot/20261124_region_sets/`. Once final, move it to
`results/pilot/`. Every file starts with `pilot_pbmc_h3k4me3_`.

| File | Contents |
|---|---|
| `<lineage>_set.tsv` | regions in the set, with log2 CPM, log2FC, gap and annotation |
| `<lineage>_set.bed` | the same regions as BED4 (0-based start) |
| `<lineage>_all_regions.tsv` | every region with its gap |
| `summary.tsv` | set size per lineage |
| `marker_check.tsv`, `marker_recovery.tsv` | known-marker check |
| `qc_samples.tsv`, `qc_plots.pdf` | per-sample QC, correlation heatmap, PCA |
| `session_info.txt` | R and package versions |
