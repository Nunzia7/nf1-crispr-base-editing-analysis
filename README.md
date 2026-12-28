# MAGeCK CRISPR analysis workflow

Public-friendly scripts for a CRISPR screen analysis workflow using MAGeCK, BEstimate, MuSA variant annotations, Python, and R.

## Workflow overview

1. `01_concatenate_fastq_lanes.sh`  
   Concatenate lane-level R1 FASTQ files into one FASTQ per sample.

2. `02_run_mageck_count.sh`  
   Run `mageck count` to quantify sgRNA abundance.

3. `03_run_mageck_test.sh`  
   Run `mageck test` for treatment-vs-control comparisons.

4. `04_generate_qc_report.sh`  
   Generate a Markdown QC/performance report from FASTQ, library, MAGeCK count, and MAGeCK test outputs.

5. `05_plot_mageck_sgrna_volcano.sh` and `plot_mageck_sgrna_volcano.py`  
   Generate sgRNA-level volcano plots and hit tables from MAGeCK `*.sgrna_summary.txt` files.

6. `06_run_bestimate.sbatch`  
   Example SLURM script to run BEstimate on a CRISPR guide library.

7. `07_merge_mageck_bestimate.py`  
   Command-line Python script for merging MAGeCK and BEstimate outputs.

8. `08_plot_bestimate_results.R`  
   R script for downstream BEstimate/MAGeCK plots and candidate-guide tables.

9. `09_join_musa_predictions_with_screen_stats.sbatch` and `join_musa_predictions_with_screen_stats.py`  
   Join MuSA variant-prediction/annotation output with MAGeCK/BEEstimate/VEP LFC/FDR annotations.

10. `10_filter_musa_variants.R`  
    Filter joined variant-prediction tables into enriched/depleted candidate categories.

11. `11_plot_musa_variant_scores.R`  
    Plot filtered NF1 variants/guides along protein coordinates using prediction scores.

## Requirements

Command-line tools:

- Bash
- SLURM, if running `*.sbatch` scripts on a cluster
- MAGeCK
- BEstimate, for base-editing guide annotation/downstream interpretation
- Python 3
- R

Python packages:

```bash
pip install -r requirements.txt
```

R packages used by steps 8, 10, and 11:

```r
install.packages(c("data.table", "dplyr", "stringr", "tidyr", "ggplot2", "scales"))
```

Run the local logic checks with `python -m unittest discover -s tests -v`. MAGeCK and BEstimate themselves are external tools and require their own installation and reference data.

## BEstimate base-editing annotation input

This workflow also uses **BEstimate** outputs for base-editor guide annotation and interpretation:

> Dinçer, C., Fussing, B., Garnett, M.J. et al. **BEstimate: a computational tool for the design and interpretation of CRISPR base editing experiments.** *Genome Biology* 27, 191 (2026). https://doi.org/10.1186/s13059-026-04077-z

BEestimate is a computational pipeline for CRISPR base-editing experiments. It identifies base-editor gRNA target sites and provides on-target/off-target predictions plus functional, structural, and clinical annotations for installed variants. In this repository, BEstimate-derived guide annotations are merged with MAGeCK screen statistics so candidate guides can be prioritized by both screening signal and predicted editing consequences.

## MuSA variant annotation input

The `after_musa/` input files are expected to come from **MuSA**:

> Scognamiglio, D., Bonetti, E., Moroni, A. et al. **MuSA: a Nextflow pipeline for deep, reproducible annotation and clinical ranking of genomic variants.** *BMC Bioinformatics* 27, 199 (2026). https://doi.org/10.1186/s12859-026-06513-0

MuSA, Multi-Source variant Annotation, is an nf-core-compliant Nextflow workflow for germline variant annotation and clinical ranking. In this CRISPR workflow, MuSA-derived variant prediction/annotation tables are joined to MAGeCK/BEEstimate guide-level results so variants can be prioritized together with screen statistics such as LFC and FDR.

## Expected project layout

The scripts are configurable, but by default they expect a structure similar to:

```text
project/
├── input/
│   ├── library_complete_G1_corrected.csv
│   ├── negative_controls.txt
│   └── NGN_library.csv
├── data/
│   ├── raw_fastq/
│   └── processed_fastq/
├── after_musa/
│   └── predictions_musa.csv        # MuSA-derived variant annotation/prediction table
├── external/
│   └── BEstimate/                 # BEstimate installation and its reference data
└── analysis/                       # MAGeCK and BEstimate outputs
```

## Running the scripts

Run commands from this repository directory. Set `PROJECT_DIR` to the data project root and `ANALYSIS_DIR` to the run output directory. Scripts use environment variables unless a command-line option is shown. Example:

```bash
PROJECT_DIR=/path/to/project \
ANALYSIS_DIR=/path/to/project/analysis \
INPUT_DIR=/path/to/project/data/raw_fastq \
OUTPUT_DIR=/path/to/project/data/processed_fastq \
bash 01_concatenate_fastq_lanes.sh
```

MAGeCK count example:

```bash
PROJECT_DIR=/path/to/project \
ANALYSIS_DIR=/path/to/project/analysis \
MAGECK_ENV=mageck \
bash 02_run_mageck_count.sh
```

Step 2 defaults to this screen's corrected 5,808-guide library, `--trim-5 22`, 20 nt guide length, and the starvation/untreated sample labels. For a different run, set `SGRNA_LIST`, `NEGATIVE_CONTROL_SGRNA_LIST`, `SAMPLE_LABELS` (comma-separated), and `FASTQ_FILES` (comma-separated paths in the same order). Check the count log to confirm the actual parameters. Use the same `OUTPUT_PREFIX` in steps 2 and 3, or pass `COUNT_PREFIX`/`COUNT_FILE` to step 3. Step 3 checks that the treatment and control labels are distinct columns in the count table.

MAGeCK test example:

```bash
PROJECT_DIR=/path/to/project \
ANALYSIS_DIR=/path/to/project/analysis \
bash 03_run_mageck_test.sh
```

Step 4 checks this library's 22 nt leader and compares 22 vs 23 nt trims; confirm that design before using its FASTQ conclusions for another library. Its report summarizes actual mapping and count values rather than asserting fixed quality ranges.

Merge MAGeCK and BEstimate example:

```bash
PROJECT_DIR=/path/to/project \
ANALYSIS_DIR=/path/to/project/analysis \
python 07_merge_mageck_bestimate.py --comparison starv_vs_UN --actwin 4-8
```

Before step 7, run step 6 with `PROJECT_DIR`, `ANALYSIS_DIR`, `BESTIMATE_REPO`, and `ENV_PREFIX` set for your installation. `ACTWIN` defaults to `4-8`; step 6 writes `bestimate_out_plus_vep_full_act4-8/`. `USE_VEP=1` is the default and needs network access. The library-as-CRISPR-table workaround requires the BEstimate library columns listed in step 6. Step 7 writes `mageck_test_x_bestimate_nf1_act4-8/<comparison>/`; its top enriched and depleted tables contain only positive and negative LFCs, respectively. Use `--actwin 3-9` when merging the alternate window.

Step 8 creates `merged_mageck_test_bestimate_plus_vep.csv`, which step 9 requires. For the default comparison and window:

```bash
PROJECT_DIR=/path/to/project ANALYSIS_DIR=/path/to/project/analysis \
ACTWIN=4-8 COMPARISONS=starv_vs_UN Rscript 08_plot_bestimate_results.R
```

Set `COMPARISONS` to a comma-separated list when processing several MAGeCK comparisons. The `ACTWIN`, `BESTIMATE_DIR`, `MERGE_DIR`, and `OFILE` settings must refer to the same BEstimate run. Step 8 needs the `*_protein_df.csv` file; run BEstimate with VEP when those annotations are required.

Join MuSA variant annotations/predictions example:

```bash
PROJECT_DIR=/path/to/project \
ANALYSIS_ROOT=/path/to/project/analysis \
python join_musa_predictions_with_screen_stats.py \
  --comparison starv_vs_UN \
  --actwin 4-8 \
  --musa /path/to/project/after_musa/predictions_musa.csv \
  --out /path/to/project/analysis/after_musa/musa_predictions_with_starv_vs_UN_screen_stats_expanded.csv
```

The join matches MuSA `vcf_id` to BEstimate `HGVS`. One variant can match multiple guides, so joined rows can exceed MuSA input rows. Then run:

```bash
ANALYSIS_DIR=/path/to/project/analysis COMPARISON=starv_vs_UN Rscript 10_filter_musa_variants.R
ANALYSIS_DIR=/path/to/project/analysis Rscript 11_plot_musa_variant_scores.R starv_vs_UN depleted
```

Steps 9–11 use the same analysis directory and comparison name. If comparing both activity windows, use separate output directories or explicitly separate the joined MuSA files and filtered outputs so one window does not overwrite the other.

Volcano plot example:

```bash
TEST_DIR=/path/to/project/analysis/mageck_test_trim_22 \
OUT_DIR=/path/to/project/analysis/mageck_test_trim_22/volcano_plots_NF1_only \
TARGET_GENE=NF1 \
bash 05_plot_mageck_sgrna_volcano.sh
```
