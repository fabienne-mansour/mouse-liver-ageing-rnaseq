# Reproducible Analysis Pipeline

## Project overview

This project investigates age-associated transcriptional differences in mouse liver using bulk RNA-seq data from Tabula Muris Senis (GSE132040).

The primary comparison is 18-month-old versus 3-month-old mice, adjusting for sex.

## 1. Environment preparation

Run commands from the repository root.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

mkdir -p data/raw data/processed results/enrichment
```

The main analysis was successfully repeated in a separate copy of the repository using a new Python 3.14.4 environment and copies of the original GEO data files. The data download commands and some additional scripts were not tested again.

## 2. Input datasets

The following original GEO files must be placed in `data/raw/`:

- `GSE132040_MACA_Bulk_metadata.csv.gz`
- `GSE132040_gene_counts.csv.gz`

Instructions for downloading the original GEO files are provided in [Data Sources and Provenance](data_sources.md).

## 3. Sample selection and quality control

```bash
python scripts/create_liver_metadata.py
python scripts/calculate_library_sizes.py
python scripts/create_qc_subset.py
python scripts/qc_summary.py
python scripts/remove_technical_counters.py
```

This stage selects the initial 12 liver samples, applies the documented provisional exclusion, removes technical counting categories and filters low-expression genes.

Expected final matrix: 11 samples and 16,577 genes.

## 4. Statistical design and differential expression

```bash
python scripts/prepare_design.py
python scripts/run_deseq2_genes_only.py
python scripts/run_deseq2_with_plate.py
```

The primary model adjusts for sex. The sensitivity model additionally adjusts for plate.

## 5. Pathway enrichment

```bash
python scripts/prepare_enrichment_lists.py
python scripts/run_go_enrichment.py
python scripts/check_plate_go_enrichment.py
```

The analysis uses mouse Gene Ontology Biological Process annotations and an experiment-specific annotated gene background.

Access to the online annotation resource is required by the current scripts.

## 6. Model comparison and figures

```bash
python scripts/compare_plate_models.py
python scripts/explore_pca_final.py
python scripts/plot_library_sizes.py
python scripts/plot_detected_genes.py
python scripts/plot_volcano.py
python scripts/plot_top20_heatmap.py
python scripts/plot_go_enrichment.py
python scripts/inspect_ighm_expression.py
```

Additional diagnostic and sensitivity scripts are available in `scripts/`.

## 7. Reproducibility status

The core pipeline was reproduction-tested in December 2026 in a separate local repository clone with a newly created Python 3.14.4 virtual environment.

Starting from copies of the original GEO files, the six data-preparation scripts, both PyDESeq2 models and three GO enrichment scripts completed successfully.

Two differential-expression tables and three GO enrichment tables matched the committed results for all compared numerical fields, using a relative tolerance of 1e-5.

The original GEO download commands, plotting scripts and remaining auxiliary scripts were not all retested. This was a core-workflow reproduction check, not independent replication on another system.

The repository contains the analysis scripts, selected figures and results tables. Raw datasets and intermediate outputs are excluded from Git.
