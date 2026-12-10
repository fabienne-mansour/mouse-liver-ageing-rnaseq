# Age-Associated Transcriptional Changes in Mouse Liver

**A documented bulk RNA-seq reanalysis of Tabula Muris Senis (GSE132040)**

📄 **[Read the full scientific report](docs/scientific_report.md)**

## Project overview

This project investigates age-associated gene-expression differences in mouse liver using publicly available bulk RNA-seq data from the Tabula Muris Senis study.

The analysis compares 3-month-old and 18-month-old mice, with particular attention to sex-associated variation, sample quality, differential expression and biological pathway enrichment.

## Research question

Which transcriptional changes are associated with ageing in mouse liver, and which biological processes are represented among the differentially expressed genes?

## Dataset and methods

- **Data source:** NCBI GEO — GSE132040
- **Study population:** 11 mouse liver samples following a documented sample-quality exclusion
- **Age groups:** 3 months (n = 6) and 18 months (n = 5)
- **Primary statistical model:** `~ sex + age_group`
- **Sensitivity model:** `~ sex + plate + age_group`
- **Differential-expression tool:** PyDESeq2
- **Pathway analysis:** GSEApy and mouse GO Biological Process annotations

The analysis used 16,577 genes after removing technical counting categories and filtering low-expression genes.

## Key findings

- **550 genes** met an adjusted p-value threshold of 0.05 in the primary differential-expression analysis.
- **423 genes** were significant in both the primary and plate-adjusted models.
- Immunoglobulin-associated genes, including *Ighm*, *Jchain* and *Igkc*, showed higher expression in older liver samples.
- Fatty-acid β-oxidation was significantly enriched among genes expressed at lower levels in older liver samples (adjusted p ≈ 4.91 × 10⁻⁶).
- The β-oxidation enrichment remained significant in the plate-adjusted sensitivity analysis.

These findings describe transcriptional associations and do not establish changes in metabolic activity or immune-cell abundance.

## Selected figures

- [Sample-level library sizes](figures/qc_library_sizes.png)
- [Exploratory PCA](figures/pca_age.png)
- [Differential-expression volcano plot](figures/volcano_age.png)
- [Top 20 gene-expression heatmap](figures/top20_gene_heatmap.png)
- [GO pathway enrichment](figures/go_enrichment.png)

Additional figures are available in the `figures/` directory.

## Repository structure

- `scripts/` — Python analysis scripts
- `docs/` — Data provenance, QC decisions and scientific documentation
- `figures/` — Selected research figures
- `tables/` — Differential-expression and pathway-enrichment results
- `requirements.txt` — Recorded Python dependencies

## Reproducibility

See [Data Sources and Provenance](docs/data_sources.md) for original data access and [Reproducible Analysis Pipeline](docs/pipeline_execution_order.md) for the execution order.

The core analysis was reproduced in a separate local repository clone using a new Python 3.14.4 virtual environment and copies of the original GEO input files.

Sample selection, quality control, gene filtering, statistical design, both PyDESeq2 models and GO enrichment ran successfully. All five reproduced result tables matched the committed tables for the compared numerical fields, within a relative tolerance of 1e-5.

The GEO download commands, plotting scripts and remaining auxiliary scripts were not retested. The online GO annotation resource may also change over time.

## Limitations

This is an exploratory reanalysis of publicly available data with a small biological sample size. Sample independence could not be verified directly from animal identifiers, and read-level sequencing QC was not independently performed.

Pathway interpretation is also limited by incomplete annotation coverage. Differential expression does not by itself demonstrate functional changes or causality.

## Project status

The primary analysis, sensitivity analyses, scientific documentation and core-workflow reproduction checks are complete.

The study remains exploratory, and independent replication by another researcher has not been performed.

## Copyright and attribution

© 2026 Fabienne Mansour.

This project presents an independent computational reanalysis of publicly available Tabula Muris Senis data (GSE132040).

The original dataset and associated research remain attributable to their respective authors. See [Data Sources and Provenance](docs/data_sources.md) for further information.
