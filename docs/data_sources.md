# Data Sources and Provenance

## Primary dataset

**Study:** Tabula Muris Senis — Bulk RNA-seq

**Repository:** NCBI Gene Expression Omnibus (GEO)

**Accession:** GSE132040

**Source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132040

**Species:** Mus musculus

**Tissue analysed:** Liver

**Age groups:** 3 months and 18 months

## Input files

The analysis uses two supplementary files from the GEO series record.

### Sample metadata

Official filename:

`GSE132040_MACA_Bulk_metadata.csv.gz`

Local location:

`data/raw/GSE132040_MACA_Bulk_metadata.csv.gz`

### Processed gene-count matrix

Official filename:

`GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz`

Local filename:

`GSE132040_gene_counts.csv.gz`

Local location:

`data/raw/GSE132040_gene_counts.csv.gz`

The count-matrix filename was shortened locally for convenience. The analysis uses the published processed gene counts, not raw FASTQ files.

## Download instructions

From the project root:

```bash
mkdir -p data/raw

curl -fL --retry 3 \
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE132040&file=GSE132040_MACA_Bulk_metadata.csv.gz&format=file" \
  -o data/raw/GSE132040_MACA_Bulk_metadata.csv.gz

curl -fL --retry 3 \
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE132040&file=GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz&format=file" \
  -o data/raw/GSE132040_gene_counts.csv.gz
```

## File integrity checks

Verify that both downloaded files are valid gzip archives:

```bash
gzip -t data/raw/GSE132040_MACA_Bulk_metadata.csv.gz
gzip -t data/raw/GSE132040_gene_counts.csv.gz
```

Successful completion without errors indicates that gzip's integrity checks passed.

## Dataset processing

The analysis selects liver samples aged 3 or 18 months, applies the documented sample-quality exclusion, removes five technical counting categories and filters low-expression genes.

The resulting primary analysis contains 11 samples and 16,577 genes.

Original datasets and intermediate count matrices are excluded from Git version control. Scripts and documentation describe how the analysis inputs are prepared.

## Reproducibility note

The core analysis was successfully reproduced in a fresh local repository clone and a new Python 3.14.4 virtual environment.

The reproduction test used copies of the original GEO input files from the working project. Both compressed files passed gzip integrity checks. The sample-processing, differential-expression and GO enrichment stages reproduced the verified results.

The documented GEO download commands were not independently rerun during this test, and not every plotting or diagnostic script was retested.
