# Sample Selection and Quality Control

## Dataset and study design

- **Dataset:** Tabula Muris Senis, GEO accession GSE132040
- **Tissue:** Mouse liver
- **Comparison:** 3-month-old versus 18-month-old mice
- **Initial selection:** 12 samples, six per age group
- **Final analysis cohort:** 11 liver samples (six aged 3 months and five aged 18 months)

Both sexes were represented in each age group. The final cohort included four females and seven males.

## Gene-count quality control

The original count matrix contained 54,352 gene rows and five technical counting categories, including `__no_feature`, `__ambiguous` and `__alignment_not_unique`.

Technical counting categories were excluded when calculating gene-assigned library sizes and the number of detected genes.

Gene-level expression filtering subsequently retained 16,577 genes with at least 10 counts in at least three samples.

## Sample exclusion: F3_384Bulk_Plate1_S123

- **Age:** 18 months
- **Sex:** Male
- **Gene-assigned counts:** 22
- **Initial count total including technical categories:** 117

This sample had an exceptionally low number of gene-assigned counts compared with the other candidate samples.

The low counts were confirmed in the original and processed count matrices. The underlying technical or biological cause remains unknown.

**Decision:** Provisionally exclude this sample from the primary differential-expression analysis because its extremely low gene-count depth provides insufficient expression information.

The exclusion was applied explicitly and reproducibly in the sample-selection script. The original sample remains identifiable in the study records.

## Retained lower-depth sample: C15_384Bulk_Plate2_S63

- **Age:** 3 months
- **Sex:** Female
- **Gene-assigned counts:** 4,459,881
- **Detected genes:** 25,056

C15 had the lowest gene-assigned count total among retained samples but showed substantial gene detection.

In exploratory PCA, C15 was not an obvious isolated sample in the first two principal components. A sensitivity analysis excluding C15 showed similar age-associated effect-size estimates for five selected genes: `Ighm`, `Jchain`, `Igkc`, `Ugt2b38` and `Dio1`.

**Decision:** Retain C15 in the primary analysis while documenting its lower count depth and the sensitivity findings.

## Final analysis cohort

After the provisional exclusion, the analysis included:

| Age group | Female | Male | Total |
|---|---:|---:|---:|
| 3 months | 2 | 4 | 6 |
| 18 months | 2 | 3 | 5 |
| **Total** | **4** | **7** | **11** |

All retained samples were included in the primary sex-adjusted differential-expression analysis.

## Limitations

Quality-control assessments were based primarily on the available processed gene-count matrix and sample metadata. Read-level metrics such as mapping rates, duplication rates and RNA integrity measurements were not independently assessed.

The exact cause of the excluded sample's extremely low counts remains unknown. The exclusion is therefore documented as a count-based quality decision rather than a confirmed technical failure.

Distinct specimen identifiers were observed, but individual animal identifiers were not available to verify biological independence directly.

These limitations should be considered when interpreting the differential-expression and pathway-enrichment results.
