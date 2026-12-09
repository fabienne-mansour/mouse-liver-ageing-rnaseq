# Age-Associated Transcriptional Changes in Mouse Liver: A Reanalysis of Tabula Muris Senis Bulk RNA-seq Data

## Abstract

Ageing can affect liver function and metabolism, and some of these changes may be reflected in gene expression. This study investigated age-associated gene-expression differences in mouse liver using publicly available bulk RNA-seq data from the Tabula Muris Senis study (GSE132040).

The analysis compared liver samples from 3-month-old and 18-month-old mice. Following quality control, 11 samples were retained, and 16,577 genes passed expression filtering. Differential-expression analysis was performed using PyDESeq2, with sex included in the statistical model. Sensitivity analyses and Gene Ontology (GO) enrichment analysis were also performed.

The primary analysis identified 550 significantly differentially expressed genes, including 319 with higher expression and 231 with lower expression in older mice. Immunoglobulin-related genes, including *Ighm*, *Jchain* and *Igkc*, showed higher expression in older samples. Fatty-acid β-oxidation was significantly enriched among genes with lower expression (adjusted p-value = 4.91 × 10⁻⁶). This pathway remained significant after adjusting for sequencing plate.

These findings suggest that ageing is associated with changes in immune-related gene expression and lipid metabolism in mouse liver. However, the small sample size and use of bulk RNA-seq mean that the results should be considered exploratory and require further validation.

## 1. Introduction

### 1.1 Biological ageing and the liver

Ageing is a gradual biological process that can affect how different organs work. The liver plays an important role in maintaining the body's metabolic balance. It is involved in processing nutrients, producing essential proteins, breaking down drugs and regulating energy metabolism.

Although the liver can maintain many of its functions as we grow older, research has shown that ageing can be associated with changes in liver metabolism, inflammation and cellular function (Hunt et al., 2019).

These changes may also be reflected in gene expression. Previous studies have identified age-associated changes in genes involved in metabolism, mitochondrial function and immune responses across mouse tissues (Schaum et al., 2020).

Studying gene expression in the liver may therefore help us better understand the biological processes associated with ageing.

### 1.2 Age-associated transcriptional changes

Gene expression refers to the process by which information stored in genes is used to produce RNA and, in many cases, proteins. Changes in gene expression can provide useful information about how cells and tissues respond to ageing.

RNA sequencing (RNA-seq) allows researchers to measure the abundance of RNA transcripts across thousands of genes. By comparing samples from different age groups, researchers can identify genes that show higher or lower expression with age (Conesa et al., 2016).

Previous research using the Tabula Muris Senis dataset has shown that ageing is associated with changes in gene expression across different mouse organs. These changes include genes involved in metabolism, mitochondrial function and immune responses (Schaum et al., 2020).

However, changes in RNA expression do not necessarily mean that protein levels or biological functions have changed in the same way. For this reason, RNA-seq findings should be interpreted as evidence of transcriptional differences rather than direct measurements of organ function.

### 1.3 Study rationale and objectives

Understanding how gene expression changes with age may help researchers identify biological processes involved in liver ageing. In this project, we used publicly available bulk RNA-seq data from the Tabula Muris Senis study to investigate differences between 3-month-old and 18-month-old mouse liver samples.

The main aim was to identify genes associated with age and explore the biological pathways linked to these differences.

The specific objectives were to:

1. Assess sample quality and prepare a suitable dataset for analysis.
2. Identify genes with different expression levels between younger and older mice, while accounting for sex.
3. Explore biological processes associated with genes showing higher or lower expression in older mice.
4. Check whether the main findings remained similar when sequencing plate was included in the statistical analysis.

As this was an exploratory analysis of a relatively small dataset, the aim was to identify age-associated gene-expression patterns rather than establish direct causes of changes in liver function.

## 2. Materials and Methods

### 2.1 Dataset and sample selection

This project used publicly available bulk RNA-seq data from the Tabula Muris Senis study (NCBI Gene Expression Omnibus accession GSE132040). The dataset provided processed gene counts and sample metadata, including tissue type, age and sex.

We focused on mouse liver samples from two age groups: 3 months and 18 months. Using the sample metadata, we selected 12 liver samples, with six samples in each age group. Initially, each group included two female and four male samples.

During quality control, one 18-month-old male sample (`F3_384Bulk_Plate1_S123`) was found to have an extremely low number of gene-assigned counts. This sample was provisionally excluded from the main analysis.

The final dataset contained 11 liver samples: six from 3-month-old mice (two female and four male) and five from 18-month-old mice (two female and three male). The sample exclusion and quality-control procedures are explained in Section 2.2.

### 2.2 Quality control and gene filtering

Sample quality was assessed using the total number of gene-assigned counts (library size) and the number of detected genes in each sample. Five technical counting categories, such as `__no_feature` and `__ambiguous`, were excluded from these calculations because they do not represent individual genes.

Of the 12 initially selected samples, one 18-month-old male sample (`F3_384Bulk_Plate1_S123`) had only 22 gene-assigned counts. This was extremely low compared with the other samples. The sample was therefore excluded from the primary analysis because it contained insufficient gene-expression information. The exact reason for the low count total could not be determined from the available data.

Another sample (`C15_384Bulk_Plate2_S63`), from a 3-month-old female mouse, had a lower library size than the other retained samples, with 4,459,881 gene-assigned counts and 25,056 detected genes. However, it still contained substantial gene-expression information and was not an obvious isolated sample in the exploratory PCA. It was therefore retained, and its possible influence was examined in a sensitivity analysis.

After excluding the low-quality sample, the final dataset contained 11 samples. The five technical counting categories were removed from the count matrix, leaving 54,352 gene rows before expression filtering.

Genes were then retained if they had at least 10 counts in at least three samples. This filtering step removed genes with very low expression, leaving 16,577 genes for differential-expression analysis.

These quality-control decisions were based on the available processed count data and sample metadata. Read-level quality measures, such as sequencing quality scores and mapping rates, were not independently assessed.

### 2.3 Exploratory analysis

Principal component analysis (PCA) was performed to explore differences between samples and identify major patterns of variation in gene expression.

For this analysis, gene counts were normalised to counts per million (CPM) using the total gene-assigned counts in each sample. The values were then transformed using log2(CPM + 1). The 500 genes with the highest variation across samples were selected for PCA.

The first principal component (PC1) explained 69.3% of the variation and showed a clear separation between male and female samples. The second principal component (PC2) explained 11.3% of the variation and showed separation between the two age groups.

No clear separation by sequencing plate was observed in the first two principal components. The retained lower-depth sample, C15, also did not appear as an obvious isolated sample.

These exploratory findings suggested that sex was an important factor associated with gene-expression differences. Therefore, sex was included in the primary differential-expression model to help account for this variation.

### 2.4 Differential-expression analysis

Differential-expression analysis was performed using PyDESeq2, a Python implementation of the DESeq2 statistical approach for analysing RNA-seq count data (Muzellec et al., 2023).

The analysis used raw gene counts from the 11 retained liver samples and the 16,577 genes that passed expression filtering. PyDESeq2 models count data using a negative binomial distribution and accounts for differences in sequencing depth between samples.

The primary analysis compared 18-month-old mice with 3-month-old mice. Sex was included in the statistical model because exploratory PCA showed a strong association between sex and gene-expression variation.

The statistical design was:

`~ sex + age_group`

For each gene, the analysis estimated the log2 fold change between older and younger mice and calculated a p-value to assess the evidence for differential expression.

Because thousands of genes were tested, p-values were adjusted for multiple testing using the Benjamini–Hochberg method. Genes with an adjusted p-value below 0.05 were considered statistically significant.

Positive log2 fold changes indicated higher expression in older mice, while negative values indicated lower expression in older mice.

### 2.5 Sensitivity analyses

Sensitivity analyses were performed to check whether the main findings remained similar when some analytical decisions were changed.

First, the differential-expression analysis was repeated with sequencing plate included as an additional variable in the statistical model:

`~ sex + plate + age_group`

This was done to assess whether differences between sequencing plates might influence the estimated age-associated changes. The results were compared with those from the primary model by examining significant genes and log2 fold changes.

Second, the lower-depth sample `C15_384Bulk_Plate2_S63` was temporarily removed to examine its possible influence on the results. The estimated age-associated changes were compared for five selected genes: *Ighm*, *Jchain*, *Igkc*, *Ugt2b38* and *Dio1*.

Cook's distance was also examined for these five genes to identify whether any individual sample had an unusually strong influence on their estimated effects.

These checks helped assess the stability of selected findings. However, because the dataset was small, they could not completely rule out the influence of unmeasured factors.

### 2.6 Gene Ontology enrichment analysis

Gene Ontology (GO) enrichment analysis was performed to explore which biological processes were represented among the differentially expressed genes.

Genes with an adjusted p-value below 0.05 were divided into two groups: those with higher expression in older mice and those with lower expression in older mice.

Enrichment analysis was performed separately for these groups using GSEApy (Fang et al., 2023) and the mouse GO Biological Process 2026 gene-set library.

The analysis used genes that were tested in the differential-expression analysis and had available GO annotations as the background. This was important because not every gene in the genome was represented in our analysis or the annotation library.

Gene symbols were standardised to improve matching with the GO annotations. GO terms containing between 10 and 500 genes from the annotated background were included.

GO terms with an adjusted p-value below 0.05 were considered significantly enriched.

Enrichment analysis was also repeated using the plate-adjusted differential-expression results to assess whether the main biological findings remained similar.

GO enrichment was used to identify biological processes associated with the gene-expression results. It did not directly measure the activity of these processes.

## 3. Results

### 3.1 Sample quality and exploratory transcriptomic patterns

Initially, 12 mouse liver samples were selected for analysis. Quality-control assessment identified one 18-month-old male sample with only 22 gene-assigned counts. This sample was excluded from the primary analysis, leaving 11 samples: six from the 3-month age group and five from the 18-month age group.

Among the retained samples, gene-assigned library sizes ranged from approximately 4.46 million to 20.83 million counts. The number of detected genes ranged from 25,056 to 38,663. Although one sample (C15) had a lower library size than the others, it still contained substantial gene-expression information and was retained for further analysis.

Principal component analysis (PCA) showed clear patterns in gene expression across samples. The first principal component (PC1) explained 69.3% of the variation and separated samples by sex. The second principal component (PC2) explained 11.3% of the variation and showed separation between the two age groups.

There was no clear grouping by sequencing plate in the first two principal components. The retained lower-depth sample, C15, did not appear as an obvious isolated sample.

These results showed that sex was strongly associated with gene-expression variation in this dataset, supporting its inclusion in the primary differential-expression model. However, PCA provides an exploratory view of the data and does not establish the causes of these patterns.

### 3.2 Age-associated differential expression

Differential-expression analysis was performed on 16,577 genes from the 11 retained mouse liver samples, using sex as a covariate in the statistical model.

A total of 550 genes were significantly associated with age, using an adjusted p-value threshold of 0.05. Of these, 319 genes showed higher expression in 18-month-old mice, while 231 genes showed lower expression compared with 3-month-old mice.

The results were visualised using a volcano plot, which displays the estimated log2 fold change for each gene against its statistical significance. This allowed us to examine both the direction and strength of the expression differences.

Several genes showed particularly large age-associated expression changes. These included *Ighm*, *Jchain* and *Igkc*, which had higher expression in older samples, and *Ugt2b38* and *Dio1*, which had lower expression.

These results suggest that ageing is associated with changes in the expression of multiple genes in mouse liver. However, statistical significance alone does not establish the biological importance of each gene.

### 3.3 Immunoglobulin-associated transcriptional differences

Several immunoglobulin-related genes showed higher expression in older mouse liver samples.

Among the most notable genes were *Ighm*, *Jchain* and *Igkc*, with estimated log2 fold changes of approximately +4.09, +4.05 and +5.48, respectively. All three were statistically significant in the primary differential-expression analysis.

These genes are associated with antibody production and immune-cell activity. Their higher expression suggests that immune-related transcriptional patterns may differ between younger and older liver samples.

The expression pattern of *Ighm* was also examined across individual samples to explore the variation between mice.

However, because the analysis used bulk RNA-seq data, it was not possible to determine whether these differences reflected changes in immune-cell numbers, changes in gene expression within particular cells, or a combination of both.

Therefore, these findings were interpreted as age-associated immunoglobulin-related expression differences rather than direct evidence of liver inflammation.

### 3.4 Enrichment of fatty-acid metabolism processes

Gene Ontology (GO) enrichment analysis was performed separately for genes showing higher and lower expression in older mice.

Eight biological process terms were significantly enriched among genes with lower expression, using an adjusted p-value threshold of 0.05. Six of these terms were related to lipid metabolism. No GO terms reached statistical significance among genes with higher expression.

One of the strongest findings was the enrichment of **fatty-acid β-oxidation (GO:0006635)** among genes with lower expression in older mice (adjusted p-value = 4.91 × 10⁻⁶).

Nine of the 46 genes represented in this GO term were found in our lower-expression gene list: *Crot*, *Eci2*, *Slc25a17*, *Amacr*, *Slc27a2*, *Etfdh*, *Acox3*, *Acadvl* and *Scp2*.

All nine genes showed negative log2 fold changes, indicating lower estimated RNA expression in older liver samples.

These findings suggest that ageing is associated with changes in the expression of genes involved in fatty-acid metabolism. However, RNA-seq measures gene expression rather than metabolic activity, so the results do not directly demonstrate reduced fatty-acid oxidation in older mice.

### 3.5 Robustness to analytical choices

Sensitivity analyses were performed to assess whether the main findings remained similar after accounting for sequencing plate and examining the influence of a lower-depth sample.

The primary differential-expression model identified 550 significant genes, while the plate-adjusted model identified 469. Of these, 423 genes were significant in both models, and all 423 showed the same direction of expression change.

The estimated log2 fold changes were strongly correlated between the two models (r = 0.984), suggesting that the overall age-associated expression patterns were similar after adjusting for sequencing plate.

The fatty-acid β-oxidation pathway also remained significantly enriched among genes with lower expression in older mice after plate adjustment (adjusted p-value ≈ 8.55 × 10⁻⁷). All nine genes contributing to this pathway in the primary analysis also remained statistically significant in the plate-adjusted differential-expression analysis.

The influence of the lower-depth sample C15 was examined by temporarily excluding it and comparing the results for five selected genes: *Ighm*, *Jchain*, *Igkc*, *Ugt2b38* and *Dio1*. Their estimated age-associated changes remained similar. In particular, the immunoglobulin-related genes *Ighm*, *Jchain* and *Igkc* also showed consistent expression differences after adjusting for sequencing plate.

Cook's distance was also assessed for these five genes, with no evidence of unusually influential observations according to the diagnostic threshold used.

Overall, these analyses supported the stability of the selected gene-level findings and the fatty-acid β-oxidation enrichment. However, not every significant gene was retained across both models, and the sensitivity checks did not establish that all findings were unaffected by analytical choices.

## 4. Discussion

### 4.1 Summary of principal findings

This study investigated age-associated gene-expression differences in mouse liver using publicly available bulk RNA-seq data from the Tabula Muris Senis study.

The primary analysis identified 550 genes with significantly different expression levels between 3-month-old and 18-month-old mice after accounting for sex. These findings suggest that several aspects of liver gene expression differ between the two age groups.

Two main biological patterns stood out. First, immunoglobulin-related genes, including *Ighm*, *Jchain* and *Igkc*, showed higher expression in older mice. This may reflect age-associated differences in immune-related activity or the composition of cells within the liver.

Second, genes involved in fatty-acid β-oxidation were significantly enriched among those showing lower expression in older mice. This suggests that ageing may be associated with changes in the transcription of genes involved in liver lipid metabolism.

The fatty-acid β-oxidation finding remained significant after adjusting for sequencing plate, and several selected genes showed similar results in additional sensitivity checks.

Together, these findings highlight possible links between ageing, immune-related gene expression and lipid metabolism in mouse liver. However, they represent transcriptional associations and do not directly establish changes in liver function.

### 4.2 Biological interpretation

The findings from this study suggest that ageing may be associated with changes in both immune-related gene expression and lipid metabolism in mouse liver.

The higher expression of immunoglobulin-related genes, including *Ighm*, *Jchain* and *Igkc*, may reflect changes in the immune-cell population within the liver. Previous research using the Tabula Muris Senis dataset reported an increase in certain immune-cell populations, including B cells, in ageing tissues (Schaum et al., 2020). Our findings are consistent with this general pattern. However, because we analysed bulk RNA-seq data, we could not determine whether the higher expression resulted from more immune cells, changes within individual cells, or both.

The enrichment of fatty-acid β-oxidation among genes with lower expression in older mice suggests that lipid metabolism may also change with age. The liver plays an important role in processing fatty acids and maintaining energy balance. Previous research has reported age-associated changes in liver lipid metabolism and mitochondrial function (Nikopoulou et al., 2023). Our findings support the importance of investigating these processes in liver ageing.

However, lower expression of genes involved in fatty-acid oxidation does not necessarily mean that fatty-acid oxidation itself was reduced. Confirming this would require additional measurements of metabolic activity.

Overall, these findings suggest that immune-related processes and lipid metabolism are useful areas for further investigation. They also show the value of combining differential-expression analysis with pathway enrichment to explore the biological meaning of RNA-seq results.

### 4.3 Strengths and limitations

One strength of this study was the use of a publicly available RNA-seq dataset, which allowed the analysis to be documented and made it possible for other researchers to repeat the work. Sample quality was assessed before differential-expression analysis, and one sample with extremely low gene-assigned counts was excluded.

Another strength was the use of a statistical model that accounted for sex, which was an important source of variation in our exploratory analysis. We also performed sensitivity analyses to examine the influence of sequencing plate and a lower-depth sample. The main fatty-acid β-oxidation finding remained significant after plate adjustment, while the selected immunoglobulin-related genes showed consistent expression differences.

However, the study had several limitations. The final analysis included only 11 liver samples, which limited statistical power and made it difficult to investigate more complex effects, such as whether ageing affected males and females differently.

The analysis also relied on processed gene-count data. Although we assessed library sizes and detected genes, we did not independently examine read-level quality measures such as mapping rates or sequencing quality. The exact reason for the extremely low counts in the excluded sample remained unknown. Individual animal identities could not be independently confirmed from the available metadata.

In addition, only two age groups were compared, so the results could not describe how gene expression changes continuously throughout life.

Another limitation was the incomplete coverage of the GO annotation library. Some important immunoglobulin-related genes, including *Ighm* and *Igkc*, were not represented in the library we used. This limited our ability to explore the immune-related findings through pathway enrichment. However, this does not mean these genes have no GO annotations elsewhere, or that incomplete coverage was the only reason no significant pathways were identified among genes with higher expression.

Finally, bulk RNA-seq measures gene expression across a mixture of liver cell types. Therefore, we could not determine which cells were responsible for the observed changes. Gene-expression differences and pathway enrichment also do not directly demonstrate changes in protein levels, metabolic activity or liver function.

These limitations mean that the findings should be considered exploratory and would benefit from further validation.

### 4.4 Future research directions

Future research could build on these findings by analysing a larger number of mouse liver samples, including more age groups and a better balance between males and females. This would help determine whether the observed gene-expression differences are consistent across different populations and stages of ageing.

An independent RNA-seq dataset could also be used to check whether the main findings can be reproduced.

Single-cell or single-nucleus RNA-seq could help identify which liver cell types contribute to the higher expression of immunoglobulin-related genes. This would be particularly useful for investigating whether the observed changes are related to immune-cell abundance or gene expression within specific cell types.

The fatty-acid β-oxidation finding could be investigated further using experiments that measure fatty-acid oxidation activity, alongside protein or enzyme measurements. This would help determine whether the lower RNA expression observed in older mice is associated with changes in metabolic function.

Finally, future studies could include more detailed sequencing quality information and confirmed animal identifiers to improve confidence in sample quality and biological independence.

Together, these approaches could help validate the findings and provide a better understanding of the biological changes associated with liver ageing.

## 5. Conclusion

This study investigated age-associated gene-expression differences in mouse liver using publicly available bulk RNA-seq data from the Tabula Muris Senis study.

The analysis identified 550 genes with significantly different expression levels between 3-month-old and 18-month-old mice after accounting for sex. Among the main findings, immunoglobulin-related genes showed higher expression in older mice, while genes involved in fatty-acid β-oxidation were significantly enriched among those showing lower expression.

The fatty-acid β-oxidation finding remained significant after adjusting for sequencing plate, supporting the consistency of this result.

Overall, these findings suggest that ageing is associated with changes in immune-related gene expression and lipid metabolism in mouse liver. However, because the analysis involved a small number of samples and measured RNA expression rather than biological function, further research is needed to confirm these findings and understand their biological significance.

## References

1. Conesa, A., Madrigal, P., Tarazona, S., et al. (2016). A survey of best practices for RNA-seq data analysis. *Genome Biology*, 17, 13. https://doi.org/10.1186/s13059-016-0881-8

2. Fang, Z., Liu, X., & Peltz, G. (2023). GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics*, 39(1), btac757. https://doi.org/10.1093/bioinformatics/btac757

3. Hunt, N. J., et al. (2019). Hallmarks of aging in the liver. *Computational and Structural Biotechnology Journal*, 17, 1151–1161. https://doi.org/10.1016/j.csbj.2019.07.021

4. Muzellec, B., Telenczuk, M., Cabeli, V., & Andreux, M. (2023). PyDESeq2: a Python package for bulk RNA-seq differential expression analysis. *Bioinformatics*, 39(9), btad547. https://doi.org/10.1093/bioinformatics/btad547

5. Nikopoulou, C., Kleinenkuhnen, N., Parekh, S., et al. (2023). Spatial and single-cell profiling of the metabolome, transcriptome and epigenome of the aging mouse liver. *Nature Aging*, 3, 1430–1445. https://doi.org/10.1038/s43587-023-00513-y

6. Schaum, N., Lehallier, B., Hahn, O., et al. (2020). Ageing hallmarks exhibit organ-specific temporal signatures. *Nature*, 583, 596–602. https://doi.org/10.1038/s41586-020-2499-y

7. National Center for Biotechnology Information. (2019). *Tabula Muris Senis: Bulk sequencing*. Gene Expression Omnibus, GSE132040. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132040

## Figures and Supplementary Tables

### Figure Captions

**Figure 1. Gene-assigned library sizes across retained mouse liver samples.**  
Total gene-assigned counts for the 11 samples included in the analysis, after excluding technical counting categories. Library sizes ranged from approximately 4.46 million to 20.83 million counts.

![Figure 1](../figures/qc_library_sizes.png)

**Figure 2. Number of detected genes across retained samples.**  
Number of genes with nonzero counts in each of the 11 retained samples, excluding technical counting categories. Detected genes ranged from 25,056 to 38,663 per sample.

![Figure 2](../figures/qc_detected_genes.png)

**Figure 3. Principal component analysis of mouse liver gene expression.**  
PCA was performed using the 500 most variable genes after CPM normalisation and log2 transformation. PC1 explained 69.3% of the variation, while PC2 explained 11.3%. The plot was used to explore age-associated patterns between samples.

![Figure 3](../figures/pca_age.png)

**Figure 4. Volcano plot of age-associated differential expression.**  
Estimated log2 fold changes and statistical significance for genes tested in the primary sex-adjusted analysis. A total of 550 genes had an adjusted p-value below 0.05.

![Figure 4](../figures/volcano_age.png)

**Figure 5. Heatmap of selected differentially expressed genes.**  
Expression patterns of 20 selected genes across the mouse liver samples, providing a visual comparison of gene-expression differences.

![Figure 5](../figures/top20_gene_heatmap.png)

**Figure 6. Gene Ontology Biological Process enrichment results.**  
Visual summary of the pathway-enrichment analysis. Fatty-acid β-oxidation was significantly enriched among genes with lower expression in older mice.

![Figure 6](../figures/go_enrichment.png)

**Figure 7. Ighm expression across individual liver samples.**  
Sample-level expression of *Ighm*, an immunoglobulin-related gene showing higher estimated expression in older mouse liver samples.

![Figure 7](../figures/ighm_expression.png)

### Supplementary Tables

The following tables provide additional results from the differential-expression, pathway-enrichment and sensitivity analyses.

**Supplementary Table S1. Primary differential-expression results.**

Gene-level results from the primary sex-adjusted analysis comparing 18-month-old and 3-month-old mouse liver samples.

[View Table S1](../tables/deseq2_primary.csv)

**Supplementary Table S2. Plate-adjusted differential-expression results.**

Gene-level results from the sensitivity model that included sex, sequencing plate and age group.

[View Table S2](../tables/deseq2_plate_adjusted.csv)

**Supplementary Table S3. GO enrichment among genes with lower expression.**

Gene Ontology Biological Process enrichment results for genes showing lower expression in older mice.

[View Table S3](../tables/go_lower_expression.csv)

**Supplementary Table S4. GO enrichment among genes with higher expression.**

Gene Ontology Biological Process enrichment results for genes showing higher expression in older mice. No GO terms reached the adjusted p-value threshold of 0.05.

[View Table S4](../tables/go_higher_expression.csv)

**Supplementary Table S5. Plate-adjusted GO enrichment results.**

GO enrichment results for genes showing lower expression in older mice using the plate-adjusted differential-expression analysis.

[View Table S5](../tables/go_lower_plate_adjusted.csv)

**Supplementary Table S6. Fatty-acid β-oxidation sensitivity results.**

Additional results used to examine the consistency of the fatty-acid β-oxidation findings across the primary and sensitivity analyses.

[View Table S6](../tables/beta_oxidation_sensitivity.csv)
