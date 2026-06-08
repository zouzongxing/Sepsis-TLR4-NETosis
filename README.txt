Repository for Transcriptomic Analysis of TLR4–NETosis/DAMP Decoupling in Sepsis

Manuscript Title

Transcriptional Decoupling of the TLR4 Recognition Axis from NETosis- and DAMP-Associated Programs in Sepsis

==================================================================

Overview

This repository contains processed gene-symbol expression matrices, sample annotation files, and R scripts used in the study.

The repository is intended to support reproduction of the principal downstream analyses, figures, and statistical results reported in the manuscript.

The supplied workflow starts from processed gene-symbol expression matrices rather than from raw GEO microarray files.

==================================================================

GEO Datasets

Discovery Cohort

GEO accession:
GSE65682

Platform:
GPL13667
Affymetrix Human Genome U219 Array

Samples:

Sepsis = 760

Healthy controls = 42

Validation Cohort

GEO accession:
GSE95233

Platform:
GPL570
Affymetrix Human Genome U133 Plus 2.0 Array

Samples:

Septic shock (D0) = 51

Healthy controls = 22

According to the original GEO annotation, GSE95233 represents a septic-shock-enriched validation cohort and was analyzed independently to evaluate reproducibility of the findings.

==================================================================

Repository Contents

GSE65682_expr_geneSymbol.csv

Processed gene-symbol expression matrix used for all downstream analyses in the discovery cohort.

GSE65682_sample_info_final.csv

Sample annotation file for the discovery cohort.

GSE95233_expr_geneSymbol.csv

Processed gene-symbol expression matrix used for all downstream analyses in the validation cohort.

GSE95233_sample_info_main.csv

Sample annotation file for the validation cohort.

Supplementary_Code_Submission_English.R

Main R script used for figure generation and statistical analyses.

==================================================================

Analysis Workflow

The analysis workflow included:

Differential expression analysis

GO enrichment analysis

KEGG pathway enrichment analysis

Gene Set Enrichment Analysis

TLR4-axis expression analysis

NETosis- and DAMP-associated transcript analysis

H4-family transcript score construction

Immune-cell enrichment scoring

Cell-composition-adjusted partial correlation analysis

Correlation comparison analysis

Validation analysis in GSE95233

Molecular docking summary analysis

==================================================================

Processed Expression Matrices

The repository provides processed gene-symbol expression matrices used in the analyses reported in the manuscript.

Preprocessing, probe annotation, probe collapsing, and normalization were completed before generation of the supplied gene-symbol matrices.

The supplied matrices represent the final processed datasets used for all downstream analyses.

==================================================================

Differential Expression Analysis

Differential expression analysis was performed using the limma package.

Thresholds:

|log2 Fold Change| > 1

False Discovery Rate (FDR) < 0.05

Differential expression results were used to characterize global transcriptomic alterations.

Genes included in the TLR4-axis, NETosis-related, and DAMP-related analyses were predefined according to prior literature and biological relevance rather than selected solely from differential expression results.

==================================================================

Functional Enrichment Analysis

Functional enrichment analyses included:

Gene Ontology (GO)

Kyoto Encyclopedia of Genes and Genomes (KEGG)

Gene Set Enrichment Analysis (GSEA)

The clusterProfiler package was used for enrichment analyses.

Gene sets used in GSEA were obtained from MSigDB.

==================================================================

TLR4 Recognition Axis

The predefined TLR4 recognition axis consisted of:

TLR4

LY96

IRAK4

TRAF6

IL1B

Expression patterns and correlation structures were evaluated in both cohorts.

==================================================================

NETosis- and DAMP-Associated Markers

Representative NETosis-associated genes:

MPO

ELANE

PADI4

Representative DAMP-associated transcripts:

HMGB1

S100A8

Associations with TLR4 were evaluated using Spearman correlation analysis and cell-composition-adjusted partial correlation analysis.

==================================================================

H4-Family Transcript Score

Histone H4 is encoded by multiple genomic loci.

To obtain a stable estimate of histone H4 transcriptional activity, an H4-family transcript score was generated.

Genes matching the H4C-family nomenclature pattern were extracted from each gene-symbol expression matrix.

The H4-family transcript score was calculated as the mean expression of retained H4C-family genes in each sample.

The H4-family transcript score reflects transcriptional regulation of histone H4 family genes and should not be interpreted as extracellular histone H4 protein abundance.

==================================================================

Immune-Cell Enrichment Scoring

Immune-cell enrichment scores were calculated using marker genes derived from published MCP-counter signatures.

For each cell population, the mean expression of retained marker genes was used as the enrichment score.

The following cell populations were included as covariates in adjusted analyses:

Neutrophils

Monocytic-lineage cells

T cells

These scores represent relative enrichment rather than absolute cell abundance.

==================================================================

Correlation Analyses

Unadjusted analyses:

Spearman correlation

Adjusted analyses:

Partial Spearman correlation

All variables were rank-transformed before partial correlation analysis.

Partial correlations were calculated using the ppcor package.

Multiple testing correction was performed using the Benjamini–Hochberg method.

==================================================================

Correlation Comparison Analysis

Differences between correlations sharing TLR4 as a common variable were evaluated using Steiger’s and Williams’ tests.

The cocor package was used for dependent overlapping correlation comparison.

Fisher’s z-based analysis was also performed as a sensitivity analysis.

==================================================================

Validation Analysis

All analytical procedures were independently repeated in GSE95233 using identical parameter settings.

This included:

H4-family transcript score construction

Immune-cell enrichment scoring

Correlation analysis

Cell-composition-adjusted analysis

Correlation comparison analysis

The validation cohort was used to assess reproducibility of the observed transcriptional decoupling pattern.

==================================================================

Molecular Docking

Protein–protein docking analyses were performed using ClusPro and HADDOCK.

Protein structures:

Human TLR4–MD2 complex:
PDB ID 3FXI

Histone H4:
Full-length structural model

Docking analyses were intended only to evaluate structural plausibility and should be interpreted as hypothesis-generating rather than direct evidence of biological interaction.

==================================================================

Software Environment

R version:

4.4.1

Major packages:

limma

clusterProfiler

ppcor

cocor

ggplot2

ggpubr

patchwork

dplyr

tidyr

data.table

==================================================================

Reproducibility

The repository contains the processed gene-symbol expression matrices, sample annotation files, and analysis script required to reproduce the principal downstream analyses reported in this study.

These materials are sufficient to reproduce:

Differential expression analyses

Functional enrichment analyses

H4-family transcript score calculations

Immune-cell enrichment analyses

Spearman correlation analyses

Partial Spearman correlation analyses

Correlation comparison analyses

Validation analyses in GSE95233

The repository is intended to reproduce analyses from the final processed gene-symbol expression matrices and does not provide a complete reconstruction of preprocessing and probe-annotation procedures from raw GEO files.

==================================================================

Notes

No new patient-level data were generated in this study.

Immune-cell enrichment scores represent relative enrichment rather than absolute cell abundance.

The H4-family transcript score reflects transcript abundance rather than extracellular histone H4 release.

Docking analyses are exploratory and hypothesis-generating.

==================================================================

Contact

For questions regarding data processing or analysis procedures, please contact the corresponding authors listed in the manuscript.