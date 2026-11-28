# sharawy-et-al-2026

Code overview for **"Age and sex shape the cellular and molecular architecture of human antiviral immunity"**

Single-cell RNA-seq of PBMCs from the LabExMI (Milieu Intérieur) cohort, stimulated with SARS-CoV-2 (COV), influenza A virus (IAV) or left unstimulated (NS).

## About this code

The files in this repository are **simplified, annotated overviews of the analysis workflow**. They were generated and cleaned with [Claude](https://claude.ai) (Anthropic) from the raw processing code used for the analyses. File paths, cluster (SLURM) settings, sample bookkeeping and logging were removed so that the main steps and key parameters are easy to follow.

They are meant to document *what was done*, not to be run as-is: some lines are placeholders (for example, data-loading helpers) and the input data are not included. Please refer to the Methods of the paper for full details and parameter choices.

## Files

| # | File | Step | Main tools |
|---|------|------|------------|
| 1 | `1_alignment_demultiplexing.sh` | Read alignment to a combined human + SARS-CoV-2 + IAV reference, and genotype-based demultiplexing of pooled donors (demuxlet, freemuxlet) | Cell Ranger 7.2.0, popscle |
| 2 | `2_processing_to_pseudo_bulk.py` | Per-library doublet detection (Scrublet, DoubletDetection), QC filtering and scran normalization; concatenation of all libraries into one object; SAM embedding with and without correction for condition and batch; pseudobulk by sample, condition and cell type | scanpy, scrublet, DoubletDetection, scranPY, SAM, decoupler |
| 3 | `3_differential_expression_gsea.py` | Pseudobulk differential expression per cell type and condition (age, sex, CMV serostatus, antibody titers; batch-adjusted), filtering of lowly expressed genes (logCPM < 1 per cell type), and gene set enrichment (fgsea, GO / Hallmark / Reactome) on Wald-statistic-ranked genes | PyDESeq2, fgsea, msigdbr |
| 4 | `4_LoY_differential_expression_mast.R` | Differential expression between cells with and without mosaic loss of Y (LoY), per cell type, conditions pooled with condition in the model | MAST (mixed-effects hurdle model) |
| 5 | `5_scCODA.py` | Cell type compositional analysis, with and without an age × sex interaction | pertpy (scCODA) |
| 6 | `6_eqtl_mapping_pipleine summary.sh` | QTL mapping from WGS genotypes: PCs as covariates, cis-QTL mapping, SuSiE fine-mapping, permutation-based FDR; run at lineage and cell type level, per condition, for response QTLs (IAV − NS, COV − NS) and for UTR-isoform usage QTLs | PCAForQTL, MatrixEQTL, susieR |
| 7 | `7_wui_isoform_usage_new.py` | Weighted UTR index (WUI): one isoform-usage score per gene, per cell type and condition, used as the feature for isoform-usage QTLs | scUTRquant output, numpy |

## Workflow

```
1 alignment + demultiplexing
        ↓
2 per-library processing → single object → pseudobulk
        ↓
   ┌────┼──────────────┬──────────────┐
   3    4              5              6 ← 7
   DE   LoY DE         composition    QTL mapping
   + GSEA (MAST)       (scCODA)       (expression, response, isoform usage)
```

Clustering and cell type annotation are not covered by these overviews.

## Data availability

Raw and processed data are not included in this repository. See the data availability statement of the paper.

## Citation

Sharawy et al. (2026). *Age and sex shape the cellular and molecular architecture of human antiviral immunity.* [journal / DOI to be added]
