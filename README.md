# sharawy-et-al-2026

Code overview for **"Age and sex shape the cellular and molecular architecture of human antiviral immunity"**

Single-cell RNA-seq of PBMCs from the Milieu Intérieur cohort, stimulated with SARS-CoV-2 (COV), influenza A virus (IAV) or left unstimulated (NS).

## About this code

The files in this repository are **simplified, annotated overviews of the scRNA-seq analysis workflow**. They were generated and cleaned with [Claude](https://claude.ai) (Anthropic) from the raw processing code used for the analyses in the Raw scripts folder. File paths, cluster (SLURM) settings, sample bookkeeping and logging were removed so that the main steps and key parameters are easy to follow.

They are meant to document what was done, not to be run as-is. Please refer to the Methods of the paper and Raw scripts for full details and parameter choices. For questions about any of the analyses, open an issue in this repository or send an email at masharaw@pasteur.fr.

## Files

| # | File | Step | Main tools |
|---|------|------|------------|
| 1 | `1_alignment_demultiplexing.sh` | Read alignment to a combined human + SARS-CoV-2 + IAV reference, and genotype-based demultiplexing of pooled donors (demuxlet, freemuxlet) | Cell Ranger 7.2.0, popscle |
| 2 | `2_processing_to_pseudo_bulk.py` | Per-library doublet detection (Scrublet, DoubletDetection), QC filtering and scran normalization; concatenation of all libraries into one object; SAM (self assembling manifold) embeddings; pseudobulk by sample, condition and cell type | scanpy, scrublet, DoubletDetection, scranPY, SAM, decoupler |
| 3 | `3_differential_expression_gsea.py` | Pseudobulk differential expression per cell type and condition (age, sex, CMV serostatus, antibody titers; batch-adjusted), filtering of lowly expressed genes (logCPM < 1 per cell type), and gene set enrichment (fgsea, GO / Hallmark / Reactome) on Wald-statistic-ranked genes | PyDESeq2, fgsea, msigdbr |
| 4 | `4_LoY_differential_expression_mast.R` | Differential expression between cells with and without mosaic loss of Y (LoY)| MAST (mixed-effects hurdle model) |
| 5 | `5_scCODA.py` | Cell type compositional analysis| pertpy (scCODA) |
| 6 | `6_eqtl_mapping_pipleine summary.sh` | QTL mapping from WGS genotypes: PCs as covariates, cis-QTL mapping (eQTLs,responseQTLs, isoformQTLs), SuSiE fine-mapping, permutation-based FDR| PCAForQTL, MatrixEQTL, susieR |
| 7 | `7_wui_isoform_usage_new.py` | Weighted UTR index (WUI): one isoform-usage score per gene, per cell type and condition, used as the feature for isoform-usage QTLs | scUTRquant output |
| 8 | `8_scDRS.sh` | Enrichment of GWAS trait signal in immune cell states: gene-level association from GWAS summary statistics (MAGMA), trait gene sets, disease scores on the pseudobulk logCPM object compared with matched control gene sets, and results summarized per cell type × condition | MAGMA, scDRS |
| 9 | `9_LoY_calling_and_proportions.py` | Mosaic loss of Y (LoY) in single cells: Y expression per cell, second-round quality control, LoY calling in men from raw Y counts and female-derived noise thresholds, and per-donor LoY proportions by cell type | scanpy, pandas|
| 9.2 | `9.2_scLinaX.sh` | X-chromosome inactivation in women: allele-specific expression on chrX (cellsnp-lite on heterozygous SNPs), SNP annotation and QC, scLinaX active-X calls per cell, and processing of the output to quantify XCI escape and XCI skew | cellsnp-lite, bcftools, ANNOVAR, scLinaX |
## Data availability

Raw and processed data are not included in this repository but elsewhere. See the data availability statement of the paper.

## Citation

Sharawy et al. (2026). *Age and sex shape the cellular and molecular architecture of human antiviral immunity.
