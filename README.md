# Liver RNA-seq

Analysis code for Zhang _et al._, Cell Metabolism (2026). This repo covers mouse liver RNA-seq experiments. Each experiment has its own script, encompassing quantification output through to the figures in the paper.

## Scripts

`hepatic_rnaseq.R` — Chow, UFDL and UFDH, fasted and refed. Contrasts UFDH vs UFDL within each feeding state and each test diet vs chow. Also covers Compass flux analysis, a ligand–receptor screen through CellPhoneDB, and a comparison against the MacArthur 2022 DEG list.

`b6j_b6n_rnaseq.R` — B6J vs B6N on UFDL, and UFDH vs UFDL within B6N. Adds Compass, custom oxidative and mitochondrial stress gene sets, and Pparg-focused plots.

`adlibitum_fasted.R` — Liver from the ad libitum/fasted cohort. Single diet factor (chow, UFDL, UFDH) with all three pairwise contrasts, plus Compass.

`PPARa_rnaseq.R` — PPARa KO vs WT. DEGs, GSEA, and enrichment of urea cycle and ammonia handling terms.

Group labels: UFDL and UFDH are the 5% and 10% protein diets (shown as KD-5% protein and KD-10% protein in figures); BJ and BN are C57BL/6J and C57BL/6N.

## Pipeline

All four follow the same general approach:

1. Import quantification — salmon through `tximport`, or TPM tables provided directly from a core.
2. Keep genes above 1 CPM in at least one sample, TMM normalise, `voom`, `lmFit`.
3. Pairwise contrasts by `eBayes`; DEG tables written to disk.
4. Volcano plots and `fgsea` against MSigDB hallmark, GO BP and Reactome.
5. Where relevant, Compass flux analysis on the normalised counts.

## Sample naming

Group labels are parsed out of sample names by position, so names have to follow the original convention:

| script | expected name | rule |
| --- | --- | --- |
| `PPARa_rnaseq.R` | `KO_1` | first two characters |
| `adlibitum_fasted.R` | `UFDH_1` | first four characters |
| `b6j_b6n_rnaseq.R` | `BN-UFDH-1` | characters 1–2 strain, 4–7 diet |
| `hepatic_rnaseq.R` | `UFDH_refed-1` | everything before the dash |

## Dependencies

Bioconductor: tximport, limma, edgeR, fgsea, ComplexHeatmap, org.Mm.eg.db, TxDb.Mmusculus.UCSC.mm10.knownGene, biomaRt.

CRAN: data.table, dplyr, ggplot2, ggrepel, ggforce, ggridges, ggtext, ggpubr, ggvenn, patchwork, msigdbr, glue, stringr, forcats, tidyr, matrixStats, seriation, circlize, svglite, kit, rstatix, rlang.

## Notes on Compass 

- Compass is run outside R. The scripts write their inputs (`normalized_counts_astsv.tsv`) and read the results back in.
- Compass was run locally on a Mac Pro with the IBM ILOG CPLEX Optimization Studio as the FBA solver. Compass was run with all default parameters; for more details, please see the [Compass codebase](https://github.com/wagnerlab-berkeley/Compass). 
- Compass input is shifted by `abs(min())` so every value is non-negative.
