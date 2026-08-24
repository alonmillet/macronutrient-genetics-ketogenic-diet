# hepatic rnaseq, diet groups fasted and refed
# tpm tables -> limma-voom -> degs, gsea, compass, ligand-receptor

library(data.table)
library(dplyr)
library(ggplot2)
library(limma)
library(edgeR)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/hepatic_RNAseq")

# import ----
# two tpm tables from separate runs, merged on gene id
tab1 = fread("tpm_tables/tcarroll_brc_20230825_14.11.04_TPM_PerSampleTable.csv")
# rebuild the colnames as group-replicate
colnames(tab1)[3:17] = paste0(colnames(tab1)[3:17] %>% strsplit(.,"_") %>% sapply(.,"[[",1),
                              "-",
                              colnames(tab1)[3:17] %>% strsplit(.,"_") %>% sapply(.,"[[",2))
tab2 = fread("tpm_tables/tcarroll_brc_20230823_15.45.52_TPM_PerSampleTable.csv")
colnames(tab2)[3:17] = paste0(colnames(tab2)[3:17] %>% strsplit(.,"_") %>% sapply(.,"[[",1),
                              "_",
                              colnames(tab2)[3:17] %>% strsplit(.,"_") %>% sapply(.,"[[",2),
                              "-",
                              colnames(tab2)[3:17] %>% strsplit(.,"_") %>% sapply(.,"[[",3))

tab = merge.data.table(tab1,tab2,by=c("IDs","Symbols"))
write.csv(tab, "Analysis/counts.csv")

# run limma ----
mat = tab[,-c(1:2)] %>% as.matrix
rownames(mat) = tab$Symbols
y = DGEList(mat)
# group is everything before the dash
sample = strsplit(colnames(mat),"-") %>% sapply(.,"[[",1)
mm = model.matrix(~0+sample)
y = y[-which(apply(cpm(y),1,max) < 1),]  # keep genes above 1 cpm in at least one sample
y = calcNormFactors(y)
y = voom(y,mm,plot=T)
fit = lmFit(y,mm)

formatted_counts = y$E
write.csv(formatted_counts, "Analysis/normalized_counts.csv")

# for compass:
formatted_counts_compass = formatted_counts + abs(min(formatted_counts))  # compass needs non-negative input
fwrite(formatted_counts_compass, "Analysis/normalized_counts_astsv.tsv", sep = "\t", row.names = T)

# pca ----
pca = prcomp(t(y$E))
pca_props = ((pca$sdev^2) / (sum(pca$sdev^2)))*100
pca_toplot = data.table(PC1 = pca$x[,1], PC2 = pca$x[,2], group = sample)
(ggplot(pca_toplot, aes(x = PC1, y = PC2, color = group, shape = group)) + 
    geom_point() + 
    ggforce::geom_mark_ellipse(aes(label = group)) + 
    theme_bw(base_size = 14) +
    theme(legend.position = "none") + 
    labs(x = paste0("PC1, ",pca_props[1] %>% formatC(.,format="f",digits = 2),"% of Variance"),
         y = paste0("PC2, ",pca_props[2] %>% formatC(.,format="f",digits = 2),"% of Variance"))) %>% 
  ggsave("Analysis/pcaplot_12_postnorm.png",.,height=10,width=10,dpi=300)

# set up DEG comparisons ----
fasted = makeContrasts(sampleUFDH - sampleUFDL, levels = colnames(coef(fit)))
tab.fasted = as.data.table(topTable(eBayes(contrasts.fit(fit,fasted)),n=Inf,sort.by = "P"), keep.rownames = T)
fwrite(tab.fasted, "Analysis/UFDH-UFDL_fasted_DEGs.csv",sep="\t")

refed = makeContrasts(sampleUFDH_refed - sampleUFDL_refed, levels = colnames(coef(fit)))
tab.refed = as.data.table(topTable(eBayes(contrasts.fit(fit,refed)),n=Inf,sort.by = "P"), keep.rownames = T)
fwrite(tab.refed, "Analysis/UFDH-UFDL_refed_DEGs.csv",sep="\t")

ufdh_chow = makeContrasts(sampleUFDH - sampleCHOW, levels = colnames(coef(fit)))
tab.ufdh_chow = as.data.table(topTable(eBayes(contrasts.fit(fit,ufdh_chow)),n=Inf,sort.by = "P"), keep.rownames = T)
fwrite(tab.ufdh_chow, "Analysis/UFDH-CHOW_DEGs.csv",sep="\t")

ufdl_chow = makeContrasts(sampleUFDL - sampleCHOW, levels = colnames(coef(fit)))
tab.ufdl_chow = as.data.table(topTable(eBayes(contrasts.fit(fit,ufdl_chow)),n=Inf,sort.by = "P"), keep.rownames = T)
fwrite(tab.ufdl_chow, "Analysis/UFDL-CHOW_DEGs.csv",sep="\t")

# volcano plots ----
library(ggrepel)
options(ggrepel.max.overlaps = Inf)
# volcano plot, labels the top 20 genes each way
volplotter = function(top.table, target) {
  top.table$logAPV = -log10(top.table$adj.P.Val)
  top.table = as.data.table(top.table)
  pval_cutoff = -log10(0.05)
  logfc_cutoff = 0.5
  top.table[, rank := frank(logAPV) + frank(abs(logFC))]  # rank on significance and effect size together
  top.table$label = FALSE
  top.table[logFC > 0, label := ifelse(rank >= .SD$rank[kit::topn(.SD$rank, 20, decreasing = T)[20]], TRUE, FALSE)]
  top.table[logFC < 0, label := ifelse(rank >= .SD$rank[kit::topn(.SD$rank, 20, decreasing = T)[20]], TRUE, FALSE)]
  top.table[, group := ifelse(abs(logFC) >= logfc_cutoff & logAPV >= pval_cutoff, "Hit", "Filter")]
  top.table[rn %in% target]$group = "Target"
  top.table[rn %in% target]$label = T
  top.table$group = factor(top.table$group, levels = c("Filter","Hit","Target"))
  top.table = top.table %>% arrange(group)
  volcano = ggplot(top.table, aes(x = logFC, y = logAPV)) +
    geom_point(aes(color = group)) +
    scale_color_manual(values = c("Hit" = "royalblue","Filter" = "gray","Target" = "salmon")) +
    geom_text_repel(label = ifelse(top.table$label==TRUE,top.table$rn,''),
                    size = 3.5, force = 15, box.padding = 0.5, point.padding = 0.5, segment.size = 0.1, min.segment.length = 0.1, max.iter = 1e7) +
    geom_vline(xintercept = -logfc_cutoff) + 
    geom_vline(xintercept = logfc_cutoff) + 
    geom_hline(yintercept = pval_cutoff) +
    theme_bw() + 
    labs(x = "Log-2 Fold Change", y = "Log-10 Adjusted P-Value") + 
    theme(legend.position = "none")
  return(volcano)
}

(volplotter(tab.fasted, c()) + ggtitle("UFDH - UFDL, Fasted")) %>% 
  ggsave("Analysis/UFDH-UFDL_fasted_volplot.png",.,width=10,height=10,dpi=400)
(volplotter(tab.refed, c()) + ggtitle("UFDH - UFDL, Refed")) %>% 
  ggsave("Analysis/UFDH-UFDL_refed_volplot.png",.,width=10,height=10,dpi=400)
(volplotter(tab.ufdh_chow, c()) + ggtitle("UFDH - CHOW")) %>% 
  ggsave("Analysis/UFDH-CHOW_volplot.png",.,width=10,height=10,dpi=400)
(volplotter(tab.ufdl_chow, c()) + ggtitle("UFDL - CHOW")) %>% 
  ggsave("Analysis/UFDL-CHOW_volplot.png",.,width=10,height=10,dpi=400)

## alternative volplot with secreted proteins highlighted
spd = fread("mouse_secreted_protein_databse.csv",header=T)
# rank0 is the known-secreted set, not predictions
secreted = spd[SPDClass == "RANK0",Gene]

volplotter_secreted = function(top.table, highlight) {
  top.table$logAPV = -log10(top.table$adj.P.Val)
  top.table = as.data.table(top.table)
  pval_cutoff = -log10(0.05)
  logfc_cutoff = 0.5
  top.table[, rank := frank(logAPV) + frank(abs(logFC))]
  top.table$label = FALSE
  top.table[, group := ifelse(abs(logFC) >= logfc_cutoff & logAPV >= pval_cutoff, "Hit", "Filter")]
  top.table[rn %in% secreted]$group = "Secreted"
  top.table[group == "Secreted" & abs(logFC) >= 2 & logAPV >= 2, label := T]
  top.table$group = factor(top.table$group, levels = c("Filter","Hit","Secreted"))
  top.table = top.table %>% arrange(group)
  volcano = ggplot(top.table, aes(x = logFC, y = logAPV)) +
    geom_point(aes(color = group)) +
    geom_point(data = top.table[rn %in% highlight], shape = 17, color = "seagreen1", size = 4) +
    scale_color_manual(values = c("Hit" = "royalblue","Filter" = "gray","Secreted" = "salmon")) +
    geom_text_repel(label = ifelse(top.table$label==TRUE | top.table$rn %in% highlight,top.table$rn,''),
                    size = 3.5, min.segment.length = 0, max.iter = 1e7) +
    geom_vline(xintercept = -logfc_cutoff) + 
    geom_vline(xintercept = logfc_cutoff) + 
    geom_hline(yintercept = pval_cutoff) +
    # dotted box marks the cutoffs used for labelling
    geom_segment(data = data.table(x=c(-Inf,-2,2,Inf),xend=c(-2,-2,2,2),y=c(2,Inf,Inf,2),yend=c(2,2,2,2)),
                 aes(x=x,y=y,xend=xend,yend=yend), linetype = "dotted", lwd = 0.5) +
    theme_bw() + 
    labs(x = "Log-2 Fold Change", y = "Log-10 Adjusted P-Value") + 
    theme(legend.position = "none")
  return(volcano)
}

(volplotter_secreted(tab.fasted, c("Gdf15","Ccl2","Lcn2","Fgf21","Apoa4")) + ggtitle("UFDH - UFDL, Fasted")) %>% 
  ggsave("Analysis/UFDH-UFDL_fasted_secreted_volplot.png",.,width=10,height=10,dpi=400)
(volplotter_secreted(tab.fasted, c("Gdf15","Ccl2","Lcn2","Fgf21","Apoa4")) + ggtitle("UFDH - UFDL, Fasted")) %>% 
  ggsave("Analysis/UFDH-UFDL_fasted_secreted_volplot.svg",.,width=10,height=10,dpi=400)
(volplotter_secreted(tab.refed, c("Gdf15","Ccl2","Lcn2","Fgf21","Apoa4")) + ggtitle("UFDH - UFDL, Refed")) %>% 
  ggsave("Analysis/UFDH-UFDL_refed_secreted_volplot.png",.,width=10,height=10,dpi=400)

# run fgsea ----
library(fgsea)
library(msigdbr)
library(glue)

# gsea dot plot of the top 10 pathways each way
fgsea_plotter = function(top.table, msigdbr_list, uplabel, downlabel, trim, return_df = F) {
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)  # signed significance as the ranking metric
  names(ranks) = top.table$rn
  
  fgseaRes = fgsea(pathways = msigdbr_list, 
                   stats = ranks,
                   eps = 0.0,
                   minSize = 15,
                   maxSize = 500) %>% as.data.table
  
  if(return_df){
    return(fgseaRes)
  }
  
  these_pways = rbind(fgseaRes[order(NES)][1:10],fgseaRes[order(-NES)][1:10]) %>% 
    mutate(pathway = stringr::str_replace_all(pathway, "_", " ")) %>%
    mutate(pathway = stringr::str_sub(pathway,trim,1000)) %>%  # trim cuts the collection prefix
    mutate(pathway = stringr::str_wrap(pathway,20)) %>%
    mutate(logp = -log10(padj)) %>%
    mutate(pathway = forcats::fct_reorder(pathway, abs(logp))) %>% 
    mutate(sign = ifelse(NES > 0, uplabel, downlabel)) %>%
    mutate(sign = factor(sign, levels = c(downlabel, uplabel)))
  
  ggplot(these_pways) +
    geom_vline(xintercept = -log10(0.05), color = "red", linetype = "dashed") +
    geom_segment(aes(x = 0, xend = logp, y = pathway, yend = pathway)) +
    geom_point(aes(x = logp, y = pathway, color = abs(NES), size = size)) +
    facet_wrap(. ~ sign, scales = "free") +
    scale_size_continuous(range=c(4,8)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    theme_bw() +
    labs(x = "Log-10 Adjusted P-Value", y = "", color = "NES", size = "Pathway Size") +
    guides(color = guide_colorbar(order = 1), 
           size = guide_legend(order = 2))
}

# hallmark, then go bp, then reactome
all_gene_sets = msigdbr(species = "Mus musculus", category = "H")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab.fasted, msigdbr_list, "UFDH", "UFDL", 9) %>% ggsave("Analysis/goH_fasted.png",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.refed, msigdbr_list, "UFDH", "UFDL", 9) %>% ggsave("Analysis/goH_refed.png",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab.fasted, msigdbr_list, "UFDH", "UFDL", 5) %>% ggsave("Analysis/goBP_fasted.png",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.refed, msigdbr_list, "UFDH", "UFDL", 5) %>% ggsave("Analysis/goBP_refed.png",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab.fasted, msigdbr_list, "UFDH", "UFDL", 9) %>% ggsave("Analysis/goReactome_fasted.png",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.refed, msigdbr_list, "UFDH", "UFDL", 9) %>% ggsave("Analysis/goReactome_refed.png",.,dpi=600,width=10,height=6)

## looking for some specific metabolic pathways ----
these.pways = c("REACTOME_REGULATION_OF_LIPID_METABOLISM_BY_PPARALPHA","REACTOME_GLUCONEOGENESIS",
                "REACTOME_GLUCOSE_METABOLISM","REACTOME_ENERGY_DEPENDENT_REGULATION_OF_MTOR_BY_LKB1_AMPK",
                "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY",
                "REACTOME_ATF4_ACTIVATES_GENES_IN_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS",
                "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE")

all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)

reactome_fasted = fgsea_plotter(tab.fasted, msigdbr_list, "UFDH", "UFDL", 9, T)
# lollipop of nes for those pathways only
(reactome_fasted[pathway %in% these.pways] %>% mutate(pathway = stringr::str_replace_all(pathway, "_", " ")) %>%
    mutate(pathway = stringr::str_sub(pathway,9,1000)) %>%
    mutate(pathway = stringr::str_wrap(pathway,20)) %>%
    mutate(logp = -log10(padj)) %>%
    mutate(pathway = forcats::fct_reorder(pathway, NES)) %>% 
    mutate(sign = ifelse(NES > 0, "UFDH", "UFDL")) %>%
    mutate(sign = factor(sign, levels = c("UFDH", "UFDL"))) %>% 
    ggplot(.,aes(x=NES,y=pathway)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_segment(aes(yend=pathway,xend=0)) +
    geom_point(aes(color=sign),size=4) +
    theme_bw() +
    ggtitle("UFDH vs. UFDL, Fasted") +
    labs(x = "Normalized Enrichment Score", y = "", color = "Up in:")) %>% 
  ggsave("Analysis/fasted_select_rxns.svg",.,dpi=600,width=7,height=5)

reactome_refed = fgsea_plotter(tab.refed, msigdbr_list, "UFDH", "UFDL", 9, T)
(reactome_refed[pathway %in% these.pways] %>% mutate(pathway = stringr::str_replace_all(pathway, "_", " ")) %>%
    mutate(pathway = stringr::str_sub(pathway,9,1000)) %>%
    mutate(pathway = stringr::str_wrap(pathway,20)) %>%
    mutate(logp = -log10(padj)) %>%
    mutate(pathway = forcats::fct_reorder(pathway, NES)) %>% 
    mutate(sign = ifelse(NES > 0, "UFDH", "UFDL")) %>%
    mutate(sign = factor(sign, levels = c("UFDH", "UFDL"))) %>% 
    ggplot(.,aes(x=NES,y=pathway)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_segment(aes(yend=pathway,xend=0)) +
    geom_point(aes(color=sign),size=4) +
    theme_bw() +
    ggtitle("UFDH vs. UFDL, Refed") +
    labs(x = "Normalized Enrichment Score", y = "", color = "Up in:")) %>% 
  ggsave("Analysis/refed_select_rxns.png",.,dpi=600,width=7,height=5)

## define custom oxidative stress pathway ----
library(patchwork)
ox_stress = c("Gpx1","Gpx2","Gpx3","Gpx4","Sod1","Sod2","Sod3","Hmox1",
              "Foxo1","Foxo3","Foxo4","Foxo6","Tlr1","Tlr2","Tlr3","Tlr4",
              "Tlr13","Nfe2l2","Ppargc1a","Egr1","Gstp1","Gsr","Nqo1","Txn1",
              "Txnrd1","Prdx1","Prdx2","Prdx3","Prdx4","Prdx5","Prdx6")

custom_plotter = function(top.table, label){
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)
  names(ranks) = top.table$rn
  
  res = fgsea(pathways = list("oxstress" = ox_stress), stats = ranks, eps = 0.0)
  p_formatted = res$padj %>% round(digits=3)
  
  plotEnrichment(ox_stress, ranks) + 
    labs(title = glue("{label}.\nNES = {round(res$NES,2)}, padj = {p_formatted}"),
         x = "Gene Rank", y = "Enrichment Score")
}

p1 = custom_plotter(tab.fasted,"UFDH - UFDL, Fasted")
p2 = custom_plotter(tab.refed,"UFDH - UFDL, Refed")

(p1 + p2) & ylim(-0.5,0.3)
ggsave("Analysis/custom_oxstress_pathway.png",dpi=600,width=8,height=5)

## define custom mito stress pathway ----
mito_stress = c("Atf3","Atf4","Atf5","Ddit3","Hif1a","Sqstm1","Pck2",
                "Sqstm1","Hspa9","Lonp1","Fgf21","Gdf15","Vldlr")

# same helper, redefined for the mito set
custom_plotter = function(top.table, label){
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)
  names(ranks) = top.table$rn
  
  res = fgsea(pathways = list("mitostress" = mito_stress), stats = ranks, eps = 0.0)
  p_formatted = res$padj %>% formatC(.,format="e",digits=2)
  
  plotEnrichment(mito_stress, ranks) + 
    labs(title = glue("{label}.\nNES = {round(res$NES,2)}, padj = {p_formatted}"),
         x = "Gene Rank", y = "Enrichment Score")
}

p1 = custom_plotter(tab.fasted,"UFDH - UFDL, Fasted")
p2 = custom_plotter(tab.refed,"UFDH - UFDL, Refed")

(p1 + p2) & ylim(-1,0.1)
ggsave("Analysis/custom_mitostress_pathway.png",dpi=600,width=8,height=5)

# analyze compass ----
library(data.table)
library(dplyr)
library(ggplot2)
library(matrixStats)
library(ComplexHeatmap)
library(ggtext)
library(glue)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/hepatic_RNAseq")

dat = fread("Analysis/compass/reactions.tsv") # output from Compass
penalties = as.matrix(dat[,-1])
rownames(penalties) = dat$V1

rxn_metadata = fread("~/scratch/R_dir/compass_reaction_metadata.csv")

# penalties to consistency scores, then centred and scaled
reaction.consistencies = -log1p(penalties)
reaction.consistencies = reaction.consistencies[which(apply(reaction.consistencies, 1, max) - apply(reaction.consistencies, 1, min) > 1e-3),]  # drop near-constant reactions
reaction.consistencies = reaction.consistencies - min(reaction.consistencies)
reaction.consistencies = scale(reaction.consistencies)

# per-reaction cohen's d between two groups, plus the plots
compass_plot_generator = function(upname,downname,titletext){
  rc = t(reaction.consistencies) %>% as.data.table(keep.rownames = TRUE)
  rc$rn = strsplit(rc$rn,"-") %>% sapply(.,"[[",1)  # group is everything before the dash
  
  means_dt = rc[rn %in% c(upname,downname), lapply(.SD,mean), by = rn]
  means = means_dt[,-1] %>% as.matrix
  rownames(means) = means_dt$rn
  mean_diffs = means[upname,] - means[downname,]
  sds = (rc[rn %in% c(upname,downname), lapply(.SD, sd), .SDcols = colnames(rc)[-1]][1] %>% as.matrix)[1,]  # sd across all samples in both groups
  cohends = mean_diffs/sds
  cohends = data.table(rxn = names(cohends), cohend = cohends)
  # split on the last underscore to peel off direction
  cohends$rxnrename = strsplit(cohends$rxn,"_(?!.*_)",perl = TRUE) %>% sapply("[[",1) %>% as.data.table
  cohends$dir = strsplit(cohends$rxn,"_(?!.*_)",perl = TRUE) %>% sapply("[[",2)
  cohends$dir = ifelse(cohends$dir == "pos", "(+)","(-)")
  cohends = merge(cohends, rxn_metadata, by.x = "rxnrename", by.y = "reaction_no_direction")
  cohends[, new_name := paste0(stringr::str_trunc(rxnrename,43)," ",dir)]
  
  cohends$subsystem_og = cohends$subsystem # keep original format for later
  highlight.these.low = c("Fatty acid oxidation","ROS detoxification")
  highlight.these.high = c("Starch and sucrose metabolism","Dietary fiber binding")
  # html tags let ggtext colour the highlighted subsystems
  cohends$subsystem = paste("<span style = 'color: ",
                            ifelse(cohends$subsystem %in% highlight.these.low,"dodgerblue",
                                   ifelse(cohends$subsystem %in% highlight.these.high, "salmon","black")),
                            ";'>",
                            ifelse(cohends$subsystem %in% c(highlight.these.low,highlight.these.high), "<b>",""),
                            cohends$subsystem,
                            ifelse(cohends$subsystem %in% c(highlight.these.low,highlight.these.high), "</b>",""),
                            "</span>",sep = "")
  subsystem_rankings = cohends[, median(cohend), by = subsystem][order(V1)]
  cohends$subsystem = factor(cohends$subsystem, levels = subsystem_rankings$subsystem)
  cohends[, color := ifelse(cohend >= 0, upname,downname)]
  cohends$color = factor(cohends$color, levels = c(downname,upname))
  
  # top 10 subsystems each direction
  these.subsystems = rbind(cohends[subsystem %in% head(subsystem_rankings[V1<0]$subsystem,n=10)],
                           cohends[subsystem %in% tail(subsystem_rankings[V1>0]$subsystem,n=10)])
  these.subsystems[, facet := ifelse(subsystem %in% head(subsystem_rankings[V1<0]$subsystem,n=10),
                                     glue("Up in {downname}"),glue("Up in {upname}"))]
  these.subsystems$facet = factor(these.subsystems$facet, levels = c(glue("Up in {downname}"),
                                                                     glue("Up in {upname}")))
  
  medians = subsystem_rankings %>% 
    filter(subsystem %in% these.subsystems$subsystem) %>%
    mutate(facet = ifelse(V1 >= 0, glue("Up in {upname}"),glue("Up in {downname}"))) %>% 
    mutate(facet = factor(facet, levels = c(glue("Up in {downname}"),glue("Up in {upname}"))))
  
  (ggplot(these.subsystems, aes(x=cohend,y=subsystem)) + 
      geom_point(aes(fill=color),size=3,shape=21,color="black") + 
      geom_point(data = medians, aes(x=V1,y=subsystem), shape = 13, size = 6, stroke = 1.5) +
      scale_fill_manual(values = c("dodgerblue", "salmon")) + 
      theme_bw() + 
      theme(strip.text = ggtext::element_markdown(), axis.text.y = ggtext::element_markdown()) +
      labs(x = "Cohen's d", y= "", fill = "Enriched in:", alpha = "Adjusted P-Value\n< 0.1?") +
      facet_wrap(~facet, scales = "free") +
      guides(fill=guide_legend(override.aes = list(size = 6),byrow=TRUE),
             alpha=guide_legend(override.aes = list(size = 6, fill = "black"),byrow=TRUE))
  )
  ggsave(glue("Analysis/compass/{titletext}_top_subsystems_scatter.png"),dpi=600,width=10,height=6)
  
  # overrepresentation analysis
  merge.data.table(cohends[cohend > 1.5, .(sig_up = .N), by = subsystem_og],
                   cohends[cohend < -1.5, .(sig_dn = .N), by = subsystem_og],
                   by = "subsystem_og",all=T) %>%
    merge.data.table(.,
                     cohends[, .(total = .N), by = subsystem_og],
                     by = "subsystem_og") %>%
    mutate(sig_up = ifelse(is.na(sig_up),0,sig_up)) %>%
    mutate(sig_dn = ifelse(is.na(sig_dn),0,sig_dn)) %>%
    mutate(diffscore = (sig_up - sig_dn)/sqrt(total)) %>%  # net hits scaled by subsystem size
    mutate(subsystem_og = ifelse(subsystem_og == "Cysteine Metabolism","Cysteine metabolism",subsystem_og)) %>% # fix typo
    mutate(dir = ifelse(diffscore>0,upname,downname) %>% factor(.,levels=c(downname,upname))) %>%
    mutate(subsystem_og = stringr::str_wrap(subsystem_og,20)) %>%
    arrange(desc(diffscore)) %>%
    filter(row_number() > max(row_number()) - 10 | row_number() <= 10) %>%
    mutate(subsystem_og = forcats::fct_reorder(subsystem_og,abs(diffscore))) %>%
    ggplot(aes(x=abs(diffscore),y=subsystem_og)) +
    geom_segment(aes(xend=0,yend=subsystem_og)) +
    geom_point(size=4) +
    facet_wrap(~dir, scales = "free_y") +
    theme_bw() +
    labs(x="Subsystem Enrichment",y="")
  ggsave(glue("Analysis/compass/{titletext}_subsystem_overrepresentation.png"),dpi=600,width=6,height=8)
  
  # plot fatty acid oxidation reactions
  fao_rxns = cohends[subsystem_og == "Fatty acid oxidation"]
  fao_rxns[,.(cohend=mean(cohend)),by=reaction_name] %>%
    arrange(cohend) %>% 
    filter(row_number() > max(row_number()) - 20 | row_number() <= 20) %>%
    mutate(dir = ifelse(cohend>0,upname,downname) %>% factor(.,levels=c(downname,upname))) %>%
    mutate(reaction_name = stringr::str_wrap(reaction_name,40)) %>%
    mutate(reaction_name = forcats::fct_reorder(reaction_name,abs(cohend))) %>%
    ggplot(aes(x=abs(cohend),y=reaction_name)) +
    geom_bar(aes(fill=dir),color="black",stat="identity") +
    scale_fill_manual(values = c("dodgerblue", "salmon")) + 
    facet_wrap(~dir,scales="free_y") +
    theme_bw() +
    labs(x="Cohen's d of Reaction",y="") +
    theme(legend.position = "none")
  ggsave(glue("Analysis/compass/{titletext}_top_FAO_reactions.png"),dpi=600,width=8,height=14)
  
  fwrite(cohends, glue("Analysis/compass/compass_cohends_{upname}_vs_{downname}.txt"))
}

compass_plot_generator("UFDH","UFDL","fasted")
compass_plot_generator("UFDH_refed","UFDL_refed","refed")
compass_plot_generator("UFDH_refed","Chow_refed","refed_CHOWcompare")
compass_plot_generator("CHOW","UFDL","chow_ufdl")
compass_plot_generator("CHOW","UFDH","chow_ufdh")

## make plot showing aa shunting and gluconeogenesis ----
library(ggridges)
chowcohends = fread("Analysis/compass/compass_cohends_UFDH_refed_vs_Chow_refed.txt")

chowcohends[, .(median = median(cohend), count = .N), by = subsystem_og] %>%
  filter(count > 20 & subsystem_og != "Miscellaneous") %>% 
  arrange(median) %>% 
  mutate(normed_median = median - mean(median)) %>%  # centre the medians before ranking
  filter(abs(normed_median) > 0.2) %>%
  mutate(grp = ifelse(normed_median>0,"UFDH_Refed","Chow_Refed") %>% 
           factor(.,levels=c("UFDH_Refed","Chow_Refed"))) %>%
  mutate(subsystem_og = forcats::fct_reorder(subsystem_og,normed_median)) %>%
  ggplot(.,aes(x=normed_median,y=subsystem_og)) +
  geom_segment(aes(xend=0,yend=subsystem_og)) +
  geom_point(aes(color = grp, size = count)) +
  scale_color_manual(values = c("salmon", "dodgerblue")) + 
  theme_bw() +
  labs(x = "Normalized Median Compass Flux", y = "", color = "Enriched in:", size = "Reaction\nCount")
ggsave("Analysis/compass/ufdh_refed_vs_chow_medians.svg",dpi=600,width=7,height=6)

these.subsystems = c("Fatty acid oxidation","Fatty acid synthesis","Glycolysis/gluconeogenesis",
                     "Starch and sucrose metabolism","Glycine, serine, alanine and threonine metabolism",
                     "Glutamate metabolism","Arginine and Proline Metabolism")
order = chowcohends[subsystem_og %in% these.subsystems, mean(cohend), by = subsystem_og][order(V1)]$subsystem_og

chowcohends[subsystem_og %in% these.subsystems] %>%
  mutate(subsystem_og = factor(subsystem_og, levels = order)) %>%
  ggplot(.,aes(x=cohend,y=subsystem_og,fill=subsystem_og)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_density_ridges(scale = 2.5, alpha = 0.4) +
  scale_fill_brewer(palette = "Spectral") +
  theme_ridges() +
  labs(x = "Normalized Compass Flux", y = "") +
  theme(legend.position = "none")
ggsave("Analysis/compass/ufdh_refed_vs_chow_selected_distributions.svg",dpi=600,width=10,height=5)

# same ridges plot for CHOW vs UFDL
cohends = fread("Analysis/compass/compass_cohends_CHOW_vs_UFDL.txt")
cohends$cohend = -1 * cohends$cohend # flip order

these.subsystems = c("Fatty acid oxidation","Fatty acid synthesis","Glycolysis/gluconeogenesis",
                     "Starch and sucrose metabolism","Glycine, serine, alanine and threonine metabolism",
                     "Glutamate metabolism","Arginine and Proline Metabolism")
order = cohends[subsystem_og %in% these.subsystems, mean(cohend), by = subsystem_og][order(V1)]$subsystem_og

cohends[subsystem_og %in% these.subsystems] %>%
  mutate(subsystem_og = factor(subsystem_og, levels = order)) %>%
  ggplot(.,aes(x=cohend,y=subsystem_og,fill=subsystem_og)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_density_ridges(scale = 2.5, alpha = 0.4) +
  scale_fill_brewer(palette = "Spectral") +
  theme_ridges() +
  labs(x = "Normalized Compass Flux", y = "", title = "UFDL - CHOW") +
  theme(legend.position = "none")
ggsave("Analysis/compass/chow_vs_ufdl_selected_distributions.svg",dpi=600,width=10,height=5)

# same ridges plot for CHOW vs UFDH
cohends = fread("Analysis/compass/compass_cohends_CHOW_vs_UFDH.txt")
cohends$cohend = -1 * cohends$cohend # flip order

these.subsystems = c("Fatty acid oxidation","Fatty acid synthesis","Glycolysis/gluconeogenesis",
                     "Starch and sucrose metabolism","Glycine, serine, alanine and threonine metabolism",
                     "Glutamate metabolism","Arginine and Proline Metabolism")
order = cohends[subsystem_og %in% these.subsystems, mean(cohend), by = subsystem_og][order(V1)]$subsystem_og

cohends[subsystem_og %in% these.subsystems] %>%
  mutate(subsystem_og = factor(subsystem_og, levels = order)) %>%
  ggplot(.,aes(x=cohend,y=subsystem_og,fill=subsystem_og)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_density_ridges(scale = 2.5, alpha = 0.4) +
  scale_fill_brewer(palette = "Spectral") +
  theme_ridges() +
  labs(x = "Normalized Compass Flux", y = "", title = "UFDH - CHOW") +
  theme(legend.position = "none")
ggsave("Analysis/compass/chow_vs_ufdh_selected_distributions.svg",dpi=600,width=10,height=5)


## volcano plot highlighting starch ----
library(ggrepel)
options(ggrepel.max.overlaps = Inf)
top.table = fread("Analysis/UFDH-UFDL_fasted_DEGs.csv")
rxn_metadata = fread("~/scratch/R_dir/compass_reaction_metadata.csv")

# genes behind the starch and sucrose compass reactions
starch.rxns = rxn_metadata[subsystem == "Starch and sucrose metabolism",associated_genes] %>%
  strsplit(.,"; ") %>% unlist %>% unique
starch.rxns = starch.rxns[!is.na(starch.rxns)]

# columns 1 and 3 are the human and mouse symbols
homologs = fread("~/R/HMD_HumanPhenotype.rpt.txt")[,c(1,3)] %>%
  `colnames<-`(c("human","mouse"))
starch.rxns = homologs[human %in% starch.rxns,mouse] %>% unique

top.table$logAPV = -log10(top.table$adj.P.Val)
top.table = as.data.table(top.table)
pval_cutoff = -log10(0.05)
logfc_cutoff = 0.5
top.table[, rank := frank(logAPV) + frank(abs(logFC))]
top.table$label = FALSE
top.table[, group := ifelse(abs(logFC) >= logfc_cutoff & logAPV >= pval_cutoff, "Hit", "Filter")]
top.table[rn %in% starch.rxns]$group = "Starch Rxns"
top.table[group == "Starch Rxns" & abs(logFC) >= logfc_cutoff & logAPV >= pval_cutoff, label := T]
top.table$group = factor(top.table$group, levels = c("Filter","Hit","Starch Rxns"))
top.table = top.table %>% arrange(group)
ggplot(top.table, aes(x = logFC, y = logAPV)) +
  geom_point(aes(color = group, size = group)) +
  scale_color_manual(values = c("Hit" = "royalblue","Filter" = "gray","Starch Rxns" = "salmon")) +
  scale_size_manual(values = c("Hit" = 2,"Filter" = 0.5,"Starch Rxns" = 4)) +
  geom_label_repel(label = ifelse(top.table$label==TRUE,top.table$rn,''),
                   size = 3.5, min.segment.length = 0, max.iter = 1e7) +
  geom_vline(xintercept = -logfc_cutoff) + 
  geom_vline(xintercept = logfc_cutoff) + 
  geom_hline(yintercept = pval_cutoff) +
  theme_bw() + 
  labs(x = "Log-2 Fold Change", y = "Log-10 Adjusted P-Value") + 
  theme(legend.position = "none")
ggsave("Analysis/compass/volcano_plot_starch_highlights.svg",dpi=600,width=6,height=5)

# L-R analysis ----
library(data.table)
library(dplyr)
library(ggplot2)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/hepatic_RNAseq")

tab.refed = fread("Analysis/UFDH-UFDL_refed_DEGs.csv")
tab.fasted = fread("Analysis/UFDH-UFDL_fasted_DEGs.csv")

spd = fread("mouse_secreted_protein_databse.csv",header=T)
secreted = spd[SPDClass == "RANK0",Gene]

# b > 0 is better than even odds of being de
refed.secreted = tab.refed[rn %in% secreted & B > 0, rn]
fasted.secreted = tab.fasted[rn %in% secreted & B > 0, rn]

# cellphonedb wants human symbols
homologs = fread("~/R/HMD_HumanPhenotype.rpt.txt")[,c(1,3)] 
homologs[V3 %in% refed.secreted]$V1 %>% unique %>% as.list %>% fwrite(.,"Analysis/ligand-receptor/refed_list.txt")
homologs[V3 %in% fasted.secreted]$V1 %>% unique %>% as.list %>% fwrite(.,"Analysis/ligand-receptor/fasted_list.txt")
# uploaded to cellphonedb v5 database

## fasted ----
# map the cellphonedb hits back onto mouse symbols
cpdb_search = fread("Analysis/ligand-receptor/fasted_cpdb.csv") %>% 
  merge.data.table(.,homologs,by.x="Gene name B",by.y="V1") %>%
  rename(receptor_mouse = V3) %>% 
  merge.data.table(.,homologs,by.x="Gene name A",by.y="V1") %>%
  rename(ligand_mouse = V3) %>%
  filter(ligand_mouse %in% fasted.secreted) %>% 
  unique

cpdb_search[,.(receptor_mouse,ligand_mouse)] %>% 
  merge.data.table(.,tab.fasted,by.x="ligand_mouse",by.y="rn") %>%
  mutate(magnitude = -log10(adj.P.Val)) %>%
  mutate(direction = ifelse(logFC >= 0, "UFDH","UFDL")) %>%
  ggplot(aes(x=ligand_mouse,y=receptor_mouse)) +
  geom_point(aes(size=AveExpr,fill=magnitude,shape=direction), color = "black") +
  scale_shape_manual(values = c("UFDH" = 24, "UFDL" = 25)) +
  theme_linedraw() +
  labs(x = "Secreted Protein in Hepatocytes", y = "Cognate Ligand", fill = "Log-10\nP-Value",
       size = "Average\nExpression",shape="Up in:",title="L-R Interactions in Fasted")

ggsave("Analysis/ligand-receptor/lr_interactions_fasted.png",dpi=600,width=12,height=8)

## refed ----
cpdb_search = fread("Analysis/ligand-receptor/refed_cpdb.csv") %>% 
  merge.data.table(.,homologs,by.x="Gene name B",by.y="V1") %>%
  rename(receptor_mouse = V3) %>% 
  merge.data.table(.,homologs,by.x="Gene name A",by.y="V1") %>%
  rename(ligand_mouse = V3) %>%
  filter(ligand_mouse %in% refed.secreted) %>% 
  unique

cpdb_search[,.(receptor_mouse,ligand_mouse)] %>% 
  merge.data.table(.,tab.refed,by.x="ligand_mouse",by.y="rn") %>%
  mutate(magnitude = -log10(adj.P.Val)) %>%
  mutate(direction = ifelse(logFC >= 0, "UFDH","UFDL")) %>%
  ggplot(aes(x=ligand_mouse,y=receptor_mouse)) +
  geom_point(aes(size=AveExpr,fill=magnitude,shape=direction), color = "black") +
  scale_shape_manual(values = c("UFDH" = 24, "UFDL" = 25)) +
  theme_linedraw() +
  labs(x = "Secreted Protein in Hepatocytes", y = "Cognate Ligand", fill = "Log-10\nP-Value",
       size = "Average\nExpression",shape="Up in:",title="L-R Interactions in Refed")

ggsave("Analysis/ligand-receptor/lr_interactions_refed.png",dpi=600,width=12,height=8)

# PPARg plot ----
library(ggpubr)
library(rlang)

fread("Analysis/normalized_counts.csv") %>% 
  filter(V1 == "Pparg") %>% melt.data.table %>% 
  mutate(group = strsplit(as.character(variable), "-") %>% sapply(.,"[[",1)) %>% 
  filter(group %in% c("UFDH_refed","UFDL_refed")) %>%
  mutate(label = ifelse(group == "UFDH_refed", "KD-10%P", "KD-5%P") %>% 
           factor(., levels = c("KD-5%P","KD-10%P"))) %>% 
  ggplot(., aes(x = label, y = value, fill = label)) +
  geom_boxplot(outliers = F) +
  geom_jitter(width = 0.2) +
  geom_pwc(method = "t.test", label = "p.signif") +
  labs(x = "Group", y = "Normalized Pparg Counts") +
  scale_fill_manual(values = c("blue","red"), guide = F) +
  theme_classic(base_size = 8)
ggsave("Analysis/pparg_plot.svg", width = 3, height = 2)

# compare against macarthur 2022 DEG list ----
library(ggvenn)

our_degs = fread("Analysis/UFDH-UFDL_refed_DEGs.csv") %>% filter(adj.P.Val < 0.05)
ma_degs = fread("macarthur_volcano_titration_rnaseq.csv") %>% filter(adj_P_Val < 0.05)

ggvenn(data = list(
  "Our Data" = our_degs$rn,
  "MacArthur 2022" = ma_degs$gene
), auto_scale = T)
ggsave("macarthur_venn.svg", width = 4, height = 3)
