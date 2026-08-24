# liver rnaseq, b6j vs b6n on 5% and 10% protein kd
# salmon quants -> limma-voom -> degs, gsea, compass

library(data.table)
library(dplyr)
library(ggplot2)
library(tximport)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(limma)
library(edgeR)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/B6J_B6N_RNAseq/")

# prep txdb ----
txdb = TxDb.Mmusculus.UCSC.mm10.knownGene
# transcript to entrez map, unmapped transcripts dropped
tx2gene = select(txdb, keys(txdb,keytype="TXNAME"), "GENEID","TXNAME") %>% tidyr::drop_na(.,GENEID)

# import ----
homedir = "/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/B6J_B6N_RNAseq/salmon_outputs"
files = file.path(homedir,list.files(homedir),"quant.sf")
# length-scaled tpm so the counts work in limma
tab = tximport(files,type="salmon",tx2gene=tx2gene,countsFromAbundance = "lengthScaledTPM")

# run limma ----
mat = tab$counts
colnames(mat) = list.files(homedir) %>% strsplit(.,"_q") %>% sapply(.,"[[",1)
y = DGEList(mat)
# strain and diet are both encoded in the sample name
background = colnames(mat) %>% substr(.,1,2)
treatment = colnames(mat) %>% substr(.,4,7)
sample = paste0(background,"_",treatment)
mm = model.matrix(~0+sample)
y = y[-which(apply(cpm(y),1,max) < 1),]  # keep genes above 1 cpm in at least one sample
y = calcNormFactors(y)
y = voom(y,mm,plot=T)
fit = lmFit(y,mm)

formatted_counts = y$E
symbols = mapIds(org.Mm.eg.db,rownames(formatted_counts),column="SYMBOL",keytype="ENTREZID",multivals="first")
rownames(formatted_counts) = symbols
write.csv(formatted_counts, "normalized_counts.csv")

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
  ggsave("Analysis/pcaplot_12_postnorm.svg",.,height=10,width=10,dpi=300)

# set up DEG comparisons ----
# both directions of the strain contrast, saved separately
contr.jn = makeContrasts(sampleBJ_UFDL - sampleBN_UFDL, levels = colnames(coef(fit)))
tab.jn = as.data.table(topTable(eBayes(contrasts.fit(fit,contr.jn)),n=Inf,sort.by = "P"), keep.rownames = T)
tab.jn$genename = mapIds(org.Mm.eg.db,tab.jn$rn,column="SYMBOL",keytype="ENTREZID",multivals="first")
fwrite(tab.jn, "Analysis/bj_ufdl-bn_ufdl.csv",sep="\t")

contr.nj = makeContrasts(sampleBN_UFDL - sampleBJ_UFDL, levels = colnames(coef(fit)))
tab.nj = as.data.table(topTable(eBayes(contrasts.fit(fit,contr.nj)),n=Inf,sort.by = "P"), keep.rownames = T)
tab.nj$genename = mapIds(org.Mm.eg.db,tab.nj$rn,column="SYMBOL",keytype="ENTREZID",multivals="first")
fwrite(tab.nj, "Analysis/bn_ufdl-bj_ufdl.csv",sep="\t")

contr.hl = makeContrasts(sampleBN_UFDH - sampleBN_UFDL, levels = colnames(coef(fit)))
tab.hl = as.data.table(topTable(eBayes(contrasts.fit(fit,contr.hl)),n=Inf,sort.by = "P"), keep.rownames = T)
tab.hl$genename = mapIds(org.Mm.eg.db,tab.hl$rn,column="SYMBOL",keytype="ENTREZID",multivals="first")
fwrite(tab.hl, "Analysis/bn_ufdh-bn_ufdl.csv",sep="\t")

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
  top.table[genename %in% target]$group = "Target"
  top.table[genename %in% target]$label = T
  top.table$group = factor(top.table$group, levels = c("Filter","Hit","Target"))
  top.table = top.table %>% arrange(group)
  volcano = ggplot(top.table, aes(x = logFC, y = logAPV)) +
    geom_point(aes(color = group)) +
    scale_color_manual(values = c("Hit" = "royalblue","Filter" = "gray","Target" = "salmon")) +
    geom_text_repel(label = ifelse(top.table$label==TRUE,top.table$genename,''),
                    size = 3.5, force = 15, box.padding = 0.5, point.padding = 0.5, segment.size = 0.1, min.segment.length = 0.1, max.iter = 1e7) +
    geom_vline(xintercept = -logfc_cutoff) + 
    geom_vline(xintercept = logfc_cutoff) + 
    geom_hline(yintercept = pval_cutoff) +
    theme_bw() + 
    labs(x = "Log-2 Fold Change", y = "Log-10 Adjusted P-Value") + 
    theme(legend.position = "none")
  return(volcano)
}

(volplotter(tab.nj, c()) + ggtitle("B6N - B6J, KD-5% protein")) %>% 
  ggsave("Analysis/b6n_b6j_volplot.svg",.,width=6,height=6,dpi=400)
(volplotter(tab.hl, c()) + ggtitle("B6N, KD-10% protein - KD-5% protein")) %>% 
  ggsave("Analysis/b6n_UFDH-UFDL_volplot.svg",.,width=6,height=6,dpi=400)

## alternative volplot with secreted proteins highlighted
spd = fread("~/scratch/for_others/for_Zhaoyue/hepatic_RNAseq/mouse_secreted_protein_databse.csv",header=T)
secreted = spd[SPDClass == "RANK0",Gene]

volplotter_secreted = function(top.table, highlight) {
  top.table$logAPV = -log10(top.table$adj.P.Val)
  top.table = as.data.table(top.table)
  pval_cutoff = -log10(0.05)
  logfc_cutoff = 0.5
  top.table[, rank := frank(logAPV) + frank(abs(logFC))]
  top.table$label = FALSE
  top.table[, group := ifelse(abs(logFC) >= logfc_cutoff & logAPV >= pval_cutoff, "Hit", "Filter")]
  top.table[genename %in% secreted]$group = "Secreted"
  top.table[group == "Secreted" & abs(logFC) >= 2 & logAPV >= 2, label := T]
  top.table$group = factor(top.table$group, levels = c("Filter","Hit","Secreted"))
  top.table = top.table %>% arrange(group)
  volcano = ggplot(top.table, aes(x = logFC, y = logAPV)) +
    geom_point(aes(color = group)) +
    geom_point(data = top.table[rn %in% highlight], shape = 17, color = "seagreen1", size = 4) +
    scale_color_manual(values = c("Hit" = "royalblue","Filter" = "gray","Secreted" = "salmon")) +
    geom_text_repel(label = ifelse(top.table$label==TRUE | top.table$genename %in% highlight,top.table$genename,''),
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

(volplotter_secreted(tab.nj, c("Gdf15","Ccl2","Lcn2","Fgf21","Apoa4")) + ggtitle("B6N - B6J, KD-5% protein")) %>% 
  ggsave("Analysis/b6n_b6j_secreted_volplot.svg",.,width=6,height=6,dpi=400)
(volplotter_secreted(tab.hl, c("Gdf15","Ccl2","Lcn2","Fgf21","Apoa4")) + ggtitle("B6N, KD-10% protein - KD-5% protein")) %>% 
  ggsave("Analysis/b6n_UFDH-UFDL_secreted_volplot.svg",.,width=6,height=6,dpi=400)

# run fgsea ----
library(fgsea)
library(msigdbr)
library(glue)

# gsea dot plot of the top 10 pathways each way
fgsea_plotter = function(top.table, msigdbr_list, uplabel, downlabel, trim, return_df = F) {
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)  # signed significance as the ranking metric
  names(ranks) = top.table$genename
  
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
fgsea_plotter(tab.nj, msigdbr_list, "B6N KD-5% protein", "B6J KD-5% protein", 9) %>% ggsave("Analysis/goH_nj.svg",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.hl, msigdbr_list, "B6N KD-10% protein", "B6N KD-5% protein", 9) %>% ggsave("Analysis/goH_hl.svg",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab.nj, msigdbr_list, "B6N KD-5% protein", "B6J KD-5% protein", 5) %>% ggsave("Analysis/goBP_nj.svg",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.hl, msigdbr_list, "B6N KD-10% protein", "B6N KD-5% protein", 5) %>% ggsave("Analysis/goBP_hl.svg",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab.nj, msigdbr_list, "B6N KD-5% protein", "B6J KD-5% protein", 9) %>% ggsave("Analysis/goReactome_nj.svg",.,dpi=600,width=10,height=6)
fgsea_plotter(tab.hl, msigdbr_list, "B6N KD-10% protein", "B6N KD-5% protein", 9) %>% ggsave("Analysis/goReactome_hl.svg",.,dpi=600,width=10,height=6)

## looking for some specific metabolic pathways ----
these.pways = c("REACTOME_REGULATION_OF_LIPID_METABOLISM_BY_PPARALPHA","REACTOME_GLUCONEOGENESIS",
                "REACTOME_GLUCOSE_METABOLISM","REACTOME_ENERGY_DEPENDENT_REGULATION_OF_MTOR_BY_LKB1_AMPK",
                "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY",
                "REACTOME_ATF4_ACTIVATES_GENES_IN_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS",
                "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE")

all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)

reactome_jn = fgsea_plotter(tab.nj, msigdbr_list, "B6N UFDL", "B6J UFDL", 9, T)
# lollipop of nes for those pathways only
(reactome_jn[pathway %in% these.pways] %>% mutate(pathway = stringr::str_replace_all(pathway, "_", " ")) %>%
    mutate(pathway = stringr::str_sub(pathway,9,1000)) %>%
    mutate(pathway = stringr::str_wrap(pathway,20)) %>%
    mutate(logp = -log10(padj)) %>%
    mutate(pathway = forcats::fct_reorder(pathway, NES)) %>% 
    mutate(sign = ifelse(NES > 0, "B6N UFDL", "B6J UFDL")) %>%
    mutate(sign = factor(sign, levels = c("B6N UFDL", "B6J UFDL"))) %>% 
    ggplot(.,aes(x=NES,y=pathway)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_segment(aes(yend=pathway,xend=0)) +
    geom_point(aes(color=sign),size=4) +
    theme_bw() +
    ggtitle("B6N - B6J, KD-5% protein") +
    labs(x = "Normalized Enrichment Score", y = "", color = "Up in:")) %>% 
  ggsave("Analysis/nj_select_rxns.svg",.,dpi=600,width=7,height=5)

reactome_hl = fgsea_plotter(tab.hl, msigdbr_list, "B6N UFDH", "B6N UFDL", 9, T)
(reactome_hl[pathway %in% these.pways] %>% mutate(pathway = stringr::str_replace_all(pathway, "_", " ")) %>%
    mutate(pathway = stringr::str_sub(pathway,9,1000)) %>%
    mutate(pathway = stringr::str_wrap(pathway,20)) %>%
    mutate(logp = -log10(padj)) %>%
    mutate(pathway = forcats::fct_reorder(pathway, NES)) %>% 
    mutate(sign = ifelse(NES > 0, "B6N UFDH", "B6N UFDL")) %>%
    mutate(sign = factor(sign, levels = c("B6N UFDH", "B6N UFDL"))) %>% 
    ggplot(.,aes(x=NES,y=pathway)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_segment(aes(yend=pathway,xend=0)) +
    geom_point(aes(color=sign),size=4) +
    theme_bw() +
    ggtitle("B6N KD-10% protein vs. KD-5% protein") +
    labs(x = "Normalized Enrichment Score", y = "", color = "Up in:")) %>% 
  ggsave("Analysis/hl_select_rxns.svg",.,dpi=600,width=7,height=5)

## define custom oxidative stress pathway ----
library(patchwork)
ox_stress = c("Gpx1","Gpx2","Gpx3","Gpx4","Sod1","Sod2","Sod3","Hmox1",
              "Foxo1","Foxo3","Foxo4","Foxo6","Tlr1","Tlr2","Tlr3","Tlr4",
              "Tlr13","Nfe2l2","Ppargc1a","Egr1","Gstp1","Gsr","Nqo1","Txn1",
              "Txnrd1","Prdx1","Prdx2","Prdx3","Prdx4","Prdx5","Prdx6")

custom_plotter = function(top.table, label){
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)
  names(ranks) = top.table$genename
  
  res = fgsea(pathways = list("oxstress" = ox_stress), stats = ranks, eps = 0.0)
  p_formatted = res$padj %>% round(digits=3)
  
  plotEnrichment(ox_stress, ranks) + 
    labs(title = glue("{label}.\nNES = {round(res$NES,2)}, padj = {p_formatted}"),
         x = "Gene Rank", y = "Enrichment Score")
}

p1 = custom_plotter(tab.nj,"B6N - B6J, KD-5% protein")
p2 = custom_plotter(tab.hl,"B6N KD-10% protein - KD-5% protein")

(p1 + p2) & ylim(-0.6,0.25)
ggsave("Analysis/custom_oxstress_pathway.svg",dpi=600,width=8,height=5)

## define custom mito stress pathway ----
mito_stress = c("Atf3","Atf4","Atf5","Ddit3","Hif1a","Sqstm1","Pck2",
                "Sqstm1","Hspa9","Lonp1","Fgf21","Gdf15","Vldlr")

# same helper, redefined for the mito set
custom_plotter = function(top.table, label){
  ranks = -log10(top.table$adj.P.Val) * sign(top.table$logFC)
  names(ranks) = top.table$genename
  
  res = fgsea(pathways = list("mitostress" = mito_stress), stats = ranks, eps = 0.0)
  p_formatted = res$padj %>% formatC(.,format="e",digits=2)
  
  plotEnrichment(mito_stress, ranks) + 
    labs(title = glue("{label}.\nNES = {round(res$NES,2)}, padj = {p_formatted}"),
         x = "Gene Rank", y = "Enrichment Score")
}

p1 = custom_plotter(tab.nj,"B6N - B6J, KD-5% protein")
p2 = custom_plotter(tab.hl,"B6N KD-10% protein - KD-5% protein")

(p1 + p2) & ylim(-0.8,0.1)
ggsave("Analysis/custom_mitostress_pathway.svg",dpi=600,width=8,height=5)

# analyze compass ----
library(data.table)
library(dplyr)
library(ggplot2)
library(matrixStats)
library(ComplexHeatmap)
library(ggtext)
library(glue)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/B6J_B6N_RNAseq")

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
  rc$rn = substr(rc$rn,1,7)  # group is the first seven characters
  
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
  ggsave(glue("Analysis/compass/{titletext}_top_subsystems_scatter.svg"),dpi=600,width=10,height=6)
  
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
  ggsave(glue("Analysis/compass/{titletext}_subsystem_overrepresentation.svg"),dpi=600,width=6,height=8)
  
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
  ggsave(glue("Analysis/compass/{titletext}_top_FAO_reactions.svg"),dpi=600,width=8,height=14)
  
  fwrite(cohends, glue("Analysis/compass/compass_cohends_{upname}_vs_{downname}.txt"))
}

compass_plot_generator("BN-UFDL","BJ-UFDL","nj")
compass_plot_generator("BN-UFDH","BN-UFDL","hl")

## ridgeline plot ----
cohends = fread("Analysis/compass/compass_cohends_BN-UFDH_vs_BN-UFDL.txt")

these.subsystems = c("Fatty acid oxidation","Fatty acid synthesis","Glycolysis/gluconeogenesis",
                     "Starch and sucrose metabolism","Glycine, serine, alanine and threonine metabolism",
                     "Glutamate metabolism","Arginine and Proline Metabolism")
order = cohends[subsystem_og %in% these.subsystems, mean(cohend), 
                by = subsystem_og][order(V1)]$subsystem_og

cohends[subsystem_og %in% these.subsystems & confidence != 0] %>%  # zero-confidence reactions dropped here
  mutate(subsystem_og = factor(subsystem_og, levels = order)) %>%
  ggplot(.,aes(x=cohend,y=subsystem_og,fill=subsystem_og)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_density_ridges(scale = 2.5, alpha = 0.4) +
  scale_fill_brewer(palette = "Spectral") +
  scale_y_discrete(expand = expand_scale(add = c(0.2, 2))) +
  theme_ridges() +
  labs(x = "Normalized Compass Flux", y = "", title = "BN UFDH - BN UFDL") +
  theme(legend.position = "none")

ggsave(glue("Analysis/compass/BN_UFDH-UFDL_ridgeline_plot.png"),
       dpi=600,width=8,height=4, bg = "white")

# pparg plots ----
fread("normalized_counts.csv") %>% 
  filter(V1 == "Pparg") %>% melt.data.table %>% 
  mutate(group = substr(as.character(variable), 1, 7)) %>% 
  filter(group %in% c("BJ-UFDL","BN-UFDL")) %>% 
  group_by(group) %>% filter(!rstatix::is_outlier(value)) %>%  # outliers dropped within each group
  ggplot(., aes(x = group, y = value, fill = group)) +
  geom_boxplot(outliers = F) +
  geom_jitter(width = 0.2) +
  geom_pwc(method = "t.test", label = "p.format") +
  labs(x = "Group", y = "Normalized Pparg Counts") +
  scale_fill_manual(values = c("blue","red"), guide = F) +
  theme_classic(base_size = 8)
ggsave("Analysis/pparg_plot.svg", width = 3, height = 2)

# do by GSEA
all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:KEGG")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
pway = msigdbr_list$BIOCARTA_PPARG_PATHWAY

ranks = -log10(tab.nj$adj.P.Val) * sign(tab.nj$logFC)
names(ranks) = tab.nj$genename

fgsea(list("pparg" = pway), ranks)
# subtitle stats are pasted in from the fgsea call above
plotEnrichment(pway, ranks) +
  labs(x = "Rank", y = "Enrichment Score", 
       title = "Biocarta PPARg Pathway",
       subtitle = "padj = 0.867, NES = 0.68")
ggsave("Analysis/pparg_pathway_plot.svg", width = 3, height = 2)

# plot as a heatmap
library(ComplexHeatmap)
library(seriation)
library(circlize)

# pathway genes plus a hand-picked adipogenesis set
genes = union(pway, c("Cebpa","Lpl","Fabp4","Cd36","Adipoq","Ncor1","Ncor2","Nrip1",
                      "Hdac3","Sirt1","Ncoa2","Ncoa3","Ppargc1b",
                      "Rxrb","Rxrg","Ppara","Ppard","Nr1h3",
                      "Plin1","Cidec","Slc2a4","Scd1","Fasn","Angptl4",
                      "Pdk4","Acox1","Cpt1a","Aqp7","Retn","Cebpb","Cebpd",
                      "Srebf1","Klf15","Ebf1","Zfp423")) %>% unique

mat.scaled = fread("normalized_counts.csv") %>% 
  filter(V1 %in% genes) %>% 
  as.matrix(., rownames = 1) %>%
  t %>% scale %>% t  # z-score each gene across samples

# seriation
d = dist(mat.scaled)           
hc = hclust(d, method = "ward.D2")
hc_olo = reorder(hc, d, method = "OLO")  

# annotation
grp = factor(substr(colnames(mat.scaled),1,7))
ha = HeatmapAnnotation(
  Group = grp,
  col = list(Group = c("BJ-UFDL" = "#4E79A7",
                       "BN-UFDH" = "#E15759",
                       "BN-UFDL" = "#59A14F")),
  annotation_name_side = "left")

col_fun = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))

svglite::svglite("Analysis/pparg_heatmap.svg", height = 6, width = 8)
Heatmap(mat.scaled, name = "Z-Scored\nPparg\nCounts", col = col_fun,
        cluster_rows = hc_olo, row_dend_reorder = FALSE, 
        row_split = 2, row_title = NULL,        
        cluster_columns = TRUE, column_split = grp,           
        top_annotation = ha, border = TRUE,
        row_names_gp = gpar(fontsize = 10, fontface = "italic"),
        column_names_gp = gpar(fontsize = 8), column_names_rot = 45)
dev.off()
