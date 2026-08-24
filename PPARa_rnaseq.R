# liver rnaseq, pparalpha ko vs wt
# salmon quants -> limma-voom -> degs, gsea

library(data.table)
library(dplyr)
library(ggplot2)
library(tximport)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(limma)
library(edgeR)

setwd("/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/PPARa_liver_RNAseq/")

# prep txdb ----
txdb = TxDb.Mmusculus.UCSC.mm10.knownGene
# transcript to entrez map, unmapped transcripts dropped
tx2gene = select(txdb, keys(txdb,keytype="TXNAME"), "GENEID","TXNAME") %>% tidyr::drop_na(.,GENEID)

# import ----
homedir = "/lustre/fs4/tavz_lab/scratch/amillet/for_others/for_Zhaoyue/PPARa_liver_RNAseq/salmon_outputs"
files = file.path(homedir,list.files(homedir),"quant.sf")
# length-scaled tpm so the counts work in limma
tab = tximport(files,type="salmon",tx2gene=tx2gene,countsFromAbundance = "lengthScaledTPM")

# run limma ----
mat = tab$counts
colnames(mat) = list.files(homedir) %>% strsplit(.,"_q") %>% sapply(.,"[[",1)
y = DGEList(mat)
# genotype is the first two characters of the sample name
sample = colnames(mat) %>% substr(.,1,2)
mm = model.matrix(~0+sample)
y = y[-which(apply(cpm(y),1,max) < 1),]  # keep genes above 1 cpm in at least one sample
y = calcNormFactors(y)
y = voom(y,mm,plot=T)
fit = lmFit(y,mm)

formatted_counts = y$E
symbols = mapIds(org.Mm.eg.db,rownames(formatted_counts),column="SYMBOL",keytype="ENTREZID",multivals="first")
rownames(formatted_counts) = symbols
write.csv(formatted_counts, "normalized_counts.csv")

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
contr = makeContrasts(sampleKO - sampleWT, levels = colnames(coef(fit)))
tab = as.data.table(topTable(eBayes(contrasts.fit(fit,contr)),n=Inf,sort.by = "P"), keep.rownames = T)
tab$genename = mapIds(org.Mm.eg.db,tab$rn,column="SYMBOL",keytype="ENTREZID",multivals="first")

# add secreted annotations
spd = fread("~/scratch/for_others/for_Zhaoyue/hepatic_RNAseq/mouse_secreted_protein_databse.csv",header=T)
# rank0 is the known-secreted set, not predictions
secreted = spd[SPDClass == "RANK0",Gene]
tab[, secreted := (genename %in% secreted)]

fwrite(tab, "Analysis/KO-WT_degs.csv",sep="\t")

# quick check for freq. of secreted
tab[B>0, .N, by = .(secreted, sign(logFC))] %>% 
  dcast(sign ~ secreted, value.var = "N") %>%
  as.matrix(., rownames = "sign") %>%
  fisher.test(.)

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

(volplotter(tab, c()) + ggtitle("KO - WT")) %>% 
  ggsave("Analysis/KO-WT_volplot.svg",.,width=6,height=6,dpi=400)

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
                   minSize = 3, # set lower to include small urea pathways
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
fgsea_plotter(tab, msigdbr_list, "KO", "WT", 9) %>% ggsave("Analysis/goH_KO-WT.svg",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab, msigdbr_list, "KO", "WT", 5) %>% ggsave("Analysis/goBP_KO-WT.svg",.,dpi=600,width=10,height=6)

all_gene_sets = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
fgsea_plotter(tab, msigdbr_list, "KO", "WT", 9) %>% ggsave("Analysis/goReactome_KO-WT.svg",.,dpi=600,width=10,height=6)

## look for ammonia/urea cycle pathways ----
all_gene_sets = msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
msigdbr_list = split(x = all_gene_sets$gene_symbol, f = all_gene_sets$gs_name)
res = fgsea_plotter(tab, msigdbr_list, "KO", "WT", 5, return_df = T)

res[pathway %in% grep("urea", res$pathway, ignore.case = T, value = T)] %>%
  fwrite(.,"Analysis/gsea/urea.csv", sep = ",")
res[pathway %in% grep("ammo", res$pathway, ignore.case = T, value = T)] %>%
  fwrite(.,"Analysis/gsea/ammonia.csv", sep = ",")
res[pathway %in% intersect(grep("fatty_acid", res$pathway, ignore.case = T, value = T),
                           grep("oxidation", res$pathway, ignore.case = T, value = T))] %>%
  fwrite(.,"Analysis/gsea/FAO.csv", sep = ",")
res[pathway %in% grep("amino", res$pathway, ignore.case = T, value = T)] %>%
  fwrite(.,"Analysis/gsea/amino.csv", sep = ",")
res[pathway %in% grep("energy", res$pathway, ignore.case = T, value = T)] %>%
  fwrite(.,"Analysis/gsea/energy.csv", sep = ",")
