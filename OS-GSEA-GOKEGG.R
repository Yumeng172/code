rm(list = ls())
library(tidyverse)
library(limma)
library(ggplot2)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
dat_expr<-readRDS('input/dat_combined_expr_training_common.Rds')
dat_group<-readRDS('input/combined_group_training.Rds')

dat_group_Sepsis<-dat_group %>% filter(dat_group$group == 'Sepsis')
dat_expr_disease<-dat_expr[, dat_group_Sepsis$sample]

score <- readRDS('output/dat_res_ssgsea.Rds')
score1 <- score[, dat_group_Sepsis$sample]

dat_group_OS <- data.frame(OS = t(score1['OS', ]))
dat_group_OS$group <- ifelse(dat_group_OS$OS >= median(dat_group_OS$OS), 'High', 'Low')

dat_expr_disease <- dat_expr_disease[
  apply(dat_expr_disease, 1, function(x) sum(x > 0) > ncol(dat_expr_disease) * 0.50),
]
ref_group <- 'Low'
test_group <- 'High'

mat_design <- model.matrix(~ 0 + factor(dat_group_OS$group))
colnames(mat_design) <- levels(factor(dat_group_OS$group))
rownames(mat_design) <- dat_group_OS$sample
fit_limma <- lmFit(dat_expr_disease, mat_design)
contrast <- paste0(test_group, '-', ref_group)
mat_contrast <- makeContrasts(contrasts = contrast, levels = mat_design)
fit_limma <- contrasts.fit(fit_limma, mat_contrast)
fit_limma <- eBayes(fit_limma)
dat_res_diff <- topTable(
  fit_limma,
  coef = contrast,
  n = Inf
) %>% 
  na.omit()

logFC_genes <- dat_res_diff$logFC
names(logFC_genes) <- rownames(dat_res_diff)
logFC_genes <- sort(logFC_genes, decreasing = T)

geneset_c5 <- read.gmt('input/c5.all.v2025.1.Hs.symbols.gmt')
res_gsea <- GSEA(
  logFC_genes,
  TERM2GENE = geneset_c5,
  seed = 2025,
  pAdjustMethod = 'BH',
  pvalueCutoff = 0.05
)

res_gsea@result$Description <- res_gsea@result$Description %>% 
  gsub('_', ' ', .)
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea <- dat_res_gsea[, c('Description', 'setSize', 'enrichmentScore', 'NES', 'pvalue', 'p.adjust', 'qvalue')]

gs_show_list <- c(
  'GOBP_REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS',
  'GOBP_REGULATION_OF_INFLAMMATORY_RESPONSE',
  'GOBP_RESPONSE_TO_MOLECULE_OF_BACTERIAL_ORIGIN',
  'GOBP_RESPONSE_TO_OXIDATIVE_STRESS')
# gs_show <- 'GOBP REACTIVE OXYGEN SPECIES METABOLIC PROCESS'

p_gsea <- gseaplot2(
  res_gsea,
  geneSetID = gs_show_list,
  color = c('#4DBBD5', '#E64B35', '#00A087', '#3C5488'
  ),
  title = 'OS_GSEA_GO'
)
ggsave(file = paste0('output/Fig-GSEA_plot_GO_OS.pdf'), p_gsea, width = 10, height = 6.5)


geneset_c2 <- read.gmt('input/c2.all.v2025.1.Hs.symbols.gmt')
res_gsea <- GSEA(
  logFC_genes,
  TERM2GENE = geneset_c2,
  seed = 2025,
  pAdjustMethod = 'BH',
  pvalueCutoff = 0.05
)
res_gsea@result$Description <- res_gsea@result$Description %>% 
  gsub('_', ' ', .)
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea <- dat_res_gsea[, c('Description', 'setSize', 'enrichmentScore', 'NES', 'pvalue', 'p.adjust', 'qvalue')]
gs_show_list <- c(
  'KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY', 
  'KEGG_MAPK_SIGNALING_PATHWAY',
  'WP_IL17_SIGNALING',
  'KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY')

p_gsea <- gseaplot2(
  res_gsea,
  geneSetID = gs_show_list,
  color = c('#E64B35', '#4DBBD5'
  ),
  title = 'OS_GSEA_KEGG'
)
ggsave(file = paste0('output/Fig-GSEA_plot_KEGG_OS_2.pdf'), p_gsea, width = 10, height = 6.5)
