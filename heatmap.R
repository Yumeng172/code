rm(list = ls())
library(tidyverse)
library(pheatmap)
dat_expr <- read.csv('input/dat_combined_expr_training_common.csv', row.names = 1, check.names = F)
dat_group <- readRDS('input/combined_group_training.Rds')
ref_group <- 'Control'
test_group <- 'Sepsis'
dat_res_diff <- readRDS('output/diff_res_limma.Rds')


gene_show <- dat_res_diff %>% 
  dplyr::filter(change != 'Not') %>% 
  dplyr::arrange(desc(logFC)) %>% 
  .[c(1:50, (nrow(.)-49):nrow(.)), ] %>% 
  rownames() %>% 
  unique()
dat_expr_show <- dat_expr[gene_show, ]


dat_anno <- data.frame(
  Group = dat_group$group,
  row.names = dat_group$sample
)

list_anno_color <- c('#4DBBD5', '#E64B35')
names(list_anno_color) <- c(ref_group, test_group)
list_anno_color <- list(Group = list_anno_color)


pdf(file = 'output/Fig1D.pdf', width = 7, height = 6)
pheatmap(
  dat_expr_show,
  scale = 'row',
  annotation_col = dat_anno,
  annotation_colors = list_anno_color,
  color = colorRampPalette(c('#006eb3', 'white', '#e4221d'))(50),
  breaks = c(seq(-3, 3, length = 50)),
  cluster_cols = F,
  cluster_rows = F,
  labels_col = '',
  border_color = NA
)
dev.off()
