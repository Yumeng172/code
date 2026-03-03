rm(list = ls())
library(tidyverse)
library(ggcorrplot)
library(psych)
library(circlize)

dat_expr <- readRDS('input/combined_expr_disease_training.Rds')
gene_show1 <- read.csv('input/hub_genes.csv', row.names = 1, check.names = F)
gene_show1 <- gene_show1$X

dat_expr_show1 <- dat_expr[gene_show1, ] %>% 
  t() %>% 
  as.data.frame()

res_cor_show1 <- psych::corr.test(
  as.matrix(dat_expr_show1),
  method = 'spearman',
  adjust = 'BH'
)
mat_cor_show1 <- res_cor_show1$r
mat_p_show1 <- res_cor_show1$p

mat_cor_show1 <- mat_cor_show1[, rev(colnames(mat_cor_show1))]

pdf(file = 'output/correlation_chord.pdf', width = 8, height = 8)
circos.par(start.degree = 90)
chordDiagram(
  mat_cor_show1,
  grid.col = c(
    '#00A087',
    '#3C5488',
    '#F39B7F',
    '#8491B4',
    '#91D1C2',
    '#DC0000'
  ),
  symmetric = T,
  col = colorRamp2(
    c(-1, 0, 1),
    c('#4DBBD5', 'white', '#E64B35')
  )
)
circos.clear()
dev.off()