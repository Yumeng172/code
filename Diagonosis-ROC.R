rm(list = ls())
library(tidyverse)
library(pROC)
library(ggplot2)
dat_expr <- readRDS('input/dat_combined_expr_training_common.Rds')
dat_group <- readRDS('input/combined_group_training.Rds')
gene_show <- readRDS('input/hub_genes.Rds')
ref_group <- 'Control'
test_group <- 'Sepsis'
s_gene <- 'GADD45A'

dat_expr_s_gene <- cbind(
  group = dat_group$group,
  t(dat_expr[s_gene, ])
) %>% 
  as.data.frame()
dat_expr_s_gene[, 2] <- as.numeric(dat_expr_s_gene[, 2])

dat_expr_s_gene$group <- factor(
  dat_expr_s_gene$group,
  levels = c(ref_group, test_group)
)

res_roc_s_gene <- roc(
  as.formula(
    paste0('group ~ ', s_gene)
  ),
  data = dat_expr_s_gene,
  auc = T,
  ci = T
)
p_roc_s_gene <- ggroc(
  res_roc_s_gene,
  legacy.axes = T,
  col = '#4DBBD5'
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  annotate(
    'text',
    label = paste0(
      s_gene,
      ': AUC = ',
      round(res_roc_s_gene$auc, 3),
      ' (',
      round(res_roc_s_gene$ci[1], 3),
      '-',
      round(res_roc_s_gene$ci[3], 3),
      ')'
    ),
    x = 0.4,
    y = 0.1
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    subtitle = s_gene,
    x = '1 - Specificity (FPR)',
    y = 'Sensitivity (TPR)'
  )
ggsave(file = 'output/Fig_valia_HP.pdf', p_roc_s_gene, height = 6, width = 6)
