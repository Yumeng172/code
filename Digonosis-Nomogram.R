rm(list = ls())
library(tidyverse)
library(rms)
library(pROC)
dat_expr <- read.csv('input/dat_combined_expr_training_common.csv', row.names = 1, check.names = F)
dat_group <- read.csv('input/combined_group_training.csv', check.names = F)
gene_show <- readRDS('input/hub_genes.Rds')
gene_show <- gene_show$X
ref_group <- 'Control'
test_group <- 'Sepsis'

dat_expr_show <- dat_expr[gene_show, ] %>% 
  t() %>% 
  as.data.frame()

dat_expr_show$group <- dat_group$group %>% 
  factor(
    levels = c(ref_group, test_group)
  )

ddist <- datadist(dat_expr_show)
options(datadist = 'ddist')

res_fit_lrm <- lrm(
  group ~ .,
  data = dat_expr_show,
  x = T,
  y = T
)

p_nom <- nomogram(
  res_fit_lrm,
  fun = plogis,
  fun.at = c(0.01, 0.1, 0.5, 0.9, 0.99),
  lp = T,
  funlabel = 'Risk'
)
pdf(file = 'output/Figdiagonosis-module.pdf', width = 8, height = 6)
plot(p_nom, col.grid = c('grey50', 'grey90'))
dev.off()

dat_expr_linear <- data.frame(
  group = dat_group$group,
  linear_predictor = res_fit_lrm$linear.predictors
) %>% 
  as.data.frame()

dat_expr_linear$group <- factor(
  dat_expr_linear$group,
  levels = c(ref_group, test_group)
)

res_roc_s_gene <- roc(
  group ~ linear_predictor,
  data = dat_expr_linear,
  auc = T,
  ci = T
)

p_roc_linear <- ggroc(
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
      'Nomogram: AUC = ',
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
    x = '1 - Specificity (FPR)',
    y = 'Sensitivity (TPR)'
  )
ggsave(file = 'output/Figdia-ROC.pdf', p_roc_linear, height = 6, width = 6)
