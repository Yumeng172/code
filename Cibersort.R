rm(list = ls())
library(tidyverse)
library(CIBERSORT)
library(ggplot2)
library(ggpubr)
library(ggcorrplot)
library(psych)
dat_expr <- read.csv('input/dat_combined_expr_training_common.csv', row.names = 1, check.names = F)
dat_group <- read.csv('input/combined_group_training.csv', check.names = F)
gene_show <- readRDS('input/hub_genes.Rds')
ref_group <- 'Control'
test_group <- 'Sepsis'

set.seed(2025)
dat_res_ciber <- cibersort(
  LM22,
  as.matrix(dat_expr),
  perm = 100,
  QN = T
) %>% 
  as.data.frame()

dat_res_ciber <- dat_res_ciber[, 1:22]

dat_res_ciber <- dat_res_ciber[, colSums(dat_res_ciber) > 0]

dat_stack_ciber <- dat_res_ciber
dat_stack_ciber$sample <- rownames(dat_stack_ciber)
dat_stack_ciber <- reshape2::melt(
  dat_stack_ciber,
  variable.name = 'cell',
  value.name = 'score'
)

dat_stack_ciber$sample <- factor(
  dat_stack_ciber$sample,
  levels = dat_group$sample
)
dat_group$sample <- factor(
  dat_group$sample,
  levels = dat_group$sample
)
dat_group$group <- factor(
  dat_group$group,
  levels = c(ref_group, test_group)
)

p_ciber_stack <- ggplot(
  dat_stack_ciber,
  aes(
    sample,
    score,
    fill = cell
  )
) +
  geom_col(
    position = 'fill'
  ) +
  theme_classic() +
  theme(
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = element_blank(),
    y = 'Relative Percentage',
    fill = 'Immune Cell'
  ) +
  scale_fill_manual(
    values = c(
      '#00A087',
      '#3C5488',
      '#F39B7F',
      '#8491B4',
      '#91D1C2',
      '#DC0000',
      '#7E6148',
      '#B09C85',
      '#0072B5',
      '#BC3C29',
      '#E18727',
      '#20854E',
      '#7876B1',
      '#6F99AD',
      '#FFDC91',
      '#EE4C97',
      '#3B4992',
      '#EE0000',
      '#008B45',
      '#631879',
      '#008280',
      '#BB0021'
    )
  )

p_group <- ggplot(
  dat_group,
  aes(
    sample,
    'Group',
    fill = group
  )
) +
  geom_tile() +
  theme_classic() +
  theme(
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank()
  ) +
  labs(
    x = element_blank(),
    y = element_blank(),
    fill = 'Group'
  ) +
  scale_fill_manual(
    values = c('#4DBBD5', '#E64B35')
  )

p_ciber_stack_group <- aplot::insert_bottom(
  p_ciber_stack,
  p_group,
  height = 0.03
)
ggsave(file = 'output/Figciber-stack.pdf', p_ciber_stack_group, width = 10, height = 6)

library(corrplot)
pdf(file = 'output/corrplot_mixed_heatmap.pdf', width = 8, height = 8)
corrplot.mixed(
  mat_cor_ciber_cell_cell,
  lower = 'number', 
  upper = 'pie', 
  tl.col = 'black', 
  tl.pos = 'lt', 
  upper.col = colorRampPalette(c('#4DBBD5', 'grey90', '#E64B35'))(100), 
  lower.col = colorRampPalette(c('#4DBBD5', 'grey90', '#E64B35'))(100), 
  diag = 'n', 
  number.cex = 0.5, 
  p.mat = mat_p_ciber_cell_cell,
  sig.level = c(0.001, 0.01, 0.05),
  insig = 'label_sig',
  pch.cex = 1.2,
  pch.col = 'black',
  addgrid.col = 'black'
)
dev.off()

dat_res_ciber_long <- dat_res_ciber
dat_res_ciber_long$group <- dat_group$group
dat_res_ciber_long <- reshape2::melt(
  dat_res_ciber_long,
  variable.name = 'cell',
  value.name = 'score'
)

dat_res_ciber_long$cell <- factor(
  dat_res_ciber_long$cell,
  levels = colnames(dat_res_ciber)
)
dat_res_ciber_long$group <- factor(
  dat_res_ciber_long$group,
  levels = c(ref_group, test_group)
)

p_ciber_boxplot <- ggplot(
  dat_res_ciber_long,
  aes(
    cell,
    score,
    fill = group
  )
) +
  geom_boxplot(
    outlier.color = NA
  ) +
  stat_compare_means(
    aes(group = group),
    label = 'p.signif',
    method = 't.test',
    paired = F,
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1.1),
      symbols = c('***', '**', '*', NA)
    )
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1
    )
  ) +
  labs(
    x = element_blank(),
    y = 'Immune Score',
    fill = 'Group'
  ) +
  scale_fill_manual(
    values = c('#006eb3', '#e4221d')
  )
ggsave(file = 'output/Fig-ciber-boxplot.pdf', p_ciber_boxplot, width = 12, height = 6)



s_gene <- 'GADD45A'
res_cor_ciber_s_gene <- psych::corr.test(
  t(dat_expr[s_gene, dat_group$group == test_group]),
  as.matrix(dat_res_ciber_disease),
  method = 'spearman',
  adjust = 'BH'
)
dat_cor_ciber_s_gene <- data.frame(
  cell = colnames(dat_res_ciber_disease),
  cor = as.vector(res_cor_ciber_s_gene$r),
  cor_abs = abs(as.vector(res_cor_ciber_s_gene$r)),
  pvalue = as.vector(res_cor_ciber_s_gene$p),
  row.names = colnames(dat_res_ciber_disease)
)
dat_cor_ciber_s_gene <- dat_cor_ciber_s_gene %>% 
  dplyr::arrange(desc(cor))

dat_cor_ciber_s_gene$cell <- factor(
  dat_cor_ciber_s_gene$cell,
  levels = dat_cor_ciber_s_gene$cell
)

p_ciber_cor_lolli <- ggplot(
  dat_cor_ciber_s_gene,
  aes(
    cell,
    cor,
    color = pvalue,
    size = cor_abs
  )
) +
  geom_segment(
    aes(
      xend = cell,
      yend = 0
    ),
    color = 'black',
    size = 0
  ) +
  geom_point(
    stat = 'identity'
  ) +
  geom_hline(
    yintercept = 0
  ) +
  coord_flip() +
  theme_bw() +
  labs(
    subtitle = s_gene,
    x = element_blank(),
    y = 'Correlation',
    size = '|Correlation|',
    color = 'P Value'
  ) +
  scale_color_gradient(
    high = '#4DBBD5',
    low = '#E64B35',
    limits = c(0, 0.05)
  ) +
  scale_size_continuous(
    limits = c(0, 1)
  )
ggsave(file = 'output/Fig-cober-lolli-GADD45A.pdf', p_ciber_cor_lolli, width = 6, height = 8)
