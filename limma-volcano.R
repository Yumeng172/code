rm(list = ls())
library(tidyverse)
library(limma)
library(ggplot2)
dat_expr <- readRDS('input/dat_combined_expr_training_common.Rds')
dat_group <- readRDS('input/combined_group_training.Rds')

dat_expr <- dat_expr[
  apply(dat_expr, 1, function(x) sum(x > 0) > ncol(dat_expr) * 0.50),
]
ref_group <- 'Control'
test_group <- 'Sepsis'


mat_design <- model.matrix(~ 0 + factor(dat_group$group))

colnames(mat_design) <- levels(factor(dat_group$group))
rownames(mat_design) <- dat_group$sample

fit_limma <- lmFit(dat_expr, mat_design)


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


dat_res_diff$P.Value[dat_res_diff$P.Value == 0] <- min(dat_res_diff$P.Value[dat_res_diff$P.Value != 0])
dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val == 0] <- min(dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val != 0])


logFC_cutoff <- 0.585

dat_res_diff$change <- case_when(
  dat_res_diff$adj.P.Val < 0.05 & dat_res_diff$logFC >= logFC_cutoff ~ 'Up',
  dat_res_diff$adj.P.Val < 0.05 & dat_res_diff$logFC <= -logFC_cutoff ~ 'Down',
  .default = 'Not'
)

table(dat_res_diff$change)


gene_DEGs <- dat_res_diff %>% 

  dplyr::filter(change != 'Not') %>% 

  dplyr::arrange(desc(logFC)) %>% 
  rownames()



dat_volcano <- dat_res_diff[, c('logFC', 'adj.P.Val', 'change')]

dat_volcano$logp <- -log10(dat_volcano$adj.P.Val)


dat_volcano$change <- factor(
  dat_volcano$change,
  levels = c('Up', 'Down', 'Not')
)

gene_show <- readRDS('input/hub_genes.Rds')
gene_show <- gene_show$X
dat_label <- dat_volcano[gene_show, ]

p_volcano <- ggplot(
  dat_volcano,
  aes(
    logFC,
    logp,
    color = change
  )
) +
  geom_point(
    alpha = 0.6
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    lty = 2
  ) +
  geom_vline(
    xintercept = c(-logFC_cutoff, logFC_cutoff),
    lty = 2
  ) +
  geom_point(
    data = dat_label,
    color = 'black',
    shape = 1
  ) +
  ggrepel::geom_label_repel(
    data = dat_label,
    aes(label = rownames(dat_label)),
    color = 'black'
  ) +
  theme_bw() +
  labs(
    x = 'LogFC',
    y = '-Log10(adj. P)',
    color = 'Change'
  ) +
  scale_x_continuous(
    limits = c(-3, 3)
  ) +
  scale_color_manual(
    values = c('#e4221d', '#006eb3', 'grey')
  )
ggsave(file = 'output/Fig1C.pdf', p_volcano, width = 7, height = 6)

saveRDS(dat_res_diff, file = 'output/diff_res_limma.Rds')
saveRDS(gene_DEGs, file = 'output/DEGs_limma.Rds')
