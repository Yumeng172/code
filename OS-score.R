rm(list = ls())
library(tidyverse)
library(GSVA)
library(sva)
library(ggplot2)
library(ggpubr)
library(ggcorrplot)
library(FactoMineR)
library(factoextra)

dat_expr<-readRDS('input/dat_combined_expr_training_common.Rds')
dat_group<-readRDS('input/combined_group_training.Rds')

ref_group <- 'Control'
test_group <- 'Sepsis'

dat_expr <- readRDS('input/dat_combined_expr_training_common.Rds')
dat_group <- readRDS('input/combined_group_training.Rds')
OS <- readRDS('input/OSDEGs.Rds')
geneset <- data.frame(OS = OS)

dat_res_ssgsea <- ssgseaParam(
  as.matrix(dat_expr),
  geneset
) %>% 
  gsva() %>% 
  as.data.frame()
saveRDS(dat_res_ssgsea, file = 'output/dat_res_ssgsea.Rds')

OS_score <- dat_res_ssgsea%>% 
  t() %>% 
  as.data.frame()
OS_score$group <- dat_group$group

p <- ggplot(OS_score, aes(group, OS, color = group)) +
  geom_jitter() +
  stat_compare_means(
    aes(group = group),
    label = 'p.signif',
    method = 'wilcox.test',
    paired = F,
    label.x.npc = 'centre', 
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c('***', '**', '*', 'ns')
    )
  ) +
  stat_summary(geom = 'crossbar', fun = median, color = 'black', linewidth = 0.05) +
  theme_bw() +
  labs(x = element_blank(), y = 'Expression', color = 'Group') +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_color_manual(values = c('#4DBBD5', '#E64B35'), 
                     guide = 'none')

ggsave(file = 'output/OSScore_boxplot_36.pdf', p, width = 8, height = 6)
