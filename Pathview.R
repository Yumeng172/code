rm(list = ls())
library(tidyverse)
library(pathview)
gene_show <- readRDS('input/OSDEGs.Rds')
dat_res_diff <- readRDS('input/diff_res.Rds')
res_gokegg <- readRDS('output/GOKEGG_result.Rds')

logFC_show <- dat_res_diff[gene_show, ]$logFC
names(logFC_show) <- gene_show

ID_pathway <- res_gokegg@result %>% 
  dplyr::filter(ONTOLOGY == 'KEGG') %>% 
  dplyr::top_n(-5, p.adjust) %>% 
  na.omit() %>% 
  .$ID

if (!dir.exists('output/pathview')) dir.create('output/pathview')
pathview(
  gene.data = logFC_show,
  pathway.id = ID_pathway,
  species = 'hsa',
  out.suffix = 'pathview',
  gene.idtype = 'SYMBOL',
  same.layer = F,
  low = '#4DBBD5',
  mid = 'grey90',
  high = '#E64B35',
  kegg.dir = 'output/pathview'
)
