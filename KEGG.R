rm(list = ls())
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(ggplot2)
library(enrichplot)
gene_show <- readRDS('output/OSDEGs.Rds')

dat_gene_entrez <- bitr(
  gene_show,
  fromType = 'SYMBOL',
  toType = 'ENTREZID',
  OrgDb = org.Hs.eg.db
)

res_kegg <- enrichKEGG(
  gene = dat_gene_entrez$ENTREZID,
  organism = 'hsa',

  pAdjustMethod = 'BH',

  pvalueCutoff = 0.05,

  qvalueCutoff = 0.1
) %>%
  setReadable(
    OrgDb = org.Hs.eg.db,
    keyType = 'ENTREZID'
  )
saveRDS(res_kegg, file = 'output/KEGG_result.Rds')

dat_res_kegg <- as.data.frame(res_kegg)
dat_res_kegg_9 <- lapply(
  c('Inflammatory mediator regulation of TRP channels', 'Neutrophil extracellular trap formation', 'Toll-like receptor signaling pathway', 'TNF signaling pathway', 'Glutathione metabolism', 'Fc epsilon RI signaling pathway', 'NOD-like receptor signaling pathway', 'IL-17 signaling pathway', 'Leukocyte transendothelial migration'),
  function(x) {
    dat_res_kegg %>% 
      dplyr::filter(Description == x) %>% 
      dplyr::arrange(p.adjust) %>% 
      na.omit()
  }
) %>% 
  do.call(rbind, .)
write.csv(dat_res_gokegg_9, file = 'output/GOKEGG_res.csv', row.names = F)
category_9 <- factor(
  dat_res_kegg_9$Description,
  levels = dat_res_kegg_9$Description
)

p_kegg_dotplot <- dotplot(
  res_kegg,
  x = 'GeneRatio',
  showCategory = category_9,
  color = 'p.adjust',
  label_format = 40
) +
  scale_fill_gradient(
    high = '#4DBBD5',
    low = '#E64B35',
    limits = c(0, 0.05)
  )
ggsave(file = 'output/Figkegg_9.pdf', p_kegg_dotplot, width = 8, height = 12)
write.csv(dat_res_kegg_top30, file = 'output/KEGG_result.csv', row.names = F)