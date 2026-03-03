rm(list = ls())
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(GOplot)
library(ggplot2)
library(enrichplot)
gene_show <- readRDS('input/OSDEGs.Rds')
dat_res_diff <- readRDS('input/diff_res.Rds')


dat_gene_entrez <- bitr(
  gene_show,
  fromType = 'SYMBOL',
  toType = 'ENTREZID',
  OrgDb = org.Hs.eg.db
)

res_go <- enrichGO(
  gene = dat_gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = 'ALL',
  pAdjustMethod = 'BH',
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1,
  readable = T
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

go_df <- as.data.frame(res_go)
go_df$ONTOLOGY <- go_df$ONTOLOGY

kegg_df <- as.data.frame(res_kegg)
kegg_df$ONTOLOGY <- 'KEGG'
kegg_df <- kegg_df[, -c(1, 2)]

res_gokegg_df <- rbind(go_df, kegg_df)
res_gokegg <- res_go
res_gokegg@result <- res_gokegg_df



dat_show_logFC <- data.frame(
  ID = dat_gene_entrez$SYMBOL,
  logFC = dat_res_diff[dat_gene_entrez$SYMBOL, 'logFC']
)

dat_gokegg_z <- res_gokegg@result[ ,c('ONTOLOGY', 'ID', 'Description', 'p.adjust', 'geneID')]
dat_gokegg_z$geneID <- str_replace_all(dat_gokegg_z$geneID, '/', ',')
colnames(dat_gokegg_z) <- c('Category', 'ID', 'Term', 'adj_pval', 'Genes')
dat_gokegg_z <- circle_dat(dat_gokegg_z, dat_show_logFC)
dat_gokegg_z_top30 <- dat_gokegg_z[, -c(5:6)]
dat_gokegg_z_top30 <- distinct(dat_gokegg_z_top30)
dat_gokegg_z_top30 <- lapply(
  c('BP', 'CC', 'MF', 'KEGG'),
  function(x) {
    dat_gokegg_z_top30 %>% 
      dplyr::filter(category == x) %>% 
      dplyr::top_n(-30, adj_pval) %>% 
      na.omit()
  }
) %>% 
  do.call(rbind, .)
write.csv(dat_gokegg_z_top30, file = 'output/GOKEGG_logFC_res.csv', row.names = F)
category_top30 <- factor(
  dat_gokegg_z_top30$term,
  levels = dat_gokegg_z_top30$term
)


category_top3 <- lapply(
  c('reactive oxygen species metabolic process', 'response to oxidative stress', 'regulation of inflammatory response', 'Neutrophil extracellular trap formation', 'Toll-like receptor signaling pathway', 'NOD-like receptor signaling pathway', 'IL-17 signaling pathway', 'Leukocyte transendothelial migration'),
  function(x) {
    dat_gokegg_z_top30 %>% 
      dplyr::filter(term == x) %>% 
      dplyr::arrange(adj_pval) %>%
      na.omit()
  }
) %>% 
  do.call(rbind, .) %>% 
  .$term

dat_gokegg_chord <- chord_dat(dat_gokegg_z[dat_gokegg_z$term %in% category_top3, ], dat_show_logFC)
length(category_top3)


p_gokegg_logFC_chord <- GOChord(
  dat_gokegg_chord,
  title = 'GOKEGG',
  space = 0.01,
  gene.order = 'logFC',
  gene.space = 0.25,
  gene.size = 5,
  lfc.col = c('#E64B35', 'grey90', '#4DBBD5'),
  ribbon.col = c('#DC0000', '#4DBBD5', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#E64B35', '#7E6148'),
  process.label = 10
)
ggsave(file = 'output/GOKEGG_logFC_chord.pdf', p_gokegg_logFC_chord, width = 12, height = 12, limitsize = FALSE, device = cairo_pdf)


dat_circ_gobp <- res_gokegg[res_gokegg$ONTOLOGY == 'BP', c('ONTOLOGY', 'ID', 'Description', 'p.adjust', 'geneID')]
dat_circ_gobp$geneID <- str_replace_all(dat_circ_gobp$geneID, '/', ',')
colnames(dat_circ_gobp) <- c('Category', 'ID', 'Term', 'adj_pval', 'Genes')
dat_circ_gobp <- circle_dat(dat_circ_gobp, dat_show_logFC)
set.seed(2025)
p_gokegg_logFC_circle <- GOCircle(
  dat_circ_gobp,
  title = 'GO:BP',
  table.legend = T,
  zsc.col = c('#E64B35', 'white', '#4DBBD5'),
  lfc.col = c('#E64B35', '#4DBBD5')
)
ggsave(file = 'output/GOKEGG_logFC_circle_1.pdf', p_gokegg_logFC_circle, width = 10, height = 10)
saveRDS(res_gokegg, file = 'output/GOKEGG_result.Rds')
