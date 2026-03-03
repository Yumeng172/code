rm(list = ls())
library(GEOquery)
library(tidyverse)
library(limma)
library(sva)
library(ggplot2)
library(FactoMineR)
library(factoextra)
ref_group <- 'Control'
test_group <- 'Sepsis'
GSE_id1 <- 'GSE13904'
GSE_id2 <- 'GSE8121'
GSE_id3 <- 'GSE9692'


gse_1 <- getGEO(
  GEO = GSE_id1,
  destdir = 'download',
  AnnotGPL = F,
  getGPL = F
)


dat_1_expr <- exprs(gse_1[[1]]) %>% as.data.frame()

dat_1_pheno <- pData(gse_1[[1]])


colnames(dat_1_pheno)


dat_1_group <- dat_1_pheno[, c('geo_accession', 'title', 'source_name_ch1')]


colnames(dat_1_group) <- c('sample', 'title', 'group')
table(dat_1_group$group)

dat_1_group$group <-ifelse(grepl('Control',dat_1_group$title),
                           'Control',
                           ifelse(grepl('Septic Shock_day1',dat_1_group$title),
                                  'Sepsis',
                                  NA))

dat_1_group <- dat_1_group[, c('sample', 'group')] %>% 
  dplyr::arrange(match(group, c(ref_group, test_group)), sample)


dat_1_group <- dat_1_group %>% na.omit()
dat_1_expr <- dat_1_expr[, dat_1_group$sample]


unique(dat_1_pheno$platform_id)
gpl_1 <- getGEO(
  GEO = unique(dat_1_pheno$platform_id),
  destdir = 'download',
  AnnotGPL = F
)
dat_1_gpl <- Table(gpl_1)

colnames(dat_1_gpl)


dat_1_gpl <- dat_1_gpl[, c('ID', 'Gene Symbol')] %>% 
  dplyr::filter(

    ! grepl('///', `Gene Symbol`) & `Gene Symbol` != ''
  ) %>% 
  na.omit()


dat_1_expr <- dat_1_expr[dat_1_gpl$ID, ]

dat_1_expr <- avereps(
  dat_1_expr,
  ID = dat_1_gpl$`Gene Symbol`
) %>% 
  as.data.frame()


na_count <- sum(is.na(dat_1_expr))
if(na_count > 0) {
  dat_1_expr <- dat_1_expr[complete.cases(dat_1_expr),]
}


range(dat_1_expr)


if(min(dat_1_expr) < 0){

  dat_1_expr <- dat_1_expr + abs(min(dat_1_expr))
}else{
  print('没有负值')
}
range(dat_1_expr)


quant_1 <- quantile(
  dat_1_expr,
  c(0, 0.25, 0.5, 0.75, 0.99, 1),
  na.rm = T
)
quant_1

if(

  (quant_1[5] > 100) |

  (quant_1[6] - quant_1[1] > 50) |
 
  (quant_1[2] < 1 & quant_1[4] > 1 & quant_1[4] < 2)
){
 
  dat_1_expr <- log2(dat_1_expr + 1)
}else{
  print('不用对数化')
}



gse_2 <- getGEO(
  GEO = GSE_id2,
  destdir = 'download',
  AnnotGPL = F,
  getGPL = F
)


dat_2_expr <- exprs(gse_2[[1]]) %>% as.data.frame()

dat_2_pheno <- pData(gse_2[[1]])


colnames(dat_2_pheno)


dat_2_group <- dat_2_pheno[, c('geo_accession', 'title', 'characteristics_ch1')]


colnames(dat_2_group) <- c('sample', 'title', 'group')
table(dat_2_group$group)



dat_2_group$group <-ifelse(grepl('Control',dat_2_group$title),
                           'Control',
                           ifelse(grepl('SepticShock_Day1',dat_2_group$title),
                                  'Sepsis',
                                  NA))

dat_2_group <- dat_2_group[, c('sample', 'group')] %>% 
  dplyr::arrange(match(group, c(ref_group, test_group)), sample)


dat_2_group <- dat_2_group %>% na.omit()
dat_2_expr <- dat_2_expr[, dat_2_group$sample]


unique(dat_2_pheno$platform_id)
gpl_2 <- getGEO(
  GEO = unique(dat_2_pheno$platform_id),
  destdir = 'download',
  AnnotGPL = F
)
dat_2_gpl <- Table(gpl_2)

colnames(dat_2_gpl)


dat_2_gpl <- dat_2_gpl[, c('ID', 'Gene Symbol')] %>% 
  dplyr::filter(
    
    ! grepl('///', `Gene Symbol`) & `Gene Symbol` != ''
  ) %>% 
  na.omit()


dat_2_expr <- dat_2_expr[dat_2_gpl$ID, ]

dat_2_expr <- avereps(
  dat_2_expr,
  ID = dat_2_gpl$`Gene Symbol`
) %>% 
  as.data.frame()


na_count <- sum(is.na(dat_2_expr))
if(na_count > 0) {
  dat_2_expr <- dat_2_expr[complete.cases(dat_2_expr),]
}


range(dat_2_expr)


if(min(dat_2_expr) < 0){

  dat_2_expr <- dat_2_expr + abs(min(dat_2_expr))
}else{
  print('没有负值')
}
range(dat_2_expr)


quant_2 <- quantile(
  dat_2_expr,
  c(0, 0.25, 0.5, 0.75, 0.99, 1),
  na.rm = T
)
quant_2

if(
  
  (quant_2[5] > 100) |
  
  (quant_2[6] - quant_2[1] > 50) |
  
  (quant_2[2] < 1 & quant_2[4] > 1 & quant_2[4] < 2)
){

  dat_2_expr <- log2(dat_2_expr + 1)
}else{
  print('不用对数化')
}





gse_3 <- getGEO(
  GEO = GSE_id3,
  destdir = 'download',
  AnnotGPL = F,
  getGPL = F
)


dat_3_expr <- exprs(gse_3[[1]]) %>% as.data.frame()

dat_3_pheno <- pData(gse_3[[1]])


colnames(dat_3_pheno)


dat_3_group <- dat_3_pheno[, c('geo_accession', 'title', 'source_name_ch1')]


colnames(dat_3_group) <- c('sample', 'title', 'group')
table(dat_3_group$group)

dat_3_group$group <- ifelse(grepl('normal',dat_3_group$group),
                            'Control',
                            'Sepsis')
dat_3_group <- dat_3_group[, c('sample', 'group')] %>% 
  dplyr::arrange(match(group, c(ref_group, test_group)), sample)


dat_3_expr <- dat_3_expr[, dat_3_group$sample]



unique(dat_3_pheno$platform_id)
gpl_3 <- getGEO(
  GEO = unique(dat_3_pheno$platform_id),
  destdir = 'download',
  AnnotGPL = F
)
dat_3_gpl <- Table(gpl_3)

colnames(dat_3_gpl)


dat_3_gpl <- dat_3_gpl[, c('ID', 'Gene Symbol')] %>% 
  dplyr::filter(
    
    ! grepl('///', `Gene Symbol`) & `Gene Symbol` != ''
  ) %>% 
  na.omit()


dat_3_expr <- dat_3_expr[dat_3_gpl$ID, ]

dat_3_expr <- avereps(
  dat_3_expr,
  ID = dat_3_gpl$`Gene Symbol`
) %>% 
  as.data.frame()


na_count <- sum(is.na(dat_3_expr))
if(na_count > 0) {
  dat_3_expr <- dat_3_expr[complete.cases(dat_3_expr),]
}


range(dat_3_expr)


if(min(dat_3_expr) < 0){
 
  dat_3_expr <- dat_3_expr + abs(min(dat_3_expr))
}else{
  print('没有负值')
}
range(dat_3_expr)


quant_1 <- quantile(
  dat_3_expr,
  c(0, 0.25, 0.5, 0.75, 0.99, 1),
  na.rm = T
)
quant_1

if(
  
  (quant_1[5] > 100) |
  
  (quant_1[6] - quant_1[1] > 50) |
  
  (quant_1[2] < 1 & quant_1[4] > 1 & quant_1[4] < 2)
){
  
  dat_3_expr <- log2(dat_3_expr + 1)
}else{
  print('不用对数化')
}


table(dat_1_group$group)
table(dat_2_group$group)
table(dat_3_group$group)

gene_intersect <- Reduce(
  
  intersect,
  list(
    rownames(dat_1_expr),
    rownames(dat_2_expr),
    rownames(dat_3_expr)
  )
)


dat_1_norm <- dat_1_expr[gene_intersect, ] %>% 
  
  normalizeBetweenArrays()
dat_2_norm <- dat_2_expr[gene_intersect, ] %>% 
  
  normalizeBetweenArrays()
dat_3_norm <- dat_3_expr[gene_intersect, ] %>% 
  
  normalizeBetweenArrays()


dat_combat_before <- cbind(
  dat_1_norm,
  dat_2_norm,
  dat_3_norm
) %>% 
  as.data.frame()


batch_combined <- c(
  rep(GSE_id1, nrow(dat_1_group)),
  rep(GSE_id2, nrow(dat_2_group)),
  rep(GSE_id3, nrow(dat_3_group))
)


dat_combat_after <- ComBat(
  dat_combat_before,
  
  batch = batch_combined
) %>% 
  normalizeBetweenArrays() %>% 
  as.data.frame()


if(min(dat_combat_after) < 0){

  dat_combat_after <- dat_combat_after + abs(min(dat_combat_after))
}



dat_before_long <- reshape2::melt(
  dat_combat_before,
  variable.name = 'sample',
  value.name = 'expr'
)
dat_after_long <- reshape2::melt(
  dat_combat_after,
  variable.name = 'sample',
  value.name = 'expr'
)


dat_before_long$dataset <- case_match(
  dat_before_long$sample,
  dat_1_group$sample ~ GSE_id1,
  dat_2_group$sample ~ GSE_id2,
  dat_3_group$sample ~ GSE_id3
) %>% 
  factor(levels = c(GSE_id1, GSE_id2,GSE_id3))
dat_after_long$dataset <- case_match(
  dat_after_long$sample,
  dat_1_group$sample ~ GSE_id1,
  dat_2_group$sample ~ GSE_id2,
  dat_3_group$sample ~ GSE_id3
) %>% 
  factor(levels = c(GSE_id1, GSE_id2,GSE_id3))


dat_before_long$sample <- factor(
  dat_before_long$sample,
  levels = colnames(dat_combat_before)
)
dat_after_long$sample <- factor(
  dat_after_long$sample,
  levels = colnames(dat_combat_after)
)


p_boxplot_before <- ggplot(
  dat_before_long,
  aes(
    sample,
    expr,
    fill = dataset
  )
) +
  geom_boxplot(
    outlier.color = NA,
    notch = T
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = element_blank(),
    y = 'Gene Expression',
    subtitle = 'Before',
    fill = 'Dataset'
  ) +
  scale_y_continuous(
    limits = c(0,1.5)
  ) +
  scale_fill_manual(
    values = c('#E64B35', '#4DBBD5','yellow')
  )
ggsave(file = 'output/boxplot_before_validation.pdf', p_boxplot_before, width = 15, height = 8)


p_boxplot_after <- ggplot(
  dat_after_long,
  aes(
    sample,
    expr,
    fill = dataset
  )
) +
  geom_boxplot(
    outlier.color = NA,
    notch = T
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = element_blank(),
    y = 'Gene Expression',
    subtitle = 'After',
    fill = 'Dataset'
  ) +
  scale_y_continuous(
    limits = c(0,1.5)
  ) +
  scale_fill_manual(
    values = c('#E64B35', '#4DBBD5','yellow')
  )
ggsave(file = 'output/boxplot_after_validation.pdf', p_boxplot_after, width = 15, height = 8)



res_pca_before <- PCA(t(dat_combat_before), graph = F)
res_pca_after <- PCA(t(dat_combat_after), graph = F)


p_pca_before <- fviz_pca_ind(
  res_pca_before,
  geom.ind = 'point',
  col.ind = factor(batch_combined, levels = c(GSE_id1, GSE_id2,GSE_id3)),
  palette = c('#E64B35', '#4DBBD5','yellow'),
  mean.point = F,
  addEllipses = T,
  ellipse.alpha = 0.1,
  ggtheme = theme_bw(),
  legend.title = 'Dataset',
  title = 'Before'
)
ggsave(file = 'output/pca_before_validation.pdf', p_pca_before, width = 8, height = 6)


p_pca_after <- fviz_pca_ind(
  res_pca_after,
  geom.ind = 'point',
  col.ind = factor(batch_combined, levels = c(GSE_id1, GSE_id2,GSE_id3)),
  palette = c('#E64B35', '#4DBBD5','yellow'),
  mean.point = F,
  addEllipses = T,
  ellipse.alpha = 0.1,
  ggtheme = theme_bw(),
  legend.title = 'Dataset',
  title = 'After'
)
ggsave(file = 'output/pca_after_validation.pdf', p_pca_after, width = 8, height = 6)



dat_combined_group <- rbind(
  dat_1_group,
  dat_2_group,
  dat_3_group
) %>%  
  dplyr::arrange(match(group, c(ref_group, test_group)), sample)
table(dat_combined_group$group)


dat_combat_after <- dat_combat_after[, dat_combined_group$sample]


dat_combat_after_disease <- dat_combat_after[, dat_combined_group$group == test_group]



saveRDS(dat_combat_after,file = 'output/combined_expr_validation.Rds')
saveRDS(dat_combined_group,file = 'output/combined_group_validation.Rds')
saveRDS(dat_combat_after_disease,file = 'output/dat_combat_after_disease_validation.Rds')
