rm(list = ls())
library(tidyverse)
library(WGCNA)
dat_expr <- read.csv('input/dat_combined_expr_training_common.csv', row.names = 1, check.names = F)
dat_group <- read.csv('input/combined_group_training.csv', check.names = F)
ref_group <- 'Control'
test_group <- 'Sepsis'

vars_all_gene <- apply(dat_expr, 1, var)
n_vars <- 0.85
gene0 <- names(
  vars_all_gene[vars_all_gene >= quantile(vars_all_gene, probs = n_vars)]
)
dat_expr <- dat_expr[gene0, ] %>% 
  t %>% 
  as.data.frame()

res_gsg <- goodSamplesGenes(
  datExpr = dat_expr,
  verbose = 3
)
if(res_gsg$allOK){
  print('all OK')
}else{
  if(sum(!res_gsg$goodGenes) == 0){
    print('genes OK')
  }else{
    print(
      paste0(
        'Removing gene(s): ',
        paste(colnames(dat_expr)[!res_gsg$goodGenes], collapse = ',')
      )
    )
  }
  if(sum(!res_gsg$goodSamples) == 0){
    print('Samples OK')
  }else{
    print(
      paste0(
        'Removing sample(s): ',
        paste(rownames(dat_expr)[!res_gsg$goodSamples], collapse = ',')
      )
    )
  }
  gene_good <- colnames(dat_expr)[res_gsg$goodGenes]
  sample_good <- rownames(dat_expr)[res_gsg$goodSamples]
  dat_expr <- dat_expr[sample_good, gene_good]
  print('Bad gene(s) and sample(s) have been removed')
}
clust_sample_tree <- hclust(
  dist(dat_expr),
  method = 'average'
)
pdf(file = 'output/Fig3A.pdf', width = 7, height = 6)
plot(
  clust_sample_tree,
  xlab = NA,
  sub = NA,
  main = 'Sample Clustering to Detect Outliers'
)
dev.off()
dat_group$group <- factor(
  dat_group$group,
  levels = c(ref_group, test_group)
)

dat_trait <- model.matrix(~ 0 + dat_group$group) %>% 
  as.data.frame()
colnames(dat_trait) <- levels(dat_group$group)
rownames(dat_trait) <- dat_group$sample
color_trait <- numbers2colors(
  dat_trait,
  color = c('grey90', '#E64B35')
)
pdf(file = 'output/Fig3A+.pdf', width = 7, height = 6)
plotDendroAndColors(
  clust_sample_tree,
  color_trait,
  groupLabels = colnames(dat_trait),
  main = 'Sample Dendrogram and Trait Heatmap'
)
dev.off()


enableWGCNAThreads()
power_vec <- 1:20
r2_cutoff <- 0.85
res_sft <- pickSoftThreshold(
  dat_expr,
  powerVector = power_vec,
  RsquaredCut = r2_cutoff,
  verbose = 5
)
pdf(file = 'output/Fig3B.pdf', width = 8, height = 6)
par(mfrow = 1:2)
plot(
  res_sft$fitIndices$Power,
  - sign(res_sft$fitIndices$slope) * res_sft$fitIndices$SFT.R.sq,
  xlab = 'Soft Threshold (power)',
  ylab = 'Scale Free Topology Model Fit, signed R^2',
  type = 'n',
  main = 'Scale Independence'
)
text(
  res_sft$fitIndices$Power,
  - sign(res_sft$fitIndices$slope) * res_sft$fitIndices$SFT.R.sq,
  labels = power_vec,
  col = '#E64B35'
)
abline(
  h = r2_cutoff,
  col = '#E64B35'
)
plot(
  res_sft$fitIndices$Power,
  res_sft$fitIndices$mean.k.,
  xlab = 'Soft Threshold (power)',
  ylab = 'Mean Connectivity',
  type = 'n',
  main = 'Mean Connectivity'
)
text(
  res_sft$fitIndices$Power,
  res_sft$fitIndices$mean.k.,
  labels = power_vec,
  col = '#E64B35'
)
dev.off()

soft_power <- res_sft$powerEstimate
soft_power
soft_power <- sum(- sign(res_sft$fitIndices$slope) * res_sft$fitIndices$SFT.R.sq < r2_cutoff) + 1
soft_power
mat_adjacency <- adjacency(
  dat_expr,
  power = soft_power
)
mat_TOM <- TOMsimilarity(mat_adjacency)
mat_dissTOM <- 1 - mat_TOM
disableWGCNAThreads()
clust_gene_tree <- hclust(
  as.dist(mat_dissTOM),
  method = 'average'
)
plot(
  clust_gene_tree,
  xlab = NA,
  sub = NA,
  main = 'Gene Clustering on TOM-Based Dissimilarity',
  labels = F
)
dev.off()
min_cluster_size <- 50
dynamic_mod <- cutreeDynamic(
  dendro = clust_gene_tree,
  distM = mat_dissTOM,
  deepSplit = 2,
  pamRespectsDendro = F,
  minClusterSize = min_cluster_size
)
table(dynamic_mod)

color_dynamic <- labels2colors(dynamic_mod)
table(color_dynamic)

plotDendroAndColors(
  clust_gene_tree,
  color_dynamic,
  groupLabels = 'Dynamic Tree Cut',
  dendroLabels = F,
  addGuide = T,
  guideHang = 0.05,
  main = 'Gene Dendrogram and Module Colors'
)
dev.off()

list_me <- moduleEigengenes(
  dat_expr,
  colors = color_dynamic
)
dat_merged_me <- list_me$eigengenes
mat_dissme <- 1 - WGCNA::cor(dat_merged_me)
clust_me_tree <- hclust(
  as.dist(mat_dissme),
  method = 'average'
)
mediss_threshold <- 0.25

pdf(file = 'output/Fig-gene-dendrogram.pdf', width = 7, height = 6)
plot(
  clust_me_tree,
  xlab = NA,
  sub = NA,
  main = 'Gene Dendrogram and Module Colors'
)
abline(
  h = mediss_threshold,
  col = '#E64B35'
)
dev.off()
res_merge <- mergeCloseModules(
  dat_expr,
  color_dynamic,
  cutHeight = mediss_threshold,
  verbose = 3
)
color_merged <- res_merge$colors

dat_merged_me_new <- res_merge$newMEs

pdf(file = 'output/Fig3C-2.pdf', width = 6, height = 6)
plotDendroAndColors(
  clust_gene_tree,
  data.frame(
    dynamic = color_dynamic,
    merged = color_merged
  ),
  groupLabels = c('Dynamic Tree Cut', 'Merged Dynamic'),
  dendroLabels = F,
  addGuide = T,
  guideHang = 0.05,
  main = 'Gene Dendrogram and Module Colors'
)
dev.off()

color_module <- color_merged
table(color_module)

mat_module_trait_cor <- WGCNA::cor(
  dat_merged_me_new,
  dat_trait,
  method = 'spearman',
  use = 'p'
)
mat_module_trait_p <- corPvalueStudent(
  mat_module_trait_cor,
  nrow(dat_expr)
)

mat_text <- paste0(
  round(mat_module_trait_cor, 2),
  '\n(',
  signif(mat_module_trait_p, 3),
  ')'
)
dim(mat_text) <- dim(mat_module_trait_cor)

pdf(file = 'output/Fig3D.pdf', width = 8, height = 8)
labeledHeatmap(
  Matrix = mat_module_trait_cor,
  xLabels = colnames(dat_trait),
  yLabels = colnames(dat_merged_me_new),
  ySymbols = colnames(dat_merged_me_new),
  colors = colorRampPalette(colors = c('#4DBBD5', 'white', '#E64B35'))(50),
  textMatrix = mat_text,
  zlim = c(-1, 1),
  main = 'Module-Trait Relationships'
)
dev.off()

mat_module_module_cor <- WGCNA::cor(
  dat_merged_me_new,
  dat_merged_me_new,
  method = 'spearman',
  use = 'p'
)
mat_module_module_p <- corPvalueStudent(
  mat_module_module_cor,
  nrow(dat_expr)
)

mat_text_module <- paste0(
  round(mat_module_module_cor, 2),
  '\n(',
  signif(mat_module_module_p, 3),
  ')'
)
dim(mat_text_module) <- dim(mat_module_module_cor)


select_module <- 'turquoise'

mat_gene_module_cor <- WGCNA::cor(
  dat_expr,
  dat_merged_me_new,
  method = 'spearman',
  use = 'p'
)
mat_gene_module_p <- corPvalueStudent(
  mat_gene_module_cor,
  nrow(dat_expr)
)
mat_gene_trait_cor <- WGCNA::cor(
  dat_expr,
  dat_trait,
  method = 'spearman',
  use = 'p'
)
mat_gene_trait_p <- corPvalueStudent(
  mat_gene_trait_cor,
  nrow(dat_expr)
)
gene_module <- gene0[color_module == select_module]

pdf(file = 'output/Fig3F.pdf', width = 8, height = 8)
verboseScatterplot(
  abs(mat_gene_module_cor[gene_module, paste0('ME', select_module)]),
  abs(mat_gene_trait_cor[gene_module, 1]),
  xlab = paste0('Module Membership in ',select_module,' Module'),
  ylab = 'Gene Significance for Trait',
  col = select_module,
  main = 'Module membership vs Gene Significance\n'
)
dev.off()

saveRDS(gene_module, file = 'output/ModuleGenes-var-0.85.Rds')
