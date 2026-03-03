rm(list = ls())
pkg <- c("Boruta", "klaR", "survival", "magrittr", "glmnet", "snow", "mlbench", "doParallel", "caret", "klaR", "UpSetR", "Boruta","e1071","xgboost")
for(i in pkg){
  library(i, character.only = T)
}

exp <- readRDS(file = 'output/dat_combined_expr_training_common.Rds')
group <- readRDS(file = 'output/combined_group_training.Rds')
OSDEGs <- readRDS('output/DEGs_3.Rds')

exp_OSDEGs <- as.matrix(t(exp[OSDEGs, ]))

group$group <- factor(group$group, levels = c("Control", "Sepsis"))
x <- exp_OSDEGs
y <- group[, 'group']

lambda_choose <- 'lambda.min' 
lasso_fea_list <- lapply(seq_len(1000), function(seeds){ # 
  set.seed(seeds) 
  cvfit <- cv.glmnet(x, y, family = "binomial", nfolds = 5) 

  fea <- rownames(coef(cvfit, s = lambda_choose))[coef(cvfit, s = lambda_choose)[, 1]!= 0] 
  if(is.element("(Intercept)", fea)) {
    fea <- fea[-1] 
  } else {
    fea <- fea 
  }
  lasso_res <- data.frame(sed = seeds,
                          len = length(fea),
                          genes = paste0(sort(fea), collapse = " | "),
                          stringsAsFactors = F)
})

dat_res <- do.call(rbind, lasso_fea_list) # 每一次迭代合成一个数据库
dat_res$marker <- factor(dat_res$genes, labels = LETTERS[1: length(unique(dat_res$genes))]) # 表示基因
dat_res$marker <- paste(dat_res$len, "genes", dat_res$marker, sep = " ")

lasso_hubgenes <- dat_res %>% 
  dplyr::filter(len != 0) %>% 
  dplyr::group_by(marker) %>% 
  dplyr::count(genes) %>% 
  dplyr::arrange(n) %>% 
  tail(1) %>% 
  as.data.frame() %>% 
  dplyr::select(genes) %>%
  stringr::str_split(., "\\|") %>% '[['(1) %>% trimws()
lasso_hubgenes

saveRDS(dat_res, file = 'output/dat_res.Rds')
saveRDS(lasso_hubgenes, file = 'output/lasso_hubgenes.Rds')

counts <- dat_res %>% dplyr::count(marker)

A <- ggplot()+
  geom_bar(data = dat_res, mapping = aes(marker), fill = "#3c5488")+
  ylab("Frequency")+
  xlab("")+
  ggtitle("Frequency of models")+
  geom_text(data = counts, aes(label = n, x = marker, y = n), vjust = -0.5)+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 12, color = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title.y = element_text(size = 12, color = "black"))
ggsave("output/LASSO.pdf", plot = A, height = 5, width = 6)


