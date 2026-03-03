rm(list = ls())
library(Boruta)
library(caret)
library(doParallel)
library(tidyverse)

set.seed(2025)

exp <- readRDS(file = 'output/dat_combined_expr_training_common.Rds')
group <- readRDS(file = 'output/combined_group_training.Rds')
DEGs_3 <- readRDS('output/DEGs_3.Rds')

df <- t(exp[DEGs_3, ]) %>% as.data.frame()
preprocess_df <- preProcess(df, method = "scale")
df <- predict(preprocess_df, df)
df$group <- factor(group$group, levels = c("Control", "Sepsis"))

cutoff_line <- 0.5


control_bag <- rfeControl(functions = treebagFuncs, method = "cv", number = 5)

treebag_res <- rfe(group ~ ., data = df, rfeControl = control_bag)

treebag_hubgenes <- predictors(treebag_res)

pdf("./output/bagged_trees.pdf", height = 7, width = 10)
plot(treebag_res, "Accuracy", type = "b", main = "Bagged Trees")
dev.off()

control_rfe <- rfeControl(functions = rfFuncs, method = "cv", number = 10)
rfe_res <- rfe(group ~ ., data = df, size = 1:(ncol(df)-1), rfeControl = control_rfe)
rfe_hubgenes <- predictors(rfe_res)

pdf("./output/random_forest.pdf", height = 7, width = 10)
plot(rfe_res, "Accuracy", type = "b", main = "RF")
dev.off()

control_bayesian <- rfeControl(functions = nbFuncs, method = "cv", number = 10)
bayesian_res <- rfe(group ~ ., data = df, size = 1:(ncol(df)-1), rfeControl = control_bayesian)
bayesian_hubgenes <- predictors(bayesian_res)

pdf("./output/bayesian.pdf", height = 7, width = 10)
plot(bayesian_res, "Accuracy", type = "b", main = "bayesian")
dev.off()

boruta_res <- Boruta(group ~ ., data = df, doTrace = 3)
boruta_hubgenes <- TentativeRoughFix(boruta_res)
boruta_hubgenes <- getSelectedAttributes(boruta_hubgenes, withTentative = F)

pdf("./output/boruta.pdf", height = 7, width = 10)
par(mar = c(7, 4, 2, 1))
plot(boruta_res, main = "Boruta", xlab = "", las = 2)
dev.off()

control_lvq <- trainControl(method = "repeatedcv", number = 10)
tuneGrid <- data.frame(size = 6, k = 1:2)
lvq_res <- train(group ~ ., data = df, method = "lvq", trControl = control_lvq, tuneGrid = tuneGrid)
importance_lqv <- varImp(lvq_res, scale = FALSE)
lqv_hubgenes <- rownames(importance_lqv$importance[which(importance_lqv$importance[, 1] > cutoff_line), ])

p_lqv <- ggplot(importance_lqv) + 
  theme_classic() + 
  labs(title = "LQV") + 
  theme(plot.title = element_text(hjust = 0.5))

ggsave("./output/importance_lqv.pdf", p_lqv, height = 8, width = 8)

dat_res <- readRDS('output/dat_res.Rds')
lasso_hubgenes <- readRDS('output/lasso_hubgenes.Rds')

ls_res <- list()
ls_res[["res"]] <- list(Bayesian = bayesian_res, RF = rfe_res, LASSO = dat_res, BaggedTrees = treebag_res, Boruta = boruta_res, LVQ = lvq_res)
ls_res[["hubgenes"]] <- list(Bayesian = bayesian_hubgenes, RF = rfe_hubgenes, LASSO = lasso_hubgenes, BaggedTrees = treebag_hubgenes, Boruta = boruta_hubgenes, LVQ = lqv_hubgenes)

saveRDS(ls_res, file = 'output/ls_res.Rds')

listInput <- ls_res$hubgenes

pdf(file = 'output/Upset_plot.pdf',height = 5,width = 6,onefile = F)
upset(fromList(listInput[c(1, 2, 3, 4, 5, 6)]), nsets = 6)
dev.off()

hub_genes <- unlist(listInput[c(1, 2, 3, 4, 5, 6)])

hub_genes <- which(table(hub_genes) >= 6) %>% names %>% 
  data.frame() 
colnames(hub_genes)[1] <- "X"

saveRDS(hub_genes, file = 'output/hub_genes.Rds')
write.csv(hub_genes, file = 'output/hub_genes.csv')


