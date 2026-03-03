rm(list = ls())
library(caret)
library(tidyverse)
library(stringr)
library(future)
library(sva)
library(e1071)
library(pROC)
library(cancerclass)
library(ggpubr)
library(circlize)
library(ComplexHeatmap)
library(ggsci)
library(GSVA)
library(RColorBrewer)

set.seed(2024)


training <- readRDS("./output/dat_combined_expr_training_common.Rds")
training_group <- readRDS("./output/combined_group_training.Rds")
validation <- readRDS("./output/dat_combined_expr_validation_common.Rds")
validation_group <- readRDS("./output/combined_group_validation.Rds")
hub_genes <- readRDS("./output/hub_genes.Rds")
hub_genes <- hub_genes$X

training <- t(training[hub_genes, ]) %>% as.data.frame() 
training$group <- factor(training_group$group, levels = c("Control", "Sepsis")) 

validation <- t(validation[hub_genes, ]) %>% as.data.frame()
validation$group <- factor(validation_group$group, levels = c("Control", "Sepsis"))

methods <- c('nb', 'svmRadialWeights', 'rf', 'kknn', 'adaboost', 'LogitBoost', 'cancerclass')
tuneGrid <- list(
  nb = expand.grid(fL = seq(0, 2, 0.5), usekernel = TRUE, adjust = seq(0.5, 1.5, 0.25)), 
  svmRadialWeights = expand.grid(sigma = seq(0.01, 0.05, 0.01), C = c(1, 3, 5, 10, 20), Weight = c(0.1, 0.5, 1, 2, 3, 5, 10)), 
  rf = expand.grid(mtry = 1:(ncol(training)-1)), 
  kknn = expand.grid(kmax = c(5, 7, 9, 11, 13), distance = 2 , kernel = 'optimal'), 
  adaboost = expand.grid(nIter = seq(50, 250, 50) , method= c('Adaboost.M1', 'Real adaboost')), 
  LogitBoost = expand.grid(nIter = seq(1, 101, 10))
)
tunectrl <- trainControl(method = "repeatedcv", number = 10, classProbs = T)

ml_res <- lapply(methods, function(m) {
  print(m)
  if (m == "cancerclass") {
    pdata <- data.frame(class = training$group, row.names = rownames(training), sample = rownames(training))
    phenoData <- new("AnnotatedDataFrame", data = pdata)
    exp.train <- ExpressionSet(assayData = t(training[, -ncol(training)]), phenoData = phenoData)
    predictor_cc <- cancerclass::fit(exp.train, class = "class", method = "welch.test")
    model.tune <- predictor_cc
  } else {
    model.tune <- train(group ~ .,
                        data = training, 
                        method = m, 
                        trControl = tunectrl,
                        tuneGrid = tuneGrid[[m]]
    )
  }
  return(model.tune)
}
) %>% rlang::set_names(., c('NB', 'SVM', 'RF', 'KKNN', 'AdaBoost', 'LogitBoost', 'Cancerclass'))


dat_lolli <- data.frame(
  AUC = ml_auc, 
  Method = rownames(ml_auc)
) %>% 
  dplyr::arrange(AUC) %>% 
  dplyr::mutate(Method = factor(Method, levels = Method))

color <- c('#aacd89','#f4cf72','#df7971','#94c6df','#60a980','#ef9366','#9d6eba')

p_auc_lolli <- ggplot(dat_lolli, aes(x = Method, y = AUC, color = Method)) +
  geom_segment(aes(xend = Method, yend = 0)) +
  geom_point(size = 6) +
  scale_color_manual(values = color) +
  coord_flip() +
  theme_classic2() +
  guides(color = "none") + 
  annotate("text", x = c(1:nrow(dat_lolli)), y = c(dat_lolli$AUC + 0.05), 
           label = round(dat_lolli$AUC, 2), 
           color = color, size = 4, angle = 0, fontface="bold", hjust=0)


ggsave('./output/auc_lollipop.pdf', p_auc_lolli, height = 7, width = 8)


best_model <- as.character(dat_lolli$Method)[which.max(dat_lolli$AUC)]
model_prob <- predict(ml_res[[best_model]], validation[, -ncol(validation)], type = "prob")
dat_roc <- data.frame(group = validation$group, value = model_prob$Sepsis)
best_roc <- roc(group ~ value, 
                data = dat_roc, 
                auc = T, 
                ci = T)

dat_roc_cutoff <- cutoff::roc(dat_roc$value, dat_roc$group)

best_roc_plot <- data.frame(specificity = best_roc$specificities,
                            sensitivity = best_roc$sensitivities) %>%
  dplyr::arrange(desc(specificity), sensitivity)

p_best_roc <- ggplot(best_roc_plot, aes(1 - specificity, sensitivity)) +
  geom_line(color = '#4DBBD5') +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  geom_area(fill = '#4DBBD5', alpha = 0.2) +
  geom_point(data = dat_roc_cutoff,
             aes(x = 1 - specificity, y = sensitivity),
             color = '#4DBBD5') +
  ggrepel::geom_text_repel(
    data = dat_roc_cutoff,
    aes(
      x = 1 - specificity,
      y = sensitivity,
      label = paste0(
        round(cutoff, 3),
        ' (',
        round(1 - specificity, 3),
        ',',
        round(sensitivity, 3),
        ')'
      )
    ),
    color = '#4DBBD5'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC = ',
      round(best_roc$auc, 3),
      ' (',
      round(best_roc$ci[1], 3),
      '-',
      round(best_roc$ci[3], 3),
      ')'
    ),
    x = 0.8,
    y = 0.1,
    color = '#4DBBD5'
  ) +
  theme_bw() +
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')

ggsave('./output/best_roc.pdf', p_best_roc, height = 8, width = 8)
