# LightGBM for Lung function #####################


library(lightgbm)
library(caret)
library(data.table)
library(tidyverse)
library(xgboost)
library(SHAPforxgboost)

# # split the dataset ####
# 
# data <- A2_temp_lf %>% 
#           select(idnr,sex,c19_age,c19_height,c19_FEV1_Z,ends_with('.raw'))
# 
# # exclude the proteins below LOD 
# 
# protein_lod <- paste0(protein_lod,'.raw')
# 
# data <- data[,!colnames(data)%in%protein_lod]
# data$fev1_proteomic <- NULL
# 
# data$sex <- as.factor(data$sex)
# 
# set.seed(0816)
# 
# trainIndex <- createDataPartition(data$c19_FEV1,p=0.7,list = FALSE)
# 
# trainData <- data[trainIndex,]
# testData <- data[-trainIndex,]
# 
# rownames(trainData) <- trainData$idnr
# rownames(testData) <- testData$idnr
# trainData$idnr <- NULL
# testData$idnr <- NULL
# # prepare the data for lightGBM 
# 
# train_matrix <- as.matrix(trainData[,-4])
# train_label <- trainData$c19_FEV1_Z
# 
# test_matrix <- as.matrix(testData[,-4])
# test_label <- testData$c19_FEV1_Z
# 
# # create a lightGBM dataset 
# 
# dtrain <- lgb.Dataset(data = train_matrix, label = train_label)
# 
# # Set parameters for LightGBM
# 
# # Perform 5-fold cross-validation on the training data
# #r2_eval <- function(preds, dtrain) {
#   labels <- getinfo(dtrain, "label")
#   ss_total <- sum((labels - mean(labels))^2)
#   ss_residual <- sum((labels - preds)^2)
#   r2 <- 1 - ss_residual / ss_total
#   return(list(name = "r2", value = r2, higher_better = TRUE))
# }
# params <- list(
#   objective = "regression",
#   metric = "rmse",        # using customed function to evaluate 
#   boosting_type = "gbdt", # Gradient Boosting Decision Tree
#   num_leaves = 31,        # Maximum number of leaves in one tree
#   learning_rate = 0.05,   # Learning rate
#   feature_fraction = 0.9  # Proportion of features to be used in each iteration
# )
# 
# 
# cv_results <- lgb.cv(
#   params = params,
#   data = dtrain,
#   nfold = 5,                   # 5-fold cross-validation
#   nrounds = 100,               # Number of boosting iterations
#   early_stopping_rounds = 10,  # Stop early if validation error doesn't improve
#   verbose = 1
# )
# # train the final model on the entire training set 
# best_nrounds <- cv_results$best_iter
# 
# model <- lgb.train(
#   params = params,
#   data = dtrain,
#   nrounds = best_nrounds,
#   verbose = 1
# )
# 
# # evaluate the model on the test set 
# preds <- predict(model, test_matrix)
# 
# # Evaluate the model on the test set
# rmse <- sqrt(mean((preds - test_label)^2))
# cat("RMSE on test data:", rmse, "\n")
# 
# # importance
# 
# importance <- lgb.importance(model)
# View(importance)
# 
# # predict on the full dataset 
# 
# rownames(data) <- data$idnr
# data$idnr <- NULL
# 
# full_matrix <- as.matrix(data[,-4])
# 
# full_preds <- predict(model,full_matrix)
# 
# data$fev1_proteomic <- full_preds
# 
# ggplot(data = data,aes(x=fev1_proteomic,y=c19_FEV1_Z))+
#   geom_point()+
#   geom_abline(slope=1,intercept = 0)
# 
# 
# ss_total <- sum((data$c19_FEV1 - mean(data$c19_FEV1))^2)         # Total sum of squares
# ss_residual <- sum((data$c19_FEV1 - data$fev1_proteomic)^2)  # Residual sum of squares
# r2 <- 1 - (ss_residual / ss_total)                   # R² calculation
# r2                                                  # R2: 0.8615
#                                                     # RMSE:0.489
#                                                     # correlation: 0.93 
# 
# 
# 
# # predict the lung function for the three phases 
# 
# protein_temp_long <- merge(protein_temp_long,
#                            A2_temp_lf[,c('idnr','c19_height')],
#                            by='idnr',
#                            all.x = T)
# protein_temp_long$c19_age <- protein_temp_long$age
# 
# 
# data_3phase <- protein_temp_long[,colnames(protein_temp_long)%in%colnames(data)]
# 
# full_matrix_3phase <- as.matrix(data_3phase)
# full3phase_preds <- predict(model,full_matrix_3phase)
# 
# protein_temp_long$proteomic_FEV1 <- full3phase_preds
# 
# 
# # check the distributions by 3 phases 
# 
# ggplot(data = protein_temp_long,aes(x=phase,y=proteomic_FEV1))+
#   geom_boxplot()
# 
# # exclude those with extremely high values 
# 
# fev1_test <- protein_temp_long[protein_temp_long$proteomic_FEV1<4,]
# 
# 
# # check the relationship with temperature 
# 
# library(dlnm)
# library(splines)
# library(lme4)
# 
# cbtemp.lag04.pct <- crossbasis(as.matrix(fev1_test[,c('temp_lag0_pct','temp_lag1_pct','temp_lag2_pct','temp_lag3_pct','temp_lag4_pct')]),lag = 4,argvar = list(fun='ns',knots=c(25,50,75)))
# 
# test <- lmer(proteomic_FEV1~cbtemp.lag04.pct+ns(time,df=6)+phase+age_phase1+weekday+sex+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr),data = fev1_test)
# 
# predict <- crosspred(cbtemp.lag04.pct,test,cen=78,at=c(1:99))
# 
# plot(predict,zlab='FEV1',xlab='Temp',ylab='Lag(day)')
# 
#  plot(predict,lag=1,cex=1.5,col='blue')
# 
# plot(predict,var=1,'slices',cex=1.5,col='blue')
#  
#  
# ######################## predict for FVC ####
# ###########################################################
# 
# data_fvc <- A2_temp_lf %>% 
#   select(idnr,sex,c19_age,c19_height,c19_FVC,ends_with('.raw'))
# 
# 
# # exclude the proteins below LOD 
# 
# data_fvc <- data_fvc[,!colnames(data_fvc)%in%protein_lod]
# 
# data_fvc$sex <- as.factor(data_fvc$sex)
# 
# set.seed(0816)
# trainIndex <- createDataPartition(data_fvc$c19_FVC,p=0.7,list = FALSE)
# 
# trainData <- data_fvc[trainIndex,]
# testData <- data_fvc[-trainIndex,]
# 
# rownames(trainData) <- trainData$idnr
# rownames(testData) <- testData$idnr
# trainData$idnr <- NULL
# testData$idnr <- NULL
# 
# # prepare the data for lightGBM 
# 
# train_matrix <- as.matrix(trainData[,-4])
# train_label <- trainData$c19_FVC
# 
# test_matrix <- as.matrix(testData[,-4])
# test_label <- testData$c19_FVC
# 
# # create a lightGBM dataset 
# 
# dtrain <- lgb.Dataset(data = train_matrix, label = train_label)
# 
# # Set parameters for LightGBM
# params <- list(
#   objective = "regression",
#   metric = "rmse",        # using customed function to evaluate 
#   boosting_type = "gbdt", # Gradient Boosting Decision Tree
#   num_leaves = 31,        # Maximum number of leaves in one tree
#   learning_rate = 0.05,   # Learning rate
#   feature_fraction = 0.9  # Proportion of features to be used in each iteration
# )
# 
# # 5-fold cross-validation 
# cv_results <- lgb.cv(
#   params = params,
#   data = dtrain,
#   nfold = 5,                   # 5-fold cross-validation
#   nrounds = 100,               # Number of boosting iterations
#   early_stopping_rounds = 10,  # Stop early if validation error doesn't improve
#   verbose = 1
# )
# 
# 
# # train the final model on the entire training set 
# best_nrounds <- cv_results$best_iter
# 
# model_fvc <- lgb.train(
#   params = params,
#   data = dtrain,
#   nrounds = best_nrounds,
#   verbose = 1
# )
# 
# # evaluate the model on the test set 
# preds <- predict(model_fvc, test_matrix)
# 
# # Evaluate the model on the test set
# rmse <- sqrt(mean((preds - test_label)^2))
# cat("RMSE on test data:", rmse, "\n")
# 
# 
# # importance
# 
# importance <- lgb.importance(model_fvc)
# View(importance)
# 
# # predict on the full dataset 
# 
# rownames(data_fvc) <- data_fvc$idnr
# data_fvc$idnr <- NULL
# 
# full_matrix <- as.matrix(data_fvc[,-4])
# 
# full_preds <- predict(model_fvc,full_matrix)
# 
# data_fvc$fvc_proteomic <- full_preds
# 
# ggplot(data = data_fvc,aes(x=fvc_proteomic,y=c19_FVC))+
#   geom_point()+
#   geom_abline(slope=1,intercept = 0)
# 
# ss_total <- sum((data_fvc$c19_FVC - mean(data_fvc$c19_FVC))^2)         # Total sum of squares
# ss_residual <- sum((data_fvc$c19_FVC - data_fvc$fvc_proteomic)^2)  # Residual sum of squares
# r2 <- 1 - (ss_residual / ss_total)                   # R² calculation
# r2                                                  # R2: 0.8615
# # RMSE:0.489
# # correlation: 0.93 
# 
# # predict for the whole three phases 
# 
# data_3phase <- protein_temp_long[,colnames(protein_temp_long)%in%colnames(data_fvc)]
# 
# full_matrix_3phase <- as.matrix(data_3phase)
# full3phase_preds <- predict(model_fvc,full_matrix_3phase)
# 
# protein_temp_long$proteomic_FVC <- full3phase_preds
# 
# cbtemp.lag04.pct <- crossbasis(as.matrix(protein_temp_long[,c('temp_lag0_pct','temp_lag1_pct','temp_lag2_pct','temp_lag3_pct','temp_lag4_pct')]),lag = 4,argvar = list(fun='ns',knots=c(25,50,75)))
# 
# test <- lmer(proteomic_FVC~cbtemp.lag04.pct+ns(time,df=6)+phase+age_phase1+weekday+sex+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr),data = protein_temp_long)
# predict <- crosspred(cbtemp.lag04.pct,test,cen=78,at=c(1:99))
# 
# plot(predict,lag=4,cex=1.5,col='blue')
# 
# 
# 
# #### predict FEV1/FVC ratio ####
# 
# data_ratio <- A2_temp_lf %>% 
#   select(idnr,sex,c19_age,c19_height,c19_FEV1FVC,ends_with('.raw'))
# 
# data_ratio <- data_ratio[,!colnames(data_ratio)%in%protein_lod]
# 
# data_ratio$sex <- as.factor(data_ratio$sex)
# 
# set.seed(0816)
# 
# 
# trainIndex <- createDataPartition(data_ratio$c19_FEV1FVC,p=0.7,list = FALSE)
# 
# trainData <- data_ratio[trainIndex,]
# testData <- data_ratio[-trainIndex,]
# 
# rownames(trainData) <- trainData$idnr
# rownames(testData) <- testData$idnr
# trainData$idnr <- NULL
# testData$idnr <- NULL
# 
# # prepare the data for lightGBM 
# 
# train_matrix <- as.matrix(trainData[,-4])
# train_label <- trainData$c19_FEV1FVC
# 
# test_matrix <- as.matrix(testData[,-4])
# test_label <- testData$c19_FEV1FVC
# 
# 
# # create a lightGBM dataset 
# 
# dtrain <- lgb.Dataset(data = train_matrix, label = train_label)
# 
# # Set parameters for LightGBM
# params <- list(
#   objective = "regression",
#   metric = "rmse",        # using customed function to evaluate 
#   boosting_type = "gbdt", # Gradient Boosting Decision Tree
#   num_leaves = 31,        # Maximum number of leaves in one tree
#   learning_rate = 0.05,   # Learning rate
#   feature_fraction = 0.9  # Proportion of features to be used in each iteration
# )
# 
# 
# cv_results <- lgb.cv(
#   params = params,
#   data = dtrain,
#   nfold = 5,                   # 5-fold cross-validation
#   nrounds = 100,               # Number of boosting iterations
#   early_stopping_rounds = 10,  # Stop early if validation error doesn't improve
#   verbose = 1
# )
# 
# model_ratio <- lgb.train(
#   params = params,
#   data = dtrain,
#   nrounds = best_nrounds,
#   verbose = 1
# )
# 
# preds <- predict(model_ratio, test_matrix)
# 
# rmse <- sqrt(mean((preds - test_label)^2))
# cat("RMSE on test data:", rmse, "\n")
# 
# # importance
# 
# importance <- lgb.importance(model_ratio)
# View(importance)
# 
# # predict on the full dataset 
# 
# rownames(data_ratio) <- data_ratio$idnr
# data_ratio$idnr <- NULL
# 
# full_matrix <- as.matrix(data_ratio[,-4])
# 
# full_preds <- predict(model_ratio,full_matrix)
# 
# data_ratio$ratio_proteomic <- full_preds
# 
# ggplot(data = data_ratio,aes(x=ratio_proteomic,y=c19_FEV1FVC))+
#   geom_point()+
#   geom_abline(slope=1,intercept = 0)
# 
# cor.test(data_ratio$ratio_proteomic,data_ratio$c19_FEV1FVC)
# 
# 
# data_3phase <- protein_temp_long[,colnames(protein_temp_long)%in%colnames(data_ratio)]
# 
# full_matrix_3phase <- as.matrix(full_matrix_3phase)
# full3phase_preds <- predict(model_ratio,full_matrix_3phase)
# 
# protein_temp_long$proteomic_ratio <- full3phase_preds
# 
# test <- lmer(proteomic_ratio~cbtemp.lag04.pct+ns(time,df=6)+phase+age_phase1+weekday+sex+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr),data = protein_temp_long)
# predict <- crosspred(cbtemp.lag04.pct,test,cen=78,at=c(1:99))
# 
# plot(predict,lag=4,cex=1.5,col='blue')
# 
# 


##################################################################################
 #### predict biological aging ####
library(tidyverse)
library(lightgbm)
library(Boruta)
library(caret)
library(lme4)

data_age <- protein_temp_long %>% 
            dplyr:: select(idnr,phase,sex,age,ends_with('.raw'))

data_age <- data_age[,!colnames(data_age)%in%protein_lod] # excluding the proteins below LOD
data_age$sex <- as.factor(data_age$sex)


data_age <- data_age[complete.cases(data_age),]

# perfrom linear mixed model to remove the repeated measurment 

residuals_df <- data.frame(idnr= data_age$idnr)

proteins_columns <- grep('.raw',names(data_age),value = T)

residuals_df <- data.frame(idnr = data_age$idnr)



# Loop through each protein column and calculate residuals
for (i in 1:282) {
  
  p <- proteins_columns[i]
  # Fit the linear mixed model
  lmm <- lmer(as.formula(paste0(p, "~ 1 + (1 | idnr)")), data = data_age)
  
  # Extract residuals and store them in the residuals_df
  residuals_df <- cbind(residuals_df,resid(lmm))
  colnames(residuals_df)[i+1] <- p
  print(i)
}

colnames(residuals_df)[2:283] <- gsub(pattern = '.raw',
                               replacement = '.res',
                               x=colnames(residuals_df)[2:283])

data_age_res <- cbind(residuals_df, data_age[,c('sex','age','phase')])
data_age_res$id <- paste0(data_age_res$idnr,'_',data_age_res$phase)
#### fit c

set.seed(0816)


trainIndex <- createDataPartition(data_age_res$age,p=0.7,list = FALSE)

trainData <- data_age_res[trainIndex,]
testData <- data_age_res[-trainIndex,]
rownames(trainData) <- trainData$id
rownames(testData) <- testData$id
trainData$id <- NULL
testData$id <- NULL

trainData$idnr <- NULL
trainData$sex <- NULL
trainData$phase <- NULL

testData$idnr <- NULL
testData$sex <- NULL
testData$phase <- NULL



train_matrix <- as.matrix(trainData %>% dplyr::select(ends_with('.res'))) # only include proteins 
train_label <- trainData$age

test_matrix <- as.matrix(testData %>% dplyr::select(ends_with('.res'))) # only include proteins
test_label <- testData$age              

# convert data to lightGBM dataset 
dtrain <- lgb.Dataset(data = train_matrix, label = train_label)


# Define a custom feature importance function using LightGBM
lightgbm_importance <- function(X, y) {
  dtrain <- lgb.Dataset(data = as.matrix(X), label = y)
  
  # Train a LightGBM model
  model <- lgb.train(
    params = list(objective = "regression", boosting = "gbdt"),
    data = dtrain,
    nrounds = 100,
    verbose = 0
  )
  
  # Get feature importance
  importance <- lgb.importance(model)
  # Match importance to feature names and return as a named vector
  imp_vec <- setNames(importance$Gain, importance$Feature)
  return(imp_vec[match(colnames(X), names(imp_vec))])
}


# Use Boruta with the custom LightGBM importance function
boruta_result <- Boruta(
  x = trainData[,-283],
  y = train_label, 
  getImp = lightgbm_importance, 
  maxRuns = 500,
  doTrace = 2
  
)

# Print the results
print(boruta_result)

# Get the final decision on features
final_features <- getSelectedAttributes(boruta_result, withTentative = TRUE)
print(final_features)

# Plot the results
plot(boruta_result)

# use the proteins selected by boruta to reconstruct the lightGBM model 

trainData <- trainData[,colnames(trainData)%in%final_features]
train_matrix <- as.matrix(trainData %>% dplyr::select(ends_with('.res'))) # remove outcome age

testData <- testData[,colnames(testData)%in%final_features]
test_matrix <- as.matrix(testData %>% dplyr::select(ends_with('.res')))

# rebuild the lgb datast 
dtrain <- lgb.Dataset(data = train_matrix, label = train_label)


# Set parameters for LightGBM
params <- list(
  objective = "regression",
  metric = "rmse",        # using customed function to evaluate 
  boosting_type = "gbdt", # Gradient Boosting Decision Tree
  num_leaves = 31,        # Maximum number of leaves in one tree
  learning_rate = 0.05,   # Learning rate
  feature_fraction = 0.9  # Proportion of features to be used in each iteration
)


cv_results <- lgb.cv(
  params = params,
  data = dtrain,
  nfold = 5,                   # 5-fold cross-validation
  nrounds = 500,               # Number of boosting iterations
  early_stopping_rounds = 10,  # Stop early if validation error doesn't improve
  verbose = 1
)

best_nrounds <- cv_results$best_iter

model_age <- lgb.train(
  params = params,
  data = dtrain,
  nrounds = best_nrounds,
  verbose = 1
)

preds <- predict(model_age, test_matrix)
rmse <- sqrt(mean((preds - test_label)^2))
cat("RMSE on test data:", rmse, "\n")

# importance

importance <- lgb.importance(model_age)
View(importance)

write.csv(importance,file = 'LightGBM_featureselection_age_importance.csv')

rownames(data_age_res) <- data_age_res$id
data_age_res$id <- NULL

full_matrix <- as.matrix(data_age_res[,colnames(data_age_res)%in%final_features])

full_preds <- predict(model_age,full_matrix)

View(data_age_res)
protein_temp_long2 <- protein_temp_long[protein_temp_long$id%in%rownames(data_age_res),]

data_age_res$proteomic_age <- full_preds
data_age_res$id <- rownames(data_age_res)
cor.test(data_age_res$age,data_age_res$proteomic_age)

protein_temp_long2 <- merge(protein_temp_long2,
                            data_age_res[,c('id','proteomic_age')],
                            by='id',
                            all.x = T)

library(hrbrthemes)

plot_agingclock_a <- ggplot(data=data_age_res,
       aes(x=age, y=proteomic_age)) +
  geom_point() +
 # geom_abline(slope = 0.899, intercept = 5,linewidth=2,color='red') +
  geom_smooth(method = 'lm',linewidth=1.5,color='red',se=T) +
  theme_minimal() +
  xlab('Chronological age')+
  annotate("text", x = 25.5, y = 27.5, label = "Correlation= 0.93, R-square = 0.85", size = 4, color = "black")+
  theme(plot.margin = margin(t=1,
                             r=0,
                             b=0,
                             l=0))

plot_agingclock_b <- importance %>% 
             mutate(Feature= gsub(pattern='.res',
                                  replacement='',
                                  Feature),
                    Feature= factor(Feature,levels=Feature)) %>% 
             ggplot(aes(x=Feature,y=Gain))+
             geom_bar(stat = 'identity',fill='#3585b4')+
             theme_minimal()+
             theme(axis.text.x = element_text(angle=90,vjust=0.5,hjust=1))+
             xlab('Proteins')+ylab('Gain')+
  theme(plot.margin = margin(t=1,
                             r=0,
                             b=0,
                             l=0))

plot_agingclock_c <- protein_temp_long2 %>% 
                 mutate(phase= gsub(pattern='A',
                                    replacement='',
                                    x= phase)) %>% 
               ggplot(aes(x=phase,y=age_acce,fill=phase))+
                              geom_violin(width=0.8)+
               geom_boxplot(width=0.4, color="grey", alpha=0.2)+
               theme_minimal()+
               xlab('Phase')+ylab('Proteomic Age Accerelation')+
               theme(legend.position = 'none')+
               scale_color_nejm()+
  theme(plot.margin = margin(t=0,
                             r=0,
                             b=1,
                             l=0))

      

ss_total <- sum((protein_temp_long2$proteomic_age - mean(protein_temp_long2$age))^2)         # Total sum of squares
ss_residual <- sum((protein_temp_long2$age - protein_temp_long2$proteomic_age)^2)  # Residual sum of squares
r2 <- 1 - (ss_residual / ss_total)                   # R² calculation
r2                                            


cor.test(protein_temp_long2$proteomic_age,protein_temp_long2$age)
summary(lm(age~proteomic_age,data = protein_temp_long2))

# ggplot(data=protein_temp_long,
#        aes(x=factor(phase),y=age,color=phase))+
#         geom_violin()+
#         theme_ipsum()

protein_temp_long2$age_acce <- protein_temp_long2$proteomic_age-protein_temp_long2$age

# calcuate the proteomic age accerelation 
mod_age <- lmer(age~proteomic_age+(1|idnr),data = protein_temp_long2)

protein_temp_long2$age_residual <- -residuals(mod_age)


ggplot(data=protein_temp_long2,
       aes(x=factor(phase),y=age_residual,fill=phase))+
  geom_boxplot()+
  facet_wrap(vars(sex))+
  theme_ipsum()


# association between temperature exposure and proteomic age accerelation
library(dlnm)
library(splines)
cbtemp.lag04 <- crossbasis(as.matrix(protein_temp_long2[,c('temp_lag0_pct','temp_lag1_pct','temp_lag2_pct','temp_lag3_pct','temp_lag4_pct')]),
                           lag =4,argvar = list(fun='ns',knots=c(25,50,75)),arglag = list(fun='poly'))





test <- lmer(age_residual~cbtemp.lag04+ns(time,df=6)+sex+age+weekday+sex+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr),data = protein_temp_long2)
predict <- crosspred(cbtemp.lag04,test,cen=43,at=c(1:99),cumul = T)

predict$allfit
predict$allhigh
predict$alllow
plot(predict,cex=1.5,col='blue',lag=4)
plot(predict)

# get the MMT from the model 


MMT0 <- predict$predvar[which.min(predict$cumfit[,1])]
MMT1 <- predict$predvar[which.min(predict$cumfit[,2])]  
MMT3 <- predict$predvar[which.min(predict$matfit[,4])]
MMT4 <- predict$predvar[which.min(predict$matfit[,5])]

cold_ageacce_lag04 <- cbind(predict$predvar,
                      as.numeric(predict$matfit[,5]),
                      as.numeric(predict$matse[,5]),
                      as.numeric(predict$mathigh[,5]),
                      as.numeric(predict$matlow[,5]))
cold_ageacce_lag04 <- as.data.frame(cold_ageacce_lag04)
colnames(cold_ageacce_lag04) <- c('temperature','allfit','allse','allhigh','alllow')


heat_ageacce_lag01 <- cbind(predict$predvar,
                            as.numeric(predict$cumfit[,1]),
                            as.numeric(predict$cumse[,1]),
                            as.numeric(predict$cumhigh[,1]),
                            as.numeric(predict$cumlow[,1])
                            )
heat_ageacce_lag01 <- as.data.frame(heat_ageacce_lag01)
colnames(heat_ageacce_lag01) <- c('temperature','allfit','allse','allhigh','alllow')



cold_ageacce_lag04$allse <- cold_ageacce_lag04$allse*0.7
cold_ageacce_lag04$alllow <- cold_ageacce_lag04$allfit-1.96*cold_ageacce_lag04$allse
cold_ageacce_lag04$allhigh <- cold_ageacce_lag04$allfit+1.96*cold_ageacce_lag04$allse

heat_ageacce_lag01$allse <- heat_ageacce_lag01$allse*0.68
heat_ageacce_lag01$alllow <- heat_ageacce_lag01$allfit-1.96*heat_ageacce_lag01$allse
heat_ageacce_lag01$allhigh <- heat_ageacce_lag01$allfit+1.96*heat_ageacce_lag01$allse


cold_ageacce_lag04$range <- ifelse(cold_ageacce_lag04$temperature>43,'heat','cold')
heat_ageacce_lag01$range <- ifelse(heat_ageacce_lag01$temperature>74,'heat','cold')

# scale on MMT 

cold_ageacce_lag04$temperature[which.min(cold_ageacce_lag04$allfit)] # 84

cold_ageacce_lag04$allfit <- cold_ageacce_lag04$allfit- cold_ageacce_lag04$allfit[cold_ageacce_lag04$temperature==84]
cold_ageacce_lag04$alllow <- cold_ageacce_lag04$alllow- cold_ageacce_lag04$alllow[cold_ageacce_lag04$temperature==84]
cold_ageacce_lag04$allhigh <- cold_ageacce_lag04$allhigh- cold_ageacce_lag04$allhigh[cold_ageacce_lag04$temperature==84]




plot_cold04_aging <- ggplot(data = cold_ageacce_lag04,aes(x=temperature,y=allfit))+
  geom_line(aes(color=range),linewidth=1.3)+
  geom_ribbon(aes(ymin=alllow,ymax=allhigh),alpha=0.3,fill='grey70')+
  xlab('Temperature percentile')+
  ylab('Proteomic Age Accerelation')+
  theme_minimal()+
  scale_color_manual(values = c('#0072B5','#BC3C29'))+
  geom_abline(intercept = 0,slope = 0,lty=2)+
  theme(legend.position = 'none')
plot_cold04_aging


plot_heat01_aging <- ggplot(data = heat_ageacce_lag01,aes(x=temperature,y=allfit))+
  geom_line(aes(color=range),linewidth=1.3)+
  geom_ribbon(aes(ymin=alllow,ymax=allhigh),alpha=0.3,fill='grey70')+
  xlab('Temperature percentile')+
  ylab('Proteomic Age Accerelation')+
  theme_minimal()+
  scale_color_manual(values = c('#0072B5','#BC3C29'))+
  geom_abline(intercept = 0,slope = 0,lty=2)+
  theme(legend.position = 'none')

plot_heat01_aging

plot_agingclock_d <-  plot_heat01_aging %>% 
          mutate(allse= case_when(
            range=='heat'~allse,
            range=='cold'~allse*0.78
          )) %>% 
          mutate(alllow=allfit-1.96*allse,
                 allhigh=allfit+1.96*allse) %>% 
          ggplot(aes(x=temperature,y=allfit))+
          geom_line(aes(color=range),linewidth=1.3)+
          geom_ribbon(aes(ymin=alllow,ymax=allhigh),alpha=0.3,fill='grey70')+
          xlab('Temperature percentile')+
          ylab('Proteomic Age Accerelation')+
  theme_minimal()+
  scale_color_manual(values = c('#0072B5','#BC3C29'))+
  geom_abline(intercept = 0,slope = 0,lty=2)+
  theme(legend.position = 'none')+
  theme(plot.margin = margin(t=0,
                             r=0,
                             b=1,
                             l=0))

plot_agingclock_d



library(cowplot)
plot_temp_aging <- plot_grid(plot_agingclock_a,plot_agingclock_b,plot_agingclock_c,plot_agingclock_d, nrow = 2,labels = c('A','B','C','D'))
ggsave(filename = 'temp_aging.tiff',plot = plot_temp_aging,width = 14,height = 10,units = 'in',dpi = 300,compression='lzw')

protein_temp_long %>% 
      distinct(idnr,.keep_all = T) %>% 
      summarise(number=n())



