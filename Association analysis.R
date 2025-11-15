
# load the packages
library(tidyverse)
library(lubridate)
library(reshape2)
library(ggplot2)
library(lme4)
library(splines)

# preliminary analysis#### 
# Regression analysis for the association between temperature and inflammation-related proteins


proteins <- protein_all[,c(4:368)]

colnames(proteins) <- gsub('-','_',colnames(proteins))
colnames(protein_all) <- gsub('-','_',colnames(protein_all))

result_temp_protein <- matrix(NA,ncol = 4,nrow = ncol(proteins))
colnames(result_temp_protein) <- c('protein','beta','se','pvalue')
k <- 1
covar <- 'temp+ch24aldy+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

# protein specific analysis
for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_protein <- as.data.frame(result_temp_protein)
result_temp_lag0 <- result_temp_protein
#mod <- lmer(IL2~temp+ch24aldy+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),REML = TRUE,data=protein_all)
#summary(mod)

sum(result_temp_protein$pvalue<0.05)

# adjsut p value for multiple comparison

result_temp_protein$p_adj <- p.adjust(result_temp_protein$pvalue,method = 'fdr')

sum(result_temp_protein$p_adj<0.05)



# analysis for temp_lag1 

covar <- 'temp_lag1+ch24aldy+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
k <- 1

result_temp_protein <- matrix(NA,ncol = 4,nrow = ncol(proteins))
colnames(result_temp_protein) <- c('protein','beta','se','pvalue')

for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_lag1 <- as.data.frame(result_temp_protein)
result_temp_lag1$p.adj <- p.adjust(result_temp_lag1$pvalue,method = 'fdr')


# calculate for cumulative lag 0-4 

protein_all$temp_lag04 <- apply(protein_all[,c('temp','temp_lag1','temp_lag2','temp_lag3','temp_lag4')],1,mean)


covar <- 'temp_lag04+ch24aldy+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
k <- 1

result_temp_protein <- matrix(NA,ncol = 4,nrow = ncol(proteins))
colnames(result_temp_protein) <- c('protein','beta','se','pvalue')

for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_lag04 <- as.data.frame(result_temp_protein)
result_temp_lag04$p.adj <- p.adjust(result_temp_lag04$pvalue,method = 'fdr')

sum(result_temp_lag04$p.adj<0.05)


# cummulative lag for 0-7

protein_all$temp_lag07 <- apply(protein_all[,c('temp','temp_lag1','temp_lag2','temp_lag3','temp_lag4','temp_lag5','temp_lag6','temp_lag7')],1,mean)

covar <- 'temp_lag07+ch24aldy+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
k <- 1

result_temp_protein <- matrix(NA,ncol = 4,nrow = ncol(proteins))
colnames(result_temp_protein) <- c('protein','beta','se','pvalue')

for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_lag07 <-  as.data.frame(result_temp_protein)
result_temp_lag07$p.adj <- p.adjust(result_temp_lag07$pvalue,method = 'fdr')

sum(result_temp_lag07$p.adj<0.05)


# check the linearity of the association ####

result_linearity <- matrix(NA,ncol = 2,nrow = ncol(proteins))
colnames(result_linearity) <- c('protein','p_nonlinear')

covar <- 'temp_lag04+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

covar_nl <- 'ns(temp_lag04,k=3)+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla_linear <- as.formula(paste(x,'~',covar,sep = ''))
  fmla_nonlinear <- as.formula(paste(x,'~',covar_nl,sep = ''))
  model_linear <- lmer(fmla_linear,data = protein_all)
  model_nonlinear <- lmer(fmla_nonlinear,data = protein_all)
  p_results <- anova(model_linear,model_nonlinear)
  result_linearity[k,1] <- x
  result_linearity[k,2] <- p_results[,8][2]
    k <- k+1
}

result_linearity <- as.data.frame(result_linearity)
sum(result_linearity$p_nonlinear<0.05) # 83 proteins has p for nonlinear <0.05, consider to apply the DLNM approach


# visualize the picture

mod <- lmer(IL18.int~ns(temp_lag04,k=3)+ns(time)+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr),data = protein_temp_long)
library(ggeffects)
library(tidyverse)
library(ggplot2)
library(grid)
ggeffect(mod,terms = 'temp_lag04') %>% plot() 


# inverse transform the data  ####

head(proteins)

# check the normality for NPX values
results.test <- data.frame()
for(i in 1:length(proteins)){	
  norm.test <- ks.test(proteins[,i], 'pnorm')
  results.normKS.stat <- as.data.frame(norm.test$statistic)
  results.normKS.p <- as.data.frame(norm.test$p.value)
  results.norm <- cbind(results.normKS.stat,results.normKS.p)
  names(results.norm) <- c("statistic","pvalue")
  results.norm$test <- "Kolmogorov-Smirnov"
  results.norm
 # results.norm$Protein <- protname$Protein_biomarker[i]
  results.test <- rbind(results.test,results.norm)
}

results.test$protein <- colnames(proteins)

results.test$normality <- ifelse(results.test$pvalue<=0.05,'non-normal','normal')
table(results.test$normality)
#non-normal 
# 365

library(FRGEpistasis)

# use inverse normal transformation 

 protein_all$id <- paste(protein_all$idnr,protein_all$phase,sep = '_') # 48 duplication observations
protein_all <- protein_all[!duplicated(protein_all$id),]

names(protein_all)[4:368] <- paste(names(protein_all)[4:368],'raw',sep = '.')

rownames(protein_all) <- protein_all$id

prot.int <- list()
for (i in colnames(protein_all)[4:368]){
  x <- protein_all[,i]
  print(head(x))
  prot <- x
  c <- 3/8
  prot.int[[i]] <- rankTransPheno(prot,c)
}

int.all <- as.data.frame(do.call(rbind,prot.int))
int.all <- t(int.all)
int.all <- as.data.frame(int.all)
rownames(int.all) <- rownames(protein_all)

names(int.all) <- gsub(x = names(int.all), pattern = "raw", replacement = "int")

int.all <- int.all %>%  # add the id column
  add_column(id = rownames(int.all),
             .before = "IL2.int")


# add the transformed to the dataset

protein_all <- merge(protein_all,
                     int.all,by = 'id',all.x = T)



# check the missing vaules in the covariates 
summary(protein_all$smoke_24)
summary(protein_all$vacc_1st)
summary(protein_all$vacc_2nd)
summary(protein_all$vacc_3rd)
table(protein_all$season,useNA = 'always')
table(protein_all$covid,useNA = 'always')

protein_all <- merge(protein_all,
                     BAMSE[,c('idnr','q24ifdat')],
                     by='idnr',all.x = T)

protein_all$time <- difftime(protein_all$date_blood,protein_all$q24ifdat)
protein_all$time <- as.numeric(protein_all$time)

protein_all$vacc_1st[is.na(protein_all$vacc_1st)] <- 0
protein_all$vacc_2nd[is.na(protein_all$vacc_2nd)] <- 0
protein_all$vacc_3rd[is.na(protein_all$vacc_3rd)] <- 0
protein_all$covid[is.na(protein_all$covid)] <- 0




## DLNM analysis ##### 
library(dlnm)
protein_all$temp_lag0 <- protein_all$temp

range <- round(range(protein_all$temp,na.rm=T),0)
tmedian <- median(protein_all$temp,na.rm=T)
percentiles <- quantile(protein_all$temp,c(50,5,10,90,95)/100,na.rm = T)

# define the matrix for exposure
xx.temp.lag1 <- as.matrix(protein_all[,c("temp_lag0",'temp_lag1')])
colnames(xx.temp.lag1) <- c('lag0','lag1')
# define the knots for lag and exposure
varknots <- equalknots(protein_all$temp,fun = 'bs',df=3,degree = 2)
#lagknots <- logknots(6,2)

# generate the crossbasis 
cbtemp.lag1 <- crossbasis(x = xx.temp.lag1,lag = 1,argvar = list(fun='bs',knots=varknots),arglag=list('lin'))

# fit the linear mixed-effect model
mtemp_lag1 <- lmer(IL2.int~cbtemp.lag1+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)

# predict at certain value
ptemp_lag1 <- crosspred(cbtemp.lag1,mtemp_lag1,cen = 3.7,at=-9.50,cumul = T)

#plot(ptemp_lag7, xlab="Temperature", zlab="RR", theta=200, phi=40, lphi=30,
#     main="3D graph of temperature effect")

#plot(ptemp_lag1,'slices',type='p',cex=1.5,var=8,ci='bars') ### specfic lag effects

plot(ptemp_lag1,'overall') # exposure response curve

ptemp_lag1$cumfit
ptemp_lag1$cumse
df.residual(mtemp_lag1)

p <- 2*pt(-abs(a/b),d)


# DLNM protein-specific cold effect ####
proteins <- protein_all[,397:761]

res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))

# lag01 

colnames(res_cold_proteins) <- c('p','est','se','pvalue')
covar <- 'cbtemp.lag1+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag1,mymodel,cen = 8.8,at=-9.50,cumul = T)
  a <- mypredict$cumfit[2]
  b <- mypredict$cumse[2]
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}
View(res_cold_proteins)

res_cold_lag01 <- res_cold_proteins
res_cold_lag01$p.adj <- p.adjust(res_cold_lag01$pvalue,method = 'fdr')


write.csv(res_cold_lag01,file = 'result_cold_lag01_99vs50.csv')


# effect of lag04 
# define the matrix for exposure
xx.temp.lag4 <- as.matrix(protein_all[,c("temp_lag0",'temp_lag1','temp_lag2','temp_lag3','temp_lag4')])
#colnames(xx.temp.lag1) <- c('lag0','lag1')
# define the knots for lag and exposure
varknots <- equalknots(protein_all$temp,fun = 'bs',df=3,degree = 2)
lagknots <- logknots(4,2)

# generate the crossbasis 
cbtemp.lag4 <- crossbasis(x = xx.temp.lag4,lag = 4,argvar = list(fun='bs',knots=varknots),arglag = list(fun='poly',degree=2))
covar <- 'cbtemp.lag4+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag4,mymodel,cen = 8.8,at=-9.50,cumul = T)
  a <- mypredict$cumfit[5]
  b <- mypredict$cumse[5]
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

View(res_cold_proteins)
res_cold_lag04 <- res_cold_proteins
res_cold_lag04$p_adj <- p.adjust(res_cold_lag04$pvalue,method = 'fdr')

write.csv(res_cold_lag04,file = 'result_cold_lag04_99vs50.csv')

# effect of lag07 
xx.temp.lag7 <- as.matrix(protein_all[,c("temp_lag0",'temp_lag1','temp_lag2','temp_lag3','temp_lag4','temp_lag5','temp_lag6','temp_lag7')])
#colnames(xx.temp.lag1) <- c('lag0','lag1')
# define the knots for lag and exposure
varknots <- equalknots(protein_all$temp,fun = 'bs',df=3,degree = 2)
lagknots <- logknots(7,2)

cbtemp.lag7 <- crossbasis(x = xx.temp.lag7,lag = 7,argvar = list(fun='bs',knots=varknots),arglag = list(fun='poly',degree=2))
covar <- 'cbtemp.lag7+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag7,mymodel,cen = 8.8,at=-9.50,cumul = T)
  a <- mypredict$cumfit[8]
  b <- mypredict$cumse[8]
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_cold_lag07 <- res_cold_proteins
res_cold_lag07$p_adj <- p.adjust(res_cold_lag07$pvalue,method = 'fdr')

write.csv(res_cold_lag07,file = 'result_cold_lag07_99vs50.csv')

## model without distributed lag #### 
covar <- 'temp_lag0+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_lag0 <-  as.data.frame(result_temp_protein)
result_temp_lag0$p.adj <- p.adjust(result_temp_lag0$pvalue,method = 'fdr')

sum(result_temp_lag0$p.adj<0.05)

protein_sig <- result_temp_lag0$protein[result_temp_lag0$p.adj<0.05]
sum(protein_sig%in%p_nonlinear) 

write.csv(result_temp_lag0,file = 'result_temp_lag0.csv')

covar <- "temp_lag04+no2_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)"
for (k in 1:ncol(proteins)){
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_temp_protein[k,1] <- x
  result_temp_protein[k,2] <- est
  result_temp_protein[k,3] <- se
  result_temp_protein[k,4] <- pvalue
  k <- k+1
}

result_temp_lag04 <- as.data.frame(result_temp_protein)
result_temp_lag04$p.adj <- p.adjust(result_temp_lag04$pvalue,method = 'fdr')
sum(result_temp_lag04$p.adj<0.05)

write.csv(result_temp_lag04,file = 'result_temp_lag04_adjno2.csv')


## selected protein analysis in DLNM ######
# NFACT
res_cold_lag01$p[res_cold_lag01$p.adj<0.05]

xx.temp.lag7 <- as.matrix(protein_all[,c("temp_lag0",'temp_lag1','temp_lag2','temp_lag3','temp_lag4','temp_lag5','temp_lag6','temp_lag7')])
#colnames(xx.temp.lag1) <- c('lag0','lag1')
# define the knots for lag and exposure
varknots <- equalknots(protein_all$temp,fun = 'bs',df=3,degree = 2)
lagknots <- logknots(7,2)

cbtemp.lag7 <- crossbasis(x = xx.temp.lag7,lag = 7,argvar = list(fun='bs',knots=varknots),arglag = list(fun='poly',degree=2))
covar <- 'cbtemp.lag7+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

mtemp_lag7 <- lmer(NFATC1.int~cbtemp.lag7+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)

# predict at certain value
ptemp_lag1 <- crosspred(cbtemp.lag7,mtemp_lag7,cen = 8.8,at=c(-10:24),cumul = T)

# 3D figure
plot(ptemp_lag1)
# lag-specific effect 
plot(ptemp_lag1,var=-9,'slices',cex=1.5,col='blue',ci.arg=list(col=grey(0.7)),xlab='Lag days',ylab='coef (95%CI)',main='Lag-specific effects of Low temperature')
# exposure response curve 
 plot(ptemp_lag1,lag=0,cex=1.5,col='blue')

# PRDX5.int
 mtemp_lag7 <- lmer(PRDX5.int~cbtemp.lag7+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)
 
 ptemp_lag1 <- crosspred(cbtemp.lag7,mtemp_lag7,cen = 8.8,at=c(-10:24),cumul = T)
 
 plot(ptemp_lag1)
 
 plot(ptemp_lag1,var=-9,'slices',cex=1.5,col='blue',ci.arg=list(col=grey(0.7)),xlab='Lag days',ylab='coef (95%CI)',main='Lag-specific effects of Low temperature')
 
 plot(ptemp_lag1,lag=0,cex=1.5,col='blue')
 
 
 
 
 # SCGB1A1.int
 
 mtemp_lag7 <- lmer(SCGB1A1.int~cbtemp.lag7+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)
 
 ptemp_lag1 <- crosspred(cbtemp.lag7,mtemp_lag7,cen = 8.8,at=c(-10:24),cumul = T)
 
 plot(ptemp_lag1) 
 plot(ptemp_lag1,var=-10,'slices',cex=1.5,col='blue',ci.arg=list(col=grey(0.7)),xlab='Lag days',ylab='coef (95%CI)',main='Lag-specific effects of Low temperature')
 plot(ptemp_lag1,lag=0,cex=1.5,col='blue')
 
 
 # IL18.int

 mtemp_lag7 <- lmer(IL18.int~cbtemp.lag7+log(time)+BMI_24+smoke_24+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)
 
 ptemp_lag1 <- crosspred(cbtemp.lag7,mtemp_lag7,cen = 8.8,at=c(-10:24),cumul = T)
 
 plot(ptemp_lag1) 
 plot(ptemp_lag1,var=-10,'slices',cex=1.5,col='blue',ci.arg=list(col=grey(0.7)),xlab='Lag days',ylab='coef (95%CI)',main='Lag-specific effects of Low temperature')
 plot(ptemp_lag1,lag=0,cex=1.5,col='blue')
 
 
 
 # DLNM air pollution effect ####
 daily_ap$date <- as.Date(daily_ap$date)
 protein_all <- merge(protein_all,
                      daily_ap[,c(1,7:37)],
                      by.x = 'date_blood',by.y = 'date',all.x = T)
 
 summary(daily_ap$pm25_lag0)
 summary(protein_all$pm25_lag0)
 hist(protein_all$pm25_lag0)
 # Lag01 for PM2.5
 
 xx.pm25.lag01 <- as.matrix(protein_all[,c('pm25_lag0','pm25_lag1')])
 
 colnames(xx.pm25.lag01) <- c('lag0','lag1')
 
 cbpm25.lag1 <- crossbasis(x=xx.pm25.lag01,lag=1,argvar = list('lin'),arglag = list(fun='integer'))
 
 covar <- 'cbpm25.lag1+ns(temp_lag0,k=3)+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 res_pm25_proteins <- as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(res_pm25_proteins) <- c('p','est','se','pvalue')
 
#model <- lmer(IL2.int~cbpm25.lag1+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)
 
# ppm25_lag1 <- crosspred(cbpm25.lag1,model,cen = 0,at=2,cumul = T)

 protein_all$pm25_lag01 <- apply(protein_all[,c('pm25_lag0','pm25_lag1')],1,mean)
 
# model for DLNM
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   mypredict <- crosspred(cbpm25.lag1,mymodel,cen = 0,at=2,cumul = T)
   a <- mypredict$cumfit[2]
   b <- mypredict$cumse[2]
   df <- df.residual(mymodel)
   p <-  2*pt(-abs(a/b),d)
   res_pm25_proteins[k,1] <- x
   res_pm25_proteins[k,2] <- a
   res_pm25_proteins[k,3] <- b
   res_pm25_proteins[k,4] <- 2*pt(-abs(a/b),d)
   k <- k+1
 }
  res_pm25_proteins$padj <- p.adjust(res_pm25_proteins$pvalue,method = 'fdr')

# model for LMER
 covar <- 'pm25_lag01+ns(temp_lag0)+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 result_pm25_protein <- as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(result_pm25_protein) <- c('p','est','se','pvalue')
for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  est <- coef(summary(mymodel))[2,1]
  se <- coef(summary(mymodel))[2,2]
  pvalue <- parameters::p_value(mymodel)[2,2]
  result_pm25_protein[k,1] <- x
  result_pm25_protein[k,2] <- est
  result_pm25_protein[k,3] <- se
  result_pm25_protein[k,4] <- pvalue
  k <- k+1
}

result_pm25_protein$padj <- p.adjust(result_pm25_protein$pvalue,method = 'fdr')

write.csv(result_pm25_protein,file = 'result_pm25_nodlnm_adjtemp.csv')

write.csv(result_pm25_protein,file = 'result_pm25_nodlnm.csv')
write.csv(res_pm25_proteins,file = 'result_pm25_dlnm.csv')

 
 
 # check the NFACT 
 xx.pm25.lag07 <- as.matrix(protein_all[,c('pm25_lag0','pm25_lag1','pm25_lag2','pm25_lag3','pm25_lag4','pm25_lag5','pm25_lag6','pm25_lag7')])
 
 cbpm25.lag07 <- crossbasis(x=xx.pm25.lag07,lag=7,argvar = list('lin'),arglag = list(fun='ns'))
 

 mymodel <- lmer(NFATC1.int~cbpm25.lag07+ns(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr),data = protein_all)

 ppm25_lag7 <- crosspred(cbpm25.lag07,mymodel,cen = 0,at=c(0:20),cumul = T)
 
 # 3D figure
 plot(ppm25_lag7)
 # lag-specific effect 
 plot(ppm25_lag7,var=2,'slices',cex=1.5,col='blue',ci.arg=list(col=grey(0.7)),xlab='Lag days',ylab='coef (95%CI)',main='Lag-specific effects of Low temperature')
 # exposure response curve 
 plot(ppm25_lag7,lag=0,cex=1.5,col='blue')
 
 
 ### Lag01 for PM10
 
 protein_all$pm10_lag01 <- apply(protein_all[,c('pm10_lag0','pm10_lag1')],1,mean)

 covar <- 'pm10_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 result_pm10_protein <- as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(result_pm10_protein) <- c('p','est','se','pvalue')
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   est <- coef(summary(mymodel))[2,1]
   se <- coef(summary(mymodel))[2,2]
   pvalue <- parameters::p_value(mymodel)[2,2]
   result_pm10_protein[k,1] <- x
   result_pm10_protein[k,2] <- est
   result_pm10_protein[k,3] <- se
   result_pm10_protein[k,4] <- pvalue
   k <- k+1
 }

 result_pm10_protein$padj <- p.adjust(result_pm10_protein$pvalue,method = 'fdr')
 write.csv(result_pm10_protein,file = 'result_pm10_protein.csv')
   
 ## Lag01 for NO2
 
 protein_all$no2_lag01 <- apply(protein_all[,c('no2_lag0','no2_lag1')],1,mean)
 
 covar <- 'no2_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 result_no2_protein <- as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(result_no2_protein) <- c('p','est','se','pvalue')
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   est <- coef(summary(mymodel))[2,1]
   se <- coef(summary(mymodel))[2,2]
   pvalue <- parameters::p_value(mymodel)[2,2]
   result_no2_protein[k,1] <- x
   result_no2_protein[k,2] <- est
   result_no2_protein[k,3] <- se
   result_no2_protein[k,4] <- pvalue
   k <- k+1
 }
 
 result_no2_protein$padj <- p.adjust(result_no2_protein$pvalue,method = 'fdr')
 write.csv(result_no2_protein,file = 'result_no2_nodlnm.csv')
 
 ## Lag01 for NOx
 protein_all$nox_lag01 <- apply(protein_all[,c('nox_lag0','nox_lag1')],1,mean)
 
 covar <- 'nox_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 result_nox_protein <- as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(result_nox_protein) <- c('p','est','se','pvalue')
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   est <- coef(summary(mymodel))[2,1]
   se <- coef(summary(mymodel))[2,2]
   pvalue <- parameters::p_value(mymodel)[2,2]
   result_nox_protein[k,1] <- x
   result_nox_protein[k,2] <- est
   result_nox_protein[k,3] <- se
   result_nox_protein[k,4] <- pvalue
   k <- k+1
 }
 
 result_nox_protein$padj <- p.adjust(result_nox_protein$pvalue,method = 'fdr')
 View(result_nox_protein) 
  
 write.csv(result_nox_protein,file = 'result_nox_nodlnm.csv')
 
 
 
 ### cold effect using Massimo's code########
 # not adjust for air pollution 
 cbtemp.lag01 <- crossbasis(protein_all$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))
 
  covar <- 'cbtemp.lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid_combined+season+(1|idnr)'
 
 res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(res_cold_proteins) <- c('p','est','se','pvalue')
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
   a <- mypredict$allfit
   b <- mypredict$allse
   df <- df.residual(mymodel)
   p <-  2*pt(-abs(a/b),d)
   res_cold_proteins[k,1] <- x
   res_cold_proteins[k,2] <- a
   res_cold_proteins[k,3] <- b
   res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
   k <- k+1
 }
 
 res_cold_lag01_noadj <- res_cold_proteins
 res_cold_lag01_noadj$p.adj <- p.adjust(res_cold_lag01_noadj$pvalue,method = 'fdr')
 
 
 sum(res_cold_lag01_noadj$p.adj<0.05)

 
 
 # adjusting for PM2.5
 
 protein_all$temp_lag01_pct <- ntile(protein_all$temp_lag01,100)
  res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 
 cbtemp.lag01 <- crossbasis(protein_temp_long$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))
 
 
 colnames(res_cold_proteins) <- c('p','est','se','pvalue')
 covar <- 'cbtemp.lag01+pm25_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_temp_long)
   mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
   a <- mypredict$allfit
   b <- mypredict$allse
   df <- df.residual(mymodel)
   p <-  2*pt(-abs(a/b),d)
   res_cold_proteins[k,1] <- x
   res_cold_proteins[k,2] <- a
   res_cold_proteins[k,3] <- b
   res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
   k <- k+1
 }
 
 res_cold_lag01_adjpm25 <- res_cold_proteins
 
 colnames(res_cold_lag01_adjpm25) <- c('p','est','se','pvalue')
 res_cold_lag01_adjpm25$p.adj <- p.adjust(res_cold_lag01_adjpm25$pvalue,method = 'fdr')
 
 
 # adjusting for NO2
 
 res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(res_cold_proteins) <- c('p','est','se','pvalue')
 
 covar <- 'cbtemp.lag01+no2_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
   a <- mypredict$allfit
   b <- mypredict$allse
   df <- df.residual(mymodel)
   p <-  2*pt(-abs(a/b),d)
   res_cold_proteins[k,1] <- x
   res_cold_proteins[k,2] <- a
   res_cold_proteins[k,3] <- b
   res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
   k <- k+1
 }
 
 res_cold_lag01_adjno2 <- res_cold_proteins
 res_cold_lag01_adjno2$p.adj <- p.adjust(res_cold_lag01_adjno2$pvalue,method = 'fdr')
 
 
# sensitivity analysis 1 adjust for rh ##### 
 
 res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(res_cold_proteins) <- c('p','est','se','pvalue')
 
 covar <- 'cbtemp.lag01+rh_lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'
 
 for (k in 1:ncol(proteins)) {
   x <- colnames(proteins)[k]
   fmla <- as.formula(paste(x,'~',covar,sep = ''))
   mymodel <- lmer(fmla,data = protein_all)
   mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
   a <- mypredict$allfit
   b <- mypredict$allse
   df <- df.residual(mymodel)
   p <-  2*pt(-abs(a/b),d)
   res_cold_proteins[k,1] <- x
   res_cold_proteins[k,2] <- a
   res_cold_proteins[k,3] <- b
   res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
   k <- k+1
 }
 
 res_cold_lag01_adjrh <- res_cold_proteins
 res_cold_lag01_adjrh$p.adj <- p.adjust(res_cold_lag01_adjrh$pvalue,method = 'fdr')
 
# sensitivity analysis 2 using lag0-4 ####
 
 res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
 colnames(res_cold_proteins) <- c('p','est','se','pvalue')
 
 
 protein_all$temp_lag04_pct <- ntile(protein_all$temp_lag04,100)
 cbtemp.lag04 <- crossbasis(protein_all$temp_lag04_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))
 
covar <- 'cbtemp.lag04+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag04,mymodel,cen = 50,at=1)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}
 
res_cold_lag04_noadj <- res_cold_proteins
res_cold_lag04_noadj$p.adj <- p.adjust(res_cold_lag04_noadj$pvalue,method = 'fdr')




# export results ####

write.csv(res_cold_lag01_noadj,file = 'res_cold_lag01_noadj.csv')
write.csv(res_cold_lag01_adjpm25,file = 'res_cold_lag01_adjpm25.csv')
write.csv(res_cold_lag01_adjno2,file = 'res_cold_lag01_adjno2.csv')
write.csv(res_cold_lag01_adjrh,file = 'res_cold_lag01_adjrh.csv')
write.csv(res_cold_lag04_noadj,file = 'res_cold_lag04_noadj.csv')

# sensitivity analysis 3 adjust for phase ##### 

res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
colnames(res_cold_proteins) <- c('p','est','se','pvalue')

covar <- 'cbtemp.lag01+factor(phase)+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_cold_lag01_adjphase <- res_cold_proteins
res_cold_lag01_adjphase$p.adj <- p.adjust(res_cold_lag01_adjphase$pvalue,method = 'fdr')

View(res_cold_lag01_adjphase)

sum(res_cold_lag01_adjphase$p.adj<0.05)


# sensitivity analysis 4 only include phase 1 and phase 2 ####
protein_p12 <- subset(protein_all,protein_all$phase%in%c('A1','A2'))

res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
colnames(res_cold_proteins) <- c('p','est','se','pvalue')


cbtemp.lag01 <- crossbasis(protein_p12$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))


covar <- 'cbtemp.lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_p12)
  mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_cold_lag01_phase12 <- res_cold_proteins
res_cold_lag01_phase12$p.adj <- p.adjust(res_cold_lag01_phase12$pvalue,method = 'fdr')
View(res_cold_lag01_phase12)


# sensitivity analysis 5 only including phase 2 and phase 3 ########
## sensitivity analysis only include phase 1 and phase 2
protein_p23 <- subset(protein_all,protein_all$phase%in%c('A2','A3'))

res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
colnames(res_cold_proteins) <- c('p','est','se','pvalue')


cbtemp.lag01 <- crossbasis(protein_p23$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))


covar <- 'cbtemp.lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_p23)
  mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_cold_lag01_phase23 <- res_cold_proteins
res_cold_lag01_phase23$p.adj <- p.adjust(res_cold_lag01_phase23$pvalue,method = 'fdr')
View(res_cold_lag01_phase23)


# sensitivity analysis6  random slope #### 
cbtemp.lag01 <- crossbasis(protein_all$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))

covar <- 'cbtemp.lag01+age+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1+time|idnr)'

res_cold_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
colnames(res_cold_proteins) <- c('p','est','se','pvalue')

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=1)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_cold_proteins[k,1] <- x
  res_cold_proteins[k,2] <- a
  res_cold_proteins[k,3] <- b
  res_cold_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_cold_lag01_randomslope <- res_cold_proteins
View(res_cold_lag01_randomslope)
res_cold_lag01_randomslope$p.adj <- p.adjust(res_cold_lag01_randomslope$pvalue,method = 'fdr')


# test the heat effect ####### 

res_heat_proteins <-as.data.frame(matrix(NA,ncol=4,nrow = ncol(proteins)))
colnames(res_heat_proteins) <- c('p','est','se','pvalue')

cbtemp.lag01 <- crossbasis(protein_all$temp_lag01_pct,lag = 0,argvar = list(fun='ns',knots=c(25,50,75)))


covar <- 'cbtemp.lag01+log(time)+weekday+vacc_1st+vacc_2nd+vacc_3rd+covid+season+(1|idnr)'

for (k in 1:ncol(proteins)) {
  x <- colnames(proteins)[k]
  fmla <- as.formula(paste(x,'~',covar,sep = ''))
  mymodel <- lmer(fmla,data = protein_all)
  mypredict <- crosspred(cbtemp.lag01,mymodel,cen = 50,at=99)
  a <- mypredict$allfit
  b <- mypredict$allse
  df <- df.residual(mymodel)
  p <-  2*pt(-abs(a/b),d)
  res_heat_proteins[k,1] <- x
  res_heat_proteins[k,2] <- a
  res_heat_proteins[k,3] <- b
  res_heat_proteins[k,4] <- 2*pt(-abs(a/b),d)
  k <- k+1
}

res_heat_lag01_noadj <- res_heat_proteins
res_heat_lag01_noadj$p.adj <- p.adjust(res_heat_lag01_noadj$pvalue,method='fdr')


write.csv(res_heat_lag01_noadj,file = 'res_heat_lag01.csv')


# check the overlap between cold and heat effect ####

protein_sig_heat <- res_heat_lag01_noadj$p[res_heat_lag01_noadj$p.adj<0.05]
protein_sig_cold <- res_cold_lag01_noadj$p[res_cold_lag01_noadj$p.adj<0.05]

protein_inter <- intersect(protein_sig_cold,protein_sig_heat)
# for the significant proteins, make the distribution plot by boxplot
for (p in protein_inter){
  plot <- ggplot(data = protein_all, aes(x = phase, y = !!sym(p))) + geom_boxplot()
  ggsave(plot = plot, file = paste0(p, '_boxplot_phase.tiff'), width = 5, height = 5, dpi = 300, units = 'in', compression = 'lzw')
}







