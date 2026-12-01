## Fitting Fine-Gray to Follic ####
################################
## run all scripts with the repository folder as working directory
library(cmprsk)
library(randomForestSRC)  # for the follic dataset

data(follic, package = "randomForestSRC")

## follic status coding: 0 = censored, 1 = relapse, 2 = death
## covariates: age, hgb, clinstg, ch, rt

## Build covariate matrix (drop intercept, drop original factors after expansion)
cov_matrix <- model.matrix(~ age + hgb + clinstg + ch, data = follic)[, -1]
#rt cannot be used because it only has one level (no variation)
#-1 drops the intercept column that gets added by default


#we have to fit one model per cause
## Fine-Gray for cause 1 (relapse)
fg_cause1 <- crr(       
  ftime   = follic$time, 
  fstatus = follic$status, 
  cov1    = cov_matrix, 
  failcode = 1, 
  cencode  = 0 
)

## Fine-Gray for cause 2 (death without relapse)
fg_cause2 <- crr(
  ftime   = follic$time,
  fstatus = follic$status,
  cov1    = cov_matrix,
  failcode = 2,
  cencode  = 0
)

## sanity checks
summary(fg_cause1)
summary(fg_cause2)

## Predicted CIF for cause 1, first observation, over model's native time grid
cif1_native <- predict(fg_cause1, cov1 = cov_matrix[1, , drop = FALSE])
head(cif1_native)
#native timegrid is irregular


#age seems to be a string predictor for both causes
#clinstg matters strongly for relapse but not for death
#ch reduces relapse risk but is not significant on death (Y is reference)
#hgb seems to be uninteresting

table(follic$status)
#more events of 1 (relapse), less for 2 -> that explains wider
#confidence intervals

