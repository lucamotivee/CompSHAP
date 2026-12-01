## Fitting CRSF to Follic ####
################################
library(randomForestSRC)

## use the same reduced covariate set as Fine-Gray 
## Multivariate competing risks call: Surv(time, status) with status coded
## 0 = censored, 1 = relapse, 2 = death, matching Fine-Gray's cencode/failcode

crsf_fit <- rfsrc(   
  Surv(time, status) ~ age + hgb + clinstg + ch,
  data      = follic,
  ntree     = 1000,
  nodesize  = 15,      # default suggested by package for surv
  splitrule = "logrankCR", 
  importance = TRUE,
  seed      = -1   
)

print(crsf_fit)

## native time grid the forest predicts on
head(crsf_fit$time.interest)
length(crsf_fit$time.interest)
#no clean timegrid, own native grid, 150 unique observed event times



## predicted CIF for both causes, first observation
## dimensions: [n.obs, n.times, n.causes]
crsf_fit$cif[1, , ]

## quick sanity plot: CIF over time for obs 1, both causes
matplot(
  crsf_fit$time.interest,
  crsf_fit$cif[1, , ],
  type = "l", lty = 1, lwd = 2,
  xlab = "Time", ylab = "CIF",
  main = "Predicted CIF, observation 1"
)
legend("topleft", legend = c("Cause 1 (relapse)", "Cause 2 (death)"),
       col = 1:2, lty = 1, lwd = 2)

