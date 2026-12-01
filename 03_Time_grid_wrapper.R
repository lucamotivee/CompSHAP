###BUILD SHARED TIME GRID##

## Shared time grid — capped at Fine-Gray cause 1's max event time (23.39)
grid_max <- min(max(fg_cause1$uftime), 
                max(fg_cause2$uftime), 
                max(crsf_fit$time.interest))
#filters out which is the limiting time point and uses that as a boarder
#caps to the smallest of those maxima
#here: 23.3922


## clinically interpretable spacing  e.g. every 0.5 years
shared_grid <- seq(0, grid_max, by = 0.5)


#GENERIC STEP FUNCTION INTERPOLATOR
#########
interpolate_cif <- function(native_times, native_cif, target_times) {
  stepfun_cif <- stepfun(native_times, c(0, native_cif))  # CIF(0) = 0 by definition
  stepfun_cif(target_times)
}

#

#FINE-GREY WRAPPER
#######
## predict.crr() returns one CIF column per observation when newdata has
## multiple rows (pred[, 1] = native times, pred[, -1] = one column per obs).
fg_wrapper <- function(model, newdata, times, cause) {
  pred <- predict(model, cov1 = as.matrix(newdata))
  native_times <- pred[, 1]
  cif_matrix   <- pred[, -1, drop = FALSE]  

  result <- apply(cif_matrix, 2, function(col) {
    interpolate_cif(native_times, col, times)
  })

  if (length(times) == 1) as.numeric(result) else t(result)
}


## test on a single observation 
fg_wrapper(fg_cause1, cov_matrix[1, , drop = FALSE], shared_grid, cause = 1)

## multi-row test
fg_wrapper(fg_cause1, as.data.frame(cov_matrix[1:5, ]), 5, cause = 1)


#CRSF Wrapper
####
## predict()$cif is [n_obs x n_native_times x n_causes]; drops to a matrix
## when nrow(newdata) == 1, so branch on whether the cause slice still has dims.
crsf_wrapper <- function(model, newdata, times, cause) {
  pred <- predict(model, newdata = newdata)
  native_times <- pred$time.interest
  cif_slice    <- pred$cif[, , cause]

  if (is.null(dim(cif_slice))) {
    ## single row -> vector over native_times
    interpolate_cif(native_times, cif_slice, times)
  } else {
    ## multi-row -> matrix [n_obs x n_native_times]
    result <- apply(cif_slice, 1, function(row) {
      interpolate_cif(native_times, row, times)
    })
    if (length(times) == 1) as.numeric(result) else t(result)
  }
}

## test
crsf_wrapper(crsf_fit, follic[1, ], shared_grid, cause = 1)

## multi-row test
crsf_wrapper(crsf_fit, follic[1:5, ], 5, cause = 1)

#Sanity check
plot(shared_grid, fg_wrapper(fg_cause1, cov_matrix[1,,drop=FALSE], shared_grid, 1),
     type = "s", col = "blue", ylim = c(0,1), ylab = "CIF", xlab = "Time")
lines(shared_grid, crsf_wrapper(crsf_fit, follic[1,], shared_grid, 1),
      type = "s", col = "red")
legend("topleft", legend = c("Fine-Gray", "CRSF"), col = c("blue","red"), lty = 1)

#####CheckoChecko#####
fg_vals   <- fg_wrapper(fg_cause1, cov_matrix[1,,drop=FALSE], shared_grid, 1)
crsf_vals <- crsf_wrapper(crsf_fit, follic[1,], shared_grid, 1)
mean(abs(fg_vals - crsf_vals))
max(abs(fg_vals - crsf_vals))

#mean absolute difference = 0.017 on average the two models
#differ by less than 2 percentage point during the follow up

#max absolute difference = 0..049


check_patients <- 1:10
diffs <- sapply(check_patients, function(i) {
  fg_vals   <- fg_wrapper(fg_cause1, cov_matrix[i,,drop=FALSE], shared_grid, 1)
  crsf_vals <- crsf_wrapper(crsf_fit, follic[i,], shared_grid, 1)
  mean(abs(fg_vals - crsf_vals))
})
summary(diffs)
#this gives evidence for an outlier

diffs_named <- setNames(diffs, check_patients)
sort(diffs_named, decreasing = TRUE)

outlier_id <- names(sort(diffs_named, decreasing = TRUE))[1]
follic[as.numeric(outlier_id), ]

plot(shared_grid, fg_wrapper(fg_cause1, cov_matrix[as.numeric(outlier_id),,drop=FALSE], shared_grid, 1),
     type = "s", col = "blue", ylim = c(0,1))
lines(shared_grid, crsf_wrapper(crsf_fit, follic[as.numeric(outlier_id), ], shared_grid, 1),
      type = "s", col = "red")


follic[as.numeric(outlier_id), ]
#8 -> patient has longest follow-up time in the entire dataset
#was there during the whole follow up time
# Fine-grey extrapolates here smoothly via parametric link function
# CRSF relies on which terminal tree nodes this patients cov profile lands in
# CRSF have noisier tranjectories in sparse regions
# fine-greys potentially over-confident extrapolation

