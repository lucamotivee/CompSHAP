# =============================================================================
# Predictive performance and calibration of ALL four approaches under the SAME
# yardstick: the IPCW Brier score for the CIF of Schoop, Beyersmann, Schumacher &
# Binder (2011).  Persons with the competing event stay in the score with observed
# value 0 for the cause under consideration and full weight 1/G(t-).
#
#   Fine-Gray (one fit per cause) | CRSF | naive cause-specific Cox (other event
#   censored, prediction 1 - S(t)) | covariate-free Aalen-Johansen benchmark
#
# - repeated 5-fold cross-validation (n_rep repetitions)/ all numbers are based on
#   out-of-fold predictions
# - pointwise 95% confidence bands and confidence intervals use patients as the unit
#   (per-patient contributions averaged over the repetitions)
# - calibration in the mean: mean predicted CIF over all patients versus the
#   Aalen-Johansen estimate (all data), per cause and time
# - additivity: sum of the two cause-specific probabilities versus the all-cause
#   event probability 1 - KM(time to any event)
#
# Depends on: 01_Fitted_FineGray.R, 02_Fitted_CRSF.R, 03_Time_grid_wrapper.R
# Output: brier_scores.csv, brier_summary.csv, calibration_curves.csv,
#   calibration_summary.csv, additivity_sums.csv, brier_curves.png, calibration_mean.png
# =============================================================================
base <- "."
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(survival); library(cmprsk); library(randomForestSRC); library(dplyr); library(tidyr); library(ggplot2) })

n_folds <- 5
n_rep   <- 10
eval_times <- shared_grid[shared_grid > 0]
tau     <- max(shared_grid)
delta_t <- diff(shared_grid)[1]
n       <- nrow(follic)
models  <- c("Fine-Gray", "CRSF", "Naive Cox", "Aalen-Johansen")
cox_all <- as.data.frame(cov_matrix); cox_all$time <- follic$time

# ---- censoring distribution (Kaplan-Meier, censoring is the "event") ---------
sf_cens <- survfit(Surv(follic$time, follic$status == 0) ~ 1)
G_at <- function(t, left = FALSE) {
  idx <- findInterval(if (left) t - 1e-10 else t, sf_cens$time)
  ifelse(idx == 0, 1, sf_cens$surv[pmax(idx, 1)])
}
cat(sprintf("Censoring survival at tau = %.0f: G = %.3f\n", tau, G_at(tau)))

# ---- per-patient weighted squared error [n x length(eval_times)] ----------------
err_matrix <- function(pred, cause) {
  t_i <- follic$time; d_i <- follic$status; G_left <- G_at(t_i, left = TRUE)
  sapply(seq_along(eval_times), function(j) {
    s  <- eval_times[j]
    ev <- as.numeric(t_i <= s & d_i == cause)
    w  <- ifelse(t_i <= s & d_i != 0, 1 / G_left, ifelse(t_i > s, 1 / G_at(s), 0))
    (ev - pred[, j])^2 * w
  })
}

# ---- naive Cox CIF proxy 1 - S(t) from the Breslow baseline hazard -------------
naive_pred <- function(train, test, cause) {
  d <- cox_all; d$ev <- as.integer(follic$status == cause)
  fit <- coxph(Surv(time, ev) ~ age + hgb + clinstg + chY, data = d[train, ])
  bh  <- basehaz(fit, centered = FALSE); H0 <- stepfun(bh$time, c(0, bh$hazard))
  lp  <- as.numeric(cov_matrix[test, names(coef(fit)), drop = FALSE] %*% coef(fit))
  1 - exp(-outer(exp(lp), H0(eval_times)))
}

# ---- containers ----------------------------------------------------------------
zero <- function() matrix(0, n, length(eval_times))
err_sum  <- lapply(models, function(m) list(`1` = zero(), `2` = zero())); names(err_sum) <- models
mean_pred_sum <- lapply(models, function(m) list(`1` = numeric(length(eval_times)), `2` = numeric(length(eval_times)))); names(mean_pred_sum) <- models
ibs_rep  <- list()

for (r in seq_len(n_rep)) {
  set.seed(2026 + r)
  fold_id <- sample(rep(seq_len(n_folds), length.out = n))
  P <- lapply(models, function(m) list(`1` = zero(), `2` = zero())); names(P) <- models
  for (k in seq_len(n_folds)) {
    tr <- which(fold_id != k); te <- which(fold_id == k)
    for (cause in 1:2) {
      cc <- as.character(cause)
      fg <- crr(ftime = follic$time[tr], fstatus = follic$status[tr], cov1 = cov_matrix[tr, ], failcode = cause, cencode = 0)
      P[["Fine-Gray"]][[cc]][te, ] <- fg_wrapper(fg, as.data.frame(cov_matrix[te, ]), eval_times, cause = cause)
      P[["Naive Cox"]][[cc]][te, ] <- naive_pred(tr, te, cause)
    }
    fit_k <- rfsrc(Surv(time, status) ~ age + hgb + clinstg + ch, data = follic[tr, ], ntree = 1000, nodesize = 15,
                   splitrule = "logrankCR", importance = "none", seed = -(1000 + 10 * r + k))
    ci <- cuminc(follic$time[tr], follic$status[tr], cencode = 0)
    for (cause in 1:2) {
      cc <- as.character(cause)
      P[["CRSF"]][[cc]][te, ] <- crsf_wrapper(fit_k, follic[te, c("age", "hgb", "clinstg", "ch")], eval_times, cause = cause)
      est <- ci[[paste("1", cause)]]
      P[["Aalen-Johansen"]][[cc]][te, ] <- matrix(interpolate_cif(est$time, est$est, eval_times), length(te), length(eval_times), byrow = TRUE)
    }
  }
  for (m in models) for (cc in c("1", "2")) {
    E <- err_matrix(P[[m]][[cc]], as.integer(cc))
    err_sum[[m]][[cc]]       <- err_sum[[m]][[cc]] + E / n_rep
    mean_pred_sum[[m]][[cc]] <- mean_pred_sum[[m]][[cc]] + colMeans(P[[m]][[cc]]) / n_rep
    ibs_rep[[length(ibs_rep) + 1]] <- data.frame(model = m, cause = as.integer(cc), rep = r, ibs = sum(colMeans(E)) * delta_t / tau)
  }
  cat(sprintf("repetition %d / %d done\n", r, n_rep))
}
ibs_rep <- bind_rows(ibs_rep)

# ---- Brier curves, differences to the benchmark, integrated Brier score ----------
curve_rows <- list(); sum_rows <- list()
for (cc in c("1", "2")) {
  E_aj <- err_sum[["Aalen-Johansen"]][[cc]]
  d_aj <- rowSums(E_aj) * delta_t / tau
  for (m in models) {
    E <- err_sum[[m]][[cc]]
    d <- rowSums(E) * delta_t / tau
    curve_rows[[length(curve_rows) + 1]] <- data.frame(
      model = m, cause = as.integer(cc), time = eval_times,
      brier = colMeans(E), se = apply(E, 2, sd) / sqrt(n),
      diff_to_AJ = colMeans(E - E_aj), diff_se = apply(E - E_aj, 2, sd) / sqrt(n))
    rr <- ibs_rep %>% filter(model == m, cause == as.integer(cc))
    dd <- d - d_aj
    sum_rows[[length(sum_rows) + 1]] <- data.frame(
      model = m, cause = as.integer(cc), ibs = mean(d),
      ci_low = mean(d) - 1.96 * sd(d) / sqrt(n), ci_high = mean(d) + 1.96 * sd(d) / sqrt(n),
      ibs_min_rep = min(rr$ibs), ibs_max_rep = max(rr$ibs),
      diff_to_AJ = mean(dd), diff_low = mean(dd) - 1.96 * sd(dd) / sqrt(n), diff_high = mean(dd) + 1.96 * sd(dd) / sqrt(n),
      rel_reduction = 1 - mean(d) / mean(d_aj))
  }
}
curves <- bind_rows(curve_rows); summ <- bind_rows(sum_rows)
write.csv(curves, file.path(base, "brier_scores.csv"), row.names = FALSE)
write.csv(summ,   file.path(base, "brier_summary.csv"), row.names = FALSE)
cat("\nIntegrated Brier score over [0, tau], ", n_rep, " x ", n_folds, "-fold CV (95% CI over patients):\n", sep = "")
print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)

# ---- calibration in the mean ---------------------------------------------------------
ci_all <- cuminc(follic$time, follic$status, cencode = 0)
ref <- lapply(1:2, function(cause) { est <- ci_all[[paste("1", cause)]]; interpolate_cif(est$time, est$est, eval_times) })
cal <- bind_rows(lapply(models, function(m) bind_rows(lapply(1:2, function(cause)
  data.frame(model = m, cause = cause, time = eval_times, mean_pred = mean_pred_sum[[m]][[as.character(cause)]], reference_AJ = ref[[cause]])))))
write.csv(cal, file.path(base, "calibration_curves.csv"), row.names = FALSE)
cal_sum <- cal %>% group_by(model, cause) %>%
  summarise(ICE = sum(abs(mean_pred - reference_AJ)) * delta_t / tau,
            diff_t5  = mean_pred[time == 5]  - reference_AJ[time == 5],
            diff_t10 = mean_pred[time == 10] - reference_AJ[time == 10],
            diff_t15 = mean_pred[time == 15] - reference_AJ[time == 15],
            diff_t23 = mean_pred[time == 23] - reference_AJ[time == 23], .groups = "drop")
write.csv(cal_sum, file.path(base, "calibration_summary.csv"), row.names = FALSE)
cat("\nCalibration in the mean (mean predicted CIF minus Aalen-Johansen; ICE = integrated absolute difference):\n")
print(as.data.frame(cal_sum %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- additivity: sum over the two causes versus the all-cause event probability ------
km_all <- survfit(Surv(follic$time, follic$status > 0) ~ 1)
allc <- 1 - summary(km_all, times = c(5, 10, 15, 23), extend = TRUE)$surv
add <- bind_rows(lapply(models, function(m) data.frame(model = m, time = c(5, 10, 15, 23),
  sum_of_causes = sapply(c(5, 10, 15, 23), function(t) { j <- which(eval_times == t); mean_pred_sum[[m]][["1"]][j] + mean_pred_sum[[m]][["2"]][j] }),
  all_cause_KM = allc)))
write.csv(add, file.path(base, "additivity_sums.csv"), row.names = FALSE)
cat("\nSum of the two cause-specific probabilities vs. all-cause event probability (1 - KM):\n")
print(as.data.frame(add %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- figures: see 06b_Brier_figures.R  ---------------------
source(file.path(base, "06b_Brier_figures.R"))
