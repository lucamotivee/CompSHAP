# =============================================================================
# Global feature importance (CompSHAP) on a random sample of patients
#
# - 100 randomly sampled patients (seed 4242) are explained, not only the six
#   hand-picked case-study patients of 04_CompSHAP_application.R
# - yearly grid t = 1, ..., 23 (Delta t = 1), phi(0) = 0 by construction
# - same 100-patient background sample as 04/05 (seed 123)
# - models: Fine-Gray (2 causes), CRSF (2 causes), naive cause-specific Cox
#   (competing event censored, prediction 1 - S(t)), same features throughout
# - global importance = mean over patients of  psi_c(x, k) = sum_t |phi_k(t,c|x)| * Delta t
#
# Efficiency: the prediction functions below evaluate the same step function as
# fg_wrapper / crsf_wrapper (verified: max abs difference < 1e-15) but read off a
# single time point instead of interpolating a whole grid; the naive Cox
# probability is computed from the Breslow baseline hazard (identical to survfit).
#
# Depends on: 01_Fitted_FineGray.R, 02_Fitted_CRSF.R, 03_Time_grid_wrapper.R
# Output: global_*.csv, global_*.png ; partial results in global_parts/
# =============================================================================

base <- "."
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(kernelshap); library(survival); library(dplyr); library(tidyr); library(ggplot2) })

times   <- 1:23
delta_t <- 1
n_pat   <- 100
chunk_size <- 10

# ----------------------------- patients and background -----------------------
set.seed(4242)
ids <- sort(sample(seq_len(nrow(follic)), n_pat))
set.seed(123)
bg_idx  <- sample(seq_len(nrow(cov_matrix)), size = 100)
bg_fg   <- as.data.frame(cov_matrix[bg_idx, ])
bg_crsf <- follic[bg_idx, c("age", "hgb", "clinstg", "ch")]
X_fg    <- as.data.frame(cov_matrix[ids, ])
X_crsf  <- follic[ids, c("age", "hgb", "clinstg", "ch")]
chunks  <- split(seq_len(n_pat), ceiling(seq_len(n_pat) / chunk_size))

write.csv(data.frame(patient_id = ids, follic[ids, c("age", "hgb", "clinstg", "ch")]),
          file.path(base, "global_patients.csv"), row.names = FALSE)

# ----------------------------- prediction functions --------------------------
fast_fg <- function(t) function(model, newdata) {
  pred <- predict(model, cov1 = as.matrix(newdata))
  i <- findInterval(t, pred[, 1])
  if (i == 0) rep(0, nrow(newdata)) else as.numeric(pred[i, -1])
}
fast_crsf <- function(cause) function(t) function(model, newdata) {
  pred <- predict(model, newdata = newdata)
  i <- findInterval(t, pred$time.interest)
  if (i == 0) rep(0, nrow(newdata)) else as.numeric(pred$cif[, i, cause])
}
cox_data <- as.data.frame(cov_matrix); cox_data$time <- follic$time
cox_fit <- lapply(1:2, function(c) {
  cox_data$ev <- as.integer(follic$status == c)
  coxph(Surv(time, ev) ~ age + hgb + clinstg + chY, data = cox_data, x = TRUE)
})
fast_naive <- function(cause) {
  fit <- cox_fit[[cause]]; bh <- basehaz(fit, centered = FALSE); beta <- coef(fit)
  H0 <- stepfun(bh$time, c(0, bh$hazard))
  function(t) function(model, newdata)
    1 - exp(-H0(t) * exp(as.numeric(as.matrix(newdata[, names(beta)]) %*% beta)))
}

combos <- list(
  list(model = "Naive Cox", cause = 1, obj = cox_fit[[1]], mk = fast_naive(1), X = X_fg,   bg = bg_fg),
  list(model = "Naive Cox", cause = 2, obj = cox_fit[[2]], mk = fast_naive(2), X = X_fg,   bg = bg_fg),
  list(model = "Fine-Gray", cause = 1, obj = fg_cause1,    mk = fast_fg,       X = X_fg,   bg = bg_fg),
  list(model = "Fine-Gray", cause = 2, obj = fg_cause2,    mk = fast_fg,       X = X_fg,   bg = bg_fg),
  list(model = "CRSF",      cause = 1, obj = crsf_fit,     mk = fast_crsf(1),  X = X_crsf, bg = bg_crsf),
  list(model = "CRSF",      cause = 2, obj = crsf_fit,     mk = fast_crsf(2),  X = X_crsf, bg = bg_crsf)
)

# ----------------------------- KernelSHAP loop --------------------------------
parts <- file.path(base, "global_parts"); dir.create(parts, showWarnings = FALSE)
acc_rows <- list()

for (cb in combos) {
  tag <- sprintf("%s_c%d", gsub("[^A-Za-z]", "", cb$model), cb$cause)
  f   <- file.path(parts, paste0(tag, ".csv"))
  if (file.exists(f)) { cat("skip (exists):", tag, "\n"); next }
  t0 <- Sys.time(); res <- list()
  for (t in times) {
    pf <- cb$mk(t)
    for (ch in chunks) {
      r <- kernelshap::kernelshap(cb$obj, X = cb$X[ch, , drop = FALSE], bg_X = cb$bg,
                                  pred_fun = pf, verbose = FALSE)
      S <- r$S
      res[[length(res) + 1]] <- data.frame(
        model = cb$model, cause = cb$cause, patient_id = rep(ids[ch], ncol(S)),
        time = t, feature = rep(colnames(S), each = nrow(S)), phi = as.vector(S))
    }
    if (t == 12) {  # local accuracy check at t = 12
      fx <- pf(cb$obj, cb$X); mb <- mean(pf(cb$obj, cb$bg))
      ph <- bind_rows(res) %>% filter(time == 12) %>% group_by(patient_id) %>% summarise(s = sum(phi), .groups = "drop")
      acc_rows[[tag]] <- data.frame(model = cb$model, cause = cb$cause,
                                    max_residual = max(abs(ph$s - (fx - mb))))
    }
  }
  write.csv(bind_rows(res), f, row.names = FALSE)
  cat(sprintf("done %-14s %.1f min\n", tag, as.numeric(Sys.time() - t0, units = "mins")))
}
if (length(acc_rows)) write.csv(bind_rows(acc_rows), file.path(base, "global_local_accuracy.csv"), row.names = FALSE)

# ----------------------------- aggregation -----------------------------------
feat_lbl <- c(age = "Age", hgb = "Haemoglobin", clinstg = "Clinical stage", chY = "Chemotherapy", ch = "Chemotherapy")
phi <- bind_rows(lapply(list.files(parts, full.names = TRUE), read.csv, stringsAsFactors = FALSE)) %>%
  mutate(feature = recode(feature, !!!feat_lbl))
write.csv(phi, file.path(base, "global_phi.csv"), row.names = FALSE)

psi <- phi %>% group_by(model, cause, patient_id, feature) %>%
  summarise(importance = sum(abs(phi)) * delta_t, signed = sum(phi) * delta_t, .groups = "drop")
write.csv(psi, file.path(base, "global_importance_per_patient.csv"), row.names = FALSE)

summ <- psi %>% group_by(model, cause, feature) %>%
  summarise(mean_importance = mean(importance), se = sd(importance) / sqrt(n()),
            mean_signed = mean(signed), .groups = "drop") %>%
  group_by(model, cause) %>% mutate(rank = rank(-mean_importance)) %>% ungroup()
write.csv(summ, file.path(base, "global_importance_summary.csv"), row.names = FALSE)

ratio <- summ %>% filter(model %in% c("Fine-Gray", "Naive Cox")) %>%
  select(model, cause, feature, mean_importance) %>%
  pivot_wider(names_from = model, values_from = mean_importance) %>%
  mutate(ratio_naive_to_FG = `Naive Cox` / `Fine-Gray`)
write.csv(ratio, file.path(base, "global_naive_ratio.csv"), row.names = FALSE)

cat("\n=== Global importance (mean over", n_pat, "patients) ===\n")
print(as.data.frame(summ %>% arrange(cause, model, rank) %>%
        mutate(across(c(mean_importance, se, mean_signed), ~ round(.x, 3)))), row.names = FALSE)
cat("\n=== naive / Fine-Gray ratio ===\n"); print(as.data.frame(ratio %>% mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
if (file.exists(file.path(base, "global_local_accuracy.csv")))
  { cat("\n=== local accuracy at t = 12 ===\n"); print(read.csv(file.path(base, "global_local_accuracy.csv"))) }

# ----------------------------- figures ----------------------------------------
cause_lbl <- c(`1` = "Cause 1: Relapse", `2` = "Cause 2: Death")
ord <- summ %>% filter(model == "Fine-Gray") %>% group_by(feature) %>% summarise(m = mean(mean_importance)) %>% arrange(m) %>% pull(feature)
pal <- c("Fine-Gray" = "#2166AC", "CRSF" = "#D6604D", "Naive Cox" = "#F4A582")

theme_g <- theme_bw(base_size = 11) + theme(legend.position = "bottom")

p1 <- summ %>% filter(model %in% c("Fine-Gray", "CRSF")) %>%
  mutate(feature = factor(feature, levels = ord), cause_lbl = cause_lbl[as.character(cause)]) %>%
  ggplot(aes(feature, mean_importance, fill = model)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = mean_importance - 1.96 * se, ymax = mean_importance + 1.96 * se),
                position = position_dodge(0.75), width = 0.25) +
  coord_flip() + facet_wrap(~ cause_lbl) + scale_fill_manual(values = pal, name = "Model") +
  labs(title = "Global feature importance (CompSHAP)",
       subtitle = sprintf("Mean of the time-integrated |SHAP| over %d random patients; error bars: 95%% CI of the mean", n_pat),
       x = NULL, y = "Mean integrated |SHAP| (probability \u00d7 years)") + theme_g
ggsave(file.path(base, "global_importance.png"), p1, width = 9, height = 4.2, dpi = 150)

p2 <- summ %>% filter(model %in% c("Fine-Gray", "Naive Cox")) %>%
  mutate(feature = factor(feature, levels = ord), cause_lbl = cause_lbl[as.character(cause)]) %>%
  ggplot(aes(feature, mean_importance, fill = model)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = mean_importance - 1.96 * se, ymax = mean_importance + 1.96 * se),
                position = position_dodge(0.75), width = 0.25) +
  coord_flip() + facet_wrap(~ cause_lbl) + scale_fill_manual(values = pal, name = NULL) +
  labs(title = "Global importance: correct (Fine-Gray) vs naive censoring",
       subtitle = sprintf("Mean over %d random patients; error bars: 95%% CI of the mean", n_pat),
       x = NULL, y = "Mean integrated |SHAP| (probability \u00d7 years)") + theme_g
ggsave(file.path(base, "global_naive_vs_correct.png"), p2, width = 9, height = 4.2, dpi = 150)

dep <- phi %>% filter(time == 12, feature == "Age", model %in% c("Fine-Gray", "CRSF")) %>%
  left_join(read.csv(file.path(base, "global_patients.csv")), by = "patient_id") %>%
  mutate(cause_lbl = cause_lbl[as.character(cause)])
p3 <- ggplot(dep, aes(age, phi, colour = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.55, size = 1.6) + geom_smooth(se = FALSE, linewidth = 0.9, method = "loess", formula = y ~ x) +
  facet_wrap(~ cause_lbl) + scale_colour_manual(values = pal, name = "Model") +
  labs(title = "Contribution of age at t = 12 years versus age",
       subtitle = sprintf("One point per patient (%d random patients); lines: loess smoother", n_pat),
       x = "Age (years)", y = expression(phi[age](12*","*c))) + theme_g
ggsave(file.path(base, "global_age_dependence.png"), p3, width = 9, height = 4.2, dpi = 150)

cat("\nSaved: global_importance.png, global_naive_vs_correct.png, global_age_dependence.png and global_*.csv\n")
