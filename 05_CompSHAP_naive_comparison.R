# =============================================================================
# CompSHAP — Naive Censoring Comparison 
#
# Baseline: a "naive" cause-specific Cox model per cause, where the OTHER
# cause is simply treated as censoring. Vanilla SurvSHAP(t) is applied to
# 1 - S(t|x) from that naive model, then contrasted against CompSHAP's
# Fine-Gray-based CIF attributions. same covariate coding, same 6 patients, same
# time grid, so any difference is attributable to the naive-censoring
# assumption.
#
# Depends on: 01_Fitted_FineGray.R, 02_Fitted_CRSF.R, 03_Time_grid_wrapper.R,
# and compshap_results.csv (produced by 04_CompSHAP_application.R — run that
# first).
# =============================================================================

source("01_Fitted_FineGray.R")
source("02_Fitted_CRSF.R")
source("03_Time_grid_wrapper.R")

library(kernelshap)
library(survival)
library(dplyr)
library(ggplot2)
library(tidyr)

# -----------------------------------------------------------------------------
# 1. Fit naive cause-specific Cox models
# -----------------------------------------------------------------------------

cox_data <- as.data.frame(cov_matrix)
cox_data$time <- follic$time
cox_data$event_c1 <- as.integer(follic$status == 1)   
cox_data$event_c2 <- as.integer(follic$status == 2) 

naive_cox_c1 <- coxph(Surv(time, event_c1) ~ age + hgb + clinstg + chY, data = cox_data, x = TRUE)
naive_cox_c2 <- coxph(Surv(time, event_c2) ~ age + hgb + clinstg + chY, data = cox_data, x = TRUE)

cat("Naive Cox (cause 1, relapse; death censored):\n")
print(summary(naive_cox_c1)$coefficients)
cat("\nNaive Cox (cause 2, death; relapse censored):\n")
print(summary(naive_cox_c2)$coefficients)

# -----------------------------------------------------------------------------
# 2. Naive wrapper returns 1 - S(t|x): a "CIF" that ignores the other cause
# -----------------------------------------------------------------------------

naive_wrapper <- local({
  cache <- list()
  function(model, newdata, times, cause = NULL) {
    key <- paste(deparse(model$call$formula), collapse = "")
    if (is.null(cache[[key]])) {
      bh <- basehaz(model, centered = FALSE)
      cache[[key]] <<- list(H0 = stepfun(bh$time, c(0, bh$hazard)), beta = coef(model))
    }
    ce  <- cache[[key]]
    lp  <- as.numeric(as.matrix(newdata[, names(ce$beta), drop = FALSE]) %*% ce$beta)
    cif <- 1 - exp(-outer(exp(lp), ce$H0(times)))
    if (length(times) == 1) as.numeric(cif) else cif
  }
})

# -----------------------------------------------------------------------------
# 3. Same patient selection as 04_CompSHAP_application.R 
# -----------------------------------------------------------------------------

horizon <- shared_grid[which.min(abs(shared_grid - grid_max / 2))]

cif_c1_all <- fg_wrapper(fg_cause1, as.data.frame(cov_matrix), horizon, cause = 1)
cif_c2_all <- fg_wrapper(fg_cause2, as.data.frame(cov_matrix), horizon, cause = 2)

candidate_ids <- c(
  "Low relapse risk"     = order(cif_c1_all)[1],
  "High relapse risk"    = order(cif_c1_all, decreasing = TRUE)[1],
  "Low death risk"       = order(cif_c2_all)[1],
  "High death risk"      = order(cif_c2_all, decreasing = TRUE)[1],
  "High relapse risk, chemotherapy" = which(follic$ch == "Y")[which.max(cif_c1_all[follic$ch == "Y"])],
  "Outlier (longest FU)" = 8L
)
keep           <- !duplicated(candidate_ids)
patient_ids    <- candidate_ids[keep]
patient_labels <- names(patient_ids)

# -----------------------------------------------------------------------------
# 4. Run naive SurvSHAP(t) loop: same scalar-predfun-per-time-point pattern
#    used throughout 
# -----------------------------------------------------------------------------

make_scalar_predfun <- function(wrapper_fn, model, cause, t) {
  function(model, newdata) as.numeric(wrapper_fn(model, newdata, times = t, cause = cause))
}

run_compshap <- function(wrapper_fn, model, x, bg, cause, times, model_label, patient_label) {
  results <- vector("list", length(times))
  for (i in seq_along(times)) {
    t <- times[i]
    predfun <- make_scalar_predfun(wrapper_fn, model, cause, t)
    shap_result <- kernelshap::kernelshap(
      object = model, X = x, bg_X = bg, pred_fun = predfun, verbose = FALSE
    )
    phi <- as.numeric(shap_result$S)
    results[[i]] <- data.frame(
      model = model_label, patient = patient_label, cause = cause, time = t,
      feature = colnames(x), phi = phi
    )
  }
  do.call(rbind, results)
}

set.seed(123)
bg_size <- if (nzchar(Sys.getenv("COMPSHAP_BG"))) as.integer(Sys.getenv("COMPSHAP_BG")) else 100
bg_idx <- sample(seq_len(nrow(cov_matrix)), size = bg_size)
bg_fg  <- as.data.frame(cov_matrix[bg_idx, ])

t_start <- Sys.time()
naive_results <- list()

for (i in seq_along(patient_ids)) {
  id    <- patient_ids[i]
  label <- patient_labels[i]
  x_fg  <- as.data.frame(cov_matrix[id, , drop = FALSE])

  cat(sprintf("[naive %s] patient %d ...\n", label, id))

  naive_results[[paste0(label, "_c1")]] <- run_compshap(
    naive_wrapper, naive_cox_c1, x_fg, bg_fg, cause = 1, times = shared_grid,
    model_label = "Naive Cox (censored)", patient_label = label
  )
  naive_results[[paste0(label, "_c2")]] <- run_compshap(
    naive_wrapper, naive_cox_c2, x_fg, bg_fg, cause = 2, times = shared_grid,
    model_label = "Naive Cox (censored)", patient_label = label
  )
}

naive_result <- do.call(rbind, naive_results)
rownames(naive_result) <- NULL

cat(sprintf("\nNaive SurvSHAP loop finished in %.1f sec (%d patients x 2 causes x %d time points = %d KernelSHAP calls)\n",
            as.numeric(Sys.time() - t_start, units = "secs"),
            length(patient_ids), length(shared_grid), length(patient_ids) * 2 * length(shared_grid)))

write.csv(naive_result, "naive_survshap_results.csv", row.names = FALSE)
cat("Saved: naive_survshap_results.csv\n")

# -----------------------------------------------------------------------------
# 5. Combine with the CompSHAP results (Fine-Gray only)
# -----------------------------------------------------------------------------

compshap_result <- read.csv("compshap_results.csv", stringsAsFactors = FALSE)
fg_result <- compshap_result %>% filter(model == "Fine-Gray")

combined <- bind_rows(
  fg_result    %>% mutate(model = "CompSHAP (Fine-Gray)"),
  naive_result %>% mutate(model = "Naive Cox (censored)")
)
write.csv(combined, "compshap_vs_naive.csv", row.names = FALSE)
cat("Saved: compshap_vs_naive.csv\n")

# -----------------------------------------------------------------------------
# 6. Quantify distortion
#    a) Integrated importance per (model, patient, cause, feature)
#    b) Spearman rank correlation 
# -----------------------------------------------------------------------------

delta_t <- diff(shared_grid)[1]

importance_combined <- combined %>%
  group_by(model, patient, cause, feature) %>%
  summarise(importance = sum(abs(phi)) * delta_t, .groups = "drop")

write.csv(importance_combined, "compshap_vs_naive_importance.csv", row.names = FALSE)
cat("Saved: compshap_vs_naive_importance.csv\n")

rank_comparison <- importance_combined %>%
  pivot_wider(names_from = model, values_from = importance) %>%
  group_by(patient, cause) %>%
  summarise(
    spearman_rho = cor(`CompSHAP (Fine-Gray)`, `Naive Cox (censored)`, method = "spearman"),
    max_abs_importance_diff = max(abs(`CompSHAP (Fine-Gray)` - `Naive Cox (censored)`)),
    .groups = "drop"
  ) %>%
  arrange(cause, patient)

cat("\n== Ranking distortion: naive vs correct (Spearman rho, 1 = identical ranking) ==\n")
print(as.data.frame(rank_comparison))
write.csv(rank_comparison, "compshap_vs_naive_rank_distortion.csv", row.names = FALSE)
cat("Saved: compshap_vs_naive_rank_distortion.csv\n")

# -----------------------------------------------------------------------------
# 7. Visualisations
# -----------------------------------------------------------------------------

feature_labels <- c(age = "Age", hgb = "Haemoglobin", clinstg = "Clinical Stage", chY = "Chemotherapy")
cause_labels   <- c(`1` = "Cause 1: Relapse", `2` = "Cause 2: Death")

plot_df <- combined %>%
  mutate(
    feature_lbl = recode(feature, !!!feature_labels),
    cause_lbl   = recode(as.character(cause), !!!cause_labels)
  )

## 7a. Trajectory overlay: Comp (solid) vs naive (dashed), same panel
p_overlay <- ggplot(plot_df, aes(x = time, y = phi, colour = feature_lbl, linetype = model)) +
  geom_line(linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
  facet_grid(patient ~ cause_lbl) +
  scale_colour_brewer(palette = "Set1", name = "Feature") +
  scale_linetype_manual(values = c("CompSHAP (Fine-Gray)" = "solid", "Naive Cox (censored)" = "dashed"), name = NULL) +
  labs(
    title    = "CompSHAP vs. naive SurvSHAP(t): trajectory distortion",
    subtitle = "Solid = correct (CIF, cause-specific) | Dashed = naive (competing event treated as censoring)",
    x = "Time", y = expression(phi[k](t*","*c))
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

ggsave("compshap_vs_naive_trajectory.png", p_overlay,
       width = 11, height = 2.2 * length(patient_ids) + 1.8, dpi = 150, limitsize = FALSE)
cat("Saved: compshap_vs_naive_trajectory.png\n")

## 7b. Importance comparison bars
p_importance_cmp <- importance_combined %>%
  mutate(
    feature_lbl = recode(feature, !!!feature_labels),
    cause_lbl   = recode(as.character(cause), !!!cause_labels)
  ) %>%
  ggplot(aes(x = reorder(feature_lbl, importance), y = importance, fill = model)) +
  geom_col(position = "dodge", width = 0.7) +
  coord_flip() +
  facet_grid(patient ~ cause_lbl) +
  scale_fill_manual(values = c("CompSHAP (Fine-Gray)" = "#2166AC", "Naive Cox (censored)" = "#F4A582"), name = NULL) +
  labs(
    title = "Global feature importance: CompSHAP vs. naive SurvSHAP(t)",
    x = NULL, y = "Integrated |SHAP value|"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

ggsave("compshap_vs_naive_importance.png", p_importance_cmp,
       width = 9, height = 2.2 * length(patient_ids) + 1.8, dpi = 150, limitsize = FALSE)
cat("Saved: compshap_vs_naive_importance.png\n")

cat("\nDone.\n")
