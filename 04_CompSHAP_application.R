# =============================================================================
# CompSHAP — Application on `follic`
# Runs the per-(cause, time point) KernelSHAP loop across the full shared_grid,
# both causes and both models (Fine-Gray, CRSF) for a small set of representative
# patients, aggregates the results (compshap_importance.csv) and draws the
# trajectory and importance figures.
#
# Depends on: 01_Fitted_FineGray.R, 02_Fitted_CRSF.R, 03_Time_grid_wrapper.R
# (sourced below in that order to rebuild fg_cause1/2, crsf_fit, shared_grid,
# fg_wrapper/crsf_wrapper).
# =============================================================================

source("01_Fitted_FineGray.R")
source("02_Fitted_CRSF.R")
source("03_Time_grid_wrapper.R")

library(kernelshap)
library(dplyr)
library(ggplot2)
library(tidyr)

# -----------------------------------------------------------------------------
# 1. Scalar predfun factory + per-(cause, time) KernelSHAP loop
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

# -----------------------------------------------------------------------------
# 2. Shared background set (fixed seed, 100 patients; shared by both models
#    and all causes for comparability)
# -----------------------------------------------------------------------------

set.seed(123)
bg_size <- if (nzchar(Sys.getenv("COMPSHAP_BG"))) as.integer(Sys.getenv("COMPSHAP_BG")) else 100   # 100 = final analysis, 50 = sensitivity run
bg_idx  <- sample(seq_len(nrow(cov_matrix)), size = bg_size)
bg_fg   <- as.data.frame(cov_matrix[bg_idx, ])
bg_crsf <- follic[bg_idx, c("age", "hgb", "clinstg", "ch")]

# -----------------------------------------------------------------------------
# 3. Select representative patients
#    Rather than looping over all 541 patients, pick a small contrasting set:
#    lowest/highest predicted risk per cause, the highest relapse risk among the
#    patients with chemotherapy, and patient 8 (longest follow-up in the dataset,
#    where the Fine-Gray model and the forest diverge).
# -----------------------------------------------------------------------------

horizon <- shared_grid[which.min(abs(shared_grid - grid_max / 2))]  # mid-follow-up time point

cif_c1_all <- fg_wrapper(fg_cause1, as.data.frame(cov_matrix), horizon, cause = 1)
cif_c2_all <- fg_wrapper(fg_cause2, as.data.frame(cov_matrix), horizon, cause = 2)

candidate_ids <- c(
  "Low relapse risk"          = order(cif_c1_all)[1],
  "High relapse risk"         = order(cif_c1_all, decreasing = TRUE)[1],
  "Low death risk"            = order(cif_c2_all)[1],
  "High death risk"           = order(cif_c2_all, decreasing = TRUE)[1],
  "High relapse risk, chemotherapy" = which(follic$ch == "Y")[which.max(cif_c1_all[follic$ch == "Y"])],
  "Outlier (longest FU)"      = 8L
)

## de-duplicate while keeping the first (most informative) label per id
keep <- !duplicated(candidate_ids)
patient_ids    <- candidate_ids[keep]
patient_labels <- names(patient_ids)

cat("Selected patients:\n")
print(data.frame(
  label = patient_labels, id = as.integer(patient_ids),
  cif_relapse_at_horizon = round(cif_c1_all[patient_ids], 3),
  cif_death_at_horizon   = round(cif_c2_all[patient_ids], 3)
))

# -----------------------------------------------------------------------------
# 4. Run CompSHAP: for each patient x cause x model, full shared_grid
# -----------------------------------------------------------------------------

t_start <- Sys.time()
all_results <- list()

for (i in seq_along(patient_ids)) {
  id    <- patient_ids[i]
  label <- patient_labels[i]

  x_fg   <- as.data.frame(cov_matrix[id, , drop = FALSE])
  x_crsf <- follic[id, c("age", "hgb", "clinstg", "ch")]

  cat(sprintf("[%s] patient %d ...\n", label, id))

  all_results[[paste0(label, "_fg_c1")]] <- run_compshap(
    fg_wrapper, fg_cause1, x_fg, bg_fg, cause = 1, times = shared_grid,
    model_label = "Fine-Gray", patient_label = label
  )
  all_results[[paste0(label, "_fg_c2")]] <- run_compshap(
    fg_wrapper, fg_cause2, x_fg, bg_fg, cause = 2, times = shared_grid,
    model_label = "Fine-Gray", patient_label = label
  )
  all_results[[paste0(label, "_crsf_c1")]] <- run_compshap(
    crsf_wrapper, crsf_fit, x_crsf, bg_crsf, cause = 1, times = shared_grid,
    model_label = "CRSF", patient_label = label
  )
  all_results[[paste0(label, "_crsf_c2")]] <- run_compshap(
    crsf_wrapper, crsf_fit, x_crsf, bg_crsf, cause = 2, times = shared_grid,
    model_label = "CRSF", patient_label = label
  )
}

compshap_result <- do.call(rbind, all_results)
rownames(compshap_result) <- NULL

cat(sprintf("\nCompSHAP loop finished in %.1f sec (%d patients x 2 causes x 2 models x %d time points = %d KernelSHAP calls)\n",
            as.numeric(Sys.time() - t_start, units = "secs"),
            length(patient_ids), length(shared_grid),
            length(patient_ids) * 4 * length(shared_grid)))

write.csv(compshap_result, "compshap_results.csv", row.names = FALSE)
cat("Saved: compshap_results.csv\n")

# -----------------------------------------------------------------------------
# 5. Aggregation: I(k, c) = sum_t |phi_k(t, c)| * delta_t
# -----------------------------------------------------------------------------

delta_t <- diff(shared_grid)[1]   # shared_grid is evenly spaced (by = 0.5)

## Readable names. Chemotherapy is called `chY` in the Fine-Gray covariate matrix and `ch`
## in the forest data, so the names are unified BEFORE aggregating and plotting.
feature_labels <- c(age = "Age", hgb = "Haemoglobin", clinstg = "Clinical stage",
                    chY = "Chemotherapy", ch = "Chemotherapy")
cause_labels   <- c(`1` = "Cause 1: Relapse", `2` = "Cause 2: Death")
patient_order  <- c("High death risk", "High relapse risk", "Low death risk",
                    "Low relapse risk", "Outlier (longest FU)", "High relapse risk, chemotherapy")

plot_df <- compshap_result %>%
  mutate(feature_lbl = recode(feature, !!!feature_labels),
         cause_lbl   = recode(as.character(cause), !!!cause_labels),
         patient     = factor(patient, levels = patient_order))

importance_df <- plot_df %>%
  group_by(model, patient, cause, feature_lbl) %>%
  summarise(importance = sum(abs(phi)) * delta_t, .groups = "drop")

write.csv(importance_df %>% rename(feature = feature_lbl), "compshap_importance.csv", row.names = FALSE)
cat("Saved: compshap_importance.csv\n")

# -----------------------------------------------------------------------------
# 6. Sanity check: local accuracy at the horizon time point, for every
#    patient/model/cause combination actually run above
# -----------------------------------------------------------------------------

check_local_accuracy_all <- function() {
  rows <- list()
  for (i in seq_along(patient_ids)) {
    id <- patient_ids[i]; label <- patient_labels[i]
    x_fg   <- as.data.frame(cov_matrix[id, , drop = FALSE])
    x_crsf <- follic[id, c("age", "hgb", "clinstg", "ch")]

    specs <- list(
      list(model_label = "Fine-Gray", wrapper = fg_wrapper,   model = fg_cause1, x = x_fg,   bg = bg_fg,   cause = 1),
      list(model_label = "Fine-Gray", wrapper = fg_wrapper,   model = fg_cause2, x = x_fg,   bg = bg_fg,   cause = 2),
      list(model_label = "CRSF",      wrapper = crsf_wrapper, model = crsf_fit,  x = x_crsf, bg = bg_crsf, cause = 1),
      list(model_label = "CRSF",      wrapper = crsf_wrapper, model = crsf_fit,  x = x_crsf, bg = bg_crsf, cause = 2)
    )
    for (s in specs) {
      predfun <- make_scalar_predfun(s$wrapper, s$model, s$cause, horizon)
      fx        <- predfun(s$model, s$x)
      f_bg_mean <- mean(predfun(s$model, s$bg))
      phi_sum   <- sum(compshap_result$phi[
        compshap_result$patient == label & compshap_result$model == s$model_label &
        compshap_result$cause == s$cause & compshap_result$time == horizon
      ])
      rows[[length(rows) + 1]] <- data.frame(
        patient = label, model = s$model_label, cause = s$cause,
        diff = fx - f_bg_mean, phi_sum = phi_sum, residual = abs(phi_sum - (fx - f_bg_mean))
      )
    }
  }
  do.call(rbind, rows)
}

accuracy_check <- check_local_accuracy_all()
cat(sprintf("\nLocal accuracy check at t=%.1f, all %d patient x model x cause combos: max residual = %.6f\n",
            horizon, nrow(accuracy_check), max(accuracy_check$residual)))
print(accuracy_check)

# -----------------------------------------------------------------------------
# 7. Visualisations
# -----------------------------------------------------------------------------

## (feature_labels, cause_labels, patient_order and plot_df are defined in section 5)

## 7a. SHAP trajectories: one plot per model, faceted by patient x cause
for (m in unique(plot_df$model)) {
  p <- ggplot(filter(plot_df, model == m), aes(x = time, y = phi, colour = feature_lbl)) +
    geom_line(linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    facet_grid(patient ~ cause_lbl) +
    scale_colour_brewer(palette = "Set1", name = "Feature") +
    labs(
      title    = paste0("CompSHAP trajectories — ", m),
      subtitle = "follic dataset, per-cause CIF explanations",
      x = "Time (years)", y = expression(phi[k](t*","*c))
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

  fname <- paste0("compshap_trajectory_", tolower(gsub("[^A-Za-z0-9]", "", m)), ".png")
  ggsave(fname, p, width = 10, height = 2.2 * length(patient_ids) + 1.5, dpi = 150, limitsize = FALSE)
  cat("Saved:", fname, "\n")
}

## 7b. Global importance bar chart: faceted by patient x cause, coloured by model
p_importance <- importance_df %>%
  mutate(cause_lbl = recode(as.character(cause), !!!cause_labels)) %>%
  ggplot(aes(x = reorder(feature_lbl, importance), y = importance, fill = model)) +
  geom_col(position = position_dodge2(preserve = "single"), width = 0.7) +
  coord_flip() +
  facet_grid(patient ~ cause_lbl) +
  scale_fill_manual(values = c("Fine-Gray" = "#2166AC", "CRSF" = "#D6604D"), name = "Model") +
  labs(
    title    = "Time-integrated feature importance per patient",
    subtitle = expression("I(k,c) = " * sum(group("|", phi[k](t[j]*","*c), "|") * Delta*t, j, "")),
    x = NULL, y = "Integrated |SHAP value| (probability × years)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

ggsave("compshap_importance.png", p_importance,
       width = 9, height = 2.2 * length(patient_ids) + 1.5, dpi = 150, limitsize = FALSE)
cat("Saved: compshap_importance.png\n")

cat("\nDone.\n")

