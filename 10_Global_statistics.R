# =============================================================================
# Additional numbers and figures for the Results section
#   (1) cross-cause comparison at t = 12 with a magnitude threshold
#   (2) aggregated importance trajectories (mean |phi| over the 100 patients)
#   (3) merged global-importance figure: Fine-Gray, CRSF, naive Cox in one panel grid
#   (4) additivity over the causes (predictions and Shapley values)
#   (5) overlap of the random sample with the background sample
#   (6) benchmark of an uninformative prediction, pi(1 - pi)
# Reads  : global_*.csv (07_Global_importance.R), brier_* (06), 01-03
# Writes : stats_global.txt, global_aggregated_trajectory.csv, global_importance_merged.png,
#          global_aggregated_trajectory.png, additivity_patients.csv
# =============================================================================
base <- "."
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(survival); library(dplyr); library(tidyr); library(ggplot2); library(kernelshap) })
sink(file.path(base, "stats_global.txt"), split = TRUE)

phi <- read.csv(file.path(base, "global_phi.csv"), stringsAsFactors = FALSE)
pat <- read.csv(file.path(base, "global_patients.csv"), stringsAsFactors = FALSE)
summ <- read.csv(file.path(base, "global_importance_summary.csv"), stringsAsFactors = FALSE)
cl <- c(`1` = "Relapse", `2` = "Death in remission")
feat_levels <- c("Age", "Haemoglobin", "Clinical stage", "Chemotherapy")

# ---- (1) cross-cause comparison at t = 12 -----------------------------------------------------
thr <- 0.01   # |phi| below one percentage point of cumulative incidence is not interpreted
cat("\n##### (1) cross-cause comparison at t = 12; threshold |phi| >=", thr, "in both causes\n")
cc <- phi %>% filter(time == 12, model %in% c("Fine-Gray", "CRSF")) %>%
  pivot_wider(names_from = cause, values_from = phi, names_prefix = "c") %>%
  group_by(model, feature) %>%
  summarise(mean_abs_relapse = mean(abs(c1)), mean_abs_death = mean(abs(c2)),
            n_both_above = sum(abs(c1) >= thr & abs(c2) >= thr),
            same_sign_above = ifelse(n_both_above > 0, mean(sign(c1[abs(c1) >= thr & abs(c2) >= thr]) == sign(c2[abs(c1) >= thr & abs(c2) >= thr])), NA),
            spearman_all = cor(c1, c2, method = "spearman"), .groups = "drop") %>%
  mutate(feature = factor(feature, levels = feat_levels)) %>% arrange(model, feature)
print(as.data.frame(cc %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- (2) aggregated trajectories -----------------------------------------------------------------
agg <- phi %>% group_by(model, cause, feature, time) %>%
  summarise(mean_abs_phi = mean(abs(phi)), mean_phi = mean(phi), .groups = "drop")
write.csv(agg, file.path(base, "global_aggregated_trajectory.csv"), row.names = FALSE)
pal_f <- c("Age" = "#1B9E77", "Haemoglobin" = "#D95F02", "Clinical stage" = "#7570B3", "Chemotherapy" = "#E7298A")
ag <- agg %>% mutate(feature = factor(feature, levels = feat_levels), cause_l = factor(cl[as.character(cause)], levels = cl),
                     model = factor(model, levels = c("Fine-Gray", "CRSF", "Naive Cox")))
p_agg <- ggplot(ag, aes(time, mean_abs_phi, colour = feature)) + geom_line(linewidth = 0.9) +
  facet_grid(model ~ cause_l) + scale_colour_manual(values = pal_f, name = NULL) +
  labs(title = "Mean absolute Shapley value over time", subtitle = "Average over 100 random patients",
       x = "Time (years)", y = expression(paste("mean ", "|", phi[k](t, c), "|"))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(base, "global_aggregated_trajectory.png"), p_agg, width = 8.5, height = 7, dpi = 150)

# ---- (3) merged global-importance figure --------------------------------------------------------
sm <- summ %>% mutate(feature = factor(feature, levels = feat_levels), cause_l = factor(cl[as.character(cause)], levels = cl),
                      model = factor(model, levels = c("Fine-Gray", "CRSF", "Naive Cox")))
p_m <- ggplot(sm, aes(feature, mean_importance, fill = model)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = mean_importance - 1.96 * se, ymax = mean_importance + 1.96 * se), position = position_dodge(0.8), width = 0.25) +
  facet_wrap(~ cause_l, scales = "free_y") +
  scale_fill_manual(values = c("Fine-Gray" = "#2166AC", "CRSF" = "#D6604D", "Naive Cox" = "#E08214"), name = NULL) +
  labs(title = "Global feature importance", subtitle = "Mean time-integrated absolute Shapley value over 100 random patients; error bars: 95% CI",
       x = NULL, y = expression(paste("mean ", psi[c](x, k)))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(base, "global_importance_merged.png"), p_m, width = 9, height = 4.4, dpi = 150)

# ---- (4) additivity over the causes ---------------------------------------------------------------
cat("\n##### (4) additivity over the causes\n")
Xfg <- as.data.frame(cov_matrix); Xcr <- follic[, c("age", "hgb", "clinstg", "ch")]
cox_data <- as.data.frame(cov_matrix); cox_data$time <- follic$time
nv <- lapply(1:2, function(c) { cox_data$ev <- as.integer(follic$status == c)
  f <- coxph(Surv(time, ev) ~ age + hgb + clinstg + chY, data = cox_data); bh <- basehaz(f, centered = FALSE)
  list(f = f, H0 = stepfun(bh$time, c(0, bh$hazard))) })
naive_cif <- function(c, t) 1 - exp(-nv[[c]]$H0(t) * exp(as.numeric(as.matrix(Xfg[, names(coef(nv[[c]]$f))]) %*% coef(nv[[c]]$f))))
rows <- list()
for (t in c(12, 23)) {
  fg <- fg_wrapper(fg_cause1, Xfg, t, 1) + fg_wrapper(fg_cause2, Xfg, t, 2)
  cr <- crsf_wrapper(crsf_fit, Xcr, t, 1) + crsf_wrapper(crsf_fit, Xcr, t, 2)
  na <- naive_cif(1, t) + naive_cif(2, t)
  km <- 1 - summary(survfit(Surv(follic$time, follic$status > 0) ~ 1), times = t)$surv
  for (m in c("Fine-Gray", "CRSF", "Naive Cox")) { s <- c("Fine-Gray" = list(fg), "CRSF" = list(cr), "Naive Cox" = list(na))[[m]]
    rows[[length(rows) + 1]] <- data.frame(model = m, time = t, mean_sum = mean(s), all_cause = km, max_sum = max(s),
                                           share_above_1 = mean(s > 1), mean_excess_over_all_cause = mean(s) - km) }
}
add <- bind_rows(rows); write.csv(add, file.path(base, "additivity_patients.csv"), row.names = FALSE)
print(as.data.frame(add %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# Shapley level: phi of the all-cause quantity CIF1 + CIF2 versus phi_1 + phi_2 (CRSF, 5 patients, t = 12).
# kernelshap is run on f = CIF1 + CIF2 directly; by linearity of the Shapley value the two must agree.
set.seed(123); bg_idx <- sample(seq_len(nrow(cov_matrix)), size = 100); bg_crsf <- follic[bg_idx, c("age", "hgb", "clinstg", "ch")]
ids5 <- pat$patient_id[1:5]
pf_all <- function(model, newdata) { p <- predict(model, newdata = newdata); i <- findInterval(12, p$time.interest); p$cif[, i, 1] + p$cif[, i, 2] }
ks <- kernelshap(crsf_fit, X = follic[ids5, c("age", "hgb", "clinstg", "ch")], bg_X = bg_crsf, pred_fun = pf_all, verbose = FALSE)
phi_all <- as.matrix(ks$S); colnames(phi_all) <- c("Age", "Haemoglobin", "Clinical stage", "Chemotherapy")
phi_sep <- phi %>% filter(model == "CRSF", time == 12, patient_id %in% ids5) %>% group_by(patient_id, feature) %>% summarise(s = sum(phi), .groups = "drop") %>%
  pivot_wider(names_from = feature, values_from = s) %>% arrange(match(patient_id, ids5))
dd <- abs(phi_all - as.matrix(phi_sep[, colnames(phi_all)]))
cat("(CRSF, 5 patients, t = 12) max |phi(CIF1 + CIF2) - (phi_1 + phi_2)| =", signif(max(dd), 3), "\n")
# the same quantity for the naive model: the summed probabilities exceed the all-cause probability, so the summed explanation
# attributes more than the all-cause probability itself (mean over the 100 patients, t = 12 and 23)
sm_n <- phi %>% filter(model == "Naive Cox", time %in% c(12, 23)) %>% group_by(time, patient_id) %>% summarise(total = sum(phi), .groups = "drop") %>% group_by(time) %>% summarise(mean_sum_phi_over_causes_and_features = mean(total))
sm_f <- phi %>% filter(model == "Fine-Gray", time %in% c(12, 23)) %>% group_by(time, patient_id) %>% summarise(total = sum(phi), .groups = "drop") %>% group_by(time) %>% summarise(mean_sum_phi_over_causes_and_features = mean(total))
cat("mean total attribution (sum over causes and features), Naive Cox:\n"); print(as.data.frame(sm_n))
cat("mean total attribution (sum over causes and features), Fine-Gray:\n"); print(as.data.frame(sm_f))

# ---- (5) overlap of random sample and background --------------------------------------------------
cat("\n##### (5) overlap\n")
set.seed(4242); ids <- sort(sample(seq_len(nrow(follic)), 100))
set.seed(123); bg <- sample(seq_len(nrow(cov_matrix)), size = 100)
cat("patients in both the explained random sample and the background sample:", length(intersect(ids, bg)), "of 100\n")

# ---- (6) uninformative benchmark pi (1 - pi) ----------------------------------------------------
cat("\n##### (6) Aalen-Johansen incidence pi and pi(1 - pi)\n")
ci <- cmprsk::cuminc(follic$time, follic$status, cencode = 0)
for (t in c(5, 12, 23)) for (c in 1:2) { nm <- paste("1", c); p <- cmprsk::timepoints(ci, t)$est[paste("1", c), ]
  cat(sprintf("t = %2d  cause %d:  pi = %.3f   pi(1-pi) = %.3f\n", t, c, p, p * (1 - p))) }
sink()
