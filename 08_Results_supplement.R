# =============================================================================
# Supplementary numbers and one figure for the Results section:
#   (1) case-study patient table, (2) Fine-Gray coefficient tables,
#   (3) local accuracy for the case studies, (4) cohort description,
#   (5) cross-cause comparison (global run), (6) sensitivity to background size
# Writes: results_supplement.txt (printed numbers)
# Depends on: 01-03, compshap_results.csv, compshap_importance.csv (100-patient background),
#             global_*.csv (07_Global_importance.R), results_bg50_v2/ (50-patient run, see README)
# =============================================================================
base <- "."
old  <- file.path(base, "results_bg50_v2")
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(survival); library(dplyr); library(tidyr); library(ggplot2) })
sink(file.path(base, "results_supplement.txt"), split = TRUE)

ids <- c("High death risk" = 122, "High relapse risk" = 426, "Low death risk" = 187,
         "Low relapse risk" = 448, "Outlier (longest FU)" = 8, "High relapse risk, chemotherapy" = 413)
set.seed(123); bg_idx <- sample(seq_len(nrow(cov_matrix)), size = 100)
bg_fg <- as.data.frame(cov_matrix[bg_idx, ]); bg_crsf <- follic[bg_idx, c("age","hgb","clinstg","ch")]
X_fg  <- as.data.frame(cov_matrix[ids, ]);    X_crsf  <- follic[ids, c("age","hgb","clinstg","ch")]
h <- 11.5

cat("\n##### (1) case-study patients: covariates and predicted CIF at t =", h, "\n")
tab <- data.frame(patient = names(ids), id = ids, follic[ids, c("age","hgb","clinstg","ch")],
  FG_relapse   = fg_wrapper(fg_cause1, X_fg, h, 1), FG_death   = fg_wrapper(fg_cause2, X_fg, h, 2),
  CRSF_relapse = crsf_wrapper(crsf_fit, X_crsf, h, 1), CRSF_death = crsf_wrapper(crsf_fit, X_crsf, h, 2))
print(format(tab, digits = 3), row.names = FALSE)
cat("background mean CIF at t = 11.5:  FG relapse", round(mean(fg_wrapper(fg_cause1, bg_fg, h, 1)), 3),
    " FG death", round(mean(fg_wrapper(fg_cause2, bg_fg, h, 2)), 3),
    " CRSF relapse", round(mean(crsf_wrapper(crsf_fit, bg_crsf, h, 1)), 3),
    " CRSF death", round(mean(crsf_wrapper(crsf_fit, bg_crsf, h, 2)), 3), "\n")

cat("\n##### (2) Fine-Gray coefficients (subdistribution HR, 95% CI, p)\n")
for (c in 1:2) {
  s <- summary(if (c == 1) fg_cause1 else fg_cause2)
  cat("cause", c, "\n")
  print(round(data.frame(HR = s$conf.int[, 1], lower = s$conf.int[, 3], upper = s$conf.int[, 4], p = s$coef[, 5]), 4))
}

cat("\n##### (3) local accuracy of the case studies at t =", h, "\n")
res <- read.csv(file.path(base, "compshap_results.csv"), stringsAsFactors = FALSE)
acc <- list()
for (m in c("Fine-Gray", "CRSF")) for (c in 1:2) {
  fx <- if (m == "Fine-Gray") fg_wrapper(if (c == 1) fg_cause1 else fg_cause2, X_fg, h, c) else crsf_wrapper(crsf_fit, X_crsf, h, c)
  mb <- if (m == "Fine-Gray") mean(fg_wrapper(if (c == 1) fg_cause1 else fg_cause2, bg_fg, h, c)) else mean(crsf_wrapper(crsf_fit, bg_crsf, h, c))
  s <- res %>% filter(model == m, cause == c, time == h) %>% group_by(patient) %>% summarise(s = sum(phi), .groups = "drop")
  s <- s[match(names(ids), s$patient), ]
  acc[[paste(m, c)]] <- max(abs(s$s - (fx - mb)))
}
print(signif(unlist(acc), 3)); cat("overall max:", signif(max(unlist(acc)), 3), "\n")

cat("\n##### (4) cohort description\n")
cat("n =", nrow(follic), " relapse:", sum(follic$status == 1), " death:", sum(follic$status == 2), " censored:", sum(follic$status == 0), "\n")
cat("age mean (SD):", round(mean(follic$age), 1), "(", round(sd(follic$age), 1), ")  median:", median(follic$age),
    " range:", round(range(follic$age), 1), "\n")
cat("hgb mean (SD):", round(mean(follic$hgb), 1), "(", round(sd(follic$hgb), 1), ")  median:", median(follic$hgb),
    " range:", range(follic$hgb), "\n")
cat("stage II:", sum(follic$clinstg == 2), "(", round(100 * mean(follic$clinstg == 2), 1), "%)  chemo Y:",
    sum(follic$ch == "Y"), "(", round(100 * mean(follic$ch == "Y"), 1), "%)\n")
cat("time range:", round(range(follic$time), 2), " median observed time:", round(median(follic$time), 1),
    " median follow-up (reverse KM):", round(summary(survfit(Surv(follic$time, follic$status == 0) ~ 1))$table["median"], 1), "\n")

# (5) the cross-cause statistics at t = 12 are in 10_Global_statistics.R; the figure in 09_Cross_cause_figure.R

cat("\n##### (6) sensitivity: background 50 vs 100 patients (case studies)\n")
lab <- c(age = "Age", hgb = "Haemoglobin", clinstg = "Clinical stage", chY = "Chemotherapy", ch = "Chemotherapy")
a <- read.csv(file.path(old, "compshap_importance.csv"), stringsAsFactors = FALSE) %>% mutate(feature = recode(feature, !!!lab)) %>% rename(imp50 = importance)
b <- read.csv(file.path(base, "compshap_importance.csv"), stringsAsFactors = FALSE) %>% rename(imp100 = importance)
j <- inner_join(a, b, by = c("model", "patient", "cause", "feature"))
cat("pairs compared:", nrow(j), " Pearson r over all values:", round(cor(j$imp50, j$imp100), 3),
    " mean abs diff:", round(mean(abs(j$imp50 - j$imp100)), 3), " median relative diff:",
    round(median(abs(j$imp50 - j$imp100) / pmax(j$imp50, 0.05)), 3), "\n")
rel <- abs(j$imp50 - j$imp100) / pmax(j$imp50, 0.05)
cat("relative difference (denominator floor 0.05): median", round(median(rel), 3), " 90th percentile", round(quantile(rel, 0.9), 3),
    " max", round(max(rel), 3), " share above 20%:", round(mean(rel > 0.2), 3), " (n =", length(rel), ")\n")
cat("absolute difference: median", round(median(abs(j$imp50 - j$imp100)), 3), " 90th percentile", round(quantile(abs(j$imp50 - j$imp100), 0.9), 3), " max", round(max(abs(j$imp50 - j$imp100)), 3), "\n")
top <- j %>% group_by(model, patient, cause) %>%
  summarise(top50 = feature[which.max(imp50)], top100 = feature[which.max(imp100)],
            rho = cor(imp50, imp100, method = "spearman"), .groups = "drop")
cat("top feature identical in", sum(top$top50 == top$top100), "of", nrow(top), "model x patient x cause combinations\n")
cat("rank correlation of the four feature importances (50 vs 100): median", round(median(top$rho, na.rm = TRUE), 2),
    " min", round(min(top$rho, na.rm = TRUE), 2), "\n")
print(as.data.frame(top %>% filter(top50 != top100)), row.names = FALSE)
nv_old <- read.csv(file.path(old, "compshap_vs_naive_rank_distortion.csv"))
nv_new <- read.csv(file.path(base, "compshap_vs_naive_rank_distortion.csv"))
cat("naive-vs-correct Spearman rho: 50-patient background (cause 1 / cause 2):",
    paste(nv_old$spearman_rho[nv_old$cause == 1], collapse = " "), "/", paste(nv_old$spearman_rho[nv_old$cause == 2], collapse = " "), "\n")
cat("                               100-patient background (cause 1 / cause 2):",
    paste(nv_new$spearman_rho[nv_new$cause == 1], collapse = " "), "/", paste(nv_new$spearman_rho[nv_new$cause == 2], collapse = " "), "\n")
sink()

# ---- concrete rank changes naive vs correct (case studies, 100-patient background) ---------------
sink(file.path(base, "results_supplement.txt"), append = TRUE, split = TRUE)
cat("\n##### (7) importance ranks: Fine-Gray (correct) vs naive Cox\n")
ni <- read.csv(file.path(base, "compshap_vs_naive_importance.csv"), stringsAsFactors = FALSE) %>%
  mutate(feature = recode(feature, !!!lab)) %>%
  group_by(model, patient, cause) %>% mutate(rank = rank(-importance, ties.method = "first")) %>% ungroup()
rk <- ni %>% select(model, patient, cause, feature, importance, rank) %>%
  tidyr::pivot_wider(names_from = model, values_from = c(importance, rank))
print(as.data.frame(rk %>% mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
print(as.data.frame(nv_new), row.names = FALSE)
sink()
