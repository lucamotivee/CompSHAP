# =============================================================================
# Reduced figures for the main text of the Results
#   (a) case-study trajectories: three patients, Fine-Gray (solid) vs CRSF (dashed), colour = feature
#   (b) naive vs correct for the same patients, Fine-Gray (solid) vs naive Cox (dashed)
#   (c) case-study importance: three patients, Fine-Gray vs CRSF
# The complete six-patient grids remain in the appendix (04_CompSHAP_application.R, 05_CompSHAP_naive_comparison.R).
# Reads : compshap_results.csv, compshap_vs_naive.csv, compshap_importance.csv
# Writes: main_case_trajectories.png, main_case_naive.png, main_case_importance.png
# =============================================================================
library(dplyr); library(ggplot2)
base <- "."
keep <- c("High death risk", "High relapse risk, chemotherapy", "Outlier (longest FU)")
feat <- c(age = "Age", hgb = "Haemoglobin", clinstg = "Clinical stage", chY = "Chemotherapy", ch = "Chemotherapy")
cl   <- c(`1` = "Relapse", `2` = "Death in remission")
pal_f <- c("Age" = "#1B9E77", "Haemoglobin" = "#D95F02", "Clinical stage" = "#7570B3", "Chemotherapy" = "#E7298A")

res <- read.csv(file.path(base, "compshap_results.csv"), stringsAsFactors = FALSE) %>%
  filter(patient %in% keep) %>%
  mutate(feature = factor(recode(feature, !!!feat), levels = names(pal_f)), cause_l = factor(cl[as.character(cause)], levels = cl),
         patient = factor(patient, levels = keep))
p1 <- ggplot(res, aes(time, phi, colour = feature, linetype = model)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) + geom_line(linewidth = 0.8) +
  facet_grid(patient ~ cause_l) + scale_colour_manual(values = pal_f, name = NULL) +
  scale_linetype_manual(values = c("Fine-Gray" = "solid", "CRSF" = "dashed"), name = NULL) +
  labs(title = "Time-dependent Shapley values of three case-study patients", x = "Time (years)", y = expression(phi[k](t*","*c))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
ggsave(file.path(base, "main_case_trajectories.png"), p1, width = 9, height = 7.5, dpi = 150)

nv <- read.csv(file.path(base, "compshap_vs_naive.csv"), stringsAsFactors = FALSE)
nv <- nv %>% filter(patient %in% keep[1:2] | patient == keep[3]) %>%
  mutate(approach = ifelse(grepl("Fine-Gray", model), "Fine-Gray (competing risks)", "Naive Cox (competing event censored)"),
         feature = factor(recode(feature, !!!feat), levels = names(pal_f)), cause_l = factor(cl[as.character(cause)], levels = cl),
         patient = factor(patient, levels = keep))
p2 <- ggplot(nv, aes(time, phi, colour = feature, linetype = approach)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) + geom_line(linewidth = 0.8) +
  facet_grid(patient ~ cause_l) + scale_colour_manual(values = pal_f, name = NULL) +
  scale_linetype_manual(values = c("Fine-Gray (competing risks)" = "solid", "Naive Cox (competing event censored)" = "dashed"), name = NULL) +
  labs(title = "Competing risks versus naive treatment of the competing event", x = "Time (years)", y = expression(phi[k](t*","*c))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical", strip.text.y = element_text(angle = 0))
ggsave(file.path(base, "main_case_naive.png"), p2, width = 9, height = 7.5, dpi = 150)

imp <- read.csv(file.path(base, "compshap_importance.csv"), stringsAsFactors = FALSE) %>%
  filter(patient %in% keep) %>%
  mutate(feature = factor(recode(feature, !!!feat), levels = rev(names(pal_f))), cause_l = factor(cl[as.character(cause)], levels = cl),
         patient = factor(patient, levels = keep))
p3 <- ggplot(imp, aes(feature, importance, fill = model)) + geom_col(position = position_dodge(0.8), width = 0.7) + coord_flip() +
  facet_grid(patient ~ cause_l) + scale_fill_manual(values = c("Fine-Gray" = "#2166AC", "CRSF" = "#D6604D"), name = NULL) +
  labs(title = "Time-integrated importance of three case-study patients", x = NULL, y = "Integrated |SHAP value| (probability x years)") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
ggsave(file.path(base, "main_case_importance.png"), p3, width = 9, height = 6, dpi = 150)
cat("saved main_case_trajectories.png, main_case_naive.png, main_case_importance.png\n")
