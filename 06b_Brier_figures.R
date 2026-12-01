# =============================================================================
# Figures for the IPCW Brier score and the calibration in the mean
# Reads brier_scores.csv and calibration_curves.csv (06_Brier_score.R).
# Writes brier_curves.png, calibration_mean.png
# =============================================================================
library(dplyr); library(ggplot2)
if (!exists("base")) base <- "."
curves <- read.csv(file.path(base, "brier_scores.csv"), stringsAsFactors = FALSE)
cal    <- read.csv(file.path(base, "calibration_curves.csv"), stringsAsFactors = FALSE)
cl <- c(`1` = "Relapse", `2` = "Death in remission")
mods <- c("Fine-Gray", "CRSF", "Naive Cox", "Aalen-Johansen")
pal <- c("Fine-Gray" = "#2166AC", "CRSF" = "#D6604D", "Naive Cox" = "#E08214", "Aalen-Johansen" = "grey30")
lt  <- c("Fine-Gray" = "solid", "CRSF" = "solid", "Naive Cox" = "dashed", "Aalen-Johansen" = "dotted")

long <- bind_rows(
  curves %>% transmute(model, cause, time, panel = "Brier score", y = brier, lo = brier - 1.96 * se, hi = brier + 1.96 * se),
  curves %>% filter(model != "Aalen-Johansen") %>% transmute(model, cause, time, panel = "Difference to benchmark", y = diff_to_AJ,
                                                          lo = diff_to_AJ - 1.96 * diff_se, hi = diff_to_AJ + 1.96 * diff_se)) %>%
  mutate(panel = factor(panel, levels = c("Brier score", "Difference to benchmark")),
         cause_l = factor(cl[as.character(cause)], levels = cl), model = factor(model, levels = mods))
zero_line <- data.frame(panel = factor("Difference to benchmark", levels = levels(long$panel)), y = 0)
p1 <- ggplot(long, aes(time, y, colour = model, fill = model, linetype = model)) +
  geom_hline(data = zero_line, aes(yintercept = y), colour = "grey60", linewidth = 0.4, inherit.aes = FALSE) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_grid(panel ~ cause_l, scales = "free_y", switch = "y") +
  scale_colour_manual(values = pal, name = NULL) + scale_fill_manual(values = pal, name = NULL) + scale_linetype_manual(values = lt, name = NULL) +
  labs(title = "IPCW Brier score of the predicted cumulative incidence (Schoop et al. 2011)",
       subtitle = "10 x 5-fold cross-validation, out-of-fold predictions; bands: 95% CI over patients; difference = model minus Aalen-Johansen",
       x = "Time (years)", y = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.placement = "outside")
ggsave(file.path(base, "brier_curves.png"), p1, width = 9, height = 6.2, dpi = 150)

calp <- cal %>% filter(model != "Aalen-Johansen") %>%
  transmute(model, cause, time, y = mean_pred)
ref  <- cal %>% filter(model == "Fine-Gray") %>% transmute(model = "Aalen-Johansen", cause, time, y = reference_AJ)
cal_long <- bind_rows(calp, ref) %>% mutate(cause_l = factor(cl[as.character(cause)], levels = cl), model = factor(model, levels = mods))
p2 <- ggplot(cal_long, aes(time, y, colour = model, linetype = model, linewidth = model)) +
  geom_line() + facet_wrap(~ cause_l) +
  scale_colour_manual(values = c(pal[1:3], "Aalen-Johansen" = "black"), name = NULL, labels = c(mods[1:3], "Aalen-Johansen (all data)")) +
  scale_linetype_manual(values = c("Fine-Gray" = "solid", "CRSF" = "solid", "Naive Cox" = "dashed", "Aalen-Johansen" = "dotted"), name = NULL,
                        labels = c(mods[1:3], "Aalen-Johansen (all data)")) +
  scale_linewidth_manual(values = c("Fine-Gray" = 0.9, "CRSF" = 0.9, "Naive Cox" = 0.9, "Aalen-Johansen" = 1.1), name = NULL,
                         labels = c(mods[1:3], "Aalen-Johansen (all data)")) +
  labs(title = "Calibration in the mean",
       subtitle = "Mean out-of-fold predicted cumulative incidence over all patients versus the Aalen-Johansen estimate",
       x = "Time (years)", y = "Mean predicted cumulative incidence") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(base, "calibration_mean.png"), p2, width = 9, height = 4.4, dpi = 150)
cat("\nSaved: brier_curves.png, calibration_mean.png\n")
