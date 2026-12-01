# =============================================================================
# Cross-cause figure: how does each feature act on relapse vs. on death?
# One panel per feature x model; x = value of the feature, y = Shapley value at t = 12;
# colour = CAUSE (relapse / death in remission), one point per patient (100 random patients).
# Reads global_phi.csv and global_patients.csv (07_Global_importance.R).
# Writes global_cross_cause.png
# =============================================================================
library(dplyr); library(ggplot2)
base <- "."
phi <- read.csv(file.path(base, "global_phi.csv"), stringsAsFactors = FALSE)
pat <- read.csv(file.path(base, "global_patients.csv"), stringsAsFactors = FALSE)

feat_levels <- c("Age", "Haemoglobin", "Clinical stage", "Chemotherapy")
feat_strip  <- c("Age" = "Age (years)", "Haemoglobin" = "Haemoglobin (g/L)",
                 "Clinical stage" = "Clinical stage (1 = I, 2 = II)", "Chemotherapy" = "Chemotherapy (0 = no, 1 = yes)")
set.seed(1)
d <- phi %>%
  filter(time == 12, model %in% c("Fine-Gray", "CRSF")) %>%
  left_join(pat, by = "patient_id") %>%
  mutate(xval = case_when(feature == "Age" ~ age, feature == "Haemoglobin" ~ hgb,
                          feature == "Clinical stage" ~ clinstg, feature == "Chemotherapy" ~ as.numeric(ch == "Y")),
         cat     = feature %in% c("Clinical stage", "Chemotherapy"),
         cause_l = factor(ifelse(cause == 1, "Relapse", "Death in remission"), levels = c("Relapse", "Death in remission")),
         feature = factor(feature, levels = feat_levels),
         model   = factor(model, levels = c("Fine-Gray", "CRSF")),
         xplot   = xval + ifelse(cat, ifelse(cause == 1, -0.07, 0.07) + runif(n(), -0.04, 0.04), 0),
         panel   = factor(paste0(feat_strip[as.character(feature)], " \u2013 ", model),
                          levels = as.vector(t(outer(feat_strip[feat_levels], c("Fine-Gray", "CRSF"), paste, sep = " \u2013 ")))))

means <- d %>% filter(cat) %>% group_by(panel, cause_l, xval) %>% summarise(phi = mean(phi), .groups = "drop")
pal <- c("Relapse" = "#1B9E77", "Death in remission" = "#7570B3")

p <- ggplot(d, aes(xplot, phi, colour = cause_l)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(alpha = 0.5, size = 1.4) +
  geom_smooth(data = filter(d, !cat), aes(group = cause_l), method = "loess", formula = y ~ x, se = FALSE, linewidth = 1) +
  geom_line(data = means, aes(xval, phi, group = cause_l), linewidth = 1) +
  geom_point(data = means, aes(xval, phi), shape = 18, size = 4) +
  facet_wrap(~ panel, ncol = 2, scales = "free_x") +
  scale_x_continuous(breaks = function(l) { b <- seq(ceiling(l[1]), floor(l[2])); if (length(b) <= 3 && diff(l) < 3) b else scales::extended_breaks()(l) }) +
  scale_colour_manual(values = pal, name = "Outcome") +
  labs(title = "Contribution of each feature to relapse and to death in remission at 12 years",
       subtitle = "Dots: individual patients (100 random patients). Lines: loess curve (continuous) or mean per level (diamonds).",
       x = "Value of the feature", y = expression(phi[k](12*","*c))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(size = 9))
ggsave(file.path(base, "global_cross_cause.png"), p, width = 9, height = 10, dpi = 150)
cat("saved global_cross_cause.png\n")
