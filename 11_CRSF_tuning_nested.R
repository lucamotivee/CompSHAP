# =============================================================================
# One documented tuning run of the competing risks survival forest, NESTED inside
# the training folds (no information from the outer test fold is used for choosing
# the hyperparameters).
#
#   outer: 5-fold cross-validation (same split as repetition 1 of 06_Brier_score.R)
#   inner: 3-fold cross-validation within each outer training set
#   grid : mtry {1,2,3,4} x nodesize {5,15,30,60} x nsplit {0,5,10,20}   (0 = deterministic splitting)
#   criterion: mean of the integrated IPCW Brier scores of relapse and death (Schoop et al. 2011),
#              censoring weights estimated on the outer training set
#   inner forests: 300 trees; outer refit of the chosen configuration: 1000 trees
#
# Reference: untuned default (mtry = 2, nodesize = 15, nsplit = 10, 1000 trees) on the same split.
# Output: tuning_choices.csv, tuning_grid.csv, tuning_summary.csv
# Depends on: 01-03
# =============================================================================
base <- "."
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(survival); library(randomForestSRC); library(dplyr) })

eval_times <- shared_grid[shared_grid > 0]; tau <- max(shared_grid); delta_t <- diff(shared_grid)[1]
n <- nrow(follic)
grid <- expand.grid(mtry = 1:4, nodesize = c(5, 15, 30, 60), nsplit = c(0, 5, 10, 20))
default_cfg <- list(mtry = 2, nodesize = 15, nsplit = 10)   

make_G <- function(idx) {
  sf <- survfit(Surv(follic$time[idx], follic$status[idx] == 0) ~ 1)
  function(t, left = FALSE) { i <- findInterval(if (left) t - 1e-10 else t, sf$time); ifelse(i == 0, 1, sf$surv[pmax(i, 1)]) }
}
ibs_cause <- function(pred, idx, cause, G) {
  t_i <- follic$time[idx]; d_i <- follic$status[idx]; Gl <- G(t_i, TRUE)
  b <- sapply(seq_along(eval_times), function(j) { s <- eval_times[j]
    ev <- as.numeric(t_i <= s & d_i == cause)
    w  <- ifelse(t_i <= s & d_i != 0, 1 / Gl, ifelse(t_i > s, 1 / G(s), 0)); mean((ev - pred[, j])^2 * w) })
  sum(b) * delta_t / tau
}
fit_pred <- function(train, test, cfg, ntree, seed) {
  fit <- rfsrc(Surv(time, status) ~ age + hgb + clinstg + ch, data = follic[train, ], ntree = ntree,
               mtry = cfg$mtry, nodesize = cfg$nodesize, nsplit = cfg$nsplit,
               splitrule = "logrankCR", importance = "none", seed = seed)
  lapply(1:2, function(cause) crsf_wrapper(fit, follic[test, c("age","hgb","clinstg","ch")], eval_times, cause = cause))
}
score <- function(preds, idx, G) c(relapse = ibs_cause(preds[[1]], idx, 1, G), death = ibs_cause(preds[[2]], idx, 2, G))

set.seed(2027)                                   # = 2026 + repetition 1
outer_id <- sample(rep(1:5, length.out = n))
choices <- list(); grid_scores <- list(); oof_default <- list(c(), c()); oof_tuned <- list(c(), c())
P_def <- list(matrix(NA_real_, n, length(eval_times)), matrix(NA_real_, n, length(eval_times)))
P_tun <- list(matrix(NA_real_, n, length(eval_times)), matrix(NA_real_, n, length(eval_times)))

for (k in 1:5) {
  tr <- which(outer_id != k); te <- which(outer_id == k)
  G_tr <- make_G(tr)
  set.seed(5000 + k); inner_id <- sample(rep(1:3, length.out = length(tr)))
  sc <- numeric(nrow(grid))
  for (g in seq_len(nrow(grid))) {
    cfg <- as.list(grid[g, ])
    P1 <- matrix(NA_real_, length(tr), length(eval_times)); P2 <- P1
    for (j in 1:3) {
      itr <- tr[inner_id != j]; iva <- which(inner_id == j)
      pr <- fit_pred(itr, tr[iva], cfg, ntree = 300, seed = -(7000 + 100 * k + j))
      P1[iva, ] <- pr[[1]]; P2[iva, ] <- pr[[2]]
    }
    s <- score(list(P1, P2), tr, G_tr); sc[g] <- mean(s)
    grid_scores[[length(grid_scores) + 1]] <- data.frame(fold = k, grid[g, ], ibs_relapse = s[1], ibs_death = s[2], criterion = mean(s))
  }
  best <- which.min(sc); cfg <- as.list(grid[best, ])
  choices[[k]] <- data.frame(fold = k, grid[best, ], inner_criterion = sc[best])
  cat(sprintf("fold %d: mtry=%d nodesize=%d nsplit=%d  (inner criterion %.4f)\n", k, cfg$mtry, cfg$nodesize, cfg$nsplit, sc[best]))
  pt <- fit_pred(tr, te, cfg, ntree = 1000, seed = -(1000 + 10 + k)); pd <- fit_pred(tr, te, default_cfg, ntree = 1000, seed = -(1000 + 10 + k))
  for (cause in 1:2) { P_tun[[cause]][te, ] <- pt[[cause]]; P_def[[cause]][te, ] <- pd[[cause]] }
}
G_all <- make_G(seq_len(n)); idx_all <- seq_len(n)
res <- data.frame(cause = c("Relapse", "Death in remission"),
                  ibs_default = c(ibs_cause(P_def[[1]], idx_all, 1, G_all), ibs_cause(P_def[[2]], idx_all, 2, G_all)),
                  ibs_tuned   = c(ibs_cause(P_tun[[1]], idx_all, 1, G_all), ibs_cause(P_tun[[2]], idx_all, 2, G_all)))
res$change <- res$ibs_tuned - res$ibs_default; res$rel_change_percent <- 100 * res$change / res$ibs_default
write.csv(bind_rows(choices), file.path(base, "tuning_choices.csv"), row.names = FALSE)
write.csv(bind_rows(grid_scores), file.path(base, "tuning_grid.csv"), row.names = FALSE)
write.csv(res, file.path(base, "tuning_summary.csv"), row.names = FALSE)
cat("\nOuter-fold performance (integrated Brier score, lower is better):\n"); print(res, row.names = FALSE)
cat("\nChosen configurations per outer fold:\n"); print(bind_rows(choices), row.names = FALSE)
cat("\nSpread of the inner criterion over the whole grid (mean over folds): min",
    round(min(tapply(bind_rows(grid_scores)$criterion, interaction(bind_rows(grid_scores)[c("mtry","nodesize","nsplit")]), mean)), 4), " max",
    round(max(tapply(bind_rows(grid_scores)$criterion, interaction(bind_rows(grid_scores)[c("mtry","nodesize","nsplit")]), mean)), 4), "\n")
