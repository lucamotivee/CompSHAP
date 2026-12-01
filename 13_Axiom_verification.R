# =============================================================================
# Numerical verification that the Shapley properties hold for the CompSHAP pipeline
# (KernelSHAP applied to f_{c,t}(x) = CIF_c(t | x) with the same background sample as in 04, 05 and 07)
#   (A) KernelSHAP with exact enumeration equals the Shapley formula evaluated by brute force
#   (B) local accuracy (efficiency) for Fine-Gray and CRSF, both causes, several time points, 20 patients
#   (C) missingness / null player: prediction function that ignores one feature
#   (D) symmetry: prediction function that is symmetric in two features, duplicated background columns
#   (E) consistency (monotonicity): f' = f + increment that raises the marginal contribution of one feature
#   (F) additivity (linearity): phi(CIF_1 + CIF_2), phi(a f + b g) versus sums of the separate values
# Reads 01-03. Writes axiom_verification.txt and axiom_verification.csv.
# =============================================================================
base <- "."
invisible(capture.output({
  source(file.path(base, "01_Fitted_FineGray.R"))
  source(file.path(base, "02_Fitted_CRSF.R"))
  source(file.path(base, "03_Time_grid_wrapper.R"))
}))
suppressMessages({ library(kernelshap); library(dplyr) })
sink(file.path(base, "axiom_verification.txt"), split = TRUE)

set.seed(123); bg_idx <- sample(seq_len(nrow(cov_matrix)), size = 100)
bg_fg <- as.data.frame(cov_matrix[bg_idx, ]); bg_cr <- follic[bg_idx, c("age", "hgb", "clinstg", "ch")]
set.seed(99); ids <- sort(sample(seq_len(nrow(follic)), 20))
X_fg <- as.data.frame(cov_matrix[ids, ]); X_cr <- follic[ids, c("age", "hgb", "clinstg", "ch")]
times <- c(2, 6, 12, 20)

# prediction functions for a fixed (cause, time)
pf_fg <- function(cause, t) function(model, newdata) as.numeric(fg_wrapper(if (cause == 1) fg_cause1 else fg_cause2, newdata, t, cause))
pf_cr <- function(cause, t) function(model, newdata) as.numeric(crsf_wrapper(crsf_fit, newdata, t, cause))
phi_of <- function(pf, X, bg) as.matrix(kernelshap(NULL, X = X, bg_X = bg, pred_fun = function(m, d) pf(m, d), verbose = FALSE)$S)
brute <- function(pf, x, bg) {                       # Shapley formula with explicit enumeration of all coalitions
  p <- ncol(bg); feats <- colnames(bg); phi <- setNames(numeric(p), feats)
  v <- function(A) { nd <- bg; if (length(A)) nd[, A] <- x[rep(1, nrow(bg)), A, drop = FALSE]; mean(pf(NULL, nd)) }
  for (k in seq_len(p)) { others <- setdiff(seq_len(p), k)
    for (s in 0:length(others)) if (length(others) >= s) {
      combs <- if (s == 0) list(integer(0)) else combn(others, s, simplify = FALSE)
      for (A in combs) phi[k] <- phi[k] + factorial(s) * factorial(p - s - 1) / factorial(p) * (v(feats[c(A, k)]) - v(feats[A])) } }
  phi }
res <- list()

cat("\n##### (A) KernelSHAP (exact) versus the Shapley formula by brute-force enumeration (4 patients, t = 12)\n")
dA <- 0
for (model in c("Fine-Gray", "CRSF")) for (cause in 1:2) {
  pf <- if (model == "Fine-Gray") pf_fg(cause, 12) else pf_cr(cause, 12)
  X <- if (model == "Fine-Gray") X_fg else X_cr; bg <- if (model == "Fine-Gray") bg_fg else bg_cr
  S <- phi_of(pf, X[1:4, ], bg)
  for (i in 1:4) dA <- max(dA, max(abs(S[i, ] - brute(pf, X[i, , drop = FALSE], bg))))
}
cat("max |phi_KernelSHAP - phi_formula| =", signif(dA, 3), "\n"); res$A <- dA

cat("\n##### (B) local accuracy: sum_k phi_k = f(x) - mean_bg f   (20 patients, 4 times, 2 causes, 2 models)\n")
dB <- 0
for (model in c("Fine-Gray", "CRSF")) for (cause in 1:2) for (t in times) {
  pf <- if (model == "Fine-Gray") pf_fg(cause, t) else pf_cr(cause, t)
  X <- if (model == "Fine-Gray") X_fg else X_cr; bg <- if (model == "Fine-Gray") bg_fg else bg_cr
  S <- phi_of(pf, X, bg); dB <- max(dB, max(abs(rowSums(S) - (pf(NULL, X) - mean(pf(NULL, bg))))))
}
cat("max deviation =", signif(dB, 3), "\n"); res$B <- dB

cat("\n##### (C) missingness / null player: CIF computed with haemoglobin replaced by a constant\n")
dC <- 0
for (model in c("Fine-Gray", "CRSF")) for (cause in 1:2) {
  base_pf <- if (model == "Fine-Gray") pf_fg(cause, 12) else pf_cr(cause, 12)
  pf <- function(m, d) { d$hgb <- 140; base_pf(m, d) }
  X <- if (model == "Fine-Gray") X_fg else X_cr; bg <- if (model == "Fine-Gray") bg_fg else bg_cr
  S <- phi_of(pf, X, bg); dC <- max(dC, max(abs(S[, "hgb"])))
}
cat("max |phi_hgb| for the model that ignores hgb =", signif(dC, 3), "\n"); res$C <- dC

cat("\n##### (D) symmetry: f depends on (age + age2)/2, background rows have age2 = age, explained patients have age2 = age\n")
dD <- 0
for (cause in 1:2) {
  Xs <- X_cr; Xs$hgb <- Xs$age; bgs <- bg_cr; bgs$hgb <- bgs$age       # column 'hgb' plays the role of the twin feature 'age2'
  pf <- function(m, d) { d2 <- d; d2$age <- (d$age + d$hgb) / 2; d2$hgb <- 140; crsf_wrapper(crsf_fit, d2, 12, cause) |> as.numeric() }
  S <- phi_of(pf, Xs, bgs); dD <- max(dD, max(abs(S[, "age"] - S[, "hgb"])))
}
cat("max |phi_age - phi_age2| =", signif(dD, 3), "\n"); res$D <- dD

cat("\n##### (E) consistency: f'(x) = f(x) + (age - 50)/100 raises the marginal contribution of age whenever age > mean(background age)\n")
bad <- 0; n_ok <- 0
for (model in c("Fine-Gray", "CRSF")) for (cause in 1:2) {
  base_pf <- if (model == "Fine-Gray") pf_fg(cause, 12) else pf_cr(cause, 12)
  pf2 <- function(m, d) base_pf(m, d) + (d$age - 50) / 100
  X <- if (model == "Fine-Gray") X_fg else X_cr; bg <- if (model == "Fine-Gray") bg_fg else bg_cr
  keep <- X$age > mean(bg$age)
  S1 <- phi_of(base_pf, X, bg); S2 <- phi_of(pf2, X, bg)
  d <- (S2[, "age"] - S1[, "age"])[keep]; n_ok <- n_ok + length(d); bad <- bad + sum(d < -1e-12)
}
cat("patients checked:", n_ok, " violations (phi'_age < phi_age):", bad, "\n"); res$E <- bad

cat("\n##### (F) additivity / linearity of the Shapley value in the explained function\n")
dF <- 0; dF2 <- 0
for (model in c("Fine-Gray", "CRSF")) for (t in times) {
  p1 <- if (model == "Fine-Gray") pf_fg(1, t) else pf_cr(1, t); p2 <- if (model == "Fine-Gray") pf_fg(2, t) else pf_cr(2, t)
  X <- if (model == "Fine-Gray") X_fg else X_cr; bg <- if (model == "Fine-Gray") bg_fg else bg_cr
  S1 <- phi_of(p1, X, bg); S2 <- phi_of(p2, X, bg)
  Ssum <- phi_of(function(m, d) p1(m, d) + p2(m, d), X, bg); dF <- max(dF, max(abs(Ssum - (S1 + S2))))
  Slin <- phi_of(function(m, d) 2 * p1(m, d) - 0.5 * p2(m, d), X, bg); dF2 <- max(dF2, max(abs(Slin - (2 * S1 - 0.5 * S2))))
}
cat("max |phi(CIF1 + CIF2) - (phi1 + phi2)| =", signif(dF, 3), "   max |phi(2 f - 0.5 g) - (2 phi_f - 0.5 phi_g)| =", signif(dF2, 3), "\n")
res$F1 <- dF; res$F2 <- dF2

cat("\n##### (G) phi at t = 0 (CIF is zero for every patient)\n")
S0 <- phi_of(function(m, d) rep(0, nrow(d)), X_fg, bg_fg); cat("max |phi| for the zero function =", max(abs(S0)), "\n")
sink()
write.csv(data.frame(check = names(res), max_deviation = unlist(res)), file.path(base, "axiom_verification.csv"), row.names = FALSE)
