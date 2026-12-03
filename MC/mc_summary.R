#!/usr/bin/env Rscript
## mc_summary.R -- summaries of the Monte Carlo study produced by mc_bp.R
## Usage: Rscript mc_summary.R [out_dir=mc_results] [--fit=../application/fit_bp.R]
a <- commandArgs(TRUE); fitf <- "../application/fit_bp.R"; out <- "mc_results"
for (x in a) if (grepl("^--fit=", x)) fitf <- sub("^--fit=", "", x) else out <- x
if (!file.exists(fitf)) fitf <- "fit_bp.R"
L <- readLines(fitf); i0 <- grep("^if \\(sys.nframe\\(\\) == 0\\)", L); tmp <- tempfile(fileext = ".R")
writeLines(if (length(i0)) L[1:(i0[1] - 1)] else L, tmp); source(tmp)
setup <- readRDS(file.path(out, "mc_setup.rds")); eta0 <- setup$eta0; Delta <- setup$Delta; th0 <- eta_to_theta(eta0)
files <- sort(list.files(out, pattern = "^mc_n[0-9]+\\.rds$")); nvec <- as.integer(sub("mc_n([0-9]+)\\.rds", "\\1", files))
o <- order(nvec); files <- files[o]; nvec <- nvec[o]

## ---- asymptotic covariance S(theta_0)^{-1}: S = E_{Z_0 ~ Beta(alpha,beta)}(B' Sigma^{-1} B) by quadrature on Beta quantiles
zg <- qbeta(ppoints(20000), eta0[1], eta0[2])
S1 <- apply(bp_g(eta0, zg, zg, Delta, 2, need_S = TRUE)$Sarr, c(2, 3), mean)
S2 <- apply(bp_g(eta0, zg, rev(zg), Delta, 2, need_S = TRUE)$Sarr, c(2, 3), mean)
cat("check: S does not depend on z_1: max abs diff =", max(abs(S1 - S2)), "\n")
Seta <- S1; Dm <- D_theta_eta(eta0)
cat("S(theta_0) in (alpha,beta,sigma):\n"); print(Seta)
Veta <- solve(Seta); Vth <- Dm %*% Veta %*% t(Dm)
asd1 <- list(alpha = sqrt(diag(Veta))[1], beta = sqrt(diag(Veta))[2], sigma = sqrt(diag(Veta))[3], mu = sqrt(diag(Vth))[1], phi = sqrt(diag(Vth))[2])
truth <- c(alpha = eta0[[1]], beta = eta0[[2]], sigma = eta0[[3]], mu = th0[[1]], phi = th0[[2]])
pars <- names(truth)

rows <- list(); Z <- list()
for (k in seq_along(files)) {
  M <- readRDS(file.path(out, files[k])); n <- nvec[k]; R <- nrow(M)
  good <- !is.na(M$conv) & M$conv == 1 & !is.na(M$spurious) & M$spurious == 0
  cat(sprintf("n = %d: R = %d, converged and genuine: %d (non-converged %d, spurious %d), clipped steps in total %d\n", n, R, sum(good),
              sum(M$conv != 1 | is.na(M$conv)), sum(M$spurious == 1, na.rm = TRUE), sum(M$clip, na.rm = TRUE)))
  G <- M[good, ]
  for (p in pars) {
    e <- G[[paste0("est.", p)]]; sS <- G[[paste0("seS.", p)]]; sW <- G[[paste0("seW.", p)]]; tr <- truth[[p]]
    asd <- asd1[[p]] / sqrt(n)
    rows[[length(rows) + 1]] <- data.frame(n = n, param = p, true = tr, mean = mean(e), bias = mean(e) - tr, relbias_pct = 100 * (mean(e) - tr) / tr,
      sd = sd(e), rmse = sqrt(mean((e - tr)^2)), asy_sd = asd, sd_over_asy = sd(e) / asd, mean_seS = mean(sS), mean_seW = mean(sW),
      cov_S = mean(abs(e - tr) <= 1.96 * sS), cov_W = mean(abs(e - tr) <= 1.96 * sW, na.rm = TRUE), n_ok = sum(good))
    Z[[paste(n, p)]] <- (e - tr) / sS
  }
}
T <- do.call(rbind, rows); write.csv(T, file.path(out, "mc_summary.csv"), row.names = FALSE)
pd <- T; pd[, c("true", "mean", "bias", "sd", "rmse", "asy_sd", "mean_seS", "mean_seW")] <- round(pd[, c("true", "mean", "bias", "sd", "rmse", "asy_sd", "mean_seS", "mean_seW")], 4)
pd[, c("relbias_pct", "sd_over_asy", "cov_S", "cov_W")] <- round(pd[, c("relbias_pct", "sd_over_asy", "cov_S", "cov_W")], 3)
options(width = 200); print(pd, row.names = FALSE)

## ---- joint check: n * empirical covariance of the estimator vs S^{-1}
for (k in seq_along(files)) { M <- readRDS(file.path(out, files[k])); G <- M[!is.na(M$conv) & M$conv == 1 & M$spurious == 0, ]
  C <- nvec[k] * cov(cbind(G$est.alpha, G$est.beta, G$est.sigma))
  cat(sprintf("\nn = %d: n * empirical covariance of (alpha,beta,sigma)-hat (top) vs S^{-1} (bottom)\n", nvec[k])); print(round(C, 3)); print(round(Veta, 3)) }

## ---- LaTeX tables (95% Wald coverage with plug-in S and sandwich)
tex <- function(ps, lab, cap) {
  nm <- c(alpha = "$\\alpha$", beta = "$\\beta$", sigma = "$\\sigma$", mu = "$\\mu$", phi = "$\\phi$")
  s <- c("\\begin{table}[ht]\n\\centering\n\\small\n\\begin{tabular}{rlrrrrrrrrr}\n\\toprule",
         "$n$ & par. & true & bias & rel.\\ bias (\\%) & s.d. & asy.\\ s.d. & RMSE & mean SE & cov.\\ ($\\widehat S$) & cov.\\ (sandwich) \\\\\n\\midrule")
  for (n in nvec) { for (p in ps) { r <- T[T$n == n & T$param == p, ]
      s <- c(s, sprintf("%s & %s & %.4g & %.4f & %.2f & %.4f & %.4f & %.4f & %.4f & %.3f & %.3f \\\\", if (p == ps[1]) n else "", nm[[p]], r$true, r$bias, r$relbias_pct, r$sd, r$asy_sd, r$rmse, r$mean_seS, r$cov_S, r$cov_W)) }
    if (n != nvec[length(nvec)]) s <- c(s, "\\midrule") }
  c(s, "\\bottomrule\n\\end{tabular}", sprintf("\\caption{%s}\n\\label{%s}\n\\end{table}", cap, lab))
}
writeLines(c(tex(c("mu", "phi", "sigma"), "tab:mc_theta", "Monte Carlo results for $(\\mu,\\phi,\\sigma)$: bias, empirical standard deviation (s.d.), asymptotic standard deviation from $S(\\theta_0)^{-1}/n$, RMSE, mean plug-in standard error, and empirical coverage of the nominal 95\\% Wald intervals based on $\\widehat S_n$ and on the sandwich estimator."),
             "", tex(c("alpha", "beta", "sigma"), "tab:mc_eta", "Same as Table~\\ref{tab:mc_theta} for $(\\alpha,\\beta,\\sigma)$.")), file.path(out, "mc_tables.tex"))

## ---- QQ-plots of the standardized estimates (theta_hat - theta_0)/SE
pdf(file.path(out, "mc_qq.pdf"), width = 3.2 * length(pars), height = 3.2 * length(nvec))
par(mfrow = c(length(nvec), length(pars)), mar = c(4, 4, 2, 1))
lab <- c(alpha = expression(alpha), beta = expression(beta), sigma = expression(sigma), mu = expression(mu), phi = expression(phi))
for (n in nvec) for (p in pars) { z <- Z[[paste(n, p)]]; qqnorm(z, main = bquote(.(p) ~ ", n =" ~ .(n)), cex = 0.5, xlab = "N(0,1) quantiles", ylab = "standardized estimate"); abline(0, 1, col = 2) }
dev.off()
cat("\nWritten to", out, ": mc_summary.csv, mc_tables.tex, mc_qq.pdf\n")
