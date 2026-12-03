#!/usr/bin/env Rscript
## =============================================================================
## mc_bp.R -- Monte Carlo for the optimal martingale estimating-function estimator
##            of the beta prime diffusion (Section "Estimation from discretely observed data")
##
## Usage (terminal, from the folder containing this file):
##   Rscript mc_bp.R                         # full study: n = 750,1500,2000; R = 1000; Delta = 1
##   Rscript mc_bp.R --check                 # only validates the simulation scheme (fast)
##   Rscript mc_bp.R --R=40 --n=750 --out=mc_test      # quick test
## Options: --R= --n=750,1500,2000 --Delta=1 --m=200 --cores= --out=mc_results
##          --alpha=15.7 --beta=18.3 --sigma=0.214 --seed=20241 --fit=../application/fit_bp.R
## Results: <out>/mc_n<n>.rds  (one file per sample size; finished sizes are skipped on re-run)
## Summaries: Rscript mc_summary.R <out>
## =============================================================================
suppressMessages(library(parallel))
opt <- list(R = 1000, n = "750,1500,2000", Delta = 1, m = 200, cores = max(1, detectCores() - 1),
            out = "mc_results", alpha = 15.7, beta = 18.3, sigma = 0.214, seed = 20241,
            fit = "../application/fit_bp.R", check = FALSE)
for (a in commandArgs(TRUE)) {
  if (a == "--check") { opt$check <- TRUE; next }
  kv <- strsplit(sub("^--", "", a), "=")[[1]]
  if (length(kv) == 2 && kv[1] %in% names(opt)) opt[[kv[1]]] <- if (kv[1] %in% c("out", "fit", "n")) kv[2] else as.numeric(kv[2])
}
if (!file.exists(opt$fit)) opt$fit <- "fit_bp.R"
if (!file.exists(opt$fit)) stop("fit_bp.R not found; use --fit=path/to/fit_bp.R")
src <- readLines(opt$fit); src <- src[!(grepl("^if \\(sys.nframe\\(\\) == 0\\)", src))]   # source functions only
tmp <- tempfile(fileext = ".R")
## cut the command-line driver (everything from 'if (sys.nframe() == 0)' on) if present
i0 <- grep("^if \\(sys.nframe\\(\\) == 0\\)", readLines(opt$fit)); L <- readLines(opt$fit)
writeLines(if (length(i0)) L[1:(i0[1] - 1)] else L, tmp); source(tmp)
Delta <- opt$Delta; eta0 <- c(alpha = opt$alpha, beta = opt$beta, sigma = opt$sigma)
nvec <- as.integer(strsplit(opt$n, ",")[[1]])

## ---- simulation of the Jacobi diffusion Z and Y = Z/(1-Z) --------------------------------
## Euler-Maruyama on a fine grid (m sub-steps per observation interval), Z_0 ~ Beta(alpha, beta) (stationary law).
## dZ = (sigma^2/2) (alpha - (alpha+beta) Z) dt + sigma sqrt(Z (1-Z)) dW ; Z is kept in [eps, 1-eps].
sim_bp <- function(n, eta, Delta, m) {
  a <- eta[1]; b <- eta[2]; s <- eta[3]; d <- Delta / m; sq <- s * sqrt(d); k0 <- 0.5 * s^2 * a * d; k1 <- 0.5 * s^2 * (a + b) * d
  eps <- 1e-10; z <- rbeta(1, a, b); out <- numeric(n); out[1] <- z; clip <- 0L
  E <- matrix(rnorm((n - 1) * m), nrow = m)
  for (i in 2:n) {
    e <- E[, i - 1]
    for (k in 1:m) {
      z <- z + k0 - k1 * z + sq * sqrt(z * (1 - z)) * e[k]
      if (z < eps) { z <- eps; clip <- clip + 1L } else if (z > 1 - eps) { z <- 1 - eps; clip <- clip + 1L }
    }
    out[i] <- z
  }
  list(y = out / (1 - out), clip = clip)
}

## ---- validation of the simulation scheme -------------------------------------------------
check_sim <- function(eta, Delta, m, N = 40000) {
  set.seed(1); x <- sim_bp(N, eta, Delta, m); z <- x$y / (1 + x$y)
  lam1 <- eta[3]^2 * (eta[1] + eta[2]) / 2
  cat(sprintf("Scheme check (n = %d, m = %d sub-steps, clipped steps: %d)\n", N, m, x$clip))
  ks <- suppressWarnings(ks.test(z[seq(1, N, by = 5)], "pbeta", eta[1], eta[2]))
  cat(sprintf("  marginal Beta(alpha,beta): KS distance (thinned) = %.4f, p = %.3f\n", ks$statistic, ks$p.value))
  cat(sprintf("  lag-1 autocorrelation: sample = %.4f, theory exp(-lambda_1 Delta) = %.4f\n", cor(z[-1], z[-N]), exp(-lam1 * Delta)))
  cat(sprintf("  mean/var of Z: sample %.4f / %.5f, theory %.4f / %.5f\n", mean(z), var(z), eta[1] / sum(eta[1:2]),
              eta[1] * eta[2] / (sum(eta[1:2])^2 * (sum(eta[1:2]) + 1))))
  zg <- z[-N]; br <- quantile(zg, seq(0, 1, length.out = 11)); bin <- cut(zg, br, include.lowest = TRUE)
  zc <- tapply(zg, bin, mean); cm <- cond_moments(zc, eta, Delta)
  cat("  conditional mean/variance by decile of Z_{t-1} (sample vs theory):\n")
  print(round(cbind(z = zc, mean_sample = tapply(z[-1], bin, mean), mean_theory = cm$mean,
                    var_sample = tapply(z[-1], bin, var), var_theory = cm$var), 5))
}
if (opt$check) { check_sim(eta0, Delta, opt$m); quit(save = "no") }

## ---- one replicate -------------------------------------------------------------------------
one_rep <- function(r, n, idx) {
  set.seed(opt$seed + 100000 * idx + r)
  t0 <- proc.time()[3]; sm <- sim_bp(n, eta0, Delta, opt$m)
  f <- tryCatch(suppressWarnings(fit_bp(sm$y, Delta, 2, 0, verbose = FALSE)), error = function(e) NULL)
  nm <- c("alpha", "beta", "sigma", "mu", "phi")
  na <- rep(NA_real_, 5); names(na) <- nm
  if (is.null(f)) return(c(rep = r, n = n, conv = 0, normF = NA, spurious = NA, clip = sm$clip, time = proc.time()[3] - t0,
                           est = na, seS = na, seW = na))
  covW <- tryCatch(solve(f$W) %*% f$V %*% t(solve(f$W)) / f$n, error = function(e) matrix(NA, 3, 3))
  rho <- exp(-f$eta[3]^2 * (f$eta[1] + f$eta[2]) / 2 * Delta)
  est <- c(f$eta, f$theta[1:2]);  seS <- c(f$se_eta_S, f$se_theta_S[1:2]);  seW <- c(sqrt(diag(covW)), f$se_theta_W[1:2])
  names(est) <- names(seS) <- names(seW) <- nm
  c(rep = r, n = n, conv = as.numeric(f$converged), normF = f$normF, spurious = as.numeric(rho < 1e-3), clip = sm$clip,
    time = proc.time()[3] - t0, est = est, seS = seS, seW = seW)
}

dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
saveRDS(list(opt = opt, eta0 = eta0, Delta = Delta), file.path(opt$out, "mc_setup.rds"))
cat(sprintf("Monte Carlo: R = %d, n = %s, Delta = %g, true (alpha, beta, sigma) = (%g, %g, %g), m = %d, cores = %d\n",
            opt$R, opt$n, Delta, eta0[1], eta0[2], eta0[3], opt$m, opt$cores))
check_sim(eta0, Delta, opt$m, N = 20000)
for (idx in seq_along(nvec)) {
  n <- nvec[idx]; f <- file.path(opt$out, sprintf("mc_n%d.rds", n))
  if (file.exists(f)) { cat("n =", n, ": already done (", f, ")\n"); next }
  t0 <- proc.time()[3]
  res <- mclapply(1:opt$R, one_rep, n = n, idx = idx, mc.cores = opt$cores, mc.preschedule = TRUE)
  bad <- sapply(res, function(x) inherits(x, "try-error") || is.null(x) || length(x) != length(res[[1]]))
  if (any(bad)) { ok <- which(!bad)[1]; res[bad] <- list(rep(NA_real_, length(res[[ok]]))) }
  M <- as.data.frame(do.call(rbind, res)); saveRDS(M, f)
  cat(sprintf("n = %d done in %.1f min: converged %d/%d, spurious roots %d, mean time/rep %.2f s\n", n, (proc.time()[3] - t0) / 60,
              sum(M$conv == 1, na.rm = TRUE), opt$R, sum(M$spurious == 1, na.rm = TRUE), mean(M$time, na.rm = TRUE)))
}
cat("Finished. Now run: Rscript mc_summary.R", opt$out, "\n")
