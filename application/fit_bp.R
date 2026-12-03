#!/usr/bin/env Rscript
## =============================================================================
## fit_bp.R -- Beta prime diffusion: diagnostics and estimation from a .csv
##
## Usage (from a terminal):
##   Rscript fit_bp.R data.csv [--col=NAME_OR_INDEX] [--Delta=1] [--scale=none|median|NUMBER]
##                    [--J=2] [--out=bp_out] [--sep=,] [--dec=.] [--header=TRUE]
##                    [--multistart=0] [--drop_nonpos=FALSE]
## Usage (from R):   source("fit_bp.R"); res <- run_bp(y, Delta = 1)   # y = positive series
##
## Model: Y_t stationary beta prime diffusion with parameters theta = (mu, phi, sigma),
##   alpha = mu (1 + phi),  beta = phi + 2.   Observations at equally spaced times (spacing Delta).
## Estimator: martingale estimating function of the paper (Section "Estimation from discretely
##   observed data"), with the optimal weight a* = B' Sigma^{-1}, on the scale Z = Y / (1 + Y):
##   h_j(z0, z1) = Q_j(z1) - exp(-lambda_j Delta) Q_j(z0),  j = 1..J,   G_n = sum_i a*(z_{i-1}) h(z_{i-1}, z_i).
## Internally the parameter is eta = (alpha, beta, sigma); the roots of G_n are invariant to the
##   reparametrization, and (mu, phi, sigma) is obtained by the delta method.
## Only sigma^2 * Delta is identifiable from equally spaced data; Delta = 1 just fixes the time unit.
## Observations with NA are allowed: only consecutive pairs (z_{i-1}, z_i) with both values observed are used.
## NOTE: the model has no scale parameter; if the data scale is arbitrary use --scale (e.g. median).
## =============================================================================

## ---------------------------------------------------------------------------
## 1. Polynomial machinery (coefficient vectors; entry k+1 <-> z^k)
## ---------------------------------------------------------------------------
polyprod <- function(p, q, M) {
  r <- numeric(length(p) + length(q) - 1)
  for (i in seq_along(p)) r[i + seq_along(q) - 1] <- r[i + seq_along(q) - 1] + p[i] * q
  out <- numeric(M + 1); m <- min(M + 1, length(r)); out[seq_len(m)] <- r[seq_len(m)]; out
}
## Q_j(z; a, b) = 2F1(-j, j + a + b - 1; a; z) as a coefficient vector of length M + 1
Qcoef <- function(j, a, b, M) {
  q <- numeric(M + 1); q[1] <- 1
  if (j >= 1) for (k in 1:j) { i <- k - 1
    q[k + 1] <- q[k] * (-j + i) * (j + a + b - 1 + i) / ((a + i) * (i + 1)) }
  q
}
## derivatives of the coefficients of Q_j with respect to (a, b, s); s does not enter
dQcoef <- function(j, a, b, M) {
  q <- Qcoef(j, a, b, M); da <- db <- numeric(M + 1)
  if (j >= 1) for (k in 1:j) { i <- 0:(k - 1)
    da[k + 1] <- q[k + 1] * sum(1 / (j + a + b - 1 + i) - 1 / (a + i))
    db[k + 1] <- q[k + 1] * sum(1 / (j + a + b - 1 + i)) }
  cbind(da, db, 0)
}
## generator on polynomials of degree <= M, in the monomial basis (bidiagonal)
Amat <- function(a, b, s, M) {
  A <- matrix(0, M + 1, M + 1)
  for (k in 1:M) { A[k, k + 1] <- s^2 / 2 * k * (a + k - 1); A[k + 1, k + 1] <- -s^2 / 2 * k * (a + b + k - 1) }
  A
}
expm_t <- function(A) {
  nrm <- max(rowSums(abs(A))); s <- max(0, ceiling(log2(max(nrm, 1e-16))) + 1)
  B <- A / 2^s; E <- diag(nrow(A)); term <- diag(nrow(A))
  for (k in 1:25) { term <- term %*% B / k; E <- E + term }
  for (i in seq_len(s)) E <- E %*% E
  E
}
## All polynomial objects for the estimating function, for eta = (a, b, s) = (alpha, beta, sigma)
bp_ops <- function(eta, Delta, J) {
  a <- eta[1]; b <- eta[2]; s <- eta[3]; M <- 2 * J
  E <- expm_t(Delta * Amat(a, b, s, M))                       # E(Z_1^k | Z_0 = z) <-> E %*% e_k
  Q <- lapply(1:J, function(j) Qcoef(j, a, b, M))
  dQ <- lapply(1:J, function(j) dQcoef(j, a, b, M))
  lam <- sapply(1:J, function(j) s^2 / 2 * j * (j + a + b - 1))
  dlam <- t(sapply(1:J, function(j) c(s^2 / 2 * j, s^2 / 2 * j, s * j * (j + a + b - 1))))
  ex <- exp(-lam * Delta)
  Bc <- array(0, c(J, 3, M + 1)); Sc <- array(0, c(J, J, M + 1))
  for (j in 1:J) {
    for (k in 1:3)
      Bc[j, k, ] <- drop(E %*% dQ[[j]][, k]) - (-Delta * dlam[j, k] * ex[j] * Q[[j]] + ex[j] * dQ[[j]][, k])
    for (l in 1:J) {
      pr <- polyprod(Q[[j]], Q[[l]], M)
      Sc[j, l, ] <- drop((E - ex[j] * ex[l] * diag(M + 1)) %*% pr)
    }
  }
  list(E = E, Q = Q, lam = lam, ex = ex, Bc = Bc, Sc = Sc, M = M, J = J)
}
vander <- function(z, M) outer(z, 0:M, "^")

## ---------------------------------------------------------------------------
## 2. Estimating function: g* = a* h, and the matrices needed for standard errors
## ---------------------------------------------------------------------------
## returns g (n x 3 matrix of g*(z0_i, z1_i; eta)) and, if need_S, the n x 3 x 3 array B' Sigma^{-1} B
bp_g <- function(eta, z0, z1, Delta, J, need_S = FALSE) {
  op <- bp_ops(eta, Delta, J); M <- op$M; n <- length(z0)
  X0 <- vander(z0, M); X1 <- vander(z1, M)
  h <- sapply(1:J, function(j) drop(X1 %*% op$Q[[j]]) - op$ex[j] * drop(X0 %*% op$Q[[j]]))
  h <- matrix(h, n, J)
  Bz <- array(0, c(n, J, 3)); Sg <- array(0, c(n, J, J))
  for (j in 1:J) { for (k in 1:3) Bz[, j, k] <- drop(X0 %*% op$Bc[j, k, ])
                   for (l in 1:J) Sg[, j, l] <- drop(X0 %*% op$Sc[j, l, ]) }
  g <- matrix(0, n, 3); Sarr <- NULL
  if (need_S) Sarr <- array(0, c(n, 3, 3))
  if (J == 2) {
    det <- Sg[, 1, 1] * Sg[, 2, 2] - Sg[, 1, 2]^2
    sinv <- function(u1, u2) cbind((Sg[, 2, 2] * u1 - Sg[, 1, 2] * u2) / det, (-Sg[, 1, 2] * u1 + Sg[, 1, 1] * u2) / det)
    w <- sinv(h[, 1], h[, 2])
    for (k in 1:3) g[, k] <- Bz[, 1, k] * w[, 1] + Bz[, 2, k] * w[, 2]
    if (need_S) {
      Wk <- lapply(1:3, function(k) sinv(Bz[, 1, k], Bz[, 2, k]))
      for (k in 1:3) for (m in 1:3) Sarr[, k, m] <- Bz[, 1, k] * Wk[[m]][, 1] + Bz[, 2, k] * Wk[[m]][, 2]
    }
  } else {
    for (i in 1:n) {
      Si <- matrix(Sg[i, , ], J, J); Bi <- matrix(Bz[i, , ], J, 3)
      Y <- solve(Si, cbind(h[i, ], Bi))
      g[i, ] <- drop(t(Bi) %*% Y[, 1])
      if (need_S) Sarr[i, , ] <- t(Bi) %*% Y[, 2:4]
    }
  }
  list(g = g, Sarr = Sarr, min_det = if (J == 2) min(det) else NA)
}
bp_G <- function(eta, z0, z1, Delta, J) colSums(bp_g(eta, z0, z1, Delta, J)$g)

## numerical Jacobian (central differences, relative step)
num_jac <- function(f, x, rel = 1e-5) {
  f0 <- f(x); J <- matrix(0, length(f0), length(x))
  for (k in seq_along(x)) { st <- rel * max(abs(x[k]), 1e-3); xp <- xm <- x; xp[k] <- x[k] + st; xm[k] <- x[k] - st
    J[, k] <- (f(xp) - f(xm)) / (2 * st) }
  J
}

## ---------------------------------------------------------------------------
## 3. Starting values and root finding
## ---------------------------------------------------------------------------
beta_mle <- function(z) {
  m <- mean(z); v <- var(z); k <- max(m * (1 - m) / v - 1, 0.5)
  o <- optim(log(c(m * k, (1 - m) * k)), function(p) -sum(dbeta(z, exp(p[1]), exp(p[2]), log = TRUE)), method = "BFGS")
  exp(o$par)
}
start_values <- function(z, Delta) {
  ab <- beta_mle(z[!is.na(z)])
  zz <- z[!is.na(z)]; rho <- suppressWarnings(cor(z[-1], z[-length(z)], use = "pairwise.complete.obs")); rho <- max(rho, 1e-2)
  sig <- sqrt(-2 * log(rho) / ((ab[1] + ab[2]) * Delta))
  c(ab, sig)
}
## Newton with backtracking in u = log(eta) on F(u) = G(exp(u)) / n; fallback: BFGS on ||F||^2
solve_ee <- function(eta0, z0, z1, Delta, J, maxit = 60, tol = 1e-9) {
  n <- length(z0)
  Ff <- function(u) bp_G(exp(u), z0, z1, Delta, J) / n
  u <- log(eta0); Fu <- Ff(u); conv <- FALSE
  for (it in 1:maxit) {
    if (sqrt(sum(Fu^2)) < tol) { conv <- TRUE; break }
    Jm <- num_jac(Ff, u)
    step <- tryCatch(solve(Jm, Fu), error = function(e) NULL)
    if (is.null(step)) break
    t <- 1; ok <- FALSE
    while (t > 1e-6) { un <- u - t * step; Fn <- tryCatch(Ff(un), error = function(e) rep(NA, 3))
      if (all(is.finite(Fn)) && sum(Fn^2) < sum(Fu^2)) { ok <- TRUE; break }; t <- t / 2 }
    if (!ok) break
    u <- un; Fu <- Fn
  }
  if (!conv && sqrt(sum(Fu^2)) < tol) conv <- TRUE
  if (!conv) {
    o <- optim(u, function(v) { f <- tryCatch(Ff(v), error = function(e) rep(1e3, 3)); sum(f^2) }, method = "BFGS", control = list(maxit = 300, reltol = 1e-14))
    if (o$value < sum(Fu^2)) { u <- o$par; Fu <- Ff(u) }
    conv <- sqrt(sum(Fu^2)) < 1e-6
  }
  list(eta = exp(u), normF = sqrt(sum(Fu^2)), converged = conv)
}

## ---------------------------------------------------------------------------
## 4. Reparametrization and delta method
## ---------------------------------------------------------------------------
eta_to_theta <- function(eta) c(mu = eta[1] / (eta[2] - 1), phi = eta[2] - 2, sigma = eta[3])
D_theta_eta <- function(eta) rbind(c(1 / (eta[2] - 1), -eta[1] / (eta[2] - 1)^2, 0), c(0, 1, 0), c(0, 0, 1))
delta_se <- function(f, eta, Cov_eta) {   # f: function of eta returning a scalar or vector
  Jf <- num_jac(function(e) as.numeric(f(e)), eta); sqrt(pmax(diag(Jf %*% Cov_eta %*% t(Jf)), 0))
}

## ---------------------------------------------------------------------------
## 5. Main fitting function
## ---------------------------------------------------------------------------
fit_bp <- function(y, Delta = 1, J = 2, multistart = 0, verbose = TRUE) {
  z <- y / (1 + y); n1 <- length(z)
  idx <- which(!is.na(z[-1]) & !is.na(z[-n1])); z0 <- z[-n1][idx]; z1 <- z[-1][idx]; n <- length(idx)
  if (n < 50) stop("Too few consecutive pairs (", n, ").")
  eta0 <- start_values(z, Delta)
  sol <- solve_ee(eta0, z0, z1, Delta, J)
  eta <- sol$eta
  ## covariance: plug-in S (main), and W, V (Theorem, part iii)
  pg <- bp_g(eta, z0, z1, Delta, J, need_S = TRUE)
  Shat <- apply(pg$Sarr, c(2, 3), mean)
  What <- num_jac(function(e) bp_G(e, z0, z1, Delta, J), eta) / n
  Vhat <- crossprod(pg$g) / n
  Cov_S <- solve(Shat) / n
  Cov_W <- tryCatch(solve(What) %*% Vhat %*% t(solve(What)) / n, error = function(e) matrix(NA, 3, 3))
  Dm <- D_theta_eta(eta); theta <- eta_to_theta(eta)
  CovT_S <- Dm %*% Cov_S %*% t(Dm); CovT_W <- Dm %*% Cov_W %*% t(Dm)
  ## other roots (random starts)
  roots <- NULL
  if (multistart > 0) {
    set.seed(1); R <- list()
    for (r in 1:multistart) {
      e0 <- eta * exp(rnorm(3, 0, 0.3)); s <- tryCatch(solve_ee(e0, z0, z1, Delta, J), error = function(e) NULL)
      ## G_n -> 0 as sigma -> infinity (zero autocorrelation); such 'roots' are not genuine and are discarded
      if (!is.null(s) && s$converged && exp(-s$eta[3]^2 * (s$eta[1] + s$eta[2]) / 2 * Delta) > 1e-3) R[[length(R) + 1]] <- s$eta
    }
    if (length(R)) roots <- unique(round(do.call(rbind, R), 3))
  }
  res <- list(eta = setNames(eta, c("alpha", "beta", "sigma")), theta = theta, Delta = Delta, J = J, n = n,
              normF = sol$normF, converged = sol$converged, start = eta0,
              S = Shat, W = What, V = Vhat, Cov_eta = Cov_S,
              Cov_theta_S = CovT_S, Cov_theta_W = CovT_W,
              se_theta_S = sqrt(diag(CovT_S)), se_theta_W = sqrt(diag(CovT_W)),
              se_eta_S = sqrt(diag(Cov_S)), roots = roots, z0 = z0, z1 = z1, min_det = pg$min_det)
  res$derived <- derived_quantities(eta, Cov_S, Delta)
  res
}

derived_quantities <- function(eta, Cov_eta, Delta) {
  fs <- list(
    "sigma^2 * Delta" = function(e) e[3]^2 * Delta,
    "lambda_1 (rate of the ACF, per time unit)" = function(e) e[3]^2 * (e[1] + e[2]) / 2,
    "half-life ln(2)/lambda_1" = function(e) log(2) / (e[3]^2 * (e[1] + e[2]) / 2),
    "lag-Delta autocorrelation exp(-lambda_1 Delta)" = function(e) exp(-e[3]^2 * (e[1] + e[2]) / 2 * Delta),
    "tail index of Y (beta - 1)" = function(e) e[2] - 1,
    "median of Y" = function(e) { q <- qbeta(0.5, e[1], e[2]); q / (1 - q) })
  out <- t(sapply(fs, function(f) c(est = f(eta), se = delta_se(f, eta, Cov_eta))))
  EY <- if (eta[2] > 2) c(est = eta[1] / (eta[2] - 1), se = delta_se(function(e) e[1] / (e[2] - 1), eta, Cov_eta)) else c(est = Inf, se = NA)
  rbind(out, "mean of Y (finite iff beta > 2)" = EY)
}

print_fit <- function(fit) {
  cat("\n================ Beta prime diffusion: estimation ================\n")
  cat(sprintf("pairs used: n = %d   Delta = %g   J = %d   converged: %s   ||G_n||/n = %.2e\n", fit$n, fit$Delta, fit$J, fit$converged, fit$normF))
  tab <- data.frame(estimate = fit$theta, se_S = fit$se_theta_S, se_W = fit$se_theta_W)
  tab$lower95 <- tab$estimate - 1.96 * tab$se_S; tab$upper95 <- tab$estimate + 1.96 * tab$se_S
  cat("\nParameters (mu, phi, sigma); se_S: plug-in S^{-1}/n; se_W: sandwich W^{-1} V W^{-T}/n\n"); print(round(tab, 4))
  tab2 <- data.frame(estimate = fit$eta, se = fit$se_eta_S)
  tab2$lower95 <- tab2$estimate - 1.96 * tab2$se; tab2$upper95 <- tab2$estimate + 1.96 * tab2$se
  cat("\nParameters (alpha, beta, sigma)\n"); print(round(tab2, 4))
  cat("\nDerived quantities (delta method)\n"); print(round(fit$derived, 4))
  if (fit$eta["alpha"] <= 1 || fit$eta["beta"] <= 1)
    cat("\nWARNING: estimated alpha or beta <= 1: outside the parameter set Theta of the theory (boundaries attainable).\n")
  if (fit$eta["alpha"] < 2 || fit$eta["beta"] < 2)
    cat("NOTE: alpha or beta is close to 1; simulation of the process requires care near the boundary.\n")
  if (!fit$converged) cat("\nWARNING: the root finder did not converge to ||G_n||/n < 1e-9; check the starting value.\n")
  if (!is.null(fit$roots)) { cat("\nDistinct genuine roots found from random starts (alpha, beta, sigma):\n"); print(fit$roots)
    if (nrow(fit$roots) > 1) cat("WARNING: more than one root found (identifiability condition (H2) may fail for this sample).\n") }
}

## ---------------------------------------------------------------------------
## 6. Diagnostics
## ---------------------------------------------------------------------------
hill <- function(y, kmax) { ys <- sort(y, decreasing = TRUE); ks <- 10:kmax
  sapply(ks, function(k) 1 / mean(log(ys[1:k] / ys[k + 1]))) -> h; list(k = ks, alpha = h) }

## --- initial diagnostics (before fitting)
diag_pre <- function(y, Delta, file = NULL) {
  z <- y / (1 + y); n <- length(y); yy <- y[!is.na(y)]; zz <- z[!is.na(z)]
  cat("\n================ Initial diagnostics ================\n")
  cat(sprintf("n = %d (non-missing: %d); min = %.4g, median = %.4g, mean = %.4g, max = %.4g\n", n, length(yy), min(yy), median(yy), mean(yy), max(yy)))
  cat(sprintf("skewness of log(Y): %.3f; coefficient of variation of Y: %.3f\n", mean((log(yy) - mean(log(yy)))^3) / sd(log(yy))^3, sd(yy) / mean(yy)))
  rho1 <- cor(z[-1], z[-n], use = "pairwise.complete.obs")
  cat(sprintf("lag-1 autocorrelation of Z = Y/(1+Y): %.3f  (implied lambda_1 = %.3f per time unit)\n", rho1, -log(max(rho1, 1e-6)) / Delta))
  ab <- beta_mle(zz)
  cat(sprintf("marginal Beta MLE of Z: alpha = %.3f, beta = %.3f  (Y ~ beta prime(alpha, beta))\n", ab[1], ab[2]))
  ks <- suppressWarnings(ks.test(zz, "pbeta", ab[1], ab[2]))
  cat(sprintf("Kolmogorov-Smirnov distance to the fitted Beta: %.4f (p-value %.3f; only indicative, the data are dependent)\n", ks$statistic, ks$p.value))
  h2 <- floor(length(zz) / 2); ks2 <- suppressWarnings(ks.test(zz[1:h2], zz[(h2 + 1):length(zz)]))
  cat(sprintf("stationarity check, first vs second half (KS): distance %.4f, p-value %.3f\n", ks2$statistic, ks2$p.value))
  hl <- hill(yy, floor(length(yy) / 2)); k10 <- floor(0.1 * length(yy)); hk <- hl$alpha[hl$k == max(10, k10)]
  cat(sprintf("Hill estimate of the tail index of Y (top 10%%): %.3f  (beta - 1 under the model; marginal MLE gives %.3f). The Hill estimator is biased downwards unless the tail is close to a pure power law, so this is only indicative.\n", hk, ab[2] - 1))
  if (!is.null(file)) { pdf(file, width = 10, height = 8); on.exit(dev.off()) }
  op <- par(mfrow = c(3, 3), mar = c(4, 4, 2, 1)); on.exit(par(op), add = TRUE)
  plot(y, type = "l", xlab = "time index", ylab = "Y", main = "Series"); plot(log(y), type = "l", xlab = "time index", ylab = "log Y", main = "log-series")
  hist(zz, breaks = 40, freq = FALSE, main = "Z = Y/(1+Y) and fitted Beta", xlab = "z"); curve(dbeta(x, ab[1], ab[2]), add = TRUE, col = 2, lwd = 2)
  qqplot(qbeta(ppoints(length(zz)), ab[1], ab[2]), zz, xlab = "Beta quantiles", ylab = "sample quantiles of Z", main = "QQ-plot of Z"); abline(0, 1, col = 2)
  ys <- sort(yy); sv <- 1 - (seq_along(ys) - 0.5) / length(ys)
  plot(log(ys), log(sv), type = "l", xlab = "log y", ylab = "log survival", main = "Tail of Y (slope ~ -(beta-1))")
  yg <- exp(seq(log(min(ys)), log(max(ys)), length.out = 200)); lines(log(yg), log(pbeta(1 / (1 + yg), ab[2], ab[1])), col = 2, lty = 2)
  legend("bottomleft", c("empirical", "marginal BP fit"), col = c(1, 2), lty = c(1, 2), bty = "n", cex = 0.8)
  plot(hl$k, hl$alpha, type = "l", xlab = "k (order statistics)", ylab = "Hill estimate", main = "Hill plot"); abline(h = ab[2] - 1, col = 2, lty = 2)
  acf(z, na.action = na.pass, lag.max = 30, main = "ACF of Z"); pacf(z, na.action = na.pass, lag.max = 30, main = "PACF of Z")
  plot(z[-n], z[-1], pch = 16, cex = 0.4, xlab = "Z_{t-1}", ylab = "Z_t", main = "Lag-1 scatter of Z")
  invisible(list(beta_mle = ab, hill = hk, rho1 = rho1))
}

## conditional mean and variance of Z_1 given Z_0 = z under eta
cond_moments <- function(z, eta, Delta) {
  M <- 2; E <- expm_t(Delta * Amat(eta[1], eta[2], eta[3], M)); X <- vander(z, M)
  m1 <- drop(X %*% E[, 2]); m2 <- drop(X %*% E[, 3]); list(mean = m1, var = m2 - m1^2)
}

## --- diagnostics after the fit
diag_post <- function(fit, y, file = NULL, Jd = 4) {
  eta <- unname(fit$eta); Delta <- fit$Delta; z0 <- fit$z0; z1 <- fit$z1; n <- fit$n
  op <- bp_ops(eta, Delta, Jd); X0 <- vander(z0, op$M); X1 <- vander(z1, op$M)
  h <- sapply(1:Jd, function(j) drop(X1 %*% op$Q[[j]]) - op$ex[j] * drop(X0 %*% op$Q[[j]]))
  sd_c <- sapply(1:Jd, function(j) sqrt(pmax(drop(X0 %*% op$Sc[j, j, ]), 1e-12)))
  r <- h / sd_c
  cat("\n================ Diagnostics after the fit ================\n")
  cat("Standardized martingale residuals r_j = h_j / sqrt(Sigma_jj), j = 1..", Jd, " (j <= ", fit$J, " used in the estimation; larger j are out-of-sample checks)\n", sep = "")
  tab <- t(sapply(1:Jd, function(j) {
    lb <- Box.test(r[, j], lag = 10, type = "Ljung-Box")$p.value
    c(mean = mean(r[, j]), t_mean = mean(r[, j]) * sqrt(n) / sd(r[, j]), sd = sd(r[, j]), acf1 = cor(r[-1, j], r[-n, j]), LjungBox_p = lb,
      cor_z0 = cor(r[, j], z0), cor_z0sq = cor(r[, j], z0^2)) }))
  rownames(tab) <- paste0("j=", 1:Jd); print(round(tab, 3))
  cat("Under the model: mean ~ 0 (|t| < 2), sd ~ 1 (not exactly: only the diagonal is standardized), no autocorrelation, no relation with z_{t-1}.\n")
  ## marginal
  ab <- eta[1:2]; zz <- c(z0, z1[n]); ks <- suppressWarnings(ks.test(zz, "pbeta", ab[1], ab[2]))
  cat(sprintf("KS distance between the sample of Z and Beta(alpha_hat, beta_hat): %.4f (indicative only)\n", ks$statistic))
  if (!is.null(file)) { pdf(file, width = 10, height = 8); on.exit(dev.off()) }
  opar <- par(mfrow = c(3, 3), mar = c(4, 4, 2, 1)); on.exit(par(opar), add = TRUE)
  hist(zz, breaks = 40, freq = FALSE, main = "Z and fitted Beta", xlab = "z"); curve(dbeta(x, ab[1], ab[2]), add = TRUE, col = 2, lwd = 2)
  qqplot(qbeta(ppoints(length(zz)), ab[1], ab[2]), zz, xlab = "fitted Beta quantiles", ylab = "sample quantiles of Z", main = "QQ-plot of Z"); abline(0, 1, col = 2)
  yy <- y[!is.na(y)]; ys <- sort(yy); sv <- 1 - (seq_along(ys) - 0.5) / length(ys)
  plot(log(ys), log(sv), type = "l", xlab = "log y", ylab = "log survival", main = "Tail of Y: data vs fit")
  yg <- exp(seq(log(min(ys)), log(max(ys)), length.out = 200)); lines(log(yg), log(pbeta(1 / (1 + yg), ab[2], ab[1])), col = 2, lty = 2)
  ## ACF of Z vs exp(-lambda_1 h)
  lam1 <- eta[3]^2 * (eta[1] + eta[2]) / 2; L <- 30
  ac <- acf(y / (1 + y), plot = FALSE, na.action = na.pass, lag.max = L)$acf[-1]
  plot(1:L, ac, type = "h", xlab = "lag (in observations)", ylab = "ACF of Z", main = "ACF of Z vs exp(-lambda_1 h Delta)")
  lines(1:L, exp(-lam1 * Delta * (1:L)), col = 2, lwd = 2)
  ## conditional mean and variance by bins
  br <- quantile(z0, seq(0, 1, length.out = 21)); bin <- cut(z0, br, include.lowest = TRUE)
  zc <- tapply(z0, bin, mean); mm <- tapply(z1, bin, mean); vv <- tapply(z1, bin, var)
  zg <- seq(min(z0), max(z0), length.out = 200); cm <- cond_moments(zg, eta, Delta)
  plot(zc, mm, pch = 16, xlab = "z_{t-1} (bin mean)", ylab = "E(Z_t | Z_{t-1})", main = "Conditional mean"); lines(zg, cm$mean, col = 2, lwd = 2)
  plot(zc, vv, pch = 16, xlab = "z_{t-1} (bin mean)", ylab = "Var(Z_t | Z_{t-1})", main = "Conditional variance"); lines(zg, cm$var, col = 2, lwd = 2)
  acf(r[, 1], main = "ACF of residuals, j = 1"); acf(r[, 2], main = "ACF of residuals, j = 2")
  plot(z0, r[, min(3, Jd)], pch = 16, cex = 0.3, xlab = "z_{t-1}", ylab = "r_3", main = "Residual j = 3 vs z_{t-1}"); abline(h = 0, col = 2)
  invisible(list(resid = r, table = tab))
}

## ---------------------------------------------------------------------------
## 7. Driver
## ---------------------------------------------------------------------------
run_bp <- function(y, Delta = 1, J = 2, scale = "none", out = "bp_out", multistart = 0, drop_nonpos = FALSE) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  y <- as.numeric(y)
  bad <- which(!is.na(y) & y <= 0)
  if (length(bad)) { if (drop_nonpos) { cat("Setting", length(bad), "non-positive values to NA.\n"); y[bad] <- NA }
                     else stop(length(bad), " non-positive values; use drop_nonpos=TRUE or transform the data.") }
  sc <- 1; if (identical(scale, "median")) sc <- median(y, na.rm = TRUE) else if (!identical(scale, "none")) sc <- as.numeric(scale)
  if (sc != 1) { cat("Data divided by scale =", sc, "\n"); y <- y / sc }
  d0 <- diag_pre(y, Delta, file = file.path(out, "diagnostics_pre.pdf"))
  fit <- fit_bp(y, Delta, J, multistart)
  print_fit(fit)
  dp <- diag_post(fit, y, file = file.path(out, "diagnostics_post.pdf"))
  fit$scale <- sc
  saveRDS(list(fit = fit, pre = d0, post = dp), file.path(out, "fit_bp.rds"))
  tab <- data.frame(parameter = names(fit$theta), estimate = fit$theta, se_S = fit$se_theta_S, se_W = fit$se_theta_W)
  write.csv(tab, file.path(out, "estimates.csv"), row.names = FALSE)
  cat("\nFiles written to", out, ": diagnostics_pre.pdf, diagnostics_post.pdf, estimates.csv, fit_bp.rds\n")
  invisible(fit)
}

if (sys.nframe() == 0) {
  args <- commandArgs(TRUE)
  if (length(args) < 1) stop("Usage: Rscript fit_bp.R data.csv [--col=] [--Delta=] [--scale=] [--J=] [--out=] [--sep=] [--dec=] [--header=] [--multistart=] [--drop_nonpos=]")
  opt <- list(col = NULL, Delta = "1", scale = "none", J = "2", out = "bp_out", sep = ",", dec = ".", header = "TRUE", multistart = "0", drop_nonpos = "FALSE")
  for (a in args[-1]) if (grepl("^--", a)) { kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]; opt[[kv[1]]] <- paste(kv[-1], collapse = "=") }
  d <- read.csv(args[1], sep = opt$sep, dec = opt$dec, header = as.logical(opt$header), stringsAsFactors = FALSE)
  col <- opt$col; if (is.null(col)) col <- which(sapply(d, is.numeric))[1]
  y <- if (!is.na(suppressWarnings(as.integer(col)))) d[[as.integer(col)]] else d[[col]]
  run_bp(y, Delta = as.numeric(opt$Delta), J = as.integer(opt$J), scale = opt$scale, out = opt$out,
         multistart = as.integer(opt$multistart), drop_nonpos = as.logical(opt$drop_nonpos))
}
