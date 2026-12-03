## =============================================================================
## Beta prime diffusions -- figures
##   Fig 1: drift / diffusion coefficients and invariant densities
##   Fig 2: transition densities (eigenfunction expansion, Theorem 1)
##   Fig 3: simulated sample paths
##   Fig 4: effect of the time-scale parameter sigma on sample paths
## Parametrization: (mu, phi) with alpha = mu(1+phi), beta = phi + 2.
## Base R only. Run:  Rscript figures.R   (writes PDFs to the working directory)
## =============================================================================

## ---- palette (Okabe-Ito subset, colourblind safe) ---------------------------
col <- c("#0072B2", "#D55E00", "#009E73")
ink <- "#222222"; grid_col <- "#E3E3E3"

## ---- parameter sets ---------------------------------------------------------
theta <- list(
  T1 = c(mu = 0.5, phi = 3),   # alpha = 2,   beta = 5
  T2 = c(mu = 2.0, phi = 2),   # alpha = 6,   beta = 4
  T3 = c(mu = 1.0, phi = 6)    # alpha = 7,   beta = 8
)
ab <- function(p) c(alpha = unname(p["mu"] * (1 + p["phi"])), beta = unname(p["phi"] + 2))

## ---- model functions --------------------------------------------------------
drift_Y  <- function(y, p, sigma = 1) sigma^2 / 2 * (1 + y) * (p["mu"] * (1 + p["phi"]) - p["phi"] * y)
diff_Y   <- function(y, sigma = 1) sigma * (1 + y) * sqrt(y)
dens_BP  <- function(y, p) { a <- ab(p); dbeta(y / (1 + y), a[1], a[2]) / (1 + y)^2 }  # = f_Y

## Jacobi polynomials Q_n(z) (Q_n(0)=1) for n = 0..N via three-term recurrence
Qmat <- function(z, a, b, N) {          # a = psi0 - 1, b = psi1 - 1 (Jacobi indices)
  x <- 1 - 2 * z
  P <- matrix(0, length(z), N + 1)
  P[, 1] <- 1
  if (N >= 1) P[, 2] <- (a + 1) + (a + b + 2) * (x - 1) / 2
  if (N >= 2) for (n in 1:(N - 1)) {
    A <- 2 * (n + 1) * (n + a + b + 1) * (2 * n + a + b)
    B <- (2 * n + a + b + 1) * ((2 * n + a + b + 2) * (2 * n + a + b) * x + a^2 - b^2)
    C <- 2 * (n + a) * (n + b) * (2 * n + a + b + 2)
    P[, n + 2] <- (B * P[, n + 1] - C * P[, n]) / A
  }
  sweep(P, 2, exp(lgamma(a + 1 + 0:N) - lgamma(a + 1) - lgamma(1 + 0:N)), "/")  # divide by P_n(1)=choose(n+a,n)
}
log_d <- function(n, al, be) {           # log d_n, eq. (dn)
  log(al + be + 2 * n - 1) + lgamma(al + n) + lgamma(al + be + n - 1) + lgamma(be) -
    lgamma(n + 1) - lgamma(al) - lgamma(al + be) - lgamma(be + n)
}
## transition density p_Y(y, Delta; y0), Theorem 1
trans_dens <- function(y, Delta, y0, p, sigma = 1, N = 150) {
  a <- ab(p); al <- a[1]; be <- a[2]
  n <- 0:N
  lam <- sigma^2 / 2 * n * (n + al + be - 1)
  w <- exp(log_d(n, al, be) - lam * Delta)
  Qy  <- Qmat(y / (1 + y), al - 1, be - 1, N)
  Qy0 <- drop(Qmat(y0 / (1 + y0), al - 1, be - 1, N))
  pmax(dens_BP(y, p) * drop(Qy %*% (w * Qy0)), 0)
}

## Sample paths: Euler scheme on the Lamperti-transformed Jacobi process
## U = asin(2Z-1) (additive noise), then Y = Z/(1-Z).
sim_path <- function(p, sigma, y0, T, h = 1e-4, seed = 1) {
  set.seed(seed)
  a <- ab(p); al <- a[1]; be <- a[2]
  kap <- sigma^2 * (al + be) / 2; th <- al / (al + be)
  nstep <- round(T / h); U <- numeric(nstep + 1)
  z0 <- y0 / (1 + y0); U[1] <- asin(2 * z0 - 1)
  lim <- pi / 2 - 1e-7
  dW <- rnorm(nstep, 0, sqrt(h))
  for (i in 1:nstep) {
    u <- U[i]; cu <- cos(u); su <- sin(u)
    dr <- (2 * kap * th - kap - kap * su + sigma^2 / 2 * su) / cu
    U[i + 1] <- max(min(u + dr * h + sigma * dW[i], lim), -lim)
  }
  z <- (1 + sin(U)) / 2
  list(t = (0:nstep) * h, y = z / (1 - z))
}

## ---- plotting helpers -------------------------------------------------------
base_par <- function(ca = 0.85, cl = 0.95, mar = c(4, 4.2, 2.2, 0.8), ...) par(mar = mar, mgp = c(2.4, 0.7, 0), tcl = -0.3,
                              col.axis = ink, col.lab = ink, col.main = ink, fg = "#777777",
                              bty = "l", las = 1, cex.axis = ca, cex.lab = cl, ...)
panel_title <- function(txt) mtext(txt, side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, col = ink)
add_grid <- function() abline(h = pretty(par("usr")[3:4]), col = grid_col, lwd = 0.8)
lab_set <- function(i) { p <- theta[[i]]; a <- ab(p)
  bquote(bold(mu==.(p["mu"])*","~phi==.(p["phi"])~~(alpha==.(a[1])*","~beta==.(a[2])))) }

## =============================================================================
## Figure 1: coefficients and invariant densities
## =============================================================================
cairo_pdf("fig_coefficients.pdf", width = 10, height = 3.6)
layout(matrix(1:3, 1)); base_par(ca = 1.3, cl = 1.45, mar = c(4.8, 5.4, 2.4, 0.8))
y <- seq(0.001, 6, length.out = 600)
## A: drift (sigma = 1)
plot(NA, xlim = c(0, 6), ylim = c(-12, 16), xlab = "y", ylab = expression(mu[Y](y)))
add_grid(); abline(h = 0, col = "#999999")
for (i in 1:3) lines(y, drift_Y(y, theta[[i]]), col = col[i], lwd = 2.8)
legend("topright", legend = sapply(1:3, function(i) as.expression(lab_set(i))), col = col, lwd = 2.8,
       bty = "n", cex = 1.3, y.intersp = 1.15, text.col = "black")
panel_title(expression(bold("A  Drift coefficient ("*sigma==1*")")))
## B: diffusion coefficient: does not depend on (mu, phi)
plot(NA, xlim = c(0, 6), ylim = c(0, 40), xlab = "y", ylab = expression(Sigma[Y](y)))
add_grid()
for (i in 1:3) lines(y, diff_Y(y, c(0.5, 1, 1.5)[i]), col = col[i], lwd = 2.8)
legend("topleft", legend = c(expression(bold(sigma==0.5)), expression(bold(sigma==1)), expression(bold(sigma==1.5))),
       col = col, lwd = 2.8, bty = "n", cex = 1.5, text.col = "black")
panel_title("B  Diffusion coefficient")
## C: invariant densities
plot(NA, xlim = c(0, 6), ylim = c(0, 1.8), xlab = "y", ylab = expression(f[Y](y)))
add_grid()
for (i in 1:3) { lines(y, dens_BP(y, theta[[i]]), col = col[i], lwd = 2.8)
                 segments(theta[[i]]["mu"], 0, theta[[i]]["mu"], dens_BP(theta[[i]]["mu"], theta[[i]]), col = col[i], lty = 3) }
panel_title(expression(bold("C  Invariant density (dotted: mean "*mu*")")))
dev.off()

## =============================================================================
## Figure 2: transition densities (Theta_1 and Theta_2 in the same panel, one panel per Delta)
## =============================================================================
Deltas <- c(0.02, 0.1, 0.5)
sets <- list(list(i = 1, y0 = 0.5), list(i = 2, y0 = 1.0))
ylim2 <- list(c(0, 3.3), c(0, 1.9), c(0, 1.9))
cairo_pdf("fig_transition.pdf", width = 10, height = 3.8)
layout(matrix(1:3, 1)); base_par(ca = 1.3, cl = 1.45, mar = c(4.8, 5.6, 2.4, 0.8))
yy <- seq(0.002, 6, length.out = 900)
for (k in 1:3) {
  plot(NA, xlim = c(0, 6), ylim = ylim2[[k]], xlab = "y", ylab = if (k == 1) expression(p[Y](y, Delta*";"~y[0])) else "")
  add_grid()
  for (r in 1:2) {
    p <- theta[[sets[[r]]$i]]; y0 <- sets[[r]]$y0
    N <- if (Deltas[k] < 0.05) 250 else 120
    lines(yy, dens_BP(yy, p), col = col[r], lwd = 2.2, lty = 2)
    lines(yy, trans_dens(yy, Deltas[k], y0, p, N = N), col = col[r], lwd = 2.2)
    abline(v = y0, col = col[r], lty = 3)
  }
  panel_title(bquote(.(LETTERS[k])~~Delta==.(Deltas[k])))
  if (k == 3) legend("topright", legend = c(expression(bold(Theta[1]*": transition")), expression(bold(Theta[1]*": invariant")),
                     expression(bold(Theta[2]*": transition")), expression(bold(Theta[2]*": invariant"))),
                     col = rep(col[1:2], each = 2), lwd = c(2.6, 2.2, 2.6, 2.2), lty = c(1, 2, 1, 2), bty = "n", cex = 1.25, y.intersp = 1.1, text.col = "black", text.font = 2)
}
dev.off()

## =============================================================================
## Figure 3: sample paths (sigma = 1)
## =============================================================================
T <- 6; npath <- 3
cairo_pdf("fig_paths.pdf", width = 10, height = 6.2)
layout(matrix(1:4, 2, byrow = FALSE), heights = c(1, 1)); base_par(ca = 1.15, cl = 1.35, mar = c(4.4, 5.0, 2.2, 0.8))
for (r in 1:2) {
  p <- theta[[r]]; a <- ab(p)
  qs <- qbeta(c(0.05, 0.95), a[1], a[2]); qs <- qs / (1 - qs)
  paths <- lapply(1:npath, function(s) sim_path(p, 1, p["mu"], T, seed = 10 * r + s))
  sub <- seq(1, length(paths[[1]]$t), by = 20)
  ## original scale
  ymax <- max(sapply(paths, function(x) max(x$y[sub])), qs[2]) * (if (r == 1) 1.45 else 1.05)
  plot(NA, xlim = c(0, T), ylim = c(0, ymax), xlab = "t", ylab = expression(Y[t]))
  add_grid(); rect(0, qs[1], T, qs[2], col = "#00000010", border = NA)
  abline(h = p["mu"], col = "#555555", lty = 2, lwd = 1.6)
  for (s in 1:npath) lines(paths[[s]]$t[sub], paths[[s]]$y[sub], col = col[s], lwd = 1.6)
  panel_title(bquote(.(LETTERS[r])~~mu==.(p["mu"])*","~phi==.(p["phi"])*","~sigma==1))
  if (r == 1) legend("topright", legend = c(expression(bold("mean "*mu)), expression(bold("5%-95% invariant range"))),
                     lty = c(2, NA), pch = c(NA, 15), col = c("#555555", "#00000045"), lwd = c(2.2, NA), pt.cex = 2, bty = "n", cex = 1.25, text.col = "black")
  ## log scale
  plot(NA, xlim = c(0, T), ylim = range(c(qs, unlist(lapply(paths, function(x) range(x$y[sub]))))), log = "y",
       xlab = "t", ylab = expression(Y[t]~"(log scale)"))
  abline(h = 10^pretty(par("usr")[3:4], n = 4), col = grid_col, lwd = 0.8)
  rect(0, qs[1], T, qs[2], col = "#00000010", border = NA)
  abline(h = p["mu"], col = "#555555", lty = 2, lwd = 1.6)
  for (s in 1:npath) lines(paths[[s]]$t[sub], paths[[s]]$y[sub], col = col[s], lwd = 1.6)
  panel_title(bquote(.(LETTERS[r])*"'"~~"same paths, log scale"))
}
dev.off()

## =============================================================================
## Figure 4: effect of sigma (same Brownian increments, theta = T1)
## =============================================================================
sigs <- c(0.5, 1, 2); T <- 6
cairo_pdf("fig_sigma.pdf", width = 10, height = 3.4)
layout(matrix(1:3, 1)); base_par()
p <- theta[[1]]; a <- ab(p)
qs <- qbeta(c(0.05, 0.95), a[1], a[2]); qs <- qs / (1 - qs)
for (k in 1:3) {
  pa <- sim_path(p, sigs[k], p["mu"], T, seed = 7)
  sub <- seq(1, length(pa$t), by = 20)
  plot(NA, xlim = c(0, T), ylim = c(0, 3.2), xlab = "t", ylab = expression(Y[t]))
  add_grid(); rect(0, qs[1], T, qs[2], col = "#00000010", border = NA)
  abline(h = p["mu"], col = "#888888", lty = 2)
  lines(pa$t[sub], pmin(pa$y[sub], 3.2), col = col[1], lwd = 1.1)
  panel_title(bquote(.(LETTERS[k])~~sigma==.(sigs[k])~~(mu==.(p["mu"])*","~phi==.(p["phi"]))))
}
dev.off()
cat("done\n")

## =============================================================================
## Figure 5: autocorrelation function (Proposition on the ACF)
##   rho(h) = sum_{n>=1} w_n exp(-lambda_n h),  w_n = d_n H_{1,n}^2 / Var(Y)
## =============================================================================
gauss_legendre <- function(n) {            # Golub-Welsch, nodes/weights on [0,1]
  i <- 1:(n - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = (e$values[o] + 1) / 2, w = e$vectors[1, o]^2)
}
GL <- gauss_legendre(1500)
acf_weights <- function(p, N = 400) {      # returns w_n (n = 1..N) and variance
  a <- ab(p); al <- a[1]; be <- a[2]
  z <- GL$x; fz <- dbeta(z, al, be)
  Q <- Qmat(z, al - 1, be - 1, N)                       # nodes x (N+1)
  H1 <- drop(crossprod(Q, GL$w * fz * z / (1 - z)))     # H_{1,n} = E[Q_n(Z) Z/(1-Z)]
  n <- 0:N
  cn2 <- exp(log_d(n, al, be)) * H1^2
  list(n = n[-1], c2 = cn2[-1], mean = H1[1], var = al * (al + be - 1) / ((be - 1)^2 * (be - 2)),
       lam1 = (al + be) / 2)
}
acf_theory <- function(h, W, sigma = 1) {
  lam <- sigma^2 / 2 * W$n * (W$n + W$lam1 * 2 - 1)
  sapply(h, function(hh) sum(W$c2 * exp(-lam * hh)) / W$var)
}
Ws <- lapply(theta, acf_weights)
for (i in 1:3) cat(sprintf("Theta%d: mean=%.4f (mu=%.2f)  sum c_n^2/Var=%.4f  w_1=%.4f\n", i, Ws[[i]]$mean,
                           theta[[i]]["mu"], sum(Ws[[i]]$c2) / Ws[[i]]$var, Ws[[i]]$c2[1] / Ws[[i]]$var))

## empirical ACF of a long simulated path of Theta1 sampled every Delta = 0.05
set.seed(2026)
pa <- sim_path(theta[[1]], 1, theta[[1]]["mu"], T = 3000, h = 1e-3, seed = 99)
step <- round(0.05 / 1e-3); ys <- pa$y[seq(1 + 20 / 1e-3, length(pa$y), by = step)]   # discard burn-in 20
ac <- acf(ys, lag.max = 60, plot = FALSE)$acf[, 1, 1]

cairo_pdf("fig_acf.pdf", width = 10, height = 6)
layout(matrix(1:4, 2, byrow = TRUE)); base_par(ca = 1.15, cl = 1.3, mar = c(4.4, 5.0, 2.4, 0.8))
hh <- seq(0, 3, length.out = 301)
## A: theoretical ACF vs exponential with rate lambda_1
plot(NA, xlim = c(0, 3), ylim = c(0, 1), xlab = "h", ylab = expression(rho(h)))
add_grid()
for (i in 1:3) { lines(hh, acf_theory(hh, Ws[[i]]), col = col[i], lwd = 2.8)
                 lines(hh, exp(-Ws[[i]]$lam1 * hh), col = col[i], lwd = 1.8, lty = 2) }
legend("topright", legend = sapply(1:3, function(i) as.expression(lab_set(i))), col = col, lwd = 2.8, bty = "n",
       cex = 0.95, y.intersp = 1.2, text.col = "black")
panel_title(expression(bold("A  ACF (solid) and "*e^{-lambda[1]*h}*" (dashed), "*sigma==1)))
## B: log scale
plot(NA, xlim = c(0, 3), ylim = c(1e-4, 1), log = "y", xlab = "h", ylab = expression(rho(h)~"(log scale)"))
abline(h = 10^(-4:0), col = grid_col, lwd = 0.8)
for (i in 1:3) { lines(hh, acf_theory(hh, Ws[[i]]), col = col[i], lwd = 2.8)
                 w1 <- Ws[[i]]$c2[1] / Ws[[i]]$var
                 lines(hh, w1 * exp(-Ws[[i]]$lam1 * hh), col = col[i], lwd = 1.8, lty = 3) }
panel_title(expression(bold("B  Log scale; dotted: "*w[1]*e^{-lambda[1]*h})))
## C: empirical vs theoretical, Theta1
lags <- 0:60
plot(NA, xlim = c(0, 3), ylim = c(0, 1), xlab = "h", ylab = expression(rho(h)))
add_grid()
lines(hh, acf_theory(hh, Ws[[1]]), col = col[1], lwd = 2)
points(lags * 0.05, ac, pch = 16, cex = 0.8, col = "#222222")
legend("topright", legend = c("theoretical", "sample ACF (one path)"), lwd = c(2.8, NA), pch = c(NA, 16), pt.cex = 1.3,
       col = c(col[1], "#222222"), bty = "n", cex = 1.1, text.col = "black", text.font = 2)
panel_title(expression(bold("C  Sample ACF, "*Theta[1]*", "*Delta==0.05)))
## D: weight of the first mode as a function of phi
phis <- seq(0.05, 12, length.out = 300)
plot(NA, xlim = c(0, 12), ylim = c(0, 1), xlab = expression(phi), ylab = expression(w[1]))
add_grid()
mus <- c(0.5, 1, 2)
for (i in 1:3) { m <- mus[i]; lines(phis, phis * ((1 + m) * (1 + phis) + 2) / ((phis + 2) * (1 + m) * (1 + phis)), col = col[i], lwd = 2.8) }
legend("bottomright", legend = c(expression(bold(mu==0.5)), expression(bold(mu==1)), expression(bold(mu==2))), col = col, lwd = 2.8,
       bty = "n", cex = 1.2, text.col = "black")
panel_title(expression(bold("D  Weight of the slowest mode, "*w[1])))
dev.off()
cat("acf done\n")

## =============================================================================
## Figure 6: conditional distribution function -- forecasting and PIT diagnostics
##   F(y, Delta; y0) = F_Y(y) + x^a (1-x)^b / (a B(a,b)) * sum_n d_n e^{-lambda_n Delta} V_n(y0) Q_{n-1}(x; a+1, b+1)
## =============================================================================
cdf_cond <- function(y, Delta, y0, p, sigma = 1, N = 150) {
  a <- ab(p); al <- a[1]; be <- a[2]
  x <- y / (1 + y); n <- 1:N
  lam <- sigma^2 / 2 * n * (n + al + be - 1)
  w <- exp(log_d(n, al, be) - lam * Delta)
  Q0 <- drop(Qmat(y0 / (1 + y0), al - 1, be - 1, N))[n + 1]
  Qs <- Qmat(x, al, be, N - 1)                       # columns 0..N-1  <->  Q_{n-1}(x; al+1, be+1)
  S <- drop(Qs %*% (w * Q0))
  pmin(pmax(pbeta(x, al, be) + exp(al * log(x) + be * log1p(-x)) / (al * beta(al, be)) * S, 0), 1)
}
q_cond <- function(tau, Delta, y0, p, sigma = 1) {
  uniroot(function(ly) cdf_cond(exp(ly), Delta, y0, p, sigma) - tau, c(-14, 9), tol = 1e-9)$root |> exp()
}
p1 <- theta[[1]]; a1 <- ab(p1)
qinv <- sapply(c(0.05, 0.5, 0.95), function(t) { q <- qbeta(t, a1[1], a1[2]); q / (1 - q) })
Dg <- seq(0.01, 1.5, length.out = 40); taus <- c(0.05, 0.5, 0.95)
fan <- lapply(c(0.1, 2), function(y0) sapply(taus, function(t) sapply(Dg, function(D) q_cond(t, D, y0, p1))))

## PIT residuals of a simulated path (true parameters), Delta = 0.1
Dpit <- 0.1
pp <- sim_path(p1, 1, p1["mu"], T = 300, h = 1e-4, seed = 1001)
ysamp <- pp$y[seq(1 + 10 / 1e-4, length(pp$y), by = round(Dpit / 1e-4))]
u <- sapply(2:length(ysamp), function(i) cdf_cond(ysamp[i], Dpit, ysamp[i - 1], p1))
cat(sprintf("PIT: n=%d  KS p-value=%.3f  lag-1 autocorr=%.3f\n", length(u), ks.test(u, "punif")$p.value, cor(u[-1], u[-length(u)])))

cairo_pdf("fig_forecast.pdf", width = 10, height = 3.8)
layout(matrix(1:3, 1)); base_par()
for (k in 1:2) {
  plot(NA, xlim = c(0, 1.5), ylim = c(0, 4), xlab = expression(Delta), ylab = expression(y))
  add_grid()
  abline(h = qinv, col = "#999999", lty = 2)
  polygon(c(Dg, rev(Dg)), c(fan[[k]][, 1], rev(fan[[k]][, 3])), col = paste0(col[k], "33"), border = NA)
  lines(Dg, fan[[k]][, 2], col = col[k], lwd = 2)
  lines(Dg, fan[[k]][, 1], col = col[k], lwd = 1); lines(Dg, fan[[k]][, 3], col = col[k], lwd = 1)
  points(0, c(0.1, 2)[k], pch = 16, col = col[k])
  panel_title(bquote(.(LETTERS[k])~~y[0]==.(c(0.1, 2)[k])~~"(5%, 50%, 95% conditional quantiles)"))
}
legend("topright", legend = "invariant quantiles", lty = 2, col = "#999999", bty = "n", cex = 0.75)
hist(u, breaks = seq(0, 1, 0.1), freq = FALSE, col = "#0072B255", border = "white", main = "", xlab = "u", ylab = "density",
     ylim = c(0, 1.6))
abline(h = 1, col = ink, lty = 2)
panel_title(expression(bold("C  PIT of simulated data ("*Delta==0.1*")")))
dev.off()

## =============================================================================
## Figure 7: CIR limit (beta -> infinity with sigma^2 beta / 2 = kappa' fixed)
## =============================================================================
al <- 2; kp <- 1; x0 <- 1; D <- 0.3
cir_dens <- function(x) { e <- exp(-kp * D); sc <- (1 - e) / 2
  dchisq(x / sc, df = 2 * al, ncp = 2 * x0 * e / (1 - e)) / sc }
bes <- c(5, 20, 100)
cairo_pdf("fig_cir.pdf", width = 10, height = 3.8)
layout(matrix(1:2, 1)); base_par()
x <- seq(0.01, 10, length.out = 500)
plot(NA, xlim = c(0, 10), ylim = c(0, 0.72), xlab = "x", ylab = expression(p[X](x, Delta*";"~x[0])))
add_grid()
for (i in 1:3) { be <- bes[i]; pr <- c(mu = al / (be - 1), phi = be - 2)
  lines(x, trans_dens(x / be, D, x0 / be, pr, sigma = sqrt(2 * kp / be), N = 250) / be, col = col[i], lwd = 2) }
lines(x, cir_dens(x), col = ink, lwd = 1.4, lty = 2)
legend("topright", legend = c(expression(beta==5), expression(beta==20), expression(beta==100), "CIR limit"),
       col = c(col, ink), lwd = c(2, 2, 2, 1.4), lty = c(1, 1, 1, 2), bty = "n", cex = 0.8)
panel_title(expression(bold("A  Transition density of "*X*"="*beta*Y)))
hh <- seq(0, 3, length.out = 301)
plot(NA, xlim = c(0, 3), ylim = c(0, 1), xlab = "h", ylab = expression(rho(h)))
add_grid()
for (i in 1:3) { be <- bes[i]; Wb <- acf_weights(c(mu = al / (be - 1), phi = be - 2), N = 300)
  lines(hh, acf_theory(hh, Wb, sigma = sqrt(2 * kp / be)), col = col[i], lwd = 2) }
lines(hh, exp(-kp * hh), col = ink, lwd = 1.4, lty = 2)
legend("topright", legend = c(expression(beta==5), expression(beta==20), expression(beta==100),
                              expression(e^{-kappa*"'"*h}~"(CIR)")), col = c(col, ink), lwd = c(2, 2, 2, 1.4), lty = c(1, 1, 1, 2),
       bty = "n", cex = 0.8)
panel_title(expression(bold("B  Autocorrelation function")))
dev.off()
cat("fig 6,7 done\n")
