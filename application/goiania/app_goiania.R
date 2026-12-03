#!/usr/bin/env Rscript
## =============================================================================
## app_goiania.R -- Application of the beta prime diffusion to the daily mean wind
## speed at the INMET station A002 (Goiania, GO, Brazil), 2021-2025.
##
## Reproduces all figures (PDF) and tables (LaTeX) of the application section.
## Usage:  Rscript app_goiania.R          (from the folder that contains this file)
## Input : data/goiania_daily_2021_2025.csv  (date, wind_speed_daily_mean, n_hours)
##         data/goiania_daily_2016_2020.csv  (only for the sensitivity analysis)
##         fit_bp.R  (estimation functions; here or in ../)
## Output: results/*.pdf, results/*.tex, results/*.csv, results/sessionInfo.txt
## Needs : R (>= 4.3), packages BTSR (dl.test), ggplot2 and cowplot
## =============================================================================
suppressMessages(library(BTSR))
fitf <- if (file.exists("fit_bp.R")) "fit_bp.R" else "../fit_bp.R"; source(fitf)
dir.create("results", showWarnings = FALSE)
K <- 3; B_DL <- 500; Delta <- 1

## ---- 1. data -------------------------------------------------------------------------------
read_series <- function(f) { d <- read.csv(f); d$date <- as.Date(d$date); d$y <- d$wind_speed_daily_mean
  d$y[!is.na(d$y) & d$y <= 0.01] <- NA; d }
deseason <- function(d, K = 3) {          # y_t / mhat(doy_t) * mean(y): K harmonics of period 365.25 days, least squares
  doy <- as.integer(format(d$date, "%j")); w <- 2 * pi * doy / 365.25
  X <- do.call(cbind, lapply(seq_len(K), function(k) cbind(cos(k * w), sin(k * w)))); ok <- !is.na(d$y)
  b <- lm.fit(cbind(1, X[ok, ]), d$y[ok])$coefficients; m <- drop(cbind(1, X) %*% b)
  list(x = d$y / m * mean(d$y, na.rm = TRUE), m = m, coef = b)
}
d <- read_series("data/goiania_daily_2021_2025.csv"); ds <- deseason(d, K); d$x <- ds$x; d$m <- ds$m

## ---- 2. fit and diagnostics (one specification) ---------------------------------------------
analyse <- function(y, dates, label) {
  f <- fit_bp(y, Delta, 2, multistart = 8, verbose = FALSE)
  pdf(NULL); dp <- diag_post(f, y, file = NULL, Jd = 4); invisible(dev.off())
  r <- dp$resid; n1 <- length(y); idx <- which(!is.na(y[-1]) & !is.na(y[-n1]))
  set.seed(123); dl <- t(sapply(1:4, function(j) { o <- dl.test(r[, j], B = B_DL); c(Cp = o$Cp, p_Cp = o$Cp.pval, Kp = o$Kp, p_Kp = o$Kp.pval) }))
  list(fit = f, resid = data.frame(date = dates[idx + 1], r1 = r[, 1], r2 = r[, 2], r3 = r[, 3], r4 = r[, 4]), tab = dp$table, dl = dl, label = label)
}
cat("Fitting the baseline specification...\n"); A <- analyse(d$x, d$date, "baseline"); f <- A$fit
write.csv(A$resid, "results/residuals_baseline.csv", row.names = FALSE)
save(A, file = "results/baseline_fit.RData")

## ---- 3. figures ----------------------------------------------------------------------------
cl <- c(obs = "grey30", fit = "firebrick", blue = "navy")
## Figure 1: original series, seasonal mean, deseasonalized series
pdf("results/fig_app_series.pdf", width = 8, height = 8.5); par(mfrow = c(3, 1), mar = c(3.8, 4.4, 2, 1), cex.lab = 1, cex.axis = 0.9)
plot(d$date, d$y, type = "l", col = cl["obs"], xlab = "", ylab = "Wind speed (m/s)", main = "(A) Daily mean wind speed and fitted seasonal mean"); lines(d$date, d$m, col = cl["fit"], lwd = 2)
legend("topright", c("Daily mean", "Seasonal mean (3 harmonics)"), col = c(cl["obs"], cl["fit"]), lty = 1, lwd = c(1, 2), bty = "n", cex = 0.85)
doy <- as.integer(format(d$date, "%j")); bin <- (doy - 1) %/% 10 + 1; bm <- tapply(d$y, bin, mean, na.rm = TRUE); bd <- tapply(doy, bin, mean)
o <- order(doy); plot(bd, bm, pch = 16, col = cl["obs"], xlab = "Day of the year", ylab = "Wind speed (m/s)", main = "(B) Mean by day of the year (10-day bins, 2021-2025) and fitted seasonal mean")
lines(doy[o][!duplicated(doy[o])], d$m[o][!duplicated(doy[o])], col = cl["fit"], lwd = 2)
plot(d$date, d$x, type = "l", col = cl["obs"], xlab = "Date", ylab = "Deseasonalized wind speed (m/s)", main = "(C) Deseasonalized series"); abline(h = mean(d$x, na.rm = TRUE), col = cl["fit"], lty = 2, lwd = 1.5)
dev.off()

## parametric bootstrap band for the ACF of Z: B series simulated from the fitted model (Euler-Maruyama, m sub-steps per day,
## same length and same missing days as the data), ACF computed as for the data; pointwise 5%-95% quantiles
acf_band <- function(eta, n, miss, L, B = 1000, m = 200, seed = 2024) {
  set.seed(seed); a <- eta[1]; b <- eta[2]; s <- eta[3]; dt <- 1 / m; k0 <- 0.5 * s^2 * a * dt; k1 <- 0.5 * s^2 * (a + b) * dt; sq <- s * sqrt(dt)
  Zs <- matrix(0, n, B); zc <- rbeta(B, a, b); Zs[1, ] <- zc
  for (i in 2:n) { for (k in 1:m) zc <- pmin(pmax(zc + k0 - k1 * zc + sq * sqrt(zc * (1 - zc)) * rnorm(B), 1e-10), 1 - 1e-10); Zs[i, ] <- zc }
  Zs[miss, ] <- NA
  Aacf <- apply(Zs, 2, function(v) acf(v, plot = FALSE, na.action = na.pass, lag.max = L)$acf[-1])
  list(q = apply(Aacf, 1, quantile, c(0.05, 0.95)), A = Aacf)
}
## Figure 2: model fit (ggplot2 / cowplot; panel C in the style of the bootstrap ACF bands of the GARTFIMA paper)
suppressMessages({library(ggplot2); library(cowplot)})
eta <- unname(f$eta); a <- eta[1]; b <- eta[2]; s <- eta[3]; lam1 <- s^2 * (a + b) / 2
x <- d$x[!is.na(d$x)]; z <- d$x / (1 + d$x); n <- length(d$x)
th <- theme_light(base_size = 14) + theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 12.5, colour = "black", face = "bold"))
## (A) marginal density
xg <- seq(0.01, max(x), length.out = 400)
pA <- ggplot(data.frame(x = x), aes(x)) + geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "grey85", colour = "white") +
  geom_line(data = data.frame(x = xg, y = exp((a - 1) * log(xg) - (a + b) * log1p(xg) - lbeta(a, b))), aes(x, y), colour = cl["fit"], linewidth = 0.9) +
  labs(title = "(A) Marginal density", x = "Deseasonalized wind speed (m/s)", y = "Density") + th
## (B) QQ-plot
pp <- ppoints(length(x)); qf <- qbeta(pp, a, b)
pB <- ggplot(data.frame(q = qf / (1 - qf), s = sort(x)), aes(q, s)) + geom_point(size = 1, colour = cl["obs"]) + geom_abline(colour = cl["fit"], linewidth = 0.9) +
  labs(title = "(B) QQ-plot", x = "Fitted beta prime quantiles (m/s)", y = "Sample quantiles (m/s)") + th
## (C) ACF with parametric bootstrap band
L <- 24; ac <- acf(z, plot = FALSE, na.action = na.pass, lag.max = L)$acf[-1]; B_ACF <- 1000
bb <- acf_band(eta, n, is.na(z), L, B = B_ACF); thr <- exp(-lam1 * Delta * (1:L))
dacf <- data.frame(lag = 1:L, acf = ac, fitted = thr, lo = bb$q[1, ], hi = bb$q[2, ]); dacf$out <- dacf$acf < dacf$lo | dacf$acf > dacf$hi
write.csv(dacf, "results/acf_bootstrap.csv", row.names = FALSE)
pC <- ggplot(dacf, aes(lag)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#6BAED6", alpha = 0.75) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) + geom_line(aes(y = fitted), colour = cl["fit"], linewidth = 0.6, linetype = "dashed") +
  geom_line(aes(y = acf), linewidth = 0.6) + geom_point(aes(y = acf), size = 0.9) +
  geom_point(data = dacf[dacf$out, ], aes(y = acf), colour = "red", shape = 4, size = 3, stroke = 1.2) +
  labs(title = "(C) ACF with parametric bootstrap band", subtitle = sprintf("Shaded: 90%% bootstrap CI (B = %d); red crosses: outside", B_ACF),
       x = "Lag (days)", y = "Autocorrelation") + th
## (D)-(E) conditional mean and variance
z0 <- f$z0; z1 <- f$z1; br <- quantile(z0, seq(0, 1, length.out = 21)); bn <- cut(z0, br, include.lowest = TRUE)
zc <- tapply(z0, bn, mean); mm <- tapply(z1, bn, mean); vv <- tapply(z1, bn, var); zg <- seq(min(z0), max(z0), length.out = 200); cm <- cond_moments(zg, eta, Delta)
pD <- ggplot() + geom_line(data = data.frame(z = zg, y = cm$mean), aes(z, y), colour = cl["fit"], linewidth = 0.9) + geom_point(data = data.frame(z = zc, y = mm), aes(z, y), colour = cl["obs"]) +
  labs(title = "(D) Conditional mean", x = expression(z[t-1]), y = expression(E(Z[t] ~ "|" ~ Z[t-1] == z))) + th
pE <- ggplot() + geom_line(data = data.frame(z = zg, y = cm$var), aes(z, y), colour = cl["fit"], linewidth = 0.9) + geom_point(data = data.frame(z = zc, y = vv), aes(z, y), colour = cl["obs"]) +
  labs(title = "(E) Conditional variance", x = expression(z[t-1]), y = expression(Var(Z[t] ~ "|" ~ Z[t-1] == z))) + th
## (F) tail
ys <- sort(x); sv <- 1 - (seq_along(ys) - 0.5) / length(ys); yg <- exp(seq(log(min(ys)), log(max(ys)), length.out = 200))
dF <- rbind(data.frame(ly = log(ys), ls = log(sv), g = "Sample"), data.frame(ly = log(yg), ls = log(pbeta(1 / (1 + yg), b, a)), g = "Fitted"))
pF <- ggplot(dF, aes(ly, ls, colour = g, linetype = g)) + geom_line(linewidth = 0.8) + scale_colour_manual(values = c(Sample = unname(cl["obs"]), Fitted = unname(cl["fit"])), name = NULL) +
  scale_linetype_manual(values = c(Sample = "solid", Fitted = "dashed"), name = NULL) + labs(title = "(F) Tail of the marginal law", x = "log(y)", y = "log survival function") + th +
  theme(legend.position = c(0.2, 0.2), legend.background = element_blank(), legend.key.height = unit(0.8, "lines"))
ggsave("results/fig_app_fit.pdf", plot_grid(pA, pB, pC, pD, pE, pF, ncol = 3, rel_widths = c(1, 1, 1.35)), width = 15, height = 8.4)

## ---- 4. tables (LaTeX) ---------------------------------------------------------------------
sk <- function(v) mean((v - mean(v))^3) / sd(v)^3
na <- sum(!is.na(d$y)); runs <- rle(is.na(d$y)); maxgap <- max(runs$lengths[runs$values])
st <- function(v) c(mean(v), sd(v), sd(v) / mean(v), sk(v), min(v), max(v))
S0 <- st(d$y[!is.na(d$y)]); S1 <- st(d$x[!is.na(d$x)])
dat <- c(days = nrow(d), obs = na, miss = nrow(d) - na, maxgap = maxgap, pairs = f$n)
tex1 <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\begin{tabular}{lrrrrrr}", "\\toprule",
          " & mean & s.d. & CV & skewness & min & max \\\\", "\\midrule",
          sprintf("Original daily mean (m/s) & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\", S0[1], S0[2], S0[3], S0[4], S0[5], S0[6]),
          sprintf("Deseasonalized (m/s) & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\", S1[1], S1[2], S1[3], S1[4], S1[5], S1[6]), "\\bottomrule", "\\end{tabular}",
          sprintf("\\caption{Descriptive statistics of the daily mean wind speed at the station of Goi\\^ania, 2021--2025: %d days, of which %d are observed (%d missing; longest run of missing days: %d), giving %d pairs of consecutive observations.}\\label{tab:appdata}", dat[1], dat[2], dat[3], dat[4], dat[5]), "\\end{table}")
writeLines(tex1, "results/tab_app_data.tex")
th <- f$theta; seS <- f$se_theta_S; seW <- f$se_theta_W; ee <- f$eta; seE <- f$se_eta_S
Cw <- solve(f$W) %*% f$V %*% t(solve(f$W)) / f$n; seEW <- sqrt(diag(Cw)); dq <- f$derived
row <- function(nm, est, s1, s2, d = 3) { s2 <- as.numeric(s2); sprintf("%s & %s & %s & %s & [%s, %s] \\\\", nm, formatC(est, format = "f", digits = d), formatC(s1, format = "f", digits = d), formatC(s2, format = "f", digits = d), formatC(est - 1.96 * s1, format = "f", digits = d), formatC(est + 1.96 * s1, format = "f", digits = d)) }
tex2 <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\begin{tabular}{lrrrr}", "\\toprule", "parameter & estimate & se ($\\hat S_n$) & se (sandwich) & 95\\% CI ($\\hat S_n$) \\\\", "\\midrule",
          row("$\\mu$", th[1], seS[1], sqrt(f$Cov_theta_W[1, 1]), 4), row("$\\phi$", th[2], seS[2], sqrt(f$Cov_theta_W[2, 2]), 3), row("$\\sigma$", th[3], seS[3], sqrt(f$Cov_theta_W[3, 3]), 4),
          row("$\\alpha=\\mu(1+\\phi)$", ee[1], seE[1], seEW[1], 3), row("$\\beta=\\phi+2$", ee[2], seE[2], seEW[2], 3), "\\midrule",
          row("$\\sigma^2\\Delta$", dq[1, 1], dq[1, 2], NA, 4), row("$\\lambda_1$", dq[2, 1], dq[2, 2], NA, 3), row("half-life (days)", dq[3, 1], dq[3, 2], NA, 3), row("$e^{-\\lambda_1\\Delta}$", dq[4, 1], dq[4, 2], NA, 3),
          "\\bottomrule", "\\end{tabular}",
          sprintf("\\caption{Estimates for the deseasonalized daily mean wind speed (Goi\\^ania, 2021--2025, $n=%d$ pairs, $\\Delta=1$ day) from the optimal estimating function with $J=2$. se: standard error from $\\hat S_n^{-1}/n$ and from the sandwich estimator (parameters only); the lower block is obtained by the delta method from $\\hat S_n^{-1}/n$.}\\label{tab:appest}", f$n), "\\end{table}")
tex2 <- gsub("NA", "--", tex2)
writeLines(tex2, "results/tab_app_est.tex")
tb <- A$tab; dl <- A$dl
tex3 <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\begin{tabular}{lrrrrr}", "\\toprule", "$j$ & mean & $t$-statistic & s.d. & DL $p$-value ($C_p$) & DL $p$-value ($K_p$) \\\\", "\\midrule",
          sprintf("%d%s & %.3f & %.2f & %.3f & %.3f & %.3f \\\\", 1:4, c("", "", "$^\\ast$", "$^\\ast$"), tb[, "mean"], tb[, "t_mean"], tb[, "sd"], dl[, "p_Cp"], dl[, "p_Kp"]), "\\bottomrule", "\\end{tabular}",
          "\\caption{Standardized martingale residuals $r_j=h_j/\\{\\Sigma_{jj}\\}^{1/2}$ at $\\hat{\\bs{\\theta}}_n$: sample mean, $t$-statistic for the null of zero mean, standard deviation and bootstrap $p$-values ($B=500$) of the D\\'omínguez--Lobato test of the martingale difference hypothesis. $^\\ast$: moments not used in the estimation.}\\label{tab:appres}", "\\end{table}")
writeLines(tex3, "results/tab_app_resid.tex")

## ---- 5. sensitivity -----------------------------------------------------------------------
sens <- list()
add <- function(lab, y, dates) { cat("Sensitivity:", lab, "\n"); A2 <- analyse(y, dates, lab); e <- A2$fit$eta; se <- A2$fit$se_eta_S
  sens[[lab]] <<- data.frame(spec = lab, n = A2$fit$n, alpha = e[1], beta = e[2], sigma = e[3], se_alpha = se[1], se_beta = se[2], se_sigma = se[3], p1 = A2$dl[1, "p_Cp"], p2 = A2$dl[2, "p_Cp"], p3 = A2$dl[3, "p_Cp"], p4 = A2$dl[4, "p_Cp"]) }
add("No seasonal adjustment", d$y, d$date)
for (k in c(2, 4)) add(sprintf("%d harmonics", k), deseason(d, k)$x, d$date)
add("3 harmonics (baseline)", d$x, d$date)
d2 <- read_series("data/goiania_daily_2016_2020.csv"); add("2016-2020, 3 harmonics", deseason(d2, 3)$x, d2$date)
SE <- do.call(rbind, sens); write.csv(SE, "results/sensitivity.csv", row.names = FALSE)
tex4 <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\begin{tabular}{lrrrrrrrr}", "\\toprule", "specification & $n$ & $\\hat\\alpha$ & $\\hat\\beta$ & $\\hat\\sigma$ & $p_1$ & $p_2$ & $p_3$ & $p_4$ \\\\", "\\midrule",
          sprintf("%s & %d & %.2f & %.2f & %.4f & %.3f & %.3f & %.3f & %.3f \\\\", SE$spec, SE$n, SE$alpha, SE$beta, SE$sigma, SE$p1, SE$p2, SE$p3, SE$p4), "\\bottomrule", "\\end{tabular}",
          "\\caption{Sensitivity of the estimates to the treatment of seasonality and to the period. $p_j$: bootstrap $p$-value ($C_p$ statistic, $B=500$) of the D\\'omínguez--Lobato test applied to $r_j$.}\\label{tab:appsens}", "\\end{table}")
writeLines(tex4, "results/tab_app_sens.tex")
writeLines(capture.output(print(sessionInfo())), "results/sessionInfo.txt")
cat("Done. Files in results/.\n")
