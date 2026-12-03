## step03_compare.R <new_dir> <shipped_MC_dir> <R>: compares replication-by-replication with the shipped mc_n*.rds
a <- commandArgs(TRUE); nd <- a[1]; od <- a[2]; R <- as.integer(a[3])
cols <- c("conv", "normF", "spurious", paste0("est.", c("alpha", "beta", "sigma", "mu", "phi")),
          paste0("seS.", c("alpha", "beta", "sigma", "mu", "phi")), paste0("seW.", c("alpha", "beta", "sigma", "mu", "phi")))
res <- NULL
for (k in 1:3) for (n in c(250, 500, 1000, 1500)) {
  f1 <- file.path(nd, paste0("mc_cen", k), sprintf("mc_n%d.rds", n)); f0 <- file.path(od, paste0("mc_cen", k), sprintf("mc_n%d.rds", n))
  if (!file.exists(f1)) next
  N <- readRDS(f1); O <- readRDS(f0); O <- O[O$rep <= R, ]; N <- N[N$rep <= R, ]
  cc <- intersect(cols, intersect(names(N), names(O))); stopifnot(nrow(N) == nrow(O))
  rel <- sapply(cc, function(v) { x <- N[[v]]; y <- O[[v]]; ok <- is.finite(x) & is.finite(y)
    if (any(is.finite(x) != is.finite(y))) return(Inf); if (!any(ok)) return(0); max(abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1e-8)) })
  res <- rbind(res, data.frame(scen = k, n = n, reps = nrow(N), conv_new = sum(N$conv == 1, na.rm = TRUE), conv_old = sum(O$conv == 1, na.rm = TRUE),
                               max_rel_diff = max(rel[names(rel) != "normF"]), worst = names(which.max(rel[names(rel) != "normF"])),
                               max_abs_normF = max(abs(N$normF - O$normF), na.rm = TRUE),
                               ident_est = mean(rowSums(abs(N[paste0("est.", c("alpha", "beta", "sigma"))] - O[paste0("est.", c("alpha", "beta", "sigma"))]) > 1e-8, na.rm = TRUE) == 0)))
}
print(res, row.names = FALSE); write.csv(res, file.path(nd, "compare_with_shipped.csv"), row.names = FALSE)
cat(sprintf("\nOVERALL (excluding normF, the norm of the estimating function at the root, which is ~0): max relative difference = %.3g;  all converged counts equal = %s\n", max(res$max_rel_diff), all(res$conv_new == res$conv_old)))
