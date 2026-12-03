## =============================================================================
## mc_figures.R -- graphical summaries of the Monte Carlo study (beta prime diffusions)
## Analogues of: (i) boxplots of the estimates by scenario/parameter/sample size,
##               (ii) pairwise joint/marginal plots (scatter + histograms + boxplots).
## Input : mc_cen1, mc_cen2, mc_cen3 (folders with mc_n<n>.rds, produced by mc_bp.R)
## Output: fig_mc_boxplots.pdf, fig_mc_pairs_scen<k>_<pair>.pdf  (in OUT)
## Usage : Rscript mc_figures.R [MC_DIR] [OUT_DIR]     (needs ggplot2, ggpubr)
## =============================================================================
suppressPackageStartupMessages({library(ggplot2); library(ggpubr)})
args <- commandArgs(TRUE)
MC  <- if (length(args) >= 1) args[1] else "."
OUT <- if (length(args) >= 2) args[2] else "."
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

scen <- data.frame(dir = c("mc_cen1", "mc_cen2", "mc_cen3"),
                   alpha = c(15.7, 5, 2), beta = c(18.3, 6, 4), sigma = c(0.214, 0.3, 0.2))
scen$mu  <- scen$alpha / (scen$beta - 1)
scen$phi <- scen$beta - 2
scen$lab <- sprintf("Scenario %d", 1:3)
ns   <- c(250, 500, 1000, 1500)
cols <- c("250" = "red", "500" = "blue", "1000" = "green3", "1500" = "purple")   # as in the ULARMA script (red/blue/green) + one more
pars <- c("mu", "phi", "sigma")
plab <- c(mu = "mu", phi = "phi", sigma = "sigma")

## ---- read results (keep converged, non-spurious replications) ---------------
D <- do.call(rbind, lapply(seq_len(nrow(scen)), function(k) {
  do.call(rbind, lapply(ns, function(n) {
    d <- readRDS(file.path(MC, scen$dir[k], sprintf("mc_n%d.rds", n)))
    d <- d[d$conv == 1 & d$spurious == 0, ]
    data.frame(scen = scen$lab[k], n = factor(n, levels = ns),
               mu = d$est.mu, phi = d$est.phi, sigma = d$est.sigma)
  }))
}))
D$scen <- factor(D$scen, levels = scen$lab)

## ---- (i) boxplots -------------------------------------------------------------
long <- do.call(rbind, lapply(pars, function(p)
  data.frame(scen = D$scen, n = D$n, param = p, est = D[[p]])))
long$param <- factor(long$param, levels = pars, labels = c("\u03bc", "\u03c6", "\u03c3"))
tr <- do.call(rbind, lapply(seq_len(nrow(scen)), function(k)
  data.frame(scen = scen$lab[k], param = pars, truth = unlist(scen[k, pars]))))
tr$scen <- factor(tr$scen, levels = scen$lab); tr$param <- factor(tr$param, levels = pars, labels = c("\u03bc", "\u03c6", "\u03c3"))

p <- ggplot(long, aes(x = "", y = est, fill = n)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.4, alpha = 0.5) +
  geom_hline(data = tr, aes(yintercept = truth), colour = "blue", linewidth = 0.7) +
  facet_wrap(vars(scen, param), ncol = 3, scales = "free", labeller = labeller(.multi_line = FALSE)) +
  scale_fill_manual(values = cols, name = "sample size (n):") +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 15) +
  theme(legend.position = "bottom", axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 12), strip.text = element_text(size = 14), legend.text = element_text(size = 14), legend.title = element_text(size = 14)) +
  coord_flip()
ggsave(file.path(OUT, "fig_mc_boxplots.pdf"), p, width = 9, height = 7.5, device = cairo_pdf)

## ---- (ii) pairwise plots, built as in the ULARMA supplementary material (ggpubr):
##      scatter + marginal histograms (density) + marginal boxplots, one 3x3 block per (scenario, pair)
sym <- c(mu = "mu", phi = "phi", sigma = "sigma")
pair_block <- function(d, x, y, tx, ty, bs = BS) {
  d <- data.frame(xh = d[[x]], yh = d[[y]], n = d$n)
  th <- theme_pubr(base_size = bs, legend = "none")
  bw <- function(v) 0.04 * (max(v) - min(v))
  p1 <- ggscatter(d, x = "xh", y = "yh", size = 1, alpha = 0.4, color = "n", ggtheme = th) + border() +
    scale_colour_manual(values = cols) + geom_hline(yintercept = ty) + geom_vline(xintercept = tx) +
    xlab(parse(text = sprintf("hat(%s)", sym[x]))) + ylab(parse(text = sprintf("hat(%s)", sym[y])))
  p2 <- gghistogram(d, x = "xh", y = "..density..", col = "n", fill = "n", binwidth = bw(d$xh), alpha = 0.4, xlab = "", ggtheme = th) +
    scale_color_manual(values = cols, name = "Sample size (n): ") + scale_fill_manual(values = cols, name = "Sample size (n): ")
  p3 <- gghistogram(d, x = "yh", y = "..density..", col = "n", fill = "n", binwidth = bw(d$yh), alpha = 0.4, xlab = "", ggtheme = th) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) + coord_flip() +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p4 <- ggboxplot(d, x = "n", y = "xh", width = 0.3, fill = "n", ylab = "", alpha = 0.4, ggtheme = th) + coord_flip() +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p5 <- ggboxplot(d, x = "n", y = "yh", width = 0.3, fill = "n", ylab = "", alpha = 0.4, ggtheme = th) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
  list(blk = ggarrange(NULL, p2, NULL, p5, p1, p3, NULL, p4, NULL, ncol = 3, nrow = 3, align = "hv",
                       widths = c(1, 2, 1), heights = c(1, 2.5, 1)), leg = p2)
}
BS <- as.numeric(Sys.getenv("BS", 9)); FW <- as.numeric(Sys.getenv("FW", 8)); FH <- as.numeric(Sys.getenv("FH", 10.5))
prs <- list(c("mu", "phi"), c("mu", "sigma"), c("phi", "sigma"))
## one figure per scenario (three pairs side by side), as in the ULARMA supplementary material
for (k in seq_len(nrow(scen))) {
  d <- D[D$scen == scen$lab[k], ]; blocks <- list(); legp <- NULL
  for (pr in prs) {
    b <- pair_block(d, pr[1], pr[2], scen[k, pr[1]], scen[k, pr[2]])
    if (is.null(legp)) legp <- b$leg + theme(legend.position = "bottom", legend.text = element_text(size = BS + 4), legend.title = element_text(size = BS + 4))
    ttl <- bquote(bold(.(scen$lab[k])*": ("*hat(.(as.name(sym[pr[1]])))*", "*hat(.(as.name(sym[pr[2]])))*")"))
    blocks[[length(blocks) + 1]] <- annotate_figure(b$blk, top = text_grob(ttl, size = BS + 4))
  }
  g <- ggarrange(plotlist = blocks, ncol = 3, nrow = 1, common.legend = TRUE, legend = "bottom", legend.grob = get_legend(legp))
  ggsave(file.path(OUT, sprintf("fig_mc_pairs_scen%d.pdf", k)), g, width = FW, height = FH, device = cairo_pdf)
}
cat("done:", OUT, "\n")
