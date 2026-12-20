## Confidence intervals for theta = mu2 - mu1 (assignment, Section 4.1) and
## their results: coverage / width tables and plots (Section 5.2, Table 3).
##
## Each method takes the two samples and returns c(lower, upper). The
## simulation loop calls them as f(x1, x2), so the defaults are the settings
## from R/config.R. No set.seed() here: the loop seeds every method itself.
##
## Formulas follow report/theory_bootstrap_ci.tex.

## ------------------------------------------------------------- the methods

## Welch's two-sample t interval:
## theta_hat +/- t_{1-alpha/2, nu} * sqrt(s1^2/n1 + s2^2/n2),
## nu = Welch-Satterthwaite degrees of freedom.
welch_ci <- function(x1, x2, conf = CONF_LEVEL) {
  n1 <- length(x1); n2 <- length(x2)
  v1 <- var(x1) / n1; v2 <- var(x2) / n2
  est <- mean(x2) - mean(x1)
  se  <- sqrt(v1 + v2)
  df  <- (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1))
  est + c(-1, 1) * qt(1 - (1 - conf) / 2, df) * se
}

## B bootstrap replicates of mean(x2*) - mean(x1*), resampling with
## replacement independently within each group (original sizes kept).
## Column b of each index matrix is one bootstrap sample.
boot_diff_means <- function(x1, x2, B = B_BOOT) {
  n1 <- length(x1); n2 <- length(x2)
  m1 <- colMeans(matrix(x1[sample.int(n1, n1 * B, replace = TRUE)], nrow = n1))
  m2 <- colMeans(matrix(x2[sample.int(n2, n2 * B, replace = TRUE)], nrow = n2))
  m2 - m1
}

## q-quantile of the replicates read at position (B + 1) q of the ordered
## values (R's quantile type 6). With B = 999 the 2.5% and 97.5% points are
## exactly the 25th and 975th replicates; a position below 1 or above B gives
## the smallest or largest replicate.
boot_quantile <- function(t, q) quantile(t, q, type = 6, names = FALSE)

## Bootstrap percentile interval: the alpha/2 and 1 - alpha/2 quantiles of the
## bootstrap distribution.
percentile_boot_ci <- function(x1, x2, B = B_BOOT, conf = CONF_LEVEL) {
  alpha <- 1 - conf
  boot_quantile(boot_diff_means(x1, x2, B), c(alpha / 2, 1 - alpha / 2))
}

## Acceleration a_hat from the two-sample jackknife. Leaving out observation j
## of its own group gives U_1j = -(x1j - mean(x1)) and U_2j = x2j - mean(x2);
## a = sum_k n_k^-3 sum_j U_kj^3 / (6 (sum_k n_k^-2 sum_j U_kj^2)^(3/2)).
bca_acceleration <- function(x1, x2) {
  n1 <- length(x1); n2 <- length(x2)
  u1 <- -(x1 - mean(x1)); u2 <- x2 - mean(x2)
  num <- sum(u1^3) / n1^3 + sum(u2^3) / n2^3
  den <- 6 * (sum(u1^2) / n1^2 + sum(u2^2) / n2^2)^1.5
  if (den > 0) num / den else 0
}

## Bias-corrected and accelerated (BCa) interval: the same kind of bootstrap
## replicates, read at the adjusted levels
##   alpha_j = Phi(z0 + (z0 + z_q) / (1 - a (z0 + z_q))),  q = alpha/2, 1 - alpha/2,
## with z0 = Phi^-1(#{theta*_b < theta_hat} / B).
bca_boot_ci <- function(x1, x2, B = B_BOOT, conf = CONF_LEVEL) {
  alpha <- 1 - conf
  est <- mean(x2) - mean(x1)
  t <- boot_diff_means(x1, x2, B)

  ## bias correction; the proportion is kept inside [1/(2B), 1 - 1/(2B)] so
  ## that z0 stays finite if every replicate falls on one side of theta_hat
  prop <- min(max(mean(t < est), 1 / (2 * B)), 1 - 1 / (2 * B))
  z0 <- qnorm(prop)
  a  <- bca_acceleration(x1, x2)

  z <- z0 + qnorm(c(alpha / 2, 1 - alpha / 2))
  levels <- pnorm(z0 + z / (1 - a * z))
  boot_quantile(t, levels)
}

CI_METHODS <- list("Welch t"              = welch_ci,
                   "Percentile bootstrap" = percentile_boot_ci,
                   "BCa bootstrap"        = bca_boot_ci)

## ------------------------------------------------------------------ tables

CI_METHOD_NAMES <- names(CI_METHODS)
CI_COLOURS <- c("Welch t" = "#257de0", "Percentile bootstrap" = "#f47230",
                "BCa bootstrap" = "#00b894")
CI_SHAPES  <- c("Welch t" = 21, "Percentile bootstrap" = 24, "BCa bootstrap" = 22)
CI_LINES   <- c("Welch t" = "solid", "Percentile bootstrap" = "22",
                "BCa bootstrap" = "42")

## Assignment Table 3, one table per sample size:
## Distribution | Hypothesis | Method | Coverage (MC se) | Average width (MC se)
ci_table <- function(summary, n) {
  d <- summary[summary$n == n, ]
  d <- d[order(match(d$dist, DISTRIBUTIONS), d$hypothesis,
               match(d$method, CI_METHOD_NAMES)), ]
  data.frame(Distribution = d$dist, Hypothesis = d$hypothesis,
             Method = d$method,
             Coverage = fmt_est(d$coverage, d$coverage_se),
             `Average width` = fmt_est(d$mean_width, d$width_se),
             check.names = FALSE)
}

latex_ci_table <- function(tab, caption, label) {
  body <- character(0)
  for (i in seq_len(nrow(tab))) {
    new_dist <- i == 1 || tab$Distribution[i] != tab$Distribution[i - 1]
    new_hyp  <- new_dist || tab$Hypothesis[i] != tab$Hypothesis[i - 1]
    if (new_dist && i > 1) body <- c(body, "\\addlinespace")
    hyp <- if (new_hyp) sprintf("$H_%s$", substr(tab$Hypothesis[i], 2, 2)) else ""
    method <- sub("Welch t", "Welch $t$", tab$Method[i], fixed = TRUE)
    body <- c(body, paste0(paste(c(if (new_dist) tab$Distribution[i] else "",
                                   hyp, method, tab$Coverage[i],
                                   tab$`Average width`[i]),
                                 collapse = " & "), " \\\\"))
  }
  c("% requires \\usepackage{booktabs}",
    "\\begin{table}[htbp]", "\\centering",
    sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    "\\begin{tabular}{lllcc}",
    "\\toprule",
    "Distribution & Hypothesis & Method & Coverage & Average width \\\\",
    "\\midrule", body, "\\bottomrule",
    "\\end{tabular}", "\\end{table}")
}

make_ci_tables <- function(summary, out_dir, n_sim) {
  if (is.null(summary)) return(invisible(NULL))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (n in SAMPLE_SIZES) {
    tab <- ci_table(summary, n)
    caption <- sprintf(paste0(
      "Coverage and average width of 95\\%% confidence intervals for ",
      "$\\theta = \\mu_2 - \\mu_1$, $n_1 = n_2 = %d$. ",
      "$H_0$: $\\theta = 0$; $H_1$: $\\theta = %.1f$. ",
      "$N_{\\mathrm{sim}} = %d$ datasets per setting, $B = %d$ bootstrap ",
      "replications; Monte Carlo standard errors in parentheses."),
      n, THETA_H1, n_sim, B_BOOT)
    file <- sprintf("table_ci_n%d", n)
    write.csv(tab, file.path(out_dir, paste0(file, ".csv")), row.names = FALSE)
    writeLines(latex_ci_table(tab, caption, sprintf("tab:ci-n%d", n)),
               file.path(out_dir, paste0(file, ".tex")))
  }
  invisible(NULL)
}

## ------------------------------------------------------------------- plots

## measure against sample size: rows = hypothesis, columns = distribution
ci_plot <- function(d, y, y_lab) {
  d$dist   <- factor(d$dist, levels = DISTRIBUTIONS)
  d$method <- factor(d$method, levels = CI_METHOD_NAMES)
  d$n_lab  <- factor(paste0("n = ", d$n), levels = paste0("n = ", SAMPLE_SIZES))
  d$hyp    <- factor(ifelse(d$hypothesis == "H0", "H[0]*':'~theta == 0",
                            sprintf("H[1]*':'~theta == %s", THETA_H1)))
  d$y <- d[[y]]
  dodge <- position_dodge(width = 0.3)
  ggplot(d, aes(n_lab, y, group = method, colour = method, fill = method,
                shape = method, linetype = method)) +
    geom_line(position = dodge, linewidth = 0.6) +
    geom_point(position = dodge, size = 2.6, colour = "white", stroke = 0.7) +
    facet_grid(hyp ~ dist,
               labeller = labeller(hyp = label_parsed, dist = label_value)) +
    scale_colour_manual(values = CI_COLOURS) +
    scale_fill_manual(values = CI_COLOURS) +
    scale_shape_manual(values = CI_SHAPES) +
    scale_linetype_manual(values = CI_LINES) +
    labs(x = expression("Sample size per group (" * n[1] == n[2] * ")"), y = y_lab) +
    theme_report()
}

make_ci_plots <- function(summary, out_dir, n_sim) {
  if (is.null(summary)) return(invisible(NULL))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ## coverage with the nominal level and its 95% Monte Carlo range
  mc_half <- 1.96 * sqrt(CONF_LEVEL * (1 - CONF_LEVEL) / n_sim)
  y_low <- min(0.88, floor((min(summary$coverage) - 0.005) * 50) / 50)
  p1 <- ci_plot(summary, "coverage", "Coverage probability")
  p1$layers <- c(
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = CONF_LEVEL - mc_half,
             ymax = CONF_LEVEL + mc_half, fill = "#efefef"),
    geom_hline(yintercept = CONF_LEVEL, colour = INK_2, linewidth = 0.5,
               linetype = "dashed"),
    p1$layers)
  p1 <- p1 +
    scale_y_continuous(limits = c(y_low, 1), breaks = seq(y_low, 1, 0.02),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(caption = sprintf(paste0(
      "Dashed line: nominal level %.2f.\nGrey band: %.4f to %.4f, the 95%% ",
      "Monte Carlo range for an interval of exact coverage %.2f with %d datasets."),
      CONF_LEVEL, CONF_LEVEL - mc_half, CONF_LEVEL + mc_half, CONF_LEVEL, n_sim))

  ## average width, log scale so that equal relative differences look equal
  p2 <- ci_plot(summary, "mean_width", "Average interval width (log scale)") +
    scale_y_log10(breaks = c(0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8),
                  expand = expansion(mult = 0.08)) +
    labs(caption = sprintf(paste0(
      "Average of U - L over %d datasets per point; B = %d bootstrap ",
      "replications. Population variance 1 in every group."), n_sim, B_BOOT))

  for (p in list(list(p1, "fig_ci_coverage"), list(p2, "fig_ci_width"))) {
    save_pdf(file.path(out_dir, paste0(p[[2]], ".pdf")), p[[1]], 7, 4.6)
    ggsave(file.path(out_dir, paste0(p[[2]], ".png")), p[[1]],
           width = 7, height = 4.6, dpi = 300, bg = "white")
  }
  invisible(list(coverage = p1, width = p2))
}
