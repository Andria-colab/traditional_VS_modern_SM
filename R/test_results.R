## Results for the hypothesis tests: Type I error and power tables and plots
## (assignment, Section 5.2, Tables 4-5 and the recommended graphs).

library(ggplot2)

TEST_METHODS   <- c("Welch t-test", "Permutation test")
METHOD_COLOURS <- c("Welch t-test" = "#257de0", "Permutation test" = "#f47230")
METHOD_SHAPES  <- c("Welch t-test" = 21, "Permutation test" = 24)
METHOD_LINES   <- c("Welch t-test" = "solid", "Permutation test" = "22")
INK <- "#191919"; INK_2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"

## ------------------------------------------------------------------ tables

## "0.052 (0.007)": estimate with its Monte Carlo standard error
fmt_est <- function(est, se) sprintf("%.3f (%.3f)", est, se)

## one row per distribution x method, one column per sample size
wide_test_table <- function(summary, which = c("H0", "H1")) {
  which <- match.arg(which)
  d <- summary[summary$hypothesis == which, ]
  rows <- expand.grid(method = TEST_METHODS, dist = DISTRIBUTIONS,
                      stringsAsFactors = FALSE)[, c("dist", "method")]
  for (n in SAMPLE_SIZES) {
    rows[[paste0("n = ", n)]] <- vapply(seq_len(nrow(rows)), function(i) {
      r <- d[d$dist == rows$dist[i] & d$method == rows$method[i] & d$n == n, ]
      fmt_est(r$rate, r$mc_se)
    }, character(1))
  }
  names(rows)[1:2] <- c("Distribution", "Method")
  rows
}

latex_test_table <- function(tab, caption, label) {
  n_cols <- ncol(tab) - 2
  head <- paste(c("Distribution", "Method",
                  sprintf("$n_1 = n_2 = %s$", sub("n = ", "", names(tab)[-(1:2)]))),
                collapse = " & ")
  body <- character(0)
  for (i in seq_len(nrow(tab))) {
    first <- i == 1 || tab$Distribution[i] != tab$Distribution[i - 1]
    if (first && i > 1) body <- c(body, "\\addlinespace")
    method <- sub("Welch t-test", "Welch $t$-test", tab$Method[i])
    body <- c(body, paste0(paste(c(if (first) tab$Distribution[i] else "",
                                   method, unlist(tab[i, -(1:2)])),
                                 collapse = " & "), " \\\\"))
  }
  c("% requires \\usepackage{booktabs}",
    "\\begin{table}[htbp]", "\\centering",
    sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    sprintf("\\begin{tabular}{ll%s}", strrep("c", n_cols)),
    "\\toprule", paste0(head, " \\\\"), "\\midrule", body, "\\bottomrule",
    "\\end{tabular}", "\\end{table}")
}

make_test_tables <- function(summary, out_dir, n_sim) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  note <- sprintf(paste0("$N_{\\mathrm{sim}} = %d$ datasets per setting, ",
                         "$\\alpha = %.2f$; Monte Carlo standard errors in parentheses."),
                  n_sim, ALPHA)
  specs <- list(
    list(which = "H0", file = "table_type1_error",
         caption = paste("Type I error rates under $H_0: \\theta = 0$.", note),
         label = "tab:type1"),
    list(which = "H1", file = "table_power",
         caption = sprintf("Statistical power under $H_1: \\theta = %.1f$. %s",
                           THETA_H1, note),
         label = "tab:power"))
  for (s in specs) {
    tab <- wide_test_table(summary, s$which)
    write.csv(tab, file.path(out_dir, paste0(s$file, ".csv")), row.names = FALSE)
    writeLines(latex_test_table(tab, s$caption, s$label),
               file.path(out_dir, paste0(s$file, ".tex")))
  }
  invisible(NULL)
}

## ------------------------------------------------------------------- plots

theme_report <- function() {
  theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
          axis.line.x = element_line(colour = AXIS, linewidth = 0.3),
          axis.text = element_text(colour = INK_2),
          axis.title = element_text(colour = INK_2),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0),
          legend.position = "top", legend.justification = "left",
          legend.title = element_blank(),
          legend.text = element_text(colour = INK),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(4, "pt"),
          plot.caption = element_text(colour = INK_2, hjust = 0, size = 8),
          panel.spacing = unit(1.2, "lines"))
}

## rejection rate against sample size, one panel per distribution
rate_plot <- function(d, y_lab) {
  d$dist   <- factor(d$dist, levels = DISTRIBUTIONS)
  d$method <- factor(d$method, levels = TEST_METHODS)
  d$n_lab  <- factor(paste0("n = ", d$n), levels = paste0("n = ", SAMPLE_SIZES))
  dodge <- position_dodge(width = 0.2)
  ggplot(d, aes(n_lab, rate, group = method, colour = method, fill = method,
                shape = method, linetype = method)) +
    geom_line(position = dodge, linewidth = 0.6) +
    geom_point(position = dodge, size = 2.8, colour = "white", stroke = 0.7) +
    facet_wrap(~ dist, nrow = 1) +
    scale_colour_manual(values = METHOD_COLOURS) +
    scale_fill_manual(values = METHOD_COLOURS) +
    scale_shape_manual(values = METHOD_SHAPES) +
    scale_linetype_manual(values = METHOD_LINES) +
    labs(x = expression("Sample size per group (" * n[1] == n[2] * ")"), y = y_lab) +
    theme_report()
}

make_test_plots <- function(summary, out_dir, n_sim) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ## Type I error with the nominal level and its 95% Monte Carlo range
  mc_half <- 1.96 * sqrt(ALPHA * (1 - ALPHA) / n_sim)
  h0 <- summary[summary$hypothesis == "H0", ]
  y_top <- max(0.1, ceiling(max(h0$rate + 0.01) * 50) / 50)
  p1 <- rate_plot(h0, "Type I error rate")
  p1$layers <- c(
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = ALPHA - mc_half,
             ymax = ALPHA + mc_half, fill = "#efefef"),
    geom_hline(yintercept = ALPHA, colour = INK_2, linewidth = 0.5,
               linetype = "dashed"),
    p1$layers)
  p1 <- p1 +
    scale_y_continuous(limits = c(0, y_top), breaks = seq(0, y_top, 0.02),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(caption = sprintf(paste0(
      "Dashed line: nominal level %.2f.\nGrey band: %.4f to %.4f, the 95%% ",
      "Monte Carlo range for a test of exact size %.2f with %d datasets."),
      ALPHA, ALPHA - mc_half, ALPHA + mc_half, ALPHA, n_sim))

  ## power
  h1 <- summary[summary$hypothesis == "H1", ]
  p2 <- rate_plot(h1, bquote("Power at" ~ theta == .(THETA_H1))) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(caption = sprintf("Significance level %.2f, %d datasets per point.",
                           ALPHA, n_sim))

  for (p in list(list(p1, "fig_type1_error"), list(p2, "fig_power"))) {
    save_pdf(file.path(out_dir, paste0(p[[2]], ".pdf")), p[[1]], 7, 3)
    ggsave(file.path(out_dir, paste0(p[[2]], ".png")), p[[1]],
           width = 7, height = 3, dpi = 300, bg = "white")
  }
  invisible(list(type1 = p1, power = p2))
}

## Vector PDF for LaTeX. The plain pdf() device works everywhere (Greek letters
## are plotmath expressions, not Unicode) but does not embed fonts, so they are
## embedded with Ghostscript when it is installed.
save_pdf <- function(file, plot, width, height) {
  ggsave(file, plot, width = width, height = height, device = "pdf",
         useDingbats = FALSE)
  if (nzchar(tools::find_gs_cmd())) {
    embedFonts(file, options = "-dPDFSETTINGS=/prepress -dEmbedAllFonts=true")
  } else {
    message("Ghostscript not found: fonts in ", basename(file),
            " are not embedded (use the PNG version if text is missing).")
  }
}
