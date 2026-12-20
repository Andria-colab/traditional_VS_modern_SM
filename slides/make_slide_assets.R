## Figures and small tables for the presentation slides, made from the saved
## simulation results (no rerun needed). Figures are drawn at slide size
## (16:9 Beamer, 160 x 90 mm); every number in the tables comes from the data.
## Run from the project folder:  Rscript slides/make_slide_assets.R

for (f in c("config.R", "test_results.R", "ci_methods.R")) source(file.path("R", f))
res   <- readRDS(file.path(OUTPUT_DIR, "simulation_results.rds"))
n_sim <- res$settings$n_sim
out   <- file.path("slides", "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tmp   <- tempfile()      # the report functions also write files; keep them out of the way

## larger text relative to the figure, no caption (the slide says it)
slide_theme <- theme(text = element_text(size = 11), plot.caption = element_blank())
save_slide <- function(p, name, w = 5.9, h = 2.35) {
  save_pdf(file.path(out, paste0(name, ".pdf")), p, w, h)
}

## the three population shapes: all mean 0, variance 1
x <- seq(-3, 4.5, length.out = 1501)
dens <- rbind(data.frame(dist = "Normal",      x = x, y = dnorm(x)),
              data.frame(dist = "Uniform",     x = x, y = dunif(x, -sqrt(3), sqrt(3))),
              data.frame(dist = "Exponential", x = x, y = dexp(x + 1)))
dens$dist <- factor(dens$dist, levels = DISTRIBUTIONS)
p_dist <- ggplot(dens, aes(x, y)) +
  geom_area(fill = METHOD_COLOURS[[1]], alpha = 0.15) +
  geom_line(colour = METHOD_COLOURS[[1]], linewidth = 0.7) +
  geom_vline(xintercept = 0, colour = INK_2, linewidth = 0.4, linetype = "dashed") +
  facet_wrap(~ dist, nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Density") +
  theme_report() + slide_theme
save_slide(p_dist, "slide_distributions", h = 2.0)

## coverage under H0 (H1 is the same up to Monte Carlo error)
ci_h0 <- res$ci_summary[res$ci_summary$hypothesis == "H0", ]
p_cov <- make_ci_plots(ci_h0, tmp, n_sim)$coverage + slide_theme +
  theme(strip.text.y = element_blank())
save_slide(p_cov, "slide_coverage")

## Type I error and power
tp <- make_test_plots(res$test_summary, tmp, n_sim)
save_slide(tp$type1 + slide_theme, "slide_type1")
save_slide(tp$power + slide_theme, "slide_power")

unlink(tmp, recursive = TRUE)

## ------------------------------------------------------------------ tables
## tabular bodies only; the slide supplies the header and rules
tab_dir <- file.path("slides", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
f3 <- function(v) sprintf("%.3f", v)
cs <- res$ci_summary; ts <- res$test_summary
ci_val <- function(d, m, n, h, what) cs[cs$dist == d & cs$method == m & cs$n == n & cs$hypothesis == h, what]
t_val  <- function(d, m, n, h) ts[ts$dist == d & ts$method == m & ts$n == n & ts$hypothesis == h, "rate"]
tex_method <- function(m) sub("Welch t", "Welch $t$", m, fixed = TRUE)

## average width at n = 10 under H0, with % difference from the Welch interval
rows <- vapply(DISTRIBUTIONS, function(d) {
  w <- vapply(CI_METHOD_NAMES, function(m) ci_val(d, m, 10, "H0", "mean_width"), numeric(1))
  pct <- 100 * (w[-1] / w[1] - 1)
  paste(d, "&", f3(w[1]), "&",
        paste(sprintf("%s \\,{\\small($%.0f\\%%$)}", f3(w[-1]), pct), collapse = " & "), "\\\\")
}, character(1))
writeLines(rows, file.path(tab_dir, "widths_n10.tex"))

## backup: all coverages and widths; bold = outside the 95% Monte Carlo range
band <- CONF_LEVEL + c(-1, 1) * 1.96 * sqrt(CONF_LEVEL * (1 - CONF_LEVEL) / n_sim)
fcov <- function(v) ifelse(v < band[1] | v > band[2], sprintf("\\textbf{%.3f}", v), f3(v))
rows <- character(0)
for (d in DISTRIBUTIONS) {
  for (m in CI_METHOD_NAMES) {
    cov <- c(ci_val(d, m, 10, "H0", "coverage"), ci_val(d, m, 10, "H1", "coverage"),
             ci_val(d, m, 100, "H0", "coverage"), ci_val(d, m, 100, "H1", "coverage"))
    wid <- c(ci_val(d, m, 10, "H0", "mean_width"), ci_val(d, m, 100, "H0", "mean_width"))
    rows <- c(rows, paste(if (m == CI_METHOD_NAMES[1]) d else "", "&", tex_method(m), "&",
                          paste(c(fcov(cov), f3(wid)), collapse = " & "), "\\\\"))
  }
  if (d != tail(DISTRIBUTIONS, 1)) rows <- c(rows, "\\addlinespace[2pt]")
}
writeLines(rows, file.path(tab_dir, "backup_ci.tex"))

## backup: Type I error and power
rows <- character(0)
for (d in DISTRIBUTIONS) {
  for (m in TEST_METHODS) {
    v <- c(t_val(d, m, 10, "H0"), t_val(d, m, 100, "H0"), t_val(d, m, 10, "H1"), t_val(d, m, 100, "H1"))
    rows <- c(rows, paste(if (m == TEST_METHODS[1]) d else "", "&",
                          sub("Welch t-test", "Welch $t$-test", m, fixed = TRUE), "&",
                          paste(f3(v), collapse = " & "), "\\\\"))
  }
  if (d != tail(DISTRIBUTIONS, 1)) rows <- c(rows, "\\addlinespace[2pt]")
}
writeLines(rows, file.path(tab_dir, "backup_tests.tex"))

## paired comparison of the two tests on the same datasets
rt <- res$raw_tests
pair <- function(d, n, h) {
  x <- rt[rt$dist == d & rt$n == n & rt$hypothesis == h, ]
  w <- x$p_welch < ALPHA; p <- x$p_perm < ALPHA
  c(perm_only = sum(p & !w), welch_only = sum(w & !p))
}
pe0 <- pair("Exponential", 10, "H0"); pe1 <- pair("Exponential", 10, "H1")
mcn <- function(k) {                      # exact McNemar = binomial test of discordant pairs
  p <- binom.test(k[["perm_only"]], sum(k))$p.value
  if (p < 1e-4) "<0.0001" else sprintf("%.4f", p)
}
writeLines(c(
  sprintf("\\newcommand{\\PermOnlyHzero}{%d}",  pe0[["perm_only"]]),
  sprintf("\\newcommand{\\WelchOnlyHzero}{%d}", pe0[["welch_only"]]),
  sprintf("\\newcommand{\\PermOnlyHone}{%d}",   pe1[["perm_only"]]),
  sprintf("\\newcommand{\\WelchOnlyHone}{%d}",  pe1[["welch_only"]]),
  sprintf("\\newcommand{\\McNemarHzero}{%s}", mcn(pe0)),
  sprintf("\\newcommand{\\McNemarHone}{%s}",  mcn(pe1))),
  file.path(tab_dir, "paired.tex"))
