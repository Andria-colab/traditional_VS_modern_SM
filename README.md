# Classical vs resampling methods: CIs and hypothesis tests

Monte Carlo study comparing the Welch t-interval with percentile and BCa
bootstrap intervals (coverage, width), and the Welch t-test with a permutation
test (Type I error, power). Course project for *Statistics with Programming*.

Software: R (developed with 4.5.1). Packages: `ggplot2` for the plots;
`parallel` (base R) runs the scenarios in parallel outside Windows. The base
seed is `SEED = 2026` in `R/config.R`.

## Running it

From this folder:

```
Rscript main.R           # full study: 1000 datasets per scenario, 4999 permutations (~1-2 min on 8 cores)
Rscript main.R --quick   # quick check: 100 datasets, 999 permutations, written to output/quick/
```

In RStudio, set the working directory to this folder and `source("main.R")`.

## Files

| File | Contents |
|---|---|
| `R/config.R` | all settings: seed, `N_SIM`, `N_PERM`, `B_BOOT`, alpha, distributions, sample sizes |
| `R/data_generation.R` | `generate_data(dist, n1, n2, theta)`: Normal / Uniform / Exponential, variance 1 (Table 2 of the assignment) |
| `R/hypothesis_tests.R` | `welch_test()`, `perm_test()` |
| `R/simulation.R` | main loop: `run_simulation()` runs 12 scenarios (3 distributions × 2 sample sizes × H0/H1) |
| `R/test_results.R` | Type I error and power tables (CSV + LaTeX) and figures (PDF + PNG) |
| `R/ci_methods.R` | Welch CI, percentile and BCa bootstrap; CI tables (Table 3, one per sample size) and coverage / width figures |
| `report/theory_bootstrap_ci.tex` | theory section on the Welch CI, bootstrap, percentile and BCa intervals |
| `slides/` | presentation: `slides.tex` (Beamer, compiled to `slides.pdf`), `make_slide_assets.R` (slide figures and tables from the saved results), `speaker_notes.md` |
| `output/` | results: `simulation_results.rds` (every simulated p-value and interval), summaries, `tables/`, `figures/` |

## Adding the confidence interval methods

`main.R` sources `R/ci_methods.R` if it exists and runs every function in the
list `CI_METHODS` on the same simulated datasets as the tests. Each function
takes the two samples and returns `c(lower, upper)`, a 95% interval for
**theta = mu2 - mu1**, that is `mean(x2) - mean(x1)`:

```r
welch_ci           <- function(x1, x2, conf = CONF_LEVEL) { ... }
percentile_boot_ci <- function(x1, x2, B = B_BOOT, conf = CONF_LEVEL) { ... }
bca_boot_ci        <- function(x1, x2, B = B_BOOT, conf = CONF_LEVEL) { ... }

CI_METHODS <- list("Welch t"              = welch_ci,
                   "Percentile bootstrap" = percentile_boot_ci,
                   "BCa bootstrap"        = bca_boot_ci)
```

- The loop calls each function as `f(x1, x2)`, so the defaults must be the
  settings from `R/config.R` (`B_BOOT = 999`, `CONF_LEVEL = 0.95`).
- Do not call `set.seed()` inside these functions. The loop seeds each method
  separately, so adding a method changes neither the simulated data nor the
  test results.
- The loop already computes coverage and average width with Monte Carlo
  standard errors (`output/ci_summary.csv`; `results$ci_summary` in R). If
  `make_ci_tables(ci_summary, dir, n_sim)` and
  `make_ci_plots(ci_summary, dir, n_sim)` are defined, `main.R` calls them
  after the simulation.
- Cross-check: under H0 the coverage of the Welch CI must equal
  1 − (Type I error of the Welch test) exactly, because both are computed on
  the same datasets.
