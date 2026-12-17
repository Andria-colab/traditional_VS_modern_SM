## Main Monte Carlo loop (assignment, Section 5.1).
##
## A scenario is one combination of distribution x sample size x hypothesis
## (3 x 2 x 2 = 12 scenarios). For each scenario N_SIM datasets are generated
## and every method -- both tests and every confidence interval -- is applied to
## the same datasets.
##
## Confidence interval methods are passed in as a named list of functions
## (CI_METHODS, defined in R/ci_methods.R). Each must take (x1, x2) and return
## c(lower, upper), a CONF_LEVEL interval for theta = mu2 - mu1.
##
## Reproducibility: each scenario gets its own seeds, and the data, the
## permutation test and each CI method use separate seeds. Results therefore do
## not depend on the number of cores, and adding a CI method does not change
## the simulated data or the test results.

## seed kinds fixed explicitly so that results match across R versions
set_sim_seed <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
}

scenario_grid <- function() {
  grid <- expand.grid(hypothesis = names(HYPOTHESES), n = SAMPLE_SIZES,
                      dist = DISTRIBUTIONS, stringsAsFactors = FALSE)
  grid <- grid[, c("dist", "n", "hypothesis")]
  grid$theta <- unname(HYPOTHESES[grid$hypothesis])
  grid$id <- seq_len(nrow(grid))
  grid
}

run_scenario <- function(sc, ci_methods, n_sim, n_perm) {
  base_seed <- SEED + 1000 * sc$id
  keys <- data.frame(dist = sc$dist, n = sc$n, hypothesis = sc$hypothesis,
                     theta = sc$theta)

  ## 1. data
  set_sim_seed(base_seed + 1)
  data <- replicate(n_sim, generate_data(sc$dist, sc$n, sc$n, sc$theta),
                    simplify = FALSE)

  ## 2. tests
  welch <- vapply(data, function(d) {
    w <- welch_test(d$x1, d$x2)
    c(w$statistic, w$df, w$p.value)
  }, numeric(3))
  set_sim_seed(base_seed + 2)
  p_perm <- vapply(data, function(d) perm_test(d$x1, d$x2, n_perm)$p.value,
                   numeric(1))
  tests <- data.frame(keys, sim = seq_len(n_sim),
                      t_welch = welch[1, ], df_welch = welch[2, ],
                      p_welch = welch[3, ], p_perm = p_perm)

  ## 3. confidence intervals (one seed per method, in list order)
  cis <- lapply(seq_along(ci_methods), function(j) {
    set_sim_seed(base_seed + 10 + j)
    b <- vapply(data, function(d) as.numeric(ci_methods[[j]](d$x1, d$x2)),
                numeric(2))
    data.frame(keys, sim = seq_len(n_sim), method = names(ci_methods)[j],
               lower = b[1, ], upper = b[2, ])
  })

  list(tests = tests, cis = do.call(rbind, cis))
}

## rejection rates: Type I error under H0, power under H1
summarise_tests <- function(raw, alpha = ALPHA) {
  keys <- raw[c("dist", "n", "hypothesis", "theta")]
  long <- rbind(data.frame(keys, method = "Welch t-test",
                           reject = raw$p_welch < alpha),
                data.frame(keys, method = "Permutation test",
                           reject = raw$p_perm < alpha))
  out <- aggregate(reject ~ dist + n + hypothesis + theta + method,
                   data = long, FUN = function(r) c(rate = mean(r), n_sim = length(r)))
  out <- do.call(data.frame, out)
  names(out)[names(out) == "reject.rate"]  <- "rate"
  names(out)[names(out) == "reject.n_sim"] <- "n_sim"
  out$mc_se <- sqrt(out$rate * (1 - out$rate) / out$n_sim)
  out$measure <- ifelse(out$hypothesis == "H0", "Type I error", "Power")
  out[order(match(out$dist, DISTRIBUTIONS), out$n, out$hypothesis,
            -xtfrm(out$method)), ]
}

## coverage and average width of each CI method
summarise_cis <- function(raw) {
  if (is.null(raw) || nrow(raw) == 0) return(NULL)
  raw$covered <- raw$lower <= raw$theta & raw$theta <= raw$upper
  raw$width <- raw$upper - raw$lower
  groups <- split(raw, raw[c("dist", "n", "hypothesis", "method")], drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(g) {
    k <- nrow(g); cov <- mean(g$covered)
    data.frame(g[1, c("dist", "n", "hypothesis", "theta", "method")],
               coverage = cov, coverage_se = sqrt(cov * (1 - cov) / k),
               mean_width = mean(g$width), width_se = sd(g$width) / sqrt(k),
               n_sim = k)
  }))
  rownames(out) <- NULL
  out[order(match(out$dist, DISTRIBUTIONS), out$n, out$hypothesis,
            match(out$method, unique(raw$method))), ]
}

## forked workers are not available on Windows, so run sequentially there
default_cores <- function() {
  if (.Platform$OS.type == "windows") 1L
  else max(1L, parallel::detectCores() - 1L)
}

run_simulation <- function(ci_methods = list(), n_sim = N_SIM, n_perm = N_PERM,
                           cores = default_cores()) {
  grid <- scenario_grid()
  one <- function(k) run_scenario(grid[k, ], ci_methods, n_sim, n_perm)
  res <- if (cores > 1) {
    parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores,
                       mc.preschedule = FALSE)
  } else {
    lapply(seq_len(nrow(grid)), one)
  }
  failed <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("scenario(s) ", paste(which(failed), collapse = ", "),
                        " failed:\n", res[[which(failed)[1]]])

  raw_tests <- do.call(rbind, lapply(res, `[[`, "tests"))
  raw_cis   <- do.call(rbind, lapply(res, `[[`, "cis"))
  list(raw_tests = raw_tests, raw_cis = raw_cis,
       test_summary = summarise_tests(raw_tests),
       ci_summary = summarise_cis(raw_cis),
       settings = list(seed = SEED, n_sim = n_sim, n_perm = n_perm,
                       b_boot = B_BOOT, alpha = ALPHA, conf_level = CONF_LEVEL,
                       ci_methods = names(ci_methods),
                       r_version = R.version.string))
}
