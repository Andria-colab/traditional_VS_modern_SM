## Hypothesis tests for H0: theta = mu2 - mu1 = 0 against H1: theta != 0
## (assignment, Section 4.2).

## Welch's two-sample t-test (two-sided).
## T = (mean(x2) - mean(x1)) / sqrt(s1^2/n1 + s2^2/n2), Welch-Satterthwaite d.f.
welch_test <- function(x1, x2, alpha = ALPHA) {
  n1 <- length(x1); n2 <- length(x2)
  v1 <- var(x1) / n1; v2 <- var(x2) / n2
  t_obs <- (mean(x2) - mean(x1)) / sqrt(v1 + v2)
  df <- (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1))
  p <- 2 * pt(-abs(t_obs), df = df)
  list(statistic = t_obs, df = df, p.value = p, reject = p < alpha)
}

## Welch t-statistic computed from group-1 sums.
## S1, Q1 are the sum and sum of squares of group 1 (vectors allowed, one entry
## per permutation); S, Q are the totals of the pooled sample. Group 2 follows
## as S - S1 and Q - Q1, so the means and variances of both groups are
## recalculated for every permutation without looping over permutations.
welch_t_from_sums <- function(S1, Q1, S, Q, n1, n2) {
  m1 <- S1 / n1
  m2 <- (S - S1) / n2
  v1 <- (Q1 - n1 * m1^2) / (n1 - 1)
  v2 <- ((Q - Q1) - n2 * m2^2) / (n2 - 1)
  (m2 - m1) / sqrt(v1 / n1 + v2 / n2)
}

## Two-sided Monte Carlo permutation test with Welch's t as the test statistic.
## Each permutation randomly reassigns the pooled observations to groups of the
## original sizes n1 and n2 (sampling without replacement).
## p = (1 + #{|T_perm| >= |T_obs|}) / (n_perm + 1), reject H0 if p < alpha.
perm_test <- function(x1, x2, n_perm = N_PERM, alpha = ALPHA) {
  n1 <- length(x1); n2 <- length(x2); N <- n1 + n2
  z <- c(x1, x2)
  z <- z - mean(z)        # Welch's t is unchanged by a common shift; centring
                          # keeps the sums-of-squares formula numerically stable
  S <- sum(z); Q <- sum(z^2)

  ## column b holds the positions that form group 1 in permutation b
  idx <- vapply(seq_len(n_perm), function(b) sample.int(N, n1), integer(n1))
  g1 <- matrix(z[idx], nrow = n1)
  t_perm <- welch_t_from_sums(colSums(g1), colSums(g1^2), S, Q, n1, n2)

  ## observed statistic through the same formula, so that a permutation that
  ## reproduces the original split gives the same value up to rounding
  g1_obs <- z[seq_len(n1)]
  t_obs <- welch_t_from_sums(sum(g1_obs), sum(g1_obs^2), S, Q, n1, n2)

  tol <- sqrt(.Machine$double.eps) * max(1, abs(t_obs))   # rounding tolerance
  n_extreme <- sum(abs(t_perm) >= abs(t_obs) - tol)
  p <- (1 + n_extreme) / (n_perm + 1)
  list(statistic = t_obs, p.value = p, reject = p < alpha)
}
