## Simulation settings shared by every part of the project (assignment, Section 5.1).

SEED       <- 2026      # base random seed; every scenario derives its own seeds from it
N_SIM      <- 1000      # Monte Carlo datasets per scenario
N_PERM     <- 4999      # random permutations per dataset (permutation test)
B_BOOT     <- 999       # bootstrap replications per dataset (bootstrap CIs)
ALPHA      <- 0.05      # significance level of the tests
CONF_LEVEL <- 0.95      # confidence level of the intervals
THETA_H1   <- 0.5       # theta = mu2 - mu1 under the alternative

DISTRIBUTIONS <- c("Normal", "Uniform", "Exponential")
SAMPLE_SIZES  <- c(10, 100)                    # n1 = n2 = n
HYPOTHESES    <- c(H0 = 0, H1 = THETA_H1)      # true theta in each case

OUTPUT_DIR <- "output"
