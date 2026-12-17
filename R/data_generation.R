## Data generator (assignment, Table 2).
## All three families have variance 1; they differ only in shape.
##   Normal      N(mu, 1)
##   Uniform     U(mu - sqrt(3), mu + sqrt(3))      variance (2 sqrt(3))^2 / 12 = 1
##   Exponential Exp(1) - 1 + mu                    variance 1, right-skewed

## n draws with mean `mu` and variance 1 from the chosen family
r_family <- function(n, dist, mu = 0) {
  switch(dist,
         Normal      = rnorm(n, mean = mu, sd = 1),
         Uniform     = runif(n, min = mu - sqrt(3), max = mu + sqrt(3)),
         Exponential = rexp(n, rate = 1) - 1 + mu,
         stop("unknown distribution: ", dist))
}

## One two-sample dataset: group 1 has mean 0, group 2 has mean theta,
## so the true parameter theta = mu2 - mu1 equals `theta`.
generate_data <- function(dist, n1, n2 = n1, theta = 0) {
  list(x1 = r_family(n1, dist, mu = 0),
       x2 = r_family(n2, dist, mu = theta))
}
