## Run test examples from GitHub issue
## https://github.com/jenfb/bkmr/issues/43

## Component-wise variable selection ####

set.seed(1)
n <- 10; M <- 3
Z <- matrix(rnorm(n * M), n, M)
y <- rnorm(n)
fit <- kmbayes(y = y, Z = Z, iter = 20000, varsel = TRUE, verbose = FALSE,
               control.params = list(mu.lambda = 1e-8, sigma.lambda = 1e-9, lambda.jump = 1e-9),
               starting.values = list(lambda = 1e-8))
p_empty <- mean(rowSums(fit$delta[10001:20000, , drop = FALSE]) == 0)

cat(sprintf("P(no exposure selected): %.3f  prior: %.3f",
            p_empty, 1 / (M + 1)))
## Expect ~0.25

ExtractPIPs(fit)
## Expect PIPs ~0.5

## Hierarchical variable selection ####

set.seed(1)
n <- 20; M <- 4
Z <- matrix(rnorm(n * M), nrow = n, ncol = M)
colnames(Z) <- paste0("z", 1:M)
y <- rnorm(n)
# Mixed group structure:
# Group 1 is multicomponent; Groups 2 and 3 are singletons.
groups <- c(1, 1, 2, 3)
fit_gp <- kmbayes(
  y = y, Z = Z, iter = 20000, varsel = TRUE, verbose = FALSE,
  groups = groups,
  control.params = list(mu.lambda = 1e-8, sigma.lambda = 1e-9, lambda.jump = 1e-9),
  starting.values = list(lambda = 1e-8))

p_empty <- mean(rowSums(fit_gp$delta[10001:20000, , drop = FALSE]) == 0)
p_empty
## Expect ~0.25

ExtractPIPs(fit_gp)
## Expect group PIPs ~0.5

