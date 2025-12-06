##############################################################
# STAT 5200 — Final Project Simulation Code
# Author: Jinnan Li
##############################################################

# ============================
# GLOBAL SETUP
# ============================

set.seed(123)

# Parameters for regression models
beta0 <- 1
beta1 <- 2
beta2 <- -1
sigma  <- 1

# Simulation settings
B <- 2000                    # number of MC repetitions
sample_sizes <- c(50, 200, 500, 1000, 5000)

# Libraries
library(ggplot2)
library(tidyverse)
library(AER)


##############################################################
# PART 1 — MULTIPLE REGRESSION WITH RANDOM X
##############################################################

# ----------------------------------------
# Function for one simulation
# ----------------------------------------
simu_multi <- function(n) {
  X1  <- rnorm(n)
  X2  <- rnorm(n)
  eps <- rnorm(n, 0, sigma)
  Y   <- beta0 + beta1*X1 + beta2*X2 + eps
  
  fit <- lm(Y ~ X1 + X2)
  b   <- coef(fit)
  
  return(c(b0 = b[1], b1 = b[2], b2 = b[3]))
}

# ----------------------------------------
# Unbiasedness check
# ----------------------------------------
res <- replicate(B, simu_multi(500))
res <- t(res)
head(res)

b1_hat <- res[, 2]
b2_hat <- res[, 3]

par(mfrow = c(1,2))

hist(b1_hat, breaks=40, col="lightblue",
     main="Unbiasedness of beta1", xlab="beta1_hat")
abline(v = beta1, col="red")

hist(b2_hat, breaks=40, col="lightyellow",
     main="Unbiasedness of beta2", xlab="beta2_hat")
abline(v = beta2, col="red")

# ----------------------------------------
# Consistency check
# ----------------------------------------
mean_b1 <- numeric(length(sample_sizes))
mean_b2 <- numeric(length(sample_sizes))

var_b1  <- numeric(length(sample_sizes))
var_b2  <- numeric(length(sample_sizes))

for (j in seq_along(sample_sizes)) {
  n   <- sample_sizes[j]
  est <- replicate(600, simu_multi(n))
  est <- t(est)
  
  mean_b1[j] <- mean(est[, 2])
  mean_b2[j] <- mean(est[, 3])
  
  var_b1[j]  <- var(est[, 2])
  var_b2[j]  <- var(est[, 3])
}

par(mfrow = c(1,2))

plot(sample_sizes, mean_b1, type="b", pch=19, col="blue",
     ylim=c(beta1-0.2, beta1+0.2),
     main="Unbiasedness of beta1", xlab="Sample size", ylab="Mean beta1_hat")
abline(h = beta1, col="red")

plot(sample_sizes, mean_b2, type="b", pch=17, col="blue",
     ylim=c(beta2-0.2, beta2+0.2),
     main="Unbiasedness of beta2", xlab="Sample size", ylab="Mean beta2_hat")
abline(h = beta2, col="red")

# Consistency

par(mfrow = c(1,2))

plot(sample_sizes, var_b1, type="b", pch=19, col="blue",
     main="Consistency of beta1", xlab="Sample size", ylab="Var(beta1_hat)")
plot(sample_sizes, var_b2, type="b", pch=17, col="blue",
     main="Consistency of beta2", xlab="Sample size", ylab="Var(beta2_hat)")



##############################################################
# PART 2 — CONDITIONAL HETEROSKEDASTICITY
##############################################################

# ----------------------------------------
# Simulation function
# ----------------------------------------
simu_hetero <- function(n) {
  X   <- rnorm(n)
  eps <- rnorm(n, 0, sigma * abs(X))   # heteroskedastic noise
  Y   <- beta0 + beta1*X + eps
  
  ols_fit <- lm(Y ~ X)
  wts     <- 1/(X^2 + 1e-8)
  wls_fit <- lm(Y ~ X, weights = wts)
  
  return(c(ols0 = coef(ols_fit)[1],
           ols1 = coef(ols_fit)[2],
           wls0 = coef(wls_fit)[1],
           wls1 = coef(wls_fit)[2]))
}

# ----------------------------------------
# Unbiasedness
# ----------------------------------------
results <- replicate(B, simu_hetero(500))
results <- t(results)
print(head(results))

ols_b1 <- results[, 2]
wls_b1 <- results[, 4]

par(mfrow = c(1,2))

hist(ols_b1, breaks=40, col="lightblue",
     main="OLS slope under heteroskedasticity", xlab="OLS beta1_hat")
abline(v = beta1, col="red")

hist(wls_b1, breaks=40, col="lightyellow",
     main="WLS slope under heteroskedasticity", xlab="WLS beta1_hat")
abline(v = beta1, col="red")

# Variance comparison
var(ols_b1)
var(wls_b1)

# ----------------------------------------
# Consistency comparison
# ----------------------------------------
mean_OLS <- numeric(length(sample_sizes))
mean_WLS <- numeric(length(sample_sizes))
var_OLS  <- numeric(length(sample_sizes))
var_WLS  <- numeric(length(sample_sizes))

for (j in seq_along(sample_sizes)) {
  n   <- sample_sizes[j]
  est <- replicate(800, simu_hetero(n))
  est <- t(est)
  
  mean_OLS[j] <- mean(est[, 2])
  mean_WLS[j] <- mean(est[, 4])
  var_OLS[j]  <- var(est[, 2])
  var_WLS[j]  <- var(est[, 4])
}

plot(sample_sizes, mean_OLS, type="b", pch=19, col="blue",
     ylim=c(beta1-0.2, beta1+0.2),
     main="Consistency: OLS vs WLS", xlab="Sample size", ylab="Mean beta1_hat")
lines(sample_sizes, mean_WLS, type="b", pch=17, col="red")
abline(h = beta1, col="black")

legend("bottomright",
       legend=c("OLS","WLS","True beta1"),
       col=c("blue","red","black"), pch=c(19,17,15))

# consistency check
par(mfrow = c(1,2))

plot(sample_sizes, var_OLS, type="b", pch=19, col="blue",
     main="Consistency of OLS", xlab="Sample size", ylab="Var(beta1_hat)")
plot(sample_sizes, var_WLS, type="b", pch=17, col="blue",
     main="Consistency of WLS", xlab="Sample size", ylab="Var(beta1_hat)")


##############################################################
# PART 3 — ENDOGENEITY and 2SLS
##############################################################

# ----------------------------------------
# Show correlation between X and epsilon
# ----------------------------------------
n <- 200
X <- rnorm(n)
u <- rnorm(n)
eps <- 0.7*X + u
Y <- 1 + 2*X + eps

plot(X, eps, pch=19, col="lightblue",
     main="Endogeneity: Cov(X, epsilon) ≠ 0",
     xlab="X", ylab="epsilon")
abline(lm(eps ~ X), col="red")
cor(X, eps)

# ----------------------------------------
# OLS sampling distribution
# ----------------------------------------
sim <- 2000
beta_hat_OLS <- numeric(sim)

for (i in 1:sim) {
  X <- rnorm(n)
  u <- rnorm(n)
  eps <- 0.7*X + u
  Y <- 1 + 2*X + eps
  beta_hat_OLS[i] <- coef(lm(Y ~ X))[2]
}

hist(beta_hat_OLS, breaks=30, col="lightblue",
     main="OLS Biased Under Endogeneity", xlab="OLS slope")
abline(v=2, col="red")
abline(v=mean(beta_hat_OLS), col="black")

# ----------------------------------------
# OLS inconsistency check
# ----------------------------------------
sample_sizes_big <- c(50, 200, 500, 1000, 5000)
beta_means_OLS <- numeric(length(sample_sizes_big))

for (j in seq_along(sample_sizes_big)) {
  n   <- sample_sizes_big[j]
  reps <- 800
  bh  <- numeric(reps)
  
  for (i in 1:reps) {
    X <- rnorm(n)
    u <- rnorm(n)
    eps <- 0.7*X + u
    Y <- 1 + 2*X + eps
    bh[i] <- coef(lm(Y ~ X))[2]
  }
  
  beta_means_OLS[j] <- mean(bh)
}

plot(sample_sizes_big, beta_means_OLS, type="b", pch=19, col="blue",
     ylim=c(1.5, 2.8),
     main="OLS Is Inconsistent When Cov(X, epsilon) ≠ 0",
     xlab="Sample size", ylab="Mean OLS beta1_hat")
abline(h=2, col="red")

# ----------------------------------------
# 2SLS simulation function
# ----------------------------------------
simu_2sls <- function(n) {
  Z   <- rnorm(n)      # instrument 1
  W   <- rnorm(n)      # instrument 2
  
  v   <- rnorm(n)      # measurement error
  u   <- rnorm(n)
  
  X <- 0.8*Z + 0.7*W + v
  
  eps <- 0.7*v + u
  
  Y <- beta0 + beta1*X + eps
  
  OLS  <- coef(lm(Y ~ X))[2]
  
  Xhat <- fitted(lm(X ~ Z + W))
  TSLS <- coef(lm(Y ~ Xhat))[2]
  
  return(c(OLS = OLS, TSLS = TSLS))
}


# ----------------------------------------
# Sampling distributions: OLS vs 2SLS
# ----------------------------------------
res <- replicate(2000, simu_2sls(200))
res <- t(res)
head(res)

df <- data.frame(
  OLS  = res[, 1],
  TSLS = res[, 2]
)

df_long <- pivot_longer(df, cols=c("OLS","TSLS"),
                        names_to="method", values_to="estimate")

ggplot(df_long, aes(estimate, fill=method)) +
  geom_density(alpha=0.45) +
  geom_vline(xintercept=beta1, linetype="dashed", size=1.1) +
  labs(title="OLS vs 2SLS Sampling Distribution (True beta1 = 2)",
       x="Estimate", y="Density") +
  theme_bw()

# ----------------------------------------
# Consistency comparison: OLS vs 2SLS
# ----------------------------------------
mean_OLS <- numeric(length(sample_sizes_big))
var_TSLS <- numeric(length(sample_sizes_big))

for (j in seq_along(sample_sizes_big)) {
  n   <- sample_sizes_big[j]
  est <- replicate(800, simu_2sls(n))
  est <- t(est)
  
  mean_OLS[j]  <- mean(est[, 1])
  var_TSLS[j] <- var(est[, 2])
}

plot(sample_sizes_big, var_TSLS, type="b", pch=19, col="blue",
     main="Consistency: 2SLS", xlab="Sample size", ylab="Variance estimator")
# lines(sample_sizes_big, mean_TSLS, type="b", pch=17, col="red")
abline(h=2, col="red")

# legend("bottomright",
#        legend=c("OLS","2SLS","True beta1"),
#        col=c("blue","red","black"),
#        pch=c(19,17,15))



