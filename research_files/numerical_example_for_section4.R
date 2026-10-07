# required packages ############################################################

library(MASS)

# evidence of "harmful multicollinearity" but no endogeneity problems ##########

set.seed(1)

n = 1000

gamma = 0.5; delta = -2; beta = 1

# generating X and Z such that they're correlated at gamma
XZ <- mvrnorm(n,
              mu = c(X = 0, Z = 0),
              Sigma = matrix(c(1, gamma, gamma, 1), ncol = 2),
              empirical = T)

e = rnorm(n)

Y = beta * XZ[, "X"] + delta * XZ[, "Z"] + e

# coefficients of opposite signs
summary(lm(Y ~ XZ[, "X"] + XZ[, "Z"]))

# but positively correlated
summary(lm(XZ[, "X"] ~ XZ[, "Z"]))

# and effect of X of different sign in bivariate correlation with Y
summary(lm(Y ~ XZ[, "X"]))

# yet, the multivariate regression is completely valid

# and, further, you'll get the correct inferences at any level of multicollinearity (i.e., gamma)
