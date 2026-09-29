# required packages ############################################################

library(tidyverse); library(cowplot)

# Kalnins' formula for b1 (b2) when only controlling for x2 (x1) ###############
kalnins_b <- function(b, g, t, d1, d2){
  if(b == "b1"){
    return((g * sqrt(t)) / (1 + t) + (d1 - t * d2) / ((1 + t) * sqrt(1 - t)))
  } else { # "b2"
    return((g * sqrt(t)) / (1 + t) + (d2 - t * d1) / ((1 + t) * sqrt(1 - t)))
  }
}

# simulation ###################################################################

simulation <- function(n, sims, g, t, d1, d2){
  
  set.seed(1)
  
  xn = rnorm(n)
  xi1 = rnorm(n)
  xi2 = rnorm(n)
    
  x1 = sqrt(t) * xn + sqrt(1 - t) * xi1
  x2 = sqrt(t) * xn + sqrt(1 - t) * xi2
  X = matrix(c(x1, x2), ncol = 2)
  
  results <- data.frame(
    theta = rep(NA, sims),
    b1 = rep(NA, sims),
    b2 = rep(NA, sims),
    b1_kalnins = rep(NA, sims), 
    b2_kalnins = rep(NA, sims),
    b1_control = rep(NA, sims),
    b2_control = rep(NA, sims)
  )
  
  for(i in 1:sims){
    
    results[i, "theta"] <- t
    
    y = g * xn + d1 * xi1 + d2 * xi2 + rnorm(n)
    
    # effect of x1 when only controlling for x2 (Kalnins' original example)
    b = solve(t(X) %*% X) %*% t(X) %*% y
    results[i, "b1"] <- b[1]
    results[i, "b2"] <- b[2]
    
    # his formula for b1 and b2 (corresponds to the bias)
    results[i, "b1_kalnins"] <- kalnins_b("b1", g, t, d1, d2)
    results[i, "b2_kalnins"] <- kalnins_b("b2", g, t, d1, d2)
    
    # effect of x1 when controlling for xi1 (xi2)
    x1_model <- lm(y ~ x1 + xi1)
    x2_model <- lm(y ~ x2 + xi2)
    results[i, "b1_control"] <- summary(x1_model)$coefficients["x1", "Estimate"]
    results[i, "b2_control"] <- summary(x2_model)$coefficients["x2", "Estimate"]
    
  }
  
  return(results)
  
}

# Kalnins' original numerical example ##########################################

# varying theta
original <- rbind(
  simulation(1000, 1000, 0, 0.01, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.1, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.2, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.3, 0.5, 0.1), # numerical example used in paper
  simulation(1000, 1000, 0, 0.4, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.5, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.6, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.7, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.8, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.9, 0.5, 0.1),
  simulation(1000, 1000, 0, 0.99, 0.5, 0.1)
)

pdf("biased.pdf", width = 10, height = 5)

# biased at any level of multicollinearity when controlling for x2 (x1)
plot_grid(
  ggplot(original) +
    geom_point(aes(x = theta, y = b1)) +
    geom_point(aes(x = theta, y = b1_kalnins), color = "red", size = 3) +
    theme_bw() +
    labs(y = expression(hat(beta[1])), x  = expression(theta)) +
    geom_hline(yintercept = 0, linetype = "dashed"),
  ggplot(original) +
    geom_point(aes(x = theta, y = b2)) +
    geom_point(aes(x = theta, y = b2_kalnins), color = "red", size = 3) +
    theme_bw() +
    labs(y = expression(hat(beta[2])), x  = expression(theta)) +
    geom_hline(yintercept = 0, linetype = "dashed"),
  ncol = 2
)

dev.off()

pdf("unbiased.pdf", width = 10, height = 5)

# unbiased at any level of multicollinearity when controlling for xi1 (xi2)
plot_grid(
  ggplot(original) +
    geom_point(aes(x = theta, y = b1_control)) +
    geom_point(aes(x = theta, y = b1_kalnins), color = "red", size = 3) +
    theme_bw() +
    labs(y = expression(hat(beta[1])), x  = expression(theta)) +
    geom_hline(yintercept = 0, linetype = "dashed"),
  ggplot(original) +
    geom_point(aes(x = theta, y = b2_control)) +
    geom_point(aes(x = theta, y = b2_kalnins), color = "red", size = 3) +
    theme_bw() +
    labs(y = expression(hat(beta[2])), x  = expression(theta)) +
    geom_hline(yintercept = 0, linetype = "dashed"),
  ncol = 2
)

dev.off()

original[, "b1_control"][original[, "theta"] == 0.5] |> boxplot()
