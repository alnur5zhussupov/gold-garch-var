rm(list=ls())
# cat('\014')  # clears the RStudio console
#install.packages(c("knitr","kableExtra"), dependencies = TRUE)
#install.packages("DistributionUtils", repos = "https://cran.r-project.org")
#install.packages("GeneralizedHyperbolic")
#install.packages("DistributionUtils")
library(tidyverse) 
library(tidyquant) 
library(timetk)
library(quantmod)
library(tseries)  
library(moments) 
library(gridExtra) 
library(rugarch)
library(zoo)
library(FinTS)
library(knitr)
library(kableExtra)


getSymbols("GLD", src = "yahoo", from = "2015-01-01", to = "2025-12-24", auto.assign = TRUE)  # sample used in the report
GLD_adj <- Ad(GLD)
GLD_weekly <- to.weekly(GLD)       
GLD_weekly <- Ad(GLD_weekly)
ret_daily  <- na.omit(diff(log(GLD_adj)))
ret_weekly <- na.omit(diff(log(GLD_weekly)))


# Split Data: First 2/3 for Training, Last 1/3 for Testing
n_obs <- length(ret_daily)
split <- floor((2/3) * n_obs)

train_daily <- ret_daily[1:split]
test_daily <- ret_daily[(split + 1):n_obs]

# Similar split for weekly
n_obs_w <- length(ret_weekly)
split_w <- floor((2/3) * n_obs_w)
train_weekly <- ret_weekly[1:split_w]
test_weekly <- ret_weekly[(split_w + 1):n_obs_w]

# Function to find the best GARCH specification based on AIC
select_best_garch <- function(data) {
  # 1. Standard GARCH with Normal Distribution
  spec1 <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                      mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                      distribution.model = "norm")
  
  # 2. Standard GARCH with Student-t 
  spec2 <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                      mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                      distribution.model = "std")
  
  # 3. GJR-GARCH with Student-t 
  spec3 <- ugarchspec(variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)),
                      mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                      distribution.model = "std")

  models <- list(spec1, spec2, spec3)
  names(models) <- c("sGARCH-norm", "sGARCH-std", "gjrGARCH-std")
  best_aic <- Inf
  best_fit <- NULL
  best_name <- ""
  
  for(name in names(models)) {
    fit <- tryCatch(ugarchfit(models[[name]], data = data), error=function(e) NULL)
    
    if(!is.null(fit)) {
      current_aic <- infocriteria(fit)[1]
      cat("Model:", name, " | AIC:", current_aic, "\n")
      
      if(current_aic < best_aic) {
        best_aic <- current_aic
        best_fit <- fit
        best_name <- name
      }
    }
  }
  
  cat("Selected Best Model:", best_name, "\n")
  return(best_fit)
}

cat("\n--- Selection for Daily Data ---\n")
best_fit_daily <- select_best_garch(train_daily)

cat("\n--- Selection for Weekly Data ---\n")
best_fit_weekly <- select_best_garch(train_weekly)

cat("\nDaily Model Coefficients:\n")
print(coef(best_fit_daily))

cat("\nWeekly Model Coefficients:\n")
print(coef(best_fit_weekly))

check_residuals <- function(fit, label) {
  # standardized residuals 
  z <- as.numeric(residuals(fit, standardize = TRUE))
  
  # Ljung-Box on z (mean serial corr) and z^2 (remaining ARCH)
  lb_z  <- Box.test(z,   lag = 10, type = "Ljung-Box")
  lb_z2 <- Box.test(z^2, lag = 10, type = "Ljung-Box")
  
  # ARCH LM test (FinTS)
  archlm <- FinTS::ArchTest(z, lags = 10)
  
  cat("\n---", label, "Residual Diagnostics ---\n")
  cat("Ljung-Box (Std Resid) p-value:", lb_z$p.value, "\n")
  cat("Ljung-Box (Squared Std Resid) p-value:", lb_z2$p.value, "\n")
  cat("ARCH LM test (lags=10) p-value:", archlm$p.value, "\n")
  
  if(lb_z2$p.value > 0.05 && archlm$p.value > 0.05) {
    cat("Result: No strong remaining ARCH effects. Model looks adequate.\n")
  } else {
    cat("Result: Some remaining ARCH/serial dependence. Model may be misspecified.\n")
  }
}


check_residuals(best_fit_daily, "Daily")
check_residuals(best_fit_weekly, "Weekly")

# 1. Daily Point Forecasts (1-step and 5-step ahead)
forc_daily_point <- ugarchforecast(best_fit_daily, n.ahead = 5)

cat("\n--- Daily Point Forecasts (Sigma) ---\n")
print(sigma(forc_daily_point))

# 2. Weekly Point Forecast (1-step ahead)
forc_weekly_point <- ugarchforecast(best_fit_weekly, n.ahead = 1)

cat("\n--- Weekly Point Forecast (Sigma) ---\n")
print(sigma(forc_weekly_point))

spec_fixed <- getspec(best_fit_daily)
setfixed(spec_fixed) <- as.list(coef(best_fit_daily))

filter_full <- ugarchfilter(spec = spec_fixed, data = ret_daily)

sigma_test <- sigma(filter_full)[(split + 1):n_obs]
mu_test <- fitted(filter_full)[(split + 1):n_obs]
actual_test <- test_daily # The realized returns


get_q <- function(fit, p){
  dist <- fit@model$modeldesc$distribution
  if(dist == "std"){
    shape <- coef(fit)["shape"]
    return(qdist(distribution = "std", p = p, shape = shape))
  } else if(dist == "norm"){
    return(qnorm(p))
  } else {
    stop(paste("Distribution not handled:", dist))
  }
}

# VaR quantiles 
q01 <- get_q(best_fit_daily, 0.01)
q05 <- get_q(best_fit_daily, 0.05)

# VaR Vectors
VaR_01 <- mu_test + sigma_test * q01
VaR_05 <- mu_test + sigma_test * q05

# Evaluation Function
evaluate_risk <- function(actual, VaR, alpha) {
  actual <- as.numeric(actual)
  VaR    <- as.numeric(VaR)
  exceedances <- sum(actual < VaR)
  n <- length(actual)
  rate <- exceedances / n
  
  cat("\n--- VaR Evaluation (Alpha =", alpha, ") ---\n")
  cat("Expected Exceedances:", round(n * alpha, 0), "\n")
  cat("Actual Exceedances:", exceedances, "\n")
  cat("Failure Rate:", round(rate * 100, 2), "%\n")

  test <- VaRTest(alpha = alpha, actual = actual, VaR = VaR, conf.level = 0.95)
  
  cat("Kupiec Test p-value:", test$uc.LRp, "\n")
  if(test$uc.LRp > 0.05) {
    cat("Result: Model Accepted (Correct coverage)\n")
  } else {
    cat("Result: Model Rejected (Incorrect coverage)\n")
  }
}

evaluate_risk(actual_test, VaR_01, 0.01)
evaluate_risk(actual_test, VaR_05, 0.05)


spec_fixed_w <- getspec(best_fit_weekly)
setfixed(spec_fixed_w) <- as.list(coef(best_fit_weekly))

# Filter on the full weekly dataset, then subset the test period
filter_full_w <- ugarchfilter(spec = spec_fixed_w, data = ret_weekly)

# Extract sigma and mu for the weekly period
sigma_test_w <- sigma(filter_full_w)[(split_w + 1):n_obs_w]
mu_test_w    <- fitted(filter_full_w)[(split_w + 1):n_obs_w]
actual_test_w <- test_weekly  # realized weekly returns

# VaR quantiles 
q01_w <- get_q(best_fit_weekly, 0.01)
q05_w <- get_q(best_fit_weekly, 0.05)
VaR_01_w <- mu_test_w + sigma_test_w * q01_w
VaR_05_w <- mu_test_w + sigma_test_w * q05_w

evaluate_risk(actual_test_w, VaR_01_w, 0.01)
evaluate_risk(actual_test_w, VaR_05_w, 0.05)

