install.packages(c("readxl", "tseries", "forecast", "rugarch","FinTS"))
library(readxl)
library(tseries)
library(forecast)
library(rugarch)
library(FinTS)

df <- read_excel("SSE_Jan2008_Oct2025.xlsx")
price <- df$Price
df$ret <- 100 * log(df$Price / c(df$Price[-1], NA))
df <- df[!is.na(df$ret), ] 
df <- df[nrow(df):1, ]    
head(df)
str(df)
head(df)

par(mfrow = c(2,1))
plot(df$Price, type = "l", main = "SSE Price", ylab = "Price")
plot(df$ret,   type = "l", main = "SSE Log Returns (%)", ylab = "Return")
par(mfrow = c(1,1))

#stationary test for price
adf.test(df$Price) #adf test not accurate results
kpss.test(df$Price) #p value very small, reject H0-> price is not stationary

#stationary test for returns
adf.test(df$ret) #adf test not accurate results
kpss.test(df$ret) #p value>0.05, cannot reject H0-> returns stationary.

#Split the data into Training and Testing sets (80-20)
n <- nrow(df)
train_size <- floor(0.8 * n)

ret_train <- df$ret[1:train_size]   # oldest → middle
ret_test  <- df$ret[(train_size+1):n]   # last 20%, newest data

#plot ACF and PACF of training returns
par(mfrow = c(1,2))
acf(ret_train,  lag.max = 30, main = "ACF of Training Returns")
pacf(ret_train, lag.max = 30, main = "PACF of Training Returns")
par(mfrow = c(1,1))
 #acf close to zero for all lags 
 #pacf no clear pattern

#finding best fit arma model


## ----------------------------------------------------------
## ARMA model selection + residual & ARCH tests for 3 models
## Assumes: ret_train already defined
## ----------------------------------------------------------



## 1. Grid search over ARMA(p,q) and store diagnostics

arma_results <- data.frame(
  p        = integer(0),
  q        = integer(0),
  AIC      = numeric(0),
  BIC      = numeric(0),
  LB_p20   = numeric(0),  # Ljung–Box p-value at lag 20
  n_nonsig = integer(0)   # number of non-significant parameters
)

arma_models <- list()
k <- 1

for (p in 0:3) {
  for (q in 0:3) {
    if (p == 0 && q == 0) next  # skip ARMA(0,0)
    
    fit <- try(Arima(ret_train, order = c(p, 0, q)), silent = TRUE)
    
    if (!inherits(fit, "try-error")) {
      # Skip if variance-covariance matrix is not available
      if (is.null(fit$var.coef)) next
      
      # AIC / BIC
      aic_val <- fit$aic
      bic_val <- fit$bic
      
      # Ljung–Box test on residuals (lag 20, or smaller if series short)
      res <- residuals(fit)
      lag_use <- min(20, length(res) - 1)
      lb      <- Box.test(res, lag = lag_use, type = "Ljung")
      lb_p    <- lb$p.value
      
      # Count non-significant parameters: |t| < 1.96
      coefs <- coef(fit)
      se    <- sqrt(diag(fit$var.coef))
      tvals <- coefs / se
      n_nonsig <- sum(abs(tvals) < 1.96)
      
      arma_results[k, ] <- c(p, q, aic_val, bic_val, lb_p, n_nonsig)
      arma_models[[k]]  <- fit
      k <- k + 1
    }
  }
}

## 2. Sort all ARMA models by AIC

arma_results <- arma_results[order(arma_results$AIC), ]
row.names(arma_results) <- NULL

# Look at top 10 models by AIC
head(arma_results, 10)

## 3. Pick a few "good" ARMA models
##    Criteria: p+q <= 5 and at most 1 non-significant parameter

good_arma <- subset(arma_results, p + q <= 5 & n_nonsig <= 1)

# Take the best 3 by AIC from these
good_arma <- head(good_arma[order(good_arma$AIC), ], 3)
good_arma

# Extract the corresponding fitted model objects
good_models <- list()
for (i in 1:nrow(good_arma)) {
  idx <- which(
    arma_results$p   == good_arma$p[i] &
      arma_results$q   == good_arma$q[i] &
      arma_results$AIC == good_arma$AIC[i]
  )[1]
  good_models[[i]] <- arma_models[[idx]]
}
names(good_models) <- paste0("ARMA(", good_arma$p, ",", good_arma$q, ")")
good_models

## 4. Residual Ljung–Box & ARCH tests for ALL 3 chosen models

diag_results <- data.frame(
  model      = character(0),
  p          = integer(0),
  q          = integer(0),
  AIC        = numeric(0),
  BIC        = numeric(0),
  LB_p20     = numeric(0),
  ARCH_p10   = numeric(0),
  stringsAsFactors = FALSE
)

for (i in 1:nrow(good_arma)) {
  p_i <- good_arma$p[i]
  q_i <- good_arma$q[i]
  fit <- good_models[[i]]
  res <- residuals(fit)
  
  # Ljung–Box at lag 20 (or smaller)
  lag_use <- min(20, length(res) - 1)
  lb  <- Box.test(res, lag = lag_use, type = "Ljung")
  lbp <- lb$p.value
  
  # ARCH LM test at lag 10
  arch <- ArchTest(res, lags = 10)
  arch_p <- arch$p.value
  
  diag_results[i, ] <- c(
    names(good_models)[i],
    p_i,
    q_i,
    fit$aic,
    fit$bic,
    lbp,
    arch_p
  )
}

diag_results

## 5. Take the "best" ARMA model (first row of good_arma) and plot residuals

best_p <- good_arma$p[1]
best_q <- good_arma$q[1]
best_arma <- good_models[[1]]

cat("Best ARMA model chosen (by AIC within criteria): ARMA(",
    best_p, ",", best_q, ")\n", sep = "")
summary(best_arma)

res_best <- residuals(best_arma)

par(mfrow = c(2,1))
acf(res_best,  lag.max = 30,
    main = paste0("ACF of ARMA(", best_p, ",", best_q, ") residuals"))
pacf(res_best, lag.max = 30,
     main = paste0("PACF of ARMA(", best_p, ",", best_q, ") residuals"))
par(mfrow = c(1,1))

# Ljung–Box and ARCH again for the best model (for convenience in console)
Box.test(res_best, lag = 20, type = "Ljung")
ArchTest(res_best, lags = 10)    
                         
#find best GARCH model
spec_garch <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1)),
  mean.model = list(armaOrder = c(2,2), include.mean = TRUE),
  distribution.model = "std"
)

fit_garch <- ugarchfit(spec_garch, data = ret_train)
show(fit_garch)

## --- PREPARATION ---------------------------------------------------------
## ret_train must already exist (your training returns)
## Make sure training returns are numeric
y <- as.numeric(ret_train)

## Mean (ARMA) models to combine with GARCH
mean_orders <- list(
  c(3, 2),   # ARMA(3,2)
  c(2, 3),   # ARMA(2,3)
  c(2, 2)    # ARMA(2,2)
)
mean_names  <- c("ARMA(3,2)", "ARMA(2,3)", "ARMA(2,2)")

## Volatility models to test
garch_types <- c("sGARCH", "eGARCH")   # standard GARCH and EGARCH

## Storage ---------------------------------------------------------------
fit_list <- list()

garch_results <- data.frame(
  model_type = character(),
  mean_model = character(),
  AIC        = numeric(),
  BIC        = numeric(),
  LB_res_p20 = numeric(),   # Ljung–Box p-value (residuals, lag 20)
  LB_sq_p20  = numeric(),   # Ljung–Box p-value (squared residuals, lag 20)
  ARCH_p10   = numeric(),   # ARCH LM p-value (lag 10)
  stringsAsFactors = FALSE
)

## Fit 3 × 2 = 6 models ---------------------------------------------------
for (gt in garch_types) {
  for (i in seq_along(mean_orders)) {
    ord   <- mean_orders[[i]]
    p     <- ord[1]
    q     <- ord[2]
    mname <- mean_names[i]
    
    cat("\nFitting", gt, "with", mname, "...\n")
    
    spec <- ugarchspec(
      variance.model = list(model = gt, garchOrder = c(1, 1)),
      mean.model     = list(armaOrder = c(p, q), include.mean = TRUE),
      distribution.model = "std"   # Student-t
    )
    
    fit <- ugarchfit(spec = spec, data = y)
    
    ## Skip if model did not converge
    if (fit@fit$convergence != 0) {
      cat("  -> did NOT converge, skipping\n")
      next
    }
    
    ## Save fitted model
    fit_name <- paste0(gt, "_", mname)
    fit_list[[fit_name]] <- fit
    
    ## ---- Compute AIC/BIC manually from log-likelihood ------------------
    llh   <- fit@fit$LLH                    # total log-likelihood
    k_par <- length(coef(fit))              # number of estimated params
    res_std <- residuals(fit, standardize = TRUE)
    n_obs <- length(res_std)
    
    aic_val <- -2 * llh + 2 * k_par
    bic_val <- -2 * llh + log(n_obs) * k_par
    
    ## ---- Diagnostics on standardized residuals -------------------------
    lag_use <- min(20, n_obs - 1)
    lb_res  <- Box.test(res_std,   lag = lag_use, type = "Ljung")
    lb_sq   <- Box.test(res_std^2, lag = lag_use, type = "Ljung")
    arch    <- ArchTest(as.numeric(res_std), lags = 10)
    
    ## Append one row to results table
    garch_results <- rbind(
      garch_results,
      data.frame(
        model_type = gt,
        mean_model = mname,
        AIC        = aic_val,
        BIC        = bic_val,
        LB_res_p20 = lb_res$p.value,
        LB_sq_p20  = lb_sq$p.value,
        ARCH_p10   = arch$p.value,
        stringsAsFactors = FALSE
      )
    )
  }
}

## View and rank models by AIC
garch_results <- garch_results[order(garch_results$AIC), ]
garch_results

## Best model name (lowest AIC)
best_row   <- garch_results[1, ]
best_row
best_name  <- paste0(best_row$model_type, "_", best_row$mean_model)
best_fit   <- fit_list[[best_name]]
cat("\nBest GARCH-type model by AIC:", best_name, "\n")








# ================================================================
#   FINAL SECTION: SHORT-TERM vs LONG-TERM FORECAST EVALUATION
#   (run AFTER you have df, ret_train, ret_test, garch_results)
# ================================================================

# Full return series
y_all   <- as.numeric(df$ret)
n_tot   <- length(y_all)

# Train / test lengths (should match your earlier split)
n_train <- length(ret_train)
n_test  <- length(ret_test)
stopifnot(n_train + n_test == n_tot)

# Out-of-sample returns (last 20%)
y_test  <- ret_test

# -----------------------------
# 0. Define horizons & naive benchmarks (for Theil U)
# -----------------------------
# Short-term: 1-step STATIC rolling forecast
# Long-term:  h_long-step ahead (from end of training)
h_long <- min(20, n_test)   # e.g. up to 20 days, but not beyond test size

## Naive benchmark for short-term:
## r̂_{t+1} = r_t (random walk on returns)
naive_short <- c(tail(ret_train, 1), head(y_test, -1))
msfe_naive_short <- mean((y_test - naive_short)^2)

## Naive benchmark for long-term:
## constant forecast = last training return
naive_long <- rep(tail(ret_train, 1), h_long)
msfe_naive_long <- mean((y_test[1:h_long] - naive_long)^2)

# -----------------------------
# 1. OPTIONAL: only keep well-specified GARCH models
#    (pass residual & ARCH tests in garch_results)
# -----------------------------
garch_ok <- subset(
  garch_results,
  LB_res_p20 > 0.05 & LB_sq_p20 > 0.05 & ARCH_p10 > 0.05
)

if (nrow(garch_ok) == 0) {
  # fallback: if filter kills everything, just use all models
  garch_ok <- garch_results
}

# -----------------------------
# 2. Loop over each selected GARCH-type model
# -----------------------------
eval_results <- data.frame(
  model_name        = character(0),
  model_type        = character(0),
  mean_model        = character(0),
  AIC               = numeric(0),
  BIC               = numeric(0),
  MSFE_short_mean   = numeric(0),
  MAE_short_mean    = numeric(0),
  TheilU_short_mean = numeric(0),
  MSFE_short_vol    = numeric(0),
  QLIKE_short       = numeric(0),
  MSFE_long_mean    = numeric(0),
  MAE_long_mean     = numeric(0),
  TheilU_long_mean  = numeric(0),
  MSFE_long_vol     = numeric(0),
  QLIKE_long        = numeric(0),
  stringsAsFactors  = FALSE
)

for (i in seq_len(nrow(garch_ok))) {
  row_i    <- garch_ok[i, ]
  type_i   <- as.character(row_i$model_type)   # "sGARCH" or "eGARCH"
  mean_i   <- as.character(row_i$mean_model)   # e.g. "ARMA(2,2)"
  m_name   <- paste0(type_i, "_", mean_i)
  
  cat("\n=== Fitting", m_name, "for forecast evaluation ===\n")
  
  # ---- parse ARMA(p,q) from string like "ARMA(2,3)" ----
  ord_str <- sub("^ARMA\\(", "", mean_i)
  ord_str <- sub("\\)$", "", ord_str)
  pq      <- as.numeric(strsplit(ord_str, ",")[[1]])
  p <- pq[1]; q <- pq[2]
  
  # ---- specify model with Student-t errors ----
  spec_i <- ugarchspec(
    variance.model = list(
      model = type_i,
      garchOrder = c(1, 1)
    ),
    mean.model = list(
      armaOrder = c(p, q),
      include.mean = TRUE
    ),
    distribution.model = "std"
  )
  
  # ---- fit using first n_train obs, hold out n_test obs ----
  fit_i <- try(
    ugarchfit(
      spec = spec_i,
      data = y_all,
      out.sample = n_test
    ),
    silent = TRUE
  )
  
  if (inherits(fit_i, "try-error") || fit_i@fit$convergence != 0) {
    cat("  -> fit failed or did not converge; skipping.\n")
    next
  }
  
  # ---- AIC/BIC (global, not per-observation) ----
  LLH    <- fit_i@fit$LLH                   # log-likelihood on estimation sample
  k_par  <- length(coef(fit_i))             # number of estimated parameters
  T_fit  <- n_tot - n_test                  # size of estimation sample
  
  AIC_i  <- -2 * LLH + 2 * k_par
  BIC_i  <- -2 * LLH + log(T_fit) * k_par
  
  # -----------------------------
  # 2A. SHORT-TERM: 1-step STATIC rolling forecasts
  # -----------------------------
  # n.roll = n_test - 1 → gives 1-step-ahead forecast for each test point
  fc_short <- ugarchforecast(
    fitORspec = fit_i,
    n.ahead   = 1,
    n.roll    = n_test - 1
  )
  
  mu_short    <- as.numeric(fc_short@forecast$seriesFor[1, ])  # length = n_test
  sigma_short <- as.numeric(fc_short@forecast$sigmaFor[1, ])   # length = n_test
  
  # Mean forecast metrics (short-term)
  err_short       <- y_test - mu_short
  MSFE_short_mean <- mean(err_short^2)
  MAE_short_mean  <- mean(abs(err_short))
  TheilU_short    <- sqrt(MSFE_short_mean / msfe_naive_short)
  
  # Volatility forecast metrics (short-term)
  rv_short        <- y_test^2
  sigma2_short    <- sigma_short^2
  MSFE_short_vol  <- mean((rv_short - sigma2_short)^2)
  QLIKE_short     <- mean(log(sigma2_short) + rv_short / sigma2_short)
  
  # -----------------------------
  # 2B. LONG-TERM: h_long-step ahead from end of training
  # -----------------------------
  fc_long <- ugarchforecast(
    fitORspec = fit_i,
    n.ahead   = h_long,
    n.roll    = 0      # multi-step from first forecast origin
  )
  
  mu_long    <- as.numeric(fc_long@forecast$seriesFor)   # length = h_long
  sigma_long <- as.numeric(fc_long@forecast$sigmaFor)    # length = h_long
  
  y_long         <- y_test[1:h_long]
  err_long       <- y_long - mu_long
  MSFE_long_mean <- mean(err_long^2)
  MAE_long_mean  <- mean(abs(err_long))
  TheilU_long    <- sqrt(MSFE_long_mean / msfe_naive_long)
  
  rv_long        <- y_long^2
  sigma2_long    <- sigma_long^2
  MSFE_long_vol  <- mean((rv_long - sigma2_long)^2)
  QLIKE_long     <- mean(log(sigma2_long) + rv_long / sigma2_long)
  
  # -----------------------------
  # 2C. Store everything (all length-1 scalars → no row-length errors)
  # -----------------------------
  eval_results <- rbind(
    eval_results,
    data.frame(
      model_name        = m_name,
      model_type        = type_i,
      mean_model        = mean_i,
      AIC               = AIC_i,
      BIC               = BIC_i,
      MSFE_short_mean   = MSFE_short_mean,
      MAE_short_mean    = MAE_short_mean,
      TheilU_short_mean = TheilU_short,
      MSFE_short_vol    = MSFE_short_vol,
      QLIKE_short       = QLIKE_short,
      MSFE_long_mean    = MSFE_long_mean,
      MAE_long_mean     = MAE_long_mean,
      TheilU_long_mean  = TheilU_long,
      MSFE_long_vol     = MSFE_long_vol,
      QLIKE_long        = QLIKE_long,
      stringsAsFactors  = FALSE
    )
  )
}

# -----------------------------
# 3. Rank models by forecast performance
# -----------------------------

# Remove any accidental empty rows
eval_results <- eval_results[!is.na(eval_results$model_name), ]

# For volatility, smaller QLIKE is better
eval_results <- eval_results[order(eval_results$QLIKE_short,
                                   eval_results$MSFE_short_mean), ]
row.names(eval_results) <- NULL

cat("\n=== Out-of-sample forecast comparison ===\n")
print(eval_results)

# Best model based on short-term volatility QLIKE
best_eval <- eval_results[1, ]
cat("\nFinal chosen model (best short-term volatility QLIKE):",
    best_eval$model_name, "\n")
print(best_eval)



############################################################
## PLOTTING: Predicted vs Actual (Short & Long Horizon)
## - Uses BEST MODEL from best_eval
## - Avoids n.roll > out.sample error
############################################################

# 1) Basic objects
y_all  <- as.numeric(df$ret)
n_tot  <- length(y_all)
n_train <- length(ret_train)
n_test  <- length(ret_test)

stopifnot(n_train + n_test == n_tot)

y_test <- tail(y_all, n_test)

# 2) Extract best model info from your evaluation table
best_type <- as.character(best_eval$model_type)   # "sGARCH" or "eGARCH"
best_mean <- as.character(best_eval$mean_model)   # e.g. "ARMA(2,3)"

cat("Using best model for plots:", best_type, "with", best_mean, "\n")

# 3) Parse ARMA(p,q) from string like "ARMA(2,3)"
ord_str <- sub("^ARMA\\(", "", best_mean)
ord_str <- sub("\\)$", "", ord_str)
pq      <- as.numeric(strsplit(ord_str, ",")[[1]])
p_best  <- pq[1]
q_best  <- pq[2]

# 4) Specify best GARCH model again
spec_best <- ugarchspec(
  variance.model = list(
    model = best_type,        # "sGARCH" or "eGARCH"
    garchOrder = c(1, 1)
  ),
  mean.model = list(
    armaOrder    = c(p_best, q_best),
    include.mean = TRUE
  ),
  distribution.model = "std"
)

# 5) Fit on full data with out.sample = n_test
#    -> this allows rolling 1-step forecasts over last n_test obs
fit_best_fore <- ugarchfit(
  spec       = spec_best,
  data       = y_all,
  out.sample = n_test
)

# -----------------------------
# SHORT-TERM: 1-step STATIC
# -----------------------------
# n.roll = n_test - 1 gives 1-step-ahead forecast for each test point
fc_short <- ugarchforecast(
  fitORspec = fit_best_fore,
  n.ahead   = 1,
  n.roll    = n_test - 1
)

fc_mean_short <- as.numeric(fc_short@forecast$seriesFor[1, ])
fc_vol_short  <- as.numeric(fc_short@forecast$sigmaFor[1, ])

# -----------------------------
# LONG-TERM: n-step AHEAD
# -----------------------------
# Forecast n_test steps ahead from the end of the training sample
fc_long <- ugarchforecast(
  fitORspec = fit_best_fore,
  n.ahead   = n_test,
  n.roll    = 0
)

fc_mean_long <- as.numeric(fc_long@forecast$seriesFor)
fc_vol_long  <- as.numeric(fc_long@forecast$sigmaFor)


############################################################
##  PLOTS
############################################################

par(mfrow = c(2,2))

# 1) Short-term mean: 1-step-ahead vs actual
plot(y_test, type = "l", col = "black", lwd = 2,
     main = "Short-Term 1-step Forecast vs Actual (Mean)",
     xlab = "Test Index", ylab = "Return")
lines(fc_mean_short, col = "blue", lwd = 2)
legend("topleft",
       legend = c("Actual", "Predicted (1-step)"),
       col    = c("black", "blue"),
       lwd    = 2, bty = "n")

# 2) Short-term volatility: forecast vs realized variance
plot(y_test^2, type = "l", col = "black", lwd = 2,
     main = "Short-Term Volatility vs Realized Variance",
     xlab = "Test Index", ylab = "Variance")
lines(fc_vol_short^2, col = "red", lwd = 2)
legend("topleft",
       legend = c("Realized Variance", "Forecast Volatility"),
       col    = c("black", "red"),
       lwd    = 2, bty = "n")

# 3) Long-term mean: n-step ahead vs actual
plot(y_test, type = "l", col = "black", lwd = 2,
     main = "Long-Term Forecast vs Actual (Mean)",
     xlab = "Test Index", ylab = "Return")
lines(fc_mean_long, col = "purple", lwd = 2)
legend("topleft",
       legend = c("Actual", "Predicted (n-step)"),
       col    = c("black", "purple"),
       lwd    = 2, bty = "n")

# 4) Long-term volatility: n-step ahead vs realized variance
plot(y_test^2, type = "l", col = "black", lwd = 2,
     main = "Long-Term Volatility vs Realized Variance",
     xlab = "Test Index", ylab = "Variance")
lines(fc_vol_long^2, col = "orange", lwd = 2)
legend("topleft",
       legend = c("Realized Variance", "Forecast Volatility (n-step)"),
       col    = c("black", "orange"),
       lwd    = 2, bty = "n")

par(mfrow = c(1,1))