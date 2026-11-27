args <- commandArgs(trailingOnly = TRUE)
start_seed <- as.integer(args[1])
Nsim <- as.integer(args[2])
outlier_type <- match.arg(args[3], c("t", "additive", "additive_end", "innovation", "none"))
outlier_value <- match.arg(args[4], c("constant", "normal"))
nonstat_ar <- as.integer(args[5])
nonstat_var <- as.integer(args[6])
nonstat_trend <- as.integer(args[7])

filename <- paste0("sim_", outlier_type, "_",
                   outlier_value, "_",
                   ifelse(nonstat_ar, "ar_", ""),
                   ifelse(nonstat_var, "var_", ""),
                   ifelse(nonstat_trend, "trend_", ""),
                   start_seed, ".RData")

lib_path <- ""
.libPaths(c(lib_path, .libPaths()))
library(robustarima)
library(robDeepTS)

Tlength <- 1000
h <- 10
out_value <- 100
my_sd <- 1.20
n_outliers <- round(0.05 * Tlength)

res <- matrix(NA, nrow = Nsim * 4, ncol = h + 1)
p <- 2
q <- 0

changing_var <- function(n, shift, scale, amplitude) {
  coefs <- (cos((2 * pi * c(1:n) * scale) / n - shift) + 1.1) * amplitude
  return(coefs)
}

changing_ar_coefs <- function(n, shift, scale) {
  coefs <- cos((2 * pi * c(1:n) * scale) / n - shift)
  return(coefs)
}

trend <- function(n, theta, amplitude, scale, shift) {
  trend <- theta * (1:n) / n + amplitude * (cos(2 * pi * scale * (1:n)/n - shift))
  return(trend)
}

for (i in 1:Nsim) {
  seed <- start_seed * 1000 + i
  set.seed(seed)
  out_pos <- sample(11:Tlength, n_outliers)
  if (outlier_value == "normal") {
    out_val <- rnorm(n_outliers, 5, 1)
  } else {
    out_val <- 100
  }
  if (outlier_type == "t") {
    u <- rt((Tlength + h), 2)
  } else {
    u <- rnorm((Tlength + h)) # white noise
  }
  if (nonstat_var) {
    sd <- changing_var(Tlength + h, 1, 2.5, 2)
  } else {
    sd <- 1.2
  }
  u <- u * sd
  if (nonstat_ar) {
    ar1_coefs <- 0.6 * changing_ar_coefs(Tlength + h, 0, 1.5)
    ar2_coefs <- 0.3 * changing_ar_coefs(Tlength + h, 1, 0.7)
  } else {
    ar1_coefs <- rep(0.5, Tlength + h)
    ar2_coefs <- rep(0.3, Tlength + h)
  }
  if (outlier_type == "innovation") {
    u[out_pos] <- out_val
  }
  y <- rep(NA,Tlength+h)
  y[1] <- u[1]
  y[2] <- u[2]
  for (j in 3:(Tlength+h)) {
    y[j] <- ar1_coefs[j] * y[j - 1] + ar2_coefs[j] * y[j - 2] + u[j]
  }
  if (nonstat_trend) {
    y <- y + trend((Tlength + h), 1, 4, 0.7, 0.7)
  }
  if (outlier_type == "additive") {
    y[out_pos] <- out_val
  }
  if (outlier_type == "additive_end") {
    out_pos[1] <- Tlength
    y[out_pos] <- out_val
  }
  y_out <- y[(Tlength + 1):(Tlength + h)]
  y_in <- y[1:Tlength]

  start_idx <- ((i - 1) * 4) + 1

# try catch for ARIMA fitting
  tryCatch({
    mymodel <- arima(y_in, order = c(p, 0, q))
    x <- predict(mymodel, h)$pred
    fe <- as.vector(x - y_out)
    res[start_idx, ] <- c(fe, "ARIMA")
  }, error = function(e) {
    message("ARIMA failed for seed ", seed, ": ", conditionMessage(e))
    res[start_idx, ] <- c(rep(NA, h), "ARIMA")
  })

# try catch for robust ARIMA fitting
  tryCatch({
    mymodel_rob <- arima.rob(y_in ~ 1, p = p, q = q)
    x_rob <- predict(mymodel_rob, h)$values
    fe_rob <- as.vector(x_rob - y_out)
    res[start_idx + 1, ] <- c(fe_rob, "robARIMA")
  }, error = function(e) {
    message("robARIMA failed for seed ", seed, ": ", conditionMessage(e))
    res[start_idx + 1, ] <- c(rep(NA, h), "robARIMA")
  })

  
  fit_lstm <- robDeepTS::LSTM(data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5), loss = "mse", verbose = 0, n_epochs = 160, n_cleaning_steps = 0, seed = seed, stand_method = "norm")
  x_lstm <- predict(fit_lstm, h)
  fe_lstm <- as.vector(x_lstm - y_out)
  res[start_idx + 2, ] <- c(fe_lstm, "LSTM")

  fit_lstm_rob5 <- robDeepTS::LSTM(data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5), loss = "huber", verbose = 0, huber_delta = 2, n_epochs = 20, n_cleaning_steps = 7, hampel_k1 = 2, hampel_k2 = 3, hampel_k3 = 4, seed = seed, stand_method = "robust")
  x_lstm_rob5 <- predict(fit_lstm_rob5, h)
  fe_lstm_rob5 <- as.vector(x_lstm_rob5 - y_out)
  res[start_idx + 3, ] <- c(fe_lstm_rob5, "robLSTM")
}

save(res, file = paste0("sim_res/", filename))
res
