args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: gefcom2012_csc.R <test_offset> <outlier_rate> <zone>")
}

test_offset <- as.integer(args[1])
outlier_rate <- as.numeric(args[2])
zone <- as.integer(args[3])
if (is.na(test_offset) || test_offset < 0L || test_offset > 990L || test_offset %% 10L != 0L) {
  stop("test_offset must be one of 0, 10, ..., 990.")
}
if (is.na(outlier_rate) || !outlier_rate %in% c(0, 0.05)) {
  stop("outlier_rate must be 0 or 0.05.")
}
if (is.na(zone) || zone < 1L || zone > 20L) {
  stop("zone must be an integer from 1 to 20.")
}

filename <- paste0("sim_gefcom2012_csc_", test_offset, "_", outlier_rate, "_", zone, ".RData")
lib_path <- ""
.libPaths(c(lib_path, .libPaths()))
library(robustarima)
library(tscompdata)
library(forecast)
library(data.table)
library(robDeepTS)
source("gefcom2012_outliers.R")

series_idx <- zone
H <- 10
test_len   <- 24 * 365 - test_offset
n_train    <- 39414 - test_len
outlier_type <- "contextual" # "contextual" or the original "global" outliers
contextual_mag <- 5          # multiplier of the hour-specific scale
mag <- 8                     # global outlier magnitude in training-data MADs
clean_baselines <- TRUE      # tsclean the fitting data for LSTM_clean
seed <- 1
season_periods <- c(24)   # hours: daily, weekly, yearly
season_Ks      <- c(1)
arima_n    <- n_train

base_params <- list(lag = 28, horizon = 1, hidden_units = c(64, 64), dropouts = c(0, 0),
                    n_epochs = 20, batch_size = 64, l1 = 0, l2 = 0,
                    lr_end = 5e-4, steps = 5000)
# Fill in after validation:
tuned_lstm  <- list(n_epochs = 20)   # LSTM (mse)
tuned_huber <- list(n_epochs = 20)   # Huber LSTM, 0 cleaning steps
tuned_rob   <- list(n_epochs = 10)   # robLSTM, 1 cleaning step

arima_rolling <- function(fit, y, origins, H, warmup = 24 * 14) {
  start <- max(1, min(origins) - warmup)       # fitted(h) is slow on long series
  if (length(origins) == 1L) {
    refit <- Arima(y[start:origins[1]], model = fit)
    return(matrix(as.numeric(forecast(refit, h = H)$mean), nrow = 1L))
  }
  refit <- Arima(y[start:length(y)], model = fit)
  do.call(cbind, lapply(seq_len(H), function(h) {
    as.numeric(fitted(refit, h = h))[origins - start + 1 + h]
  }))
}

m_arima <- function(y, n_fit, origins, H, seed) {
  fit <- auto.arima(ts(tail(y[1:n_fit], arima_n)), seasonal = FALSE)
  arima_rolling(fit, y, origins, H)
}

m_robarima <- function(y, n_fit, origins, H, seed) {
  if (length(origins) != 1L || origins[1] != n_fit)
    stop("robARIMA requires a single forecast origin at the end of its fitting data")
  ytr <- tail(y[1:n_fit], arima_n)
  o <- arimaorder(auto.arima(ts(ytr), seasonal = FALSE))
  # With differencing, arima.rob's intercept is a time trend, not a level.
  formula <- if (o[2] == 0) ytr ~ 1 else ytr ~ 0
  fit <- arima.rob(formula, p = o[1], d = o[2], q = o[3], n.predict = H)
  if (fit$inf != 1L)
    stop("robARIMA optimization did not converge")
  predictions <- predict(fit, n.predict = H)$values
  if (length(predictions) != H || any(!is.finite(predictions)))
    stop("robARIMA produced invalid forecasts")
  matrix(as.numeric(predictions), nrow = 1L)
}

# CSC forecasts only at n_fit, so the cleaned fitting data is also its input history.
with_initial_cleaning <- function(method, clean = TRUE) {
  function(y, n_fit, origins, H, seed) {
    if (clean)
      y[seq_len(n_fit)] <- as.numeric(forecast::tsclean(ts(y[seq_len(n_fit)], frequency = 24)))
    method(y, n_fit, origins, H, seed)
  }
}

make_lstm <- function(loss, n_cleaning_steps, params = list(), arch = LSTM) {
  p <- modifyList(base_params, params)
  function(y, n_fit, origins, H, seed) {
    fit <- do.call(arch, c(list(data = y[1:n_fit], loss = loss, n_cleaning_steps = n_cleaning_steps,
                                seed = seed, verbose = 0), p))
    n_last <- max(origins)
    z <- y[1:n_last]
    if (n_cleaning_steps > 0) {
      z[1:n_fit] <- fit$cleaned_data * fit$scale_data + fit$location_data
      if (n_last > n_fit)
        z[(n_fit + 1):n_last] <- robDeepTS:::clean_new_data(
          fit, c(rep(NA_real_, n_fit), y[(n_fit + 1):n_last]),
          n_fit + 1, n_last, error_scale = NULL, causal = FALSE)
    }
    hist <- matrix(z[outer(origins, (1 - p$lag):0, "+")], nrow = length(origins))
    preds <- robDeepTS:::predict_windows(fit, hist, H)
  }
}

harm <- function(t, periods = season_periods, Ks = season_Ks)
  do.call(cbind, Map(function(P, K) do.call(cbind, lapply(seq_len(K), function(k)
    cbind(sin(2 * pi * k * t / P), cos(2 * pi * k * t / P)))), periods, Ks))

with_season <- function(method, ...) {
  function(y, n_fit, origins, H, seed) {
    Z <- harm(seq_along(y), ...)
    d <- data.frame(y = y[1:n_fit], Z[1:n_fit, , drop = FALSE])
    s <- as.numeric(Z %*% coef(MASS::rlm(y ~ ., data = d, maxit = 50))[-1])   # no intercept: level stays in the remainder
    seasonal_forecast <- do.call(cbind, lapply(seq_len(H), function(h) s[origins + h]))
    method(y - s, n_fit, origins, H, seed) + seasonal_forecast
  }
}

inject_outliers <- function(z, rate, scale, mag, seed) {
  if (rate == 0) return(z)
  set.seed(seed)
  k <- round(rate * length(z)); idx <- sample(length(z), k)
  z[idx] <- z[idx] + sample(c(-1, 1), k, TRUE) * mag * scale
  z
}

contaminate <- function(x, observed, n_fit, rate) {
  if (!outlier_type %in% c("global", "contextual"))
    stop("Unknown outlier_type: ", outlier_type)
  if (outlier_type == "global")
    return(inject_outliers(x, rate, mad(x[seq_len(n_fit)]), mag, seed))
  if (rate == 0) return(x)
  scales <- hourly_scales(x[seq_len(n_fit)], observed[seq_len(n_fit)])
  inject_contextual(x, scales, rate, contextual_mag, seed)$values
}

evaluate <- function(method, x, n_fit, origins, rate = 0, observed) {
  A <- do.call(cbind, lapply(seq_len(H), function(h) x[origins + h]))
  x_c <- contaminate(x, observed, n_fit, rate)
  F <- method(x_c, n_fit, origins, H, seed)
  expected_dim <- as.integer(c(length(origins), H))
  if (!is.matrix(F) || !identical(dim(F), expected_dim)) {
    actual_dim <- if (is.null(dim(F))) paste0("no dimensions (", length(F), " values)") else
      paste(dim(F), collapse = " x ")
    stop("Method returned an invalid forecast shape: ", actual_dim,
         "; expected a ", expected_dim[1], " x ", expected_dim[2], " matrix.")
  }
  (F - A) / sd(x[1:n_fit])
}

load_series <- function(i) {
  x <- gefcom2012_load[[i]]
  n <- length(x)
  if (anyNA(x[(n - test_len + 1):n])) stop("NAs in test period of zone ", i)
  as.numeric(na.interp(ts(x)))                 # NA gaps (backcast weeks) are all in the training part
}

gru_p <- list(n_epochs = 30, lr_end = 0.001)
robgru_p <- list(n_epochs = 10, lr_end = 0.001)
tcn_p <- list(hidden_units = c(64, 64, 64), dropouts = c(0, 0, 0), n_epochs = 30)
robtcn_p <- list(hidden_units = c(64, 64, 64), dropouts = c(0, 0, 0), n_epochs = 20)


methods <- list(
  ARIMA_S      = with_season(m_arima),
  robARIMA_S   = with_season(m_robarima),
  LSTM       = make_lstm("mse",   0, tuned_lstm),
  LSTM_huber = make_lstm("huber", 0, tuned_huber),
  LSTM_clean = with_initial_cleaning(make_lstm("mse", 0, tuned_lstm), clean_baselines),
  robLSTM    = make_lstm("huber", 1, tuned_rob),
  robLSTM_k3    = make_lstm("huber", 1, append(tuned_rob, list(hampel_k1 = 3, hampel_k2 = 4, hampel_k3 = 5))),
  GRU       = make_lstm("mse",   0, gru_p, arch = GRU),
  robGRU = make_lstm("huber", 1, robgru_p, arch = GRU),
  TCN    = make_lstm("mse", 0, tcn_p, arch = TCN),
  robTCN    = make_lstm("huber", 1, robtcn_p, arch = TCN)
)

run_series <- function(i, rate) {
  x <- load_series(i)
  n <- length(x)
  n_train <- n - test_len
  origins <- n_train
  result <- data.table(rate = rate, test_offset = test_offset, series = i,
                       origin = origins)
  for (nm in names(methods)) {
    cat("  ", nm, "rate", rate, "\n")
    evaluation <- tryCatch(
      list(errors = evaluate(methods[[nm]], x, n_train, origins, rate,
                             observed = !is.na(gefcom2012_load[[i]])), error = NA_character_),
      error = function(e) {
        message(nm, " failed for zone ", i, ": ", conditionMessage(e))
        list(errors = NULL, error = conditionMessage(e))
      }
    )
    set(result, j = paste0("status_", nm),
        value = if (is.null(evaluation$errors)) "error" else "ok")
    set(result, j = paste0("error_", nm), value = evaluation$error)
    for (h in seq_len(H)) {
      se_name <- sprintf("se_%s_h%02d", nm, h)
      ae_name <- sprintf("ae_%s_h%02d", nm, h)
      if (is.null(evaluation$errors)) {
        set(result, j = se_name, value = NA_real_)
        set(result, j = ae_name, value = NA_real_)
      } else {
        set(result, j = se_name, value = evaluation$errors[1, h]^2)
        set(result, j = ae_name, value = abs(evaluation$errors[1, h]))
      }
    }
  }
  result
}

idx <- if (is.null(series_idx)) seq_along(gefcom2012_load) else series_idx
res <- rbindlist(lapply(idx, function(i) {
  cat("load zone", i, "rate", outlier_rate, "\n")
  run_series(i, outlier_rate)
}))

if (anyDuplicated(res, by = c("rate", "test_offset", "series"))) {
  stop("Results contain duplicate rows for a rate, test offset, and load zone.")
}
results_dir <- if (outlier_type == "contextual") "gefcom2012_res_contextual" else "gefcom2012_res"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
save(res, file = file.path(results_dir, filename))
res