library(robustarima)

source("utils.R")

Tlength <- 1000
h <- 10
my_sd <- 1.20
p <- 2
q <- 0
seed <- 1

set.seed(seed)
u <- rnorm(Tlength + h) * my_sd  # Setting C: clean, standard normal innovations
ar1_coefs <- rep(0.5, Tlength + h)
ar2_coefs <- rep(0.3, Tlength + h)

y <- rep(NA, Tlength + h)
y[1] <- u[1]
y[2] <- u[2]
for (j in 3:(Tlength + h)) {
    y[j] <- ar1_coefs[j] * y[j - 1] + ar2_coefs[j] * y[j - 2] + u[j]
}
y_out <- y[(Tlength + 1):(Tlength + h)]
y_in <- y[1:Tlength]

timings <- data.frame(method = character(), elapsed_sec = numeric())

record_time <- function(method, expr) {
    t <- system.time(expr)
    timings <<- rbind(timings, data.frame(method = method, elapsed_sec = as.numeric(t["elapsed"])))
}

n_trial <- 5

for (i in 1:n_trial) {
# ARIMA
record_time("ARIMA", {
    mymodel <- arima(y_in, order = c(p, 0, q))
    predict(mymodel, h)$pred
})

# robust ARIMA
record_time("rob.ARIMA", {
    mymodel_rob <- arima.rob(y_in ~ 1, p = p, q = q)
    predict(mymodel_rob, h)$values
})

# LSTM (baseline)
record_time("LSTM", {
    fit_lstm <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        verbose = 0, n_epochs = 160, n_cleaning_steps = 0, seed = seed, stand_method = "norm", n_preds = 10)
})

# rob.LSTM.1: mean/sd + Huber, no cleaning
record_time("rob.LSTM.1", {
    fit <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        loss = "huber", verbose = 0, huber_delta = 2, n_epochs = 160, n_preds = 10,
        n_cleaning_steps = 0, seed = seed, stand_method = "norm")
})

# rob.LSTM.2: median/MAD + Huber, no cleaning
record_time("rob.LSTM.2", {
    fit <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        loss = "huber", verbose = 0, huber_delta = 2, n_epochs = 160, n_preds = 10,
        n_cleaning_steps = 0, seed = seed, stand_method = "robust")
})

# rob.LSTM.3: + 1 cleaning step
record_time("rob.LSTM.3", {
    fit <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        loss = "huber", verbose = 0, huber_delta = 2, n_epochs = 80, n_preds = 10,
        n_cleaning_steps = 1, seed = seed, stand_method = "robust")
})

# rob.LSTM.5: + 7 cleaning steps, redescending Hampel
record_time("rob.LSTM.5", {
    fit <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        loss = "huber", verbose = 0, huber_delta = 2, n_epochs = 20, n_preds = 10,
        n_cleaning_steps = 7, seed = seed, stand_method = "robust")
})

# rob.LSTM.7: + 7 cleaning steps, non-redescending Hampel
record_time("rob.LSTM.7", {
    fit <- train_model_in_new_session(train_and_predict_LSTM, data = y_in, lag = 10, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
        loss = "huber", verbose = 0, huber_delta = 2, hampel_k1 = 2, hampel_k2 = 2, hampel_k3 = 2,
        redecreasing_hampel_function = FALSE, n_epochs = 20, n_preds = 10,
        n_cleaning_steps = 7, seed = seed, stand_method = "robust")
})
}

print(timings)

med_timings <- aggregate(elapsed_sec ~ method, median, data = as.data.frame(timings))

colnames(timings)
?aggregate
timings2 <- timings[-c(1:4), ]
xtable(timings2[-c(1:2), ])
