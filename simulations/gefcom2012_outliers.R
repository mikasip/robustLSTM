# Estimate each hour's scale from observed same-hour day-to-day differences.
hourly_scales <- function(x, observed) {
  if (length(x) != length(observed) || length(x) <= 24 || anyNA(observed))
    stop("Hourly scales require matching training values and observation indicators")
  later <- 25:length(x)
  valid <- observed[later] & observed[later - 24]
  hour <- (later - 1) %% 24 + 1
  diffs <- x[later] - x[later - 24]
  scales <- vapply(seq_len(24), function(h) {
    mad(diffs[valid & hour == h]) / sqrt(2)
  }, numeric(1))
  if (any(!is.finite(scales) | scales <= 0))
    stop("Cannot estimate positive scales for all 24 hours")
  scales
}

# Every input position is equally likely, including interpolated training values.
inject_contextual <- function(x, scales, rate, magnitude, seed) {
  if (length(rate) != 1L || !is.finite(rate) || rate < 0 || rate > 1)
    stop("Outlier rate must be between 0 and 1")
  if (length(magnitude) != 1L || !is.finite(magnitude) || magnitude <= 0)
    stop("Contextual outlier magnitude must be positive")
  if (length(scales) != 24L || any(!is.finite(scales) | scales <= 0))
    stop("Contextual outliers require 24 positive hourly scales")
  n_outliers <- round(rate * length(x))
  if (n_outliers == 0L) return(list(values = x, index = integer(0)))
  set.seed(seed)
  idx <- sample.int(length(x), n_outliers)
  hour <- (idx - 1) %% 24 + 1
  contaminated <- x
  contaminated[idx] <- x[idx] + sample(c(-1, 1), n_outliers, replace = TRUE) *
    magnitude * scales[hour]
  list(values = contaminated, index = idx)
}
