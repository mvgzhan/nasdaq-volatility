# Diploma Work: forecast NASDAQ Composite return variation over five sessions.
# Source: Nasdaq, Inc., NASDAQ Composite [NASDAQCOM], via FRED.
# https://fred.stlouisfed.org/series/NASDAQCOM
# Run: Rscript nasdaq_volatility_pilot.R [NASDAQCOM.csv] [output-directory]
# With no arguments, use NASDAQCOM.csv in the working directory if available,
# or download the selected date range directly from FRED.
# Run the script to create validation_forecasts.png and the results tables.

if (!requireNamespace("rpart", quietly = TRUE)) {
  stop("Install the recommended R package with install.packages('rpart').")
}

args <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args)) args[[1L]] else "NASDAQCOM.csv"
output_dir <- if (length(args) > 1L) args[[2L]] else "nasdaq_pilot_results"

if (!length(args) && !file.exists(input_csv)) {
  fred_csv <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?",
                    "id=NASDAQCOM&cosd=2015-01-01&coed=2025-12-31")
  input_csv <- tempfile(fileext = ".csv")
  downloaded <- tryCatch(
    utils::download.file(fred_csv, input_csv, mode = "wb", quiet = TRUE),
    error = function(e) 1L
  )
  if (is.na(downloaded) || downloaded != 0L) {
    stop("Download NASDAQCOM.csv from FRED and pass its path as the first argument.")
  }
}
if (!file.exists(input_csv)) stop("Input CSV is missing: ", input_csv)

read_fred_closes <- function(path) {
  raw <- utils::read.csv(path, colClasses = "character", check.names = FALSE,
                         na.strings = c("", ".", "NA"), strip.white = TRUE)
  names(raw) <- tolower(names(raw))
  date_column <- intersect(c("observation_date", "date"), names(raw))
  if (length(date_column) != 1L || !"nasdaqcom" %in% names(raw)) {
    stop("The FRED CSV must contain a date column and NASDAQCOM.")
  }
  dates <- as.Date(raw[[date_column]], format = "%Y-%m-%d")
  if (anyNA(dates)) stop("Every CSV row must have a valid ISO date.")
  in_range <- dates >= as.Date("2015-01-01") & dates <= as.Date("2025-12-31")
  dates <- dates[in_range]
  raw_close <- raw$nasdaqcom[in_range]
  if (anyDuplicated(dates)) stop("The selected NASDAQCOM series contains duplicate dates.")
  close <- suppressWarnings(as.numeric(raw_close))
  if (any(!is.na(raw_close) & (!is.finite(close) | close <= 0))) {
    stop("All reported closing values must be finite positive numbers.")
  }
  # FRED marks holidays and other dates without a close as missing.
  # Remove those rows, so five rows always means five observed sessions.
  series <- data.frame(date = dates, close = close)
  series <- series[!is.na(series$close), ]
  series <- series[order(series$date), ]
  if (!nrow(series) || min(series$date) > as.Date("2015-01-05") ||
      max(series$date) < as.Date("2025-12-29")) {
    stop("Supply daily FRED data covering the full 2015-2025 study period.")
  }
  if (any(format(series$date, "%u") %in% c("6", "7"))) {
    stop("Unexpected weekend observation in the NASDAQCOM closing series.")
  }
  series
}

series <- read_fred_closes(input_csv)
all_dates <- series$date
total_sessions <- nrow(series)
horizon <- 5L
train_end <- sum(all_dates <= as.Date("2020-12-31"))
validation_end <- sum(all_dates <= as.Date("2022-12-31"))
stopifnot(train_end > 60L + horizon,
          validation_end - train_end >= horizon,
          total_sessions > validation_end)
analysis_dates <- all_dates[seq_len(validation_end)]
close <- series$close[seq_len(validation_end)]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Each row represents a trading session. Returns are in percent.
session <- seq_along(close)
returns <- c(NA_real_, 100 * diff(log(close)))
squared_returns <- returns^2

trailing_mean <- function(values, window) {
  as.numeric(stats::filter(values, rep(1 / window, window), sides = 1))
}

model_data <- data.frame(
  session = session,
  recent_5 = trailing_mean(squared_returns, 5L),
  recent_20 = trailing_mean(squared_returns, 20L),
  recent_60 = trailing_mean(squared_returns, 60L),
  latest_return = returns,
  target = NA_real_
)

# Issue the forecast after close t. The outcome uses only sessions t+1 to t+5.
scorable_origins <- seq_len(validation_end - horizon)
model_data$target[scorable_origins] <- vapply(
  scorable_origins,
  function(t) sum(squared_returns[t + seq_len(horizon)]),
  numeric(1)
)

# Training labels must end by the training cutoff. Validation always uses
# complete five-session blocks, starting with the forecast at the cutoff.
training <- model_data[
  session + horizon <= train_end & complete.cases(model_data), ]
validation_origins <- seq.int(train_end, validation_end - horizon, by = horizon)
validation <- model_data[validation_origins, ]
stopifnot(
  max(training$session + horizon) == train_end,
  min(validation$session + 1L) == train_end + 1L,
  max(validation$session + horizon) <= validation_end,
  all(diff(validation_origins) == horizon),
  all(complete.cases(validation))
)

# GARCH(1,1) with a zero conditional mean. A log/logit parameterization
# imposes omega > 0, alpha,beta > 0 and alpha + beta < 1.
garch_parameters <- function(theta) {
  persistence <- stats::plogis(theta[2L])
  shock_share <- stats::plogis(theta[3L])
  c(omega = exp(theta[1L]),
    alpha = persistence * shock_share,
    beta = persistence * (1 - shock_share))
}

filter_variance <- function(squared, parameters, initial_variance) {
  variance <- numeric(length(squared) + 1L)
  variance[2L] <- initial_variance
  for (t in seq.int(2L, length(squared))) {
    variance[t + 1L] <- parameters[["omega"]] +
      parameters[["alpha"]] * squared[t] +
      parameters[["beta"]] * variance[t]
  }
  variance
}

train_sessions <- seq.int(2L, train_end)
train_squared <- squared_returns[seq_len(train_end)]
initial_variance <- mean(train_squared[train_sessions])

garch_loss <- function(theta) {
  variance <- filter_variance(
    train_squared, garch_parameters(theta), initial_variance
  )[train_sessions]
  # Gaussian quasi-log-likelihood, dropping the constant and the factor 1/2.
  mean(log(variance) + train_squared[train_sessions] / variance)
}

starts <- rbind(c(0.90, 0.08), c(0.97, 0.06), c(0.75, 0.16))
fits <- lapply(seq_len(nrow(starts)), function(i) {
  persistence <- starts[i, 1L]
  alpha <- starts[i, 2L]
  initial_guess <- c(log(initial_variance * (1 - persistence)),
                     qlogis(persistence), qlogis(alpha / persistence))
  stats::optim(initial_guess, garch_loss, method = "L-BFGS-B",
               lower = c(-20, -12, -12), upper = c(10, 12, 12),
               control = list(factr = 1e6))
})
converged <- Filter(function(fit) fit$convergence == 0L && is.finite(fit$value), fits)
if (!length(converged)) stop("GARCH estimation did not converge.")
best_fit <- converged[[which.min(vapply(converged, `[[`, numeric(1), "value"))]]
garch <- garch_parameters(best_fit$par)
persistence <- garch[["alpha"]] + garch[["beta"]]
stopifnot(garch[["omega"]] > 0, persistence < 1)

# Hold parameters fixed. The filter updates the variance using returns as
# they become available. Each analytical forecast starts with h[t+1|t].
filtered_variance <- filter_variance(squared_returns, garch, initial_variance)
next_variance <- filtered_variance[validation_origins + 1L]
garch_forecast <- next_variance
for (step in seq.int(2L, horizon)) {
  next_variance <- garch[["omega"]] + persistence * next_variance
  garch_forecast <- garch_forecast + next_variance
}

# A shallow regression tree gives a supervised ML comparison.
tree <- rpart::rpart(
  target ~ recent_5 + recent_20 + recent_60 + latest_return,
  data = training,
  method = "anova",
  control = rpart::rpart.control(
    maxdepth = 3L, minsplit = 70L, minbucket = 35L, cp = 0.001, xval = 0L
  )
)

forecasts <- data.frame(
  origin = validation_origins,
  first_session = validation_origins + 1L,
  last_session = validation_origins + horizon,
  forecast_date = analysis_dates[validation_origins],
  first_date = analysis_dates[validation_origins + 1L],
  last_date = analysis_dates[validation_origins + horizon],
  observed = validation$target,
  rolling_20 = horizon * validation$recent_20,
  garch = garch_forecast,
  tree = unname(stats::predict(tree, newdata = validation))
)
model_columns <- c("rolling_20", "garch", "tree")
stopifnot(all(is.finite(as.matrix(forecasts[c("observed", model_columns)]))),
          all(forecasts$observed > 0), all(forecasts[model_columns] > 0),
          all(forecasts$forecast_date < forecasts$first_date))

# QLIKE = z - log(z) - 1, with z = observed / forecast.
metrics <- do.call(rbind, lapply(model_columns, function(model) {
  prediction <- forecasts[[model]]
  error <- forecasts$observed - prediction
  ratio <- forecasts$observed / prediction
  data.frame(model = model, blocks = nrow(forecasts),
             QLIKE = mean(ratio - log(ratio) - 1),
             RMSE = sqrt(mean(error^2)), MAE = mean(abs(error)))
}))

lags <- 20L
acf_values <- function(values) {
  as.numeric(stats::acf(values, lag.max = lags, plot = FALSE)$acf)[-1L]
}
diagnostics <- data.frame(
  lag = seq_len(lags),
  return_acf = acf_values(returns[train_sessions]),
  squared_return_acf = acf_values(squared_returns[train_sessions])
)
training_series <- data.frame(
  session = train_sessions,
  date = analysis_dates[train_sessions],
  log_return_pct = returns[train_sessions],
  rolling_rms_20_pct = sqrt(model_data$recent_20[train_sessions])
)
study_summary <- data.frame(
  source_series = "FRED NASDAQCOM",
  first_date = all_dates[1L],
  last_date = all_dates[total_sessions],
  total_sessions = total_sessions,
  last_training_date = all_dates[train_end],
  first_validation_date = all_dates[train_end + 1L],
  last_validation_date = all_dates[validation_end],
  first_held_out_date = all_dates[validation_end + 1L],
  train_close_count = train_end,
  tree_training_rows = nrow(training),
  validation_close_count = validation_end - train_end,
  scored_blocks = nrow(forecasts),
  held_out_close_count = total_sessions - validation_end,
  omega = garch[["omega"]],
  alpha = garch[["alpha"]],
  beta = garch[["beta"]],
  persistence = persistence
)

utils::write.csv(metrics, file.path(output_dir, "validation_metrics.csv"), row.names = FALSE)
utils::write.csv(forecasts, file.path(output_dir, "validation_forecasts.csv"), row.names = FALSE)
utils::write.csv(diagnostics, file.path(output_dir, "training_acf.csv"), row.names = FALSE)
utils::write.csv(training_series, file.path(output_dir, "training_returns.csv"), row.names = FALSE)
utils::write.csv(study_summary, file.path(output_dir, "pilot_summary.csv"), row.names = FALSE)

# Draw the report figure once and reuse the same design for PNG and PDF.
draw_validation_chart <- function(forecasts, x, x_range, x_ticks, x_labels, x_title) {
  series <- c("observed", "rolling_20", "garch", "tree")
  labels <- c("Observed proxy", "Rolling-20", "GARCH(1,1)", "Regression tree")
  colors <- c("#465864", "#006E70", "#7860A0", "#9E4D2B")
  line_types <- c(1, 1, 2, 3)
  line_widths <- c(1.55, 1.40, 1.40, 1.40)
  ink <- "#405765"
  y_max <- max(forecasts[series]) * 1.06
  y_ticks <- pretty(c(0, y_max), n = 5)
  y_ticks <- y_ticks[y_ticks >= 0 & y_ticks <= y_max]

  previous <- graphics::par(mfrow = c(1, 1), mai = c(0.48, 0.63, 0.43, 0.09),
                            mgp = c(1.8, 0.4, 0), xaxs = "i", yaxs = "i",
                            family = "sans")
  on.exit(graphics::par(previous))
  graphics::plot(x, forecasts$observed, type = "n", axes = FALSE, ann = FALSE,
                 xlim = x_range, ylim = c(0, y_max))
  graphics::abline(h = y_ticks, col = "#D6E1E5", lwd = 0.8)
  for (i in seq_along(series)) {
    graphics::lines(x, forecasts[[series[i]]], col = colors[i],
                    lty = line_types[i], lwd = line_widths[i])
  }

  graphics::axis(1, at = x_ticks, labels = x_labels, tick = FALSE,
                 cex.axis = 0.78, col.axis = ink)
  graphics::axis(2, at = y_ticks, tick = FALSE, las = 1,
                 cex.axis = 0.78, col.axis = ink)
  graphics::mtext(x_title, side = 1, line = 1.36, col = ink, cex = 0.81)
  graphics::mtext(expression("Five-session variance proxy (" * "%"^2 * ")"),
                  side = 2, line = 2.05, col = ink, cex = 0.81)
  graphics::legend(x = x_range[1], y = y_max * 1.105, legend = labels,
                   yjust = 0.5, horiz = TRUE, bty = "n", xpd = NA,
                   col = colors, lty = line_types, lwd = line_widths,
                   seg.len = 2.35, x.intersp = 0.7, cex = 0.8, text.col = "#172B37")
}

plot_dates <- as.numeric(forecasts$last_date)
plot_limits <- as.numeric(c(as.Date("2020-12-31"), as.Date("2022-12-31")))
tick_dates <- seq(as.Date("2021-01-01"), as.Date("2022-12-31"), by = "3 months")
plot_ticks <- as.numeric(tick_dates)
plot_labels <- paste(month.abb[as.integer(format(tick_dates, "%m"))], format(tick_dates, "%y"))

# The two-page study brief uses this exact R-generated image.
grDevices::png(file.path(output_dir, "validation_forecasts.png"),
               width = 7.03, height = 3.48, units = "in", res = 320, bg = "white")
draw_validation_chart(forecasts, plot_dates, plot_limits, plot_ticks, plot_labels,
                      "Final trading session in the five-session block")
invisible(grDevices::dev.off())

grDevices::pdf(file.path(output_dir, "pilot_figures.pdf"), width = 9, height = 6)
graphics::par(mfrow = c(2, 1), mar = c(4, 4.5, 2, 1))
graphics::plot(training_series$session, training_series$log_return_pct, type = "l",
               col = "#286F80", main = "Daily NASDAQ Composite log returns (training only)",
               xlab = "Trading session", ylab = "Log return (%)")
graphics::plot(diagnostics$lag, diagnostics$squared_return_acf, type = "h",
               lwd = 3, col = "#286F80",
               ylim = range(0, diagnostics$return_acf, diagnostics$squared_return_acf),
               main = "Autocorrelation: returns and squared returns",
               xlab = "Lag (sessions)", ylab = "ACF")
graphics::points(diagnostics$lag, diagnostics$return_acf, pch = 16, col = "#BA5A38")
graphics::abline(h = 0, col = "grey60")
graphics::legend("topright", c("Squared returns", "Returns"),
                 col = c("#286F80", "#BA5A38"), pch = c(15, 16), bty = "n")

draw_validation_chart(forecasts, plot_dates, plot_limits, plot_ticks, plot_labels,
                      "Final trading session in the five-session block")
invisible(grDevices::dev.off())

print(metrics, digits = 5, row.names = FALSE)
print(study_summary, digits = 5, row.names = FALSE)
cat("Results written to", normalizePath(output_dir), "\n")
