# ==============================================================================
# Internet traffic time series analysis (bits, 5-minute intervals)
# ==============================================================================
# Data: UK academic network backbone, 19 Nov 2004 -> 27 Jan 2005
#       (Time Series Data Library, R. Hyndman; Cortez et al.)
#
# This script:
#   1. Loads the data and cleans the dates
#   2. Checks data quality (corrupted rows, missing values, duplicates, gaps)
#   3. Rebuilds a regular 5-minute time grid and fills the gaps
#   4. Plots the series (base R + interactive dygraphs)
#   5. Explores the seasonal patterns (hour of day, day of week)
#   6. Decomposes the series (STL on the log scale, MSTL for daily + weekly)
#   7. Studies autocorrelation (ACF / PACF) and stationarity
#   8. Forecasts the last day: seasonal naive baseline vs SARIMA, STL + ETS
#      and ARIMA + Fourier terms
#   9. Evaluates the models with MAE, RMSE, MAPE and bias
# ==============================================================================

# ---- 1. Libraries -------------------------------------------------------------
library(readr)
library(lubridate)
library(dygraphs)
library(xts)
library(dplyr)     # note: masks xts::first/last and stats::filter/lag (no impact here)
library(forecast)  # stl, mstl, msts, fourier, auto.arima, snaive, accuracy, na.interp
library(ggplot2)   # needed for ggtitle(), xlab(), ylab() with autoplot()

# ---- 2. Load the data ---------------------------------------------------------
data_path <- "internet-traffic-data-in-bits-fr.csv"

data <- read_csv(
  data_path,
  skip = 1,
  col_names = c("Date", "Traffic"),
  col_types = cols(
    Date    = col_character(),
    Traffic = col_double()
  )
)

head(data)
tail(data)
summary(data)

# ---- 3. Clean the dates -------------------------------------------------------
# Keep the raw strings to diagnose parsing failures instead of silent NAs.
raw_date  <- data$Date
data$Date <- ymd_hms(raw_date, tz = "GMT", quiet = TRUE)

n_parse_failed <- sum(is.na(data$Date))
if (n_parse_failed > 0) {
  warning(n_parse_failed, " date(s) could not be parsed and will be removed.")
  cat("Examples of unparsed strings:\n")
  print(head(unique(raw_date[is.na(data$Date)]), 10))
  cat("Traffic values on these rows (summary):\n")
  print(summary(data$Traffic[is.na(data$Date)]))   # shows they are abnormal too

  data <- data[!is.na(data$Date), ]
}

# Sort by date so the series is in time order
data <- data[order(data$Date), ]

# ---- 4. Data quality checks ---------------------------------------------------
cat("\n=== Data quality ===\n")

# a) Missing values
n_missing <- sum(is.na(data$Traffic))
cat("Missing values (Traffic):", n_missing, "\n")
cat("Unparsed dates (removed):", n_parse_failed, "\n")

# b) Duplicated timestamps
n_dup_dates <- sum(duplicated(data$Date))
cat("Duplicated timestamps:", n_dup_dates, "\n")
if (n_dup_dates > 0) {
  data <- data[!duplicated(data$Date), ]   # keep the first occurrence
}

# c) Irregular time intervals
diffs <- diff(data$Date)
units(diffs) <- "mins"
diff_table <- table(round(as.numeric(diffs), 2))
cat("Intervals between observations, in minutes (most frequent):\n")
print(head(sort(diff_table, decreasing = TRUE), 5))

most_common_interval <- as.numeric(names(sort(diff_table, decreasing = TRUE))[1])
n_irregular <- sum(round(as.numeric(diffs), 2) != most_common_interval, na.rm = TRUE)
cat("Irregular intervals:", n_irregular, "out of", length(diffs), "\n")

# d) Descriptive statistics (after cleaning)
cat("\n=== Descriptive statistics ===\n")
print(summary(data$Traffic))
cat("Standard deviation:", sd(data$Traffic, na.rm = TRUE), "\n")

# ---- 5. Rebuild a regular 5-minute grid ---------------------------------------
# ts() assumes equally spaced points. Removing the corrupted rows created gaps,
# which would slowly shift the daily cycle. We rebuild the full 5-minute grid
# and fill the missing points by (seasonal) interpolation.
full_grid <- data.frame(Date = seq(min(data$Date), max(data$Date), by = "5 min"))
data_full <- left_join(full_grid, data, by = "Date")

n_filled <- sum(is.na(data_full$Traffic))
cat("\nPoints added to fill the gaps:", n_filled,
    sprintf("(%.2f%% of the series)\n", 100 * n_filled / nrow(data_full)))

# Two seasonal periods: daily (288 points) and weekly (288 * 7 = 2016 points).
# ts.frequency = 288 keeps the daily cycle as the main frequency (used by snaive).
day_period  <- 24 * 12
week_period <- day_period * 7

Traffic.msts <- msts(data_full$Traffic,
                     seasonal.periods = c(day_period, week_period),
                     ts.frequency     = day_period)
data_full$Traffic <- as.numeric(na.interp(Traffic.msts))   # fill the gaps

# Rebuild the msts object from the filled values (keeps both seasonal periods)
Traffic.msts <- msts(data_full$Traffic,
                     seasonal.periods = c(day_period, week_period),
                     ts.frequency     = day_period)

# Simple ts version (daily frequency) for STL, ACF and the train/test split
Traffic.ts <- ts(data_full$Traffic, frequency = day_period)

# ---- 6. Static plot (base R) ----------------------------------------------------
plot(
  data_full$Date, data_full$Traffic,
  type = "l",
  xaxt = "n",
  xlab = "",
  ylab = "Internet traffic (bits)",
  col  = "royalblue3",
  main = "Internet traffic over time"
)
axis.POSIXct(
  1,
  at     = seq(data_full$Date[1], tail(data_full$Date, 1), by = "weeks"),
  format = "%d/%m/%y",
  las    = 2
)

# ---- 7. Interactive plot (dygraphs) ---------------------------------------------
Traffic.xts <- xts(data_full$Traffic, order.by = data_full$Date)

print(
  dygraph(Traffic.xts, main = "Internet traffic (interactive)") |>
    dyRangeSelector() |>
    dyAxis("y", label = "Traffic (bits)")
)

# ---- 8. Seasonal patterns ----------------------------------------------------------
# a) Average traffic by hour of the day (daily seasonality)
by_hour <- data_full |>
  mutate(hour = hour(Date)) |>
  group_by(hour) |>
  summarise(mean_traffic = mean(Traffic))
print(by_hour, n = 24)

print(
  ggplot(by_hour, aes(hour, mean_traffic)) +
    geom_line(colour = "royalblue3") +
    geom_point(colour = "royalblue3") +
    ggtitle("Average traffic by hour of the day") +
    xlab("Hour") + ylab("Traffic (bits)")
)

# b) Average traffic by day of the week (weekly seasonality)
by_day <- data_full |>
  mutate(day = wday(Date, label = TRUE, week_start = 1)) |>
  group_by(day) |>
  summarise(mean_traffic = mean(Traffic))
print(by_day)

# c) Weekly average (shows the Christmas / New Year holiday drop)
by_week <- data_full |>
  mutate(week = floor_date(Date, "week", week_start = 1)) |>
  group_by(week) |>
  summarise(mean_traffic = mean(Traffic),
            min_traffic  = min(Traffic),
            max_traffic  = max(Traffic))
print(by_week)

# ---- 9. Decomposition ---------------------------------------------------------------
# The daily swings shrink when the level drops (e.g. during the holidays):
# the seasonality is multiplicative. STL is additive, so we work on the log scale.

# a) STL on the log scale, daily period
Traffic.stl <- stl(log(Traffic.ts), s.window = "periodic", robust = TRUE)
plot(Traffic.stl, main = "STL decomposition (log scale, daily period)")

# b) Classical decomposition, for comparison
Traffic.decomp <- decompose(Traffic.ts, type = "multiplicative")
plot(Traffic.decomp)

# c) MSTL: daily + weekly seasonality together (log scale)
Traffic.mstl <- mstl(log(Traffic.msts))
print(autoplot(Traffic.mstl) +
        ggtitle("MSTL decomposition (log scale): daily + weekly seasonality"))

# ---- 10. Autocorrelation and stationarity ------------------------------------------
# a) On the raw series: slow decay = non-stationary, spikes every 288 lags = daily cycle
par(mfrow = c(1, 2))
acf(Traffic.ts,  lag.max = 2 * day_period, main = "ACF - raw series")
pacf(Traffic.ts, lag.max = 2 * day_period, main = "PACF - raw series")
par(mfrow = c(1, 1))

# b) After log + seasonal differencing (lag 288) + first differencing:
#    the series should look much closer to stationary
Traffic.diff <- diff(diff(log(Traffic.ts), lag = day_period))
par(mfrow = c(1, 2))
acf(Traffic.diff,  lag.max = 2 * day_period, main = "ACF - differenced series")
pacf(Traffic.diff, lag.max = 2 * day_period, main = "PACF - differenced series")
par(mfrow = c(1, 1))

# ---- 11. Forecasting -------------------------------------------------------------------
# Time-based split (never random for a time series): the last day is the test set.
h <- day_period          # forecast horizon = 1 day
n <- length(Traffic.ts)

train.ts <- window(Traffic.ts, end   = time(Traffic.ts)[n - h])
test.ts  <- window(Traffic.ts, start = time(Traffic.ts)[n - h + 1])

# a) Baseline: seasonal naive ("same value as the same time yesterday")
fc_baseline <- snaive(train.ts, h = h)

# b) SARIMA with seasonal differencing at lag 288 (one day)
#    A full SARIMA with seasonal AR/MA terms at lag 288 is far too slow.
#    Seasonal differencing (D = 1) is cheap: the model works on the change
#    versus the same time yesterday, and the non-seasonal ARMA part models
#    how that change evolves. lambda = 0 applies a log transform
#    (multiplicative seasonality); forecasts come back on the original scale.
fit_sarima <- auto.arima(train.ts,
                         d = 0, D = 1,            # no regular differencing, 1 seasonal
                         max.P = 0, max.Q = 0,    # no seasonal AR/MA terms (too slow at lag 288)
                         lambda = 0,
                         stepwise = TRUE)
print(fit_sarima)                                  # e.g. ARIMA(1,0,0)(0,1,0)[288]
fc_sarima <- forecast(fit_sarima, h = h)

# If auto.arima is slow on your machine, use the fixed model instead:
# fit_sarima <- Arima(train.ts, order = c(1, 0, 0), seasonal = c(0, 1, 0), lambda = 0)
# fc_sarima  <- forecast(fit_sarima, h = h)

# Residual check: should look like white noise
checkresiduals(fit_sarima)

# c) STL + exponential smoothing (log scale)
#    STL removes the daily cycle, exponential smoothing forecasts the rest,
#    and the cycle is added back.
fc_stl <- stlf(train.ts, h = h, lambda = 0, s.window = 7,
               robust = TRUE, method = "ets", etsmodel = "ANN")

# d) ARIMA + Fourier terms (kept for comparison: it performed poorly)
#    The Fourier terms learn ONE fixed daily/weekly shape for the whole
#    10 weeks, including the Christmas weeks, so the shape is too flat for a
#    normal day and the forecast is biased upward.
K <- c(10, 5)
X <- fourier(Traffic.msts, K = K)
X_train <- X[1:(n - h), ]
X_test  <- X[(n - h + 1):n, ]

fit_fourier <- auto.arima(train.ts, xreg = X_train, seasonal = FALSE, lambda = 0)
print(fit_fourier)
fc_fourier <- forecast(fit_fourier, xreg = X_test, h = h)

# e) Plot the forecasts against the actual values (last 3 days + test day)
print(
  autoplot(window(train.ts, start = time(train.ts)[n - h - 3 * day_period])) +
    autolayer(fc_baseline$mean, series = "Seasonal naive") +
    autolayer(fc_sarima$mean,   series = "SARIMA") +
    autolayer(fc_stl$mean,      series = "STL + ETS") +
    autolayer(test.ts,          series = "Actual values") +
    ggtitle("Last day: forecasts vs actual values") +
    xlab("Time (days)") + ylab("Traffic (bits)")
)

# ---- 12. Evaluation (test set) -----------------------------------------------------------
eval_model <- function(fc) {
  acc  <- accuracy(fc, test.ts)["Test set", c("MAE", "RMSE", "MAPE")]
  bias <- mean(fc$mean - test.ts)          # > 0 = over-forecast, < 0 = under-forecast
  c(acc, Bias = bias)
}

results <- rbind(
  "Seasonal naive"  = eval_model(fc_baseline),
  "SARIMA"          = eval_model(fc_sarima),
  "STL + ETS"       = eval_model(fc_stl),
  "ARIMA + Fourier" = eval_model(fc_fourier)
)

cat("\n=== Model evaluation (test set = last day) ===\n")
print(round(results, 2))

# -> A model is only worth using if it beats the seasonal naive baseline.