EXTRAP <- c("Automatic ARIMA" = "arima", "Exponential smoothing (ETS)" = "ets",
  "Random walk with drift" = "drift", "Straight-line trend" = "trend",
  "Constant growth trend" = "growth", "Repeat last value" = "naive")

fc <- function(v, h, method, freq = 1) {
  n <- length(v)
  if (n < 5) stop2("at least five observed values are needed.")
  if (method == "growth" && any(v <= 0)) stop2("constant growth needs positive values only.")
  y <- ts(v, frequency = freq)
  t <- 1:n
  lin <- function(w) {
    m <- stats::lm(w ~ t)
    stats::predict(m, data.frame(t = n + 1:h), interval = "prediction", level = .95)
  }
  r <- suppressWarnings(switch(method,
    arima = forecast::forecast(forecast::auto.arima(y), h = h, level = 95),
    ets = forecast::forecast(forecast::ets(y), h = h, level = 95),
    drift = forecast::rwf(y, h = h, drift = TRUE, level = 95),
    naive = forecast::naive(y, h = h, level = 95), trend = lin(v), growth = exp(lin(log(v))),
    stop2("Unknown method.")))
  if (is.matrix(r)) data.frame(fit = r[, 1], lo = r[, 2], hi = r[, 3]) else data.frame(
    fit = as.numeric(r$mean), lo = as.numeric(r$lower), hi = as.numeric(r$upper))
}

add_periods <- function(x, periods, back) {
  if (!x$dated && !is.null(x$time)) stop2(
    "New periods can only be added to annual, quarterly or monthly data.")
  n <- length(x$idx)
  pos <- if (back) c(rep(NA, periods), 1:n) else c(1:n, rep(NA, periods))
  x$data <- x$data[pos, , drop = FALSE]
  x$flags <- x$flags[pos, , drop = FALSE]
  x$flags[is.na(x$flags)] <- 0L
  rownames(x$data) <- rownames(x$flags) <- NULL
  x$idx <- as.integer(
    if (back) c(min(x$idx) - periods:1, x$idx) else c(x$idx, max(x$idx) + 1:periods))
  if (x$dated) x$data[[x$time]] <- if (x$freq == 1) x$idx else period_label(x$idx, x$freq)
  x
}

#' Extend a series beyond its observed range
#'
#' Fills missing values at the end (or start) of a series and, optionally, adds
#' future (or earlier) periods.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Method to use. The first choice is the default.
#' @param direction Forward or backward.
#' @param periods Number of periods to add. 0 fills only existing gaps at the ends.
#' @param overwrite Replace the variable instead of adding a new one?
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_extrapolate <- function(x, vars, method = "arima", direction = c("forward", "backward"),
  periods = 0, overwrite = FALSE) {
  direction <- match.arg(direction)
  need_num(x, vars)
  periods <- as.integer(periods)
  back <- direction == "backward"
  if (is.na(periods) || periods < 0) stop2("The number of extra periods cannot be negative.")
  if (periods > 0) x <- if (is_panel(x)) per_unit(x, function(z) add_periods(z, periods, back)) else
    add_periods(x, periods, back)
  if (is_panel(x)) {
    bd <- list()
    for (v in vars) {
      x <- per_unit(x, function(z) cm_extrapolate(z, v, method, direction, 0, overwrite), base = v)
      bd <- c(bd, x$bands)
    }
    x$bands <- bd
    return(x)
  }
  bands <- list()
  for (v in vars) {
    z <- x$data[[v]]
    ok <- which(!is.na(z))
    if (!length(ok)) stop2(v, " is empty.")
    s <- ok[1]:ok[length(ok)]
    if (anyNA(z[s])) stop2(v, " has gaps inside the series. Fill them on tab 3 first.")
    tgt <- if (back) seq_len(ok[1] - 1) else seq_len(length(z))[-seq_len(ok[length(ok)])]
    if (!length(tgt)) {
      x <- add_note(x, v, " has nothing missing at the ", if (back) "start" else "end",
        ", so nothing was changed.")
      next
    }
    f <- tryCatch(fc(if (back) rev(z[s]) else z[s], length(tgt), method, x$freq),
      error = function(e) stop2(v, ": ", conditionMessage(e)))
    if (back) f <- f[nrow(f):1,]
    z[tgt] <- f$fit
    fl <- x$flags[[v]]
    fl[tgt] <- 2L
    nm <- if (overwrite) v else new_name(x, paste0(v, "_ext"))
    x <- put_var(x, nm, z, fl)
    l <- labels_of(x)[tgt]
    bands[[nm]] <- data.frame(Period = l, Estimate = f$fit, Lower_95 = f$lo, Upper_95 = f$hi,
      row = tgt, row.names = NULL)
    x <- add_note(x, "Extrapolated ", length(tgt), " value(s) of ", v,
      if (!overwrite) paste0(" into ", nm), " using: ", method_label(method, EXTRAP), " (", l[1],
      if (length(l) > 1) paste0(" to ", l[length(l)]), ").")
    if (length(tgt) > length(s) / 4) x <- add_note(x, "Warning: ", nm, " is extended by ",
      length(tgt), " periods from only ", length(s),
      " observed ones. Treat the later values as very uncertain.")
    if (all(z[s] >= 0) && any(f$fit < 0)) x <- add_note(x, "Warning: some extrapolated values of ",
      nm, " are negative although the series never is. Try the constant growth method.")
  }
  x$bands <- bands
  x
}

#' Which extrapolation method suits this series?
#'
#' Forecasts from several earlier dates and compares with what really happened.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param var Name of the variable.
#' @param h Number of values to predict in each test.
#' @param direction Forward or backward.
#' @return A data frame that ranks the methods by their errors on hidden values.
#' @export
cm_compare_extrapolation <- function(x, var, h = 1, direction = c("forward", "backward")) {
  direction <- match.arg(direction)
  need_num(x, var)
  if (is_panel(x)) return(
    compare_units(x, var, function(z) cm_compare_extrapolation(z, var, h, direction)))
  z <- x$data[[var]]
  ok <- which(!is.na(z))
  z <- z[ok[1]:ok[length(ok)]]
  if (anyNA(z)) stop2(var, " has gaps inside the series. Fill them on tab 3 first.")
  if (direction == "backward") z <- rev(z)
  n <- length(z)
  h <- max(1L, min(as.integer(h), n %/% 4))
  last <- n - h
  cuts <- seq(max(10, 2 * x$freq + 1, last - 7), last)
  cuts <- cuts[cuts >= 10]
  if (n < 12 || !length(cuts) || last < 10) stop2(
    "At least 12 observed values are needed for this comparison.")
  meth <- if (any(z <= 0)) EXTRAP[EXTRAP != "growth"] else EXTRAP
  out <- do.call(rbind,
    lapply(meth, function(m) {
      e <- unlist(lapply(cuts,
        function(k) tryCatch(fc(z[1:k], h, m, x$freq)$fit - z[k + 1:h],
          error = function(e) rep(NA, h))))
      data.frame(Method = method_label(m, EXTRAP),
        Typical_error_RMSE = sqrt(mean(e^2, na.rm = TRUE)),
        Average_error_MAE = mean(abs(e), na.rm = TRUE), id = unname(m))
    }))
  out <- out[order(out$Typical_error_RMSE),]
  rownames(out) <- NULL
  attr(out, "h") <- h
  attr(out, "tests") <- length(cuts)
  out
}
