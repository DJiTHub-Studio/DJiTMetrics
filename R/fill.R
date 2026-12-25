INTERP <- c("Straight line (linear)" = "linear", "Constant growth (log-linear)" = "loglinear",
  "Smooth curve, no overshooting (monotone)" = "monotone", "Smooth curve (cubic spline)" = "spline",
  "Seasonal (quarterly or monthly data)" = "seasonal", "Repeat last value" = "locf")
method_label <- function(m, set) {
  n <- names(set)[match(m, set)]
  ifelse(is.na(n), m, n)
}

# v: vector whose first and last elements are observed
fill_vec <- function(v, method, freq = 1) {
  n <- length(v)
  ok <- which(!is.na(v))
  if (length(ok) == n) return(v)
  if (length(ok) < 2) stop2("At least two observed values are needed.")
  if (method == "loglinear" && any(v[ok] <= 0)) stop2(
    "constant growth needs positive values only. Use a straight line instead.")
  if (method == "seasonal" && freq == 1) stop2(
    "the seasonal method needs quarterly or monthly data.")
  if (method == "seasonal" && length(ok) < 2 * freq + 1) stop2(
    "the seasonal method needs more than two full years of data.")
  if (method %in% c("spline", "monotone") && length(ok) < 4) stop2(
    "smooth curves need at least four observed values.")
  f <- switch(method, linear = approx(ok, v[ok], xout = 1:n)$y,
    loglinear = exp(approx(ok, log(v[ok]), xout = 1:n)$y),
    spline = spline(ok, v[ok], xout = 1:n, method = "natural")$y,
    monotone = splinefun(ok, v[ok], method = "monoH.FC")(1:n), locf = v[ok][findInterval(1:n, ok)],
    seasonal = as.numeric(forecast::na.interp(ts(v, frequency = freq))), stop2("Unknown method."))
  f[ok] <- v[ok]
  f
}

#' Fill gaps inside a series
#'
#' Only gaps between two observed values are filled. Missing values at the
#' start or end are never touched here: see cm_extrapolate().
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Method to use. The first choice is the default.
#' @param max_gap Longest gap to fill.
#' @param overwrite Replace the variable instead of adding a new one?
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' x <- cm_set_time(cm_example("practice"), "Year")
#' cm_interpolate(x, "Capital_stock", "linear")
#' @export
cm_interpolate <- function(x, vars, method = "linear", max_gap = Inf, overwrite = FALSE) {
  need_num(x, vars)
  if (is_panel(x)) {
    for (v in vars) x <- per_unit(x, function(z) cm_interpolate(z, v, method, max_gap, overwrite),
      base = v)
    return(x)
  }
  for (v in vars) {
    z <- x$data[[v]]
    ok <- which(!is.na(z))
    if (length(ok) < 2) stop2(v, " has fewer than two observed values.")
    s <- ok[1]:ok[length(ok)]
    m <- is.na(z[s])
    if (!any(m)) {
      x <- add_note(x, v, " has no gaps inside the series, so nothing was changed.")
      next
    }
    f <- tryCatch(fill_vec(z[s], method, x$freq),
      error = function(e) stop2(v, ": ", conditionMessage(e)))
    r <- rle(m)
    long <- inverse.rle(list(lengths = r$lengths, values = r$values & r$lengths > max_gap))
    use <- m & !long
    z[s][use] <- f[use]
    fl <- x$flags[[v]]
    fl[s][use] <- 1L
    nm <- if (overwrite) v else new_name(x, paste0(v, "_filled"))
    if (any(z[ok] < 0) == FALSE && any(z[s] < 0, na.rm = TRUE))
    x <- add_note(x, "Warning: ", nm, " has negative interpolated values although ", v,
      " is never negative. Try a straight line or the monotone curve.")
    x <- add_note(put_var(x, nm, z, fl), "Interpolated ", sum(use), " value(s) of ", v,
      if (!overwrite) paste0(" into ", nm), " using: ", method_label(method, INTERP), " (",
      paste(utils::head(labels_of(x)[s][use], 8), collapse = ", "), if (sum(use) > 8) " and others",
      ").",
      if (any(long)) paste0(" ", sum(long), " value(s) in gaps longer than ", max_gap,
        " were left missing."))
  }
  x
}

#' Which interpolation method suits this series?
#'
#' Hides observed values, fills them with each method and measures the error.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param var Name of the variable.
#' @return A data frame that ranks the methods by their errors on hidden values.
#' @export
cm_compare_interpolation <- function(x, var) {
  need_num(x, var)
  if (is_panel(x)) return(compare_units(x, var, function(z) cm_compare_interpolation(z, var)))
  z <- x$data[[var]]
  ok <- which(!is.na(z))
  if (length(ok) < 6) stop2("At least six observed values are needed for this comparison.")
  z <- z[ok[1]:ok[length(ok)]]
  n <- length(z)
  g <- max(1L, runs_na(z)$longest)
  starts <- Filter(function(i) !anyNA(z[i:(i + g - 1)]), if (n - g >= 2) 2:(n - g) else integer())
  if (length(starts) < 3) {
    g <- 1L
    starts <- setdiff(which(!is.na(z)), c(1, n))
  }
  meth <- INTERP[if (x$freq == 1) INTERP != "seasonal" else TRUE]
  if (any(z <= 0, na.rm = TRUE)) meth <- meth[meth != "loglinear"]
  out <- do.call(rbind,
    lapply(meth, function(m) {
      e <- unlist(lapply(starts, function(i) {
        h <- i:(i + g - 1)
        y <- z
        y[h] <- NA
        tryCatch(fill_vec(y, m, x$freq)[h] - z[h], error = function(e) rep(NA, g))
      }))
      data.frame(Method = method_label(m, INTERP),
        Typical_error_RMSE = sqrt(mean(e^2, na.rm = TRUE)),
        Average_error_MAE = mean(abs(e), na.rm = TRUE), id = unname(m))
    }))
  out <- out[order(out$Typical_error_RMSE),]
  rownames(out) <- NULL
  attr(out, "gap") <- g
  attr(out, "tests") <- length(starts)
  out
}

# Smoothest high-frequency path whose sum, average or last value matches the
# low-frequency data exactly (Denton-Cholette, constant indicator).
denton <- function(y, k, how) {
  if (length(y) < 2) stop2("at least two observed values are needed.")
  n <- length(y) * k
  C <- kronecker(diag(length(y)),
    matrix(switch(how, sum = rep(1, k), average = rep(1 / k, k), last = c(rep(0, k - 1), 1)), 1))
  D <- diff(diag(n))
  m <- length(y)
  A <- rbind(cbind(2 * crossprod(D), t(C)), cbind(C, matrix(0, m, m)))
  solve(A, c(rep(0, n), y))[1:n]
}

#' Convert annual data to quarterly or monthly (or quarterly to monthly)
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param to New frequency.
#' @param flows Variables that are totals over the period, such as GDP.
#' @param last Variables measured at the end of the period.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_to_higher_frequency <- function(x, to, flows = character(), last = character()) {
  if (!x$dated) stop2("Set the time column on tab 1 first.")
  if (to <= x$freq || to %% x$freq) stop2("Choose a higher frequency than the one you have.")
  if (is_panel(x)) return(per_unit(x, function(z) cm_to_higher_frequency(z, to, flows, last)))
  k <- to %/% x$freq
  vars <- num_vars(x)
  if (!length(vars)) stop2("There are no number columns to convert.")
  idx <- as.integer(rep(x$idx * k, each = k) + rep(0:(k - 1), length(x$idx)))
  tn <- x$time
  df <- setNames(data.frame(period_label(idx, to)), tn)
  fl <- setNames(data.frame(rep(0L, length(idx))), tn)
  notes <- character()
  for (v in vars) {
    z <- x$data[[v]]
    ok <- which(!is.na(z))
    if (!length(ok)) {
      df[[v]] <- NA_real_
      fl[[v]] <- 0L
      next
    }
    s <- ok[1]:ok[length(ok)]
    if (anyNA(z[s])) stop2(v, " still has gaps. Fill them on this tab first, then convert.")
    how <- if (v %in% flows) "sum" else if (v %in% last) "last" else "average"
    w <- as.vector(outer(1:k, (s - 1) * k, "+"))
    q <- rep(NA_real_, length(idx))
    q[w] <- tryCatch(denton(z[s], k, how), error = function(e) stop2(v, ": ", conditionMessage(e)))
    df[[v]] <- q
    fl[[v]] <- ifelse(is.na(q), 0L, 4L)
    notes <- c(notes,
      paste0(v, " (",
        c(sum = "adds up to", average = "averages to", last = "ends each period at")[[how]],
        " the original)"))
    if (all(z[s] > 0) && any(q[w] <= 0)) x <- add_note(x, "Warning: converted ", v,
      " has zero or negative values although the original does not.")
  }
  tr <- grep("^(ln|d|g)_|_lag1$|_sq$", vars, value = TRUE)
  if (length(tr)) x <- add_note(x, "Warning: ", paste(tr, collapse = ", "),
    " were created before the conversion. It is safer to convert the original series and create logs, differences and lags afterwards.")
  x$data <- df
  x$flags <- fl
  x$idx <- idx
  x <- add_note(x, "Converted from ", FREQ_NAMES[[as.character(x$freq)]], " to ",
    FREQ_NAMES[[as.character(to)]], " with the Denton-Cholette method: ",
    paste(notes, collapse = "; "), ".")
  x$freq <- as.integer(to)
  add_note(x,
    "Warning: converting to a higher frequency adds rows but no new information. It makes series smoother and can make results look more significant than they are. Report it, and check your results against the original frequency.")
}

EVERY <- c("Weekly" = "week", "Monthly" = "month", "Quarterly" = "quarter", "Annual" = "year")
# frequencies that are lower than the one of the data
lower_choices <- function(x) {
  if (is.null(x) || is.null(x$time)) return(character())
  d <- day_labels(x)
  if (!is.null(d)) {
    gap <- if (length(d) > 1) stats::median(diff(as.numeric(d))) else 1
    return(if (gap < 5) EVERY else if (gap < 20) EVERY[-1] else character())
  }
  if (!x$dated) return(character())
  switch(as.character(x$freq), "12" = EVERY[3:4], "4" = EVERY[4], character())
}
#' Convert data to a lower frequency, such as daily prices to monthly
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param to New frequency: "week", "month", "quarter" or "year".
#' @param averages Names of variables to average, such as interest rates.
#' @param sums Names of variables that add up, such as trading volume. All other variables take the
#'   last value of each period, as is usual for prices.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_to_lower_frequency(dk, "year", averages = "IBO")
#' @export
cm_to_lower_frequency <- function(x, to, averages = character(), sums = character()) {
  if (!to %in% lower_choices(x)) stop2(
    "This conversion is not possible. The data need dates, and the new frequency must be lower than the one you have.")
  vars <- num_vars(x)
  if (length(b <- setdiff(c(averages, sums), vars))) stop2("Not found in the data: ",
    paste(b, collapse = ", "), ".")
  if (length(b <- intersect(averages, sums))) stop2(paste(b, collapse = ", "),
    " cannot be averaged and added up at the same time.")
  if (is_panel(x)) return(per_unit(x, function(z) cm_to_lower_frequency(z, to,
    intersect(averages, names(z$data)), intersect(sums, names(z$data)))))
  d <- day_labels(x)
  tn <- x$time
  fr <- c(week = 1L, month = 12L, quarter = 4L, year = 1L)[[to]]
  if (is.null(d)) {
    id <- x$idx %/% (x$freq %/% fr)
    full <- x$freq %/% fr
  } else {
    lt <- as.POSIXlt(d)
    y <- lt$year + 1900
    id <- switch(to, week = (as.numeric(d) + 3) %/% 7, month = y * 12 + lt$mon,
      quarter = y * 4 + lt$mon %/% 3, year = y)
    full <- NA
  }
  ids <- if (to == "week") unique(id) else seq(min(id), max(id))
  if (length(ids) < 2) stop2("The data are too short for this frequency.")
  grp <- factor(id, ids)
  n <- tabulate(grp, length(ids))
  df <- list()
  fl <- list()
  for (v in vars) {
    how <- if (v %in% averages) "average" else if (v %in% sums) "sum" else "last"
    z <- split(x$data[[v]], grp)
    df[[v]] <- unname(vapply(z, function(q) {
      if (how != "last" && !is.na(full) && (length(q) < full || anyNA(q))) return(NA_real_)
      q <- q[!is.na(q)]
      if (!length(q)) NA_real_ else switch(how, average = mean(q), sum = sum(q), last = q[length(q)])
    }, 1))
    fl[[v]] <- unname(vapply(split(x$flags[[v]], grp), function(q) if (length(q)) max(q) else 0L, 1L))
    fl[[v]][is.na(df[[v]])] <- 0L
  }
  lab <- if (to == "week") format(d[cumsum(n)]) else period_label(as.integer(ids), fr)
  if (to == "year") lab <- as.integer(ids)
  first <- setNames(data.frame(lab), tn)
  x$data <- cbind(first, as.data.frame(df, check.names = FALSE))
  x$flags <- cbind(setNames(data.frame(rep(0L, length(ids))), tn), as.data.frame(fl, check.names = FALSE))
  x$bands <- NULL
  x$dated <- to != "week"
  x$freq <- fr
  x$idx <- if (to == "week") seq_along(ids) else as.integer(ids)
  tr <- grep("^(ln|d|dln|d2|g|r|yoy|vol)_|_lag1$|_sq$", vars, value = TRUE)
  if (length(tr)) x <- add_note(x, "Warning: ", paste(tr, collapse = ", "),
    " were created before the conversion. Convert the original series, and create returns, logs and differences afterwards.")
  part <- function(v, w) if (length(v)) paste0(w, ": ", paste(v, collapse = ", "))
  x <- add_note(x, "Converted to ", tolower(names(EVERY)[EVERY == to]), " data. ",
    paste(c(part(setdiff(vars, c(averages, sums)), "Last value of each period"),
      part(averages, "average"), part(sums, "sum")), collapse = "; "), ".")
  if (!is.null(d)) add_note(x, "The first and last periods may be incomplete, because the data can start or end inside them.") else x
}

# Panel version of the method comparisons: errors are divided by each unit's
# standard deviation before averaging, so large countries do not dominate.
compare_units <- function(x, var, f) {
  R <- lapply(units_of(x), function(u) {
    z <- one_unit(x, u)
    r <- tryCatch(f(z), error = function(e) NULL)
    s <- sd(z$data[[var]], na.rm = TRUE)
    if (is.null(r) || is.na(s) || s == 0) return(NULL)
    r$Typical_error_RMSE <- r$Typical_error_RMSE / s
    r$Average_error_MAE <- r$Average_error_MAE / s
    r
  })
  R <- Filter(Negate(is.null), R)
  if (!length(R)) stop2("No unit has enough observed values for this comparison.")
  ids <- Reduce(intersect, lapply(R, `[[`, "id"))
  out <- do.call(rbind,
    lapply(ids, function(i) {
      q <- do.call(rbind, lapply(R, function(r) r[r$id == i,]))
      data.frame(Method = q$Method[1], Typical_error_RMSE = mean(q$Typical_error_RMSE),
        Average_error_MAE = mean(q$Average_error_MAE), id = i)
    }))
  out <- out[order(out$Typical_error_RMSE),]
  rownames(out) <- NULL
  for (a in c("gap", "h")) attr(out, a) <- attr(R[[1]], a)
  attr(out, "tests") <- sum(vapply(R, function(r) attr(r, "tests"), 1L))
  attr(out, "units") <- length(R)
  out
}
