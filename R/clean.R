runs_na <- function(v) {
  # leading, trailing and inner missing counts, plus the longest inner gap
  m <- is.na(v)
  n <- length(v)
  if (all(m)) return(list(lead = n, trail = 0L, inner = 0L, longest = 0L))
  ok <- which(!m)
  lead <- ok[1] - 1L
  trail <- n - ok[length(ok)]
  r <- rle(m[ok[1]:ok[length(ok)]])
  list(lead = lead, trail = trail, inner = sum(r$lengths[r$values]),
    longest = max(0L, r$lengths[r$values]))
}

#' Check the data for problems
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @return A data frame with one row per variable: type, number of values and gaps.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_check(dk)
#' @export
cm_check <- function(x) {
  vars <- setdiff(names(x$data), c(x$time, x$pid))
  do.call(rbind,
    lapply(vars, function(v) {
      z <- x$data[[v]]
      if (!is.numeric(z)) {
        p <- parse_number(z)
        return(data.frame(Variable = v, Type = "Text", Observed = sum(!is.na(p$value)),
          Missing = NA_integer_, Gaps_inside = NA_integer_, Longest_gap = NA_integer_,
          Missing_at_start = NA_integer_, Missing_at_end = NA_integer_, Outliers = NA_integer_,
          Estimated = 0L,
          What_to_do = if (sum(p$failed) == 0) "Convert to numbers" else paste0(
            "Convert to numbers (", sum(p$failed), " cell(s) are not numbers, e.g. \"",
            z[which(p$failed)[1]], "\")")))
      }
      if (is_panel(x)) {
        R <- apply(as_wide(x, v), 2, runs_na)
        R <- R[vapply(R, function(q) q$lead < n_periods(x), TRUE)]
        f <- function(k, g) if (length(R)) g(vapply(R, function(q) as.numeric(q[[k]]), 1)) else 0
        r <- list(lead = f("lead", sum), trail = f("trail", sum), inner = f("inner", sum),
          longest = f("longest", max))
      } else r <- runs_na(z)
      o <- if (sum(!is.na(z)) >= 8) nrow(cm_outliers(x, v)) else 0L
      todo <- c(if (r$inner) "Fill gaps (tab 3)",
        if (r$lead + r$trail) if (!r$trail && grepl("^(d|dln|g|r|yoy|d2|vol)_|_lag1$", v)) "Ready" else
          "Extend (tab 4) or shorten the sample",
        if (o) "Look at possible outliers",
        if (length(unique(stats::na.omit(z))) < 2) "No variation: not usable in a model")
      data.frame(Variable = v, Type = "Number", Observed = sum(!is.na(z)), Missing = sum(is.na(z)),
        Gaps_inside = r$inner, Longest_gap = r$longest, Missing_at_start = r$lead,
        Missing_at_end = r$trail, Outliers = o, Estimated = sum(x$flags[[v]] > 0),
        What_to_do = if (length(todo)) paste(todo, collapse = "; ") else "Ready")
    }))
}

#' Convert text columns to numbers
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param decimal Decimal mark used in the text.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_to_numeric <- function(x, vars, decimal = ".") {
  for (v in vars) {
    if (is.numeric(x$data[[v]])) next
    p <- parse_number(x$data[[v]], decimal)
    if (all(is.na(p$value))) stop2(v, " contains no numbers, so it was left as text.")
    bad <- unique(x$data[[v]][p$failed])
    x$data[[v]] <- p$value
    x <- add_note(x, "Converted ", v, " from text to numbers.",
      if (length(bad)) paste0(" Set to missing because they are not numbers: ",
        paste0("\"", utils::head(bad, 5), "\"", collapse = ", "), "."))
  }
  x
}

#' Treat a code such as -999 as missing
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param value Code that stands for a missing value.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_set_missing <- function(x, vars, value) {
  need_num(x, vars)
  if (length(value) != 1 || is.na(value)) stop2("Type the number that means 'missing'.")
  for (v in vars) {
    hit <- which(x$data[[v]] == value)
    x$data[[v]][hit] <- NA
    x$flags[[v]][hit] <- 0L
    x <- add_note(x, "Set ", length(hit), " cell(s) equal to ", value, " in ", v, " to missing.")
  }
  x
}

#' Remove rows that are exact copies of another row
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_drop_duplicates <- function(x) {
  d <- duplicated(x$data)
  if (!any(d)) return(add_note(x, "No duplicate rows were found."))
  add_note(subset_rows(x, !d), "Removed ", sum(d), " duplicate row(s).")
}

#' Keep some variables and drop the rest
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to keep.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_select <- function(x, vars) {
  keep <- unique(c(x$pid, x$time, vars))
  keep <- names(x$data)[names(x$data) %in% keep]
  gone <- setdiff(names(x$data), keep)
  x$data <- x$data[, keep, drop = FALSE]
  x$flags <- x$flags[, keep, drop = FALSE]
  add_note(x, "Dropped: ", paste(gone, collapse = ", "), ".")
}

#' Rename a variable
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param from Old name.
#' @param to New name.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_rename <- function(x, from, to) {
  to2 <- clean_names(to)
  if (to2 %in% names(x$data)) stop2("There is already a variable called ", to2, ".")
  names(x$data)[names(x$data) == from] <- to2
  names(x$flags)[names(x$flags) == from] <- to2
  for (k in c("var", "val")) if (from %in% names(x$labels[[k]])) names(x$labels[[k]])[
    names(x$labels[[k]]) == from] <- to2
  if (identical(x$time, from)) x$time <- to2
  if (identical(x$pid, from)) x$pid <- to2
  add_note(x, "Renamed ", from, " to ", to2, ".")
}

#' Find possible outliers, allowing for trend and seasonality
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param var Name of the variable.
#' @return A data frame with the possible outliers.
#' @export
cm_outliers <- function(x, var) {
  need_num(x, var)
  z <- x$data[[var]]
  empty <- data.frame(Period = character(), Value = numeric(), Suggested = numeric(),
    row = integer())
  if (is_panel(x)) {
    n <- n_periods(x)
    us <- units_of(x)
    return(do.call(rbind,
      c(list(empty),
        lapply(seq_along(us), function(i) {
          o <- cm_outliers(one_unit(x, us[i]), var)
          if (nrow(o)) {
            o$Period <- paste(us[i], o$Period)
            o$row <- o$row + (i - 1L) * n
          }
          o
        }))))
  }
  ok <- which(!is.na(z))
  if (length(ok) < 8 || stats::var(z[ok]) == 0) return(empty)
  s <- ok[1]:ok[length(ok)]
  o <- suppressWarnings(tryCatch(forecast::tsoutliers(stats::ts(z[s], frequency = x$freq)),
    error = function(e) list(index = integer())))
  if (!length(o$index)) return(empty)
  keep <- !is.na(z[s][o$index])
  i <- s[o$index[keep]]
  data.frame(Period = labels_of(x)[i], Value = z[i], Suggested = as.numeric(o$replacements)[keep],
    row = i)
}

#' Treat outliers in chosen periods
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param var Name of the variable.
#' @param periods Periods with the outliers.
#' @param how "missing" blanks the value, "replace" uses a value in line with neighbouring periods.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_treat_outliers <- function(x, var, periods, how = c("missing", "replace")) {
  how <- match.arg(how)
  o <- cm_outliers(x, var)
  o <- o[o$Period %in% as.character(periods),]
  if (!nrow(o)) stop2("Choose at least one period to treat.")
  if (how == "missing") {
    x$data[[var]][o$row] <- NA
    x$flags[[var]][o$row] <- 0L
  } else {
    x$data[[var]][o$row] <- o$Suggested
    x$flags[[var]][o$row] <- 3L
  }
  add_note(x, var, ": ",
    if (how == "missing") "set outliers to missing in " else
      "replaced outliers with values in line with neighbouring periods in ",
    paste(o$Period, collapse = ", "), " (original values: ",
    paste(signif(o$Value, 6), collapse = ", "), ").")
}

# Transformations of one series: name prefix or suffix, label, and calculation.
# k is the number of periods in a year.
TRANSFORMS <- list(
  log = list("ln_", "Natural log", "natural log", function(z, k) log(z)),
  diff = list("d_", "First difference", "first difference", function(z, k) z - lagged(z)),
  dlog = list("dln_", "First difference of the log", "first difference of the natural log",
    function(z, k) log(z) - lagged(log(z))),
  growth = list("g_", "Log return or growth rate (%)", "log return or growth rate, 100 x change in logs",
    function(z, k) 100 * (log(z) - lagged(log(z)))),
  simple = list("r_", "Simple return or % change", "simple return, percentage change",
    function(z, k) 100 * (z / lagged(z) - 1)),
  yoy = list("yoy_", "Change on the same period a year earlier (%)",
    "percentage change on the same period a year earlier",
    function(z, k) 100 * (z / lagged(z, k) - 1)),
  diff2 = list("d2_", "Second difference", "second difference",
    function(z, k) z - 2 * lagged(z) + lagged(z, 2)),
  absret = list("vol_", "Size of the return (simple volatility)",
    "absolute log return in percent, a simple measure of volatility",
    function(z, k) abs(100 * (log(z) - lagged(log(z))))),
  lag = list("_lag1", "One-period lag", "one-period lag", function(z, k) lagged(z)),
  square = list("_sq", "Square", "square", function(z, k) z^2),
  standardise = list("z_", "Standardised (mean 0, SD 1)", "standardised, mean 0 and standard deviation 1",
    function(z, k) (z - mean(z, na.rm = TRUE)) / sd(z, na.rm = TRUE)),
  demean = list("dm_", "Difference from the mean", "difference from the mean",
    function(z, k) z - mean(z, na.rm = TRUE)))
lagged <- function(a, k = 1, fill = NA) c(rep(fill, min(k, length(a))), a[seq_len(max(0, length(a) - k))])
transform_values <- function(z, how, x, v) {
  if (how %in% c("log", "dlog", "growth", "absret") && any(z <= 0, na.rm = TRUE)) stop2(v,
    " has zero or negative values, so its logarithm does not exist.",
    if (how != "log") " Use the simple return or the first difference.")
  if (how %in% c("simple", "yoy") && any(z <= 0, na.rm = TRUE)) stop2(v,
    " has zero or negative values, so a percentage change has no clear meaning. Use the first difference.")
  if (how == "yoy" && (!x$dated || x$freq == 1)) stop2(
    "The change on a year earlier needs quarterly or monthly data.",
    if (!is.null(day_labels(x))) " Convert the data to monthly on tab 3 first.")
  TRANSFORMS[[how]][[4]](z, x$freq)
}
transform_choices <- function(asym = TRUE) c(
  stats::setNames(names(TRANSFORMS), vapply(TRANSFORMS, `[[`, "", 2)),
  if (asym) c("Rising and falling parts (asymmetry)" = "asym"))

#' Create transformed variables, such as logs, differences and returns
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param how One or more transformations: "log", "diff" (first difference), "dlog" (first
#'   difference of the log), "growth" (log return in percent), "simple" (simple return in percent),
#'   "yoy" (change on a year earlier), "diff2", "absret" (absolute log return), "lag", "square",
#'   "standardise", "demean" or "asym" (rising and falling parts).
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' st <- cm_set_time(cm_example("denmark"), "Quarter")
#' st <- cm_transform(st, "LRM", c("diff", "lag"))
#' head(as.data.frame(st))
#' @export
cm_transform <- function(x, vars, how = "log") {
  bad <- setdiff(how, c(names(TRANSFORMS), "asym"))
  if (!length(how)) stop2("Choose at least one transformation.")
  if (length(bad)) stop2("Unknown transformation: ", paste(bad, collapse = ", "), ".")
  need_num(x, vars)
  if (is_panel(x)) return(per_unit(x, function(z) cm_transform(z, vars, how)))
  for (h in how) for (v in vars) {
    z <- x$data[[v]]
    f <- x$flags[[v]]
    if (h == "asym") {
      dz <- c(0, diff(z))
      dz[is.na(dz) & !is.na(z)] <- 0
      for (s in c("pos", "neg")) {
        q <- cumsum(ifelse(is.na(dz), 0, if (s == "pos") pmax(dz, 0) else pmin(dz, 0)))
        q[is.na(z)] <- NA
        x <- put_var(x, paste0(v, "_", s), q, ifelse(is.na(q), 0L, f))
      }
      x <- add_note(x, "Created ", v, "_pos and ", v, "_neg (accumulated rises and falls of ", v,
        ").")
      next
    }
    r <- transform_values(z, h, x, v)
    # a value is marked as estimated when any value used in it was estimated
    k <- if (h == "yoy") x$freq else 1
    g <- if (h == "lag") lagged(f, 1, 0L) else if (h == "diff2") pmax(f, lagged(f, 1, 0L),
      lagged(f, 2, 0L)) else if (h %in% c("diff", "dlog", "growth", "simple", "yoy", "absret")) pmax(f,
        lagged(f, k, 0L)) else f
    g[is.na(r)] <- 0L
    p <- TRANSFORMS[[h]][[1]]
    nm <- if (startsWith(p, "_")) paste0(v, p) else paste0(p, v)
    x <- add_note(put_var(x, nm, r, g), "Created ", nm, " (", TRANSFORMS[[h]][[3]], " of ", v, ").")
  }
  x
}

#' Keep a range of periods
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param from First period to keep.
#' @param to Last period to keep.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_sample <- function(x, from, to) {
  l <- period_labels(x)
  a <- match(as.character(from), l)
  b <- match(as.character(to), l)
  if (is.na(a) || is.na(b) || a >= b) stop2("The start period must come before the end period.")
  keep <- x$idx %in% unique(x$idx)[a:b]
  add_note(subset_rows(x, keep), "Kept ", from, " to ", to, " only.")
}

#' Create a variable from two others, or an interaction with a dummy
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param a First variable.
#' @param b Second variable.
#' @param how How to combine them.
#' @param name Name of the new variable or data set.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_combine <- function(x, a, b, how = c("times", "divide", "plus", "minus"), name = "") {
  how <- match.arg(how)
  need_num(x, c(a, b))
  p <- x$data[[a]]
  q <- x$data[[b]]
  z <- switch(how, times = p * q, divide = ifelse(q == 0, NA, p / q), plus = p + q, minus = p - q)
  nm <- if (nzchar(name)) clean_names(name) else paste(a,
    c(times = "x", divide = "per", plus = "plus", minus = "minus")[[how]], b, sep = "_")
  nm <- new_name(x, nm)
  fl <- pmax(x$flags[[a]], x$flags[[b]])
  fl[is.na(z)] <- 0L
  add_note(put_var(x, nm, z, fl), "Created ", nm, " (", a, " ",
    c(times = "times", divide = "divided by", plus = "plus", minus = "minus")[[how]], " ", b, ").")
}

#' Create a 0/1 variable for a range of periods, such as a crisis
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param from First period with the value 1.
#' @param to Last period with the value 1.
#' @param name Name of the new variable or data set.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_dummy <- function(x, from, to, name = "dummy") {
  l <- period_labels(x)
  a <- match(as.character(from), l)
  b <- match(as.character(to), l)
  if (is.na(a) || is.na(b) || a > b) stop2("The start period must not come after the end period.")
  nm <- new_name(x, clean_names(name))
  z <- as.numeric(x$idx %in% unique(x$idx)[a:b])
  add_note(put_var(x, nm, z, 0L * seq_along(z)), "Created ", nm, ": 1 from ", from, " to ", to,
    ", 0 otherwise.")
}

#' Create a 0/1 variable for a group of countries or firms, such as those with a policy
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param units Names of the units, such as countries.
#' @param name Name of the new variable or data set.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_dummy_units <- function(x, units, name = "treated_group") {
  if (!is_panel(x)) stop2("This step needs panel data.")
  if (!length(units) || !all(units %in% units_of(x))) stop2("Choose units that are in the data.")
  nm <- new_name(x, clean_names(name))
  add_note(put_var(x, nm, as.numeric(x$ent %in% units), integer(length(x$ent))), "Created ", nm,
    ": 1 for ", paste(units, collapse = ", "), ", 0 for the other units.")
}
