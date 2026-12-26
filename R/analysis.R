#' Summary statistics
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @return A data frame with one row per variable.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_describe(dk)
#' @export
cm_describe <- function(x, vars = num_vars(x)) {
  need_num(x, vars)
  do.call(rbind,
    lapply(vars, function(v) {
      z <- stats::na.omit(x$data[[v]])
      n <- length(z)
      m <- mean(z)
      s2 <- mean((z - m)^2)
      sk <- mean((z - m)^3) / s2^1.5
      ku <- mean((z - m)^4) / s2^2
      jb <- n / 6 * (sk^2 + (ku - 3)^2 / 4)
      data.frame(Variable = v, N = n, Mean = m, Median = median(z), Std_dev = sd(z), Min = min(z),
        Max = max(z), Skewness = sk, Kurtosis = ku,
        Jarque_Bera_p = pchisq(jb, 2, lower.tail = FALSE))
    }))
}

#' Correlation matrix
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @return A data frame with the correlations.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_correlation(dk)
#' @export
cm_correlation <- function(x, vars = num_vars(x)) {
  need_num(x, vars)
  m <- cor(x$data[, vars, drop = FALSE], use = "pairwise.complete.obs")
  data.frame(Variable = vars, m, check.names = FALSE, row.names = NULL)
}

observed_span <- function(x, v) {
  z <- x$data[[v]]
  ok <- which(!is.na(z))
  if (length(ok) < 12) stop2(v, " has only ", length(ok),
    " values. At least 12 are needed for a unit root test.")
  z <- z[ok[1]:ok[length(ok)]]
  if (anyNA(z)) stop2(v, " has gaps inside the series. Fill them on tab 3 first.")
  if (var(z) == 0) stop2(v, " never changes, so it cannot be tested.")
  z
}

# ur.df() never considers zero lags, so the lag is chosen here on a common sample
adf_lag <- function(z, trend, ml, criterion) {
  if (ml < 1) return(0L)
  dz <- diff(z)
  n <- length(dz)
  r <- (ml + 1):n
  m <- length(r)
  L <- vapply(seq_len(ml), function(l) dz[r - l], numeric(m))
  X <- cbind(1, z[r], if (trend) r)
  ic <- vapply(0:ml,
    function(l) {
      W <- cbind(X, L[, seq_len(l), drop = FALSE])
      info_crit(sum(lm.fit(W, dz[r])$residuals^2), m, ncol(W), criterion)
    },
    1)
  which.min(ic) - 1L
}

ur_one <- function(z, test, trend, max_lag, criterion) {
  if (test == "ADF") {
    ml <- min(max_lag, max(0, floor(length(z) / 3) - 3))
    lag <- adf_lag(z, trend, ml, criterion)
    # re-estimated on the full available sample once the lag is chosen, as EViews and Stata users expect
    u <- urca::ur.df(z, type = if (trend) "trend" else "drift", lags = lag, selectlags = "Fixed")
    st <- u@teststat[1, 1]
    cv <- u@cval[1,]
  } else if (test == "PP") {
    u <- urca::ur.pp(z, type = "Z-tau", model = if (trend) "trend" else "constant", lags = "short")
    st <- u@teststat[1]
    cv <- u@cval[1,]
    lag <- u@lag
  } else {
    u <- urca::ur.kpss(z, type = if (trend) "tau" else "mu", lags = "short")
    st <- u@teststat[1]
    cv <- u@cval[1, c("1pct", "5pct", "10pct")]
    lag <- u@lag
  }
  cv <- as.numeric(cv[1:3])
  hit <- if (test == "KPSS") st > cv else st < cv
  list(stat = as.numeric(st), cv = cv, lag = lag, reject = hit,
    stars = if (hit[1]) "***" else if (hit[2]) "**" else if (hit[3]) "*" else "")
}

#' Unit root tests in levels and first differences
#'
#' ADF and Phillips-Perron have a unit root as the null hypothesis. KPSS has
#' stationarity as the null, so it is read the other way round.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param tests Tests to run.
#' @param trend Include a time trend? For the Johansen test: the form of the trend.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_unit_roots(dk, c("LRM", "LRY"))
#' @export
cm_unit_roots <- function(x, vars, tests = c("ADF", "PP", "KPSS"), trend = FALSE,
  max_lag = c("1" = 2, "4" = 4, "12" = 12)[[as.character(x$freq)]], criterion = c("BIC", "AIC")) {
  criterion <- match.arg(criterion)
  need_series(x)
  need_num(x, vars)
  if (!length(tests)) stop2("Choose at least one test.")
  rows <- list()
  verdict <- list()
  for (v in vars) {
    z <- observed_span(x, v)
    ord <- c()
    for (t in tests) {
      # first differences are tested with a constant only
      a <- ur_one(z, t, trend, max_lag, criterion)
      b <- ur_one(diff(z), t, FALSE, max_lag, criterion)
      sl <- if (t == "KPSS") !a$reject[2] else a$reject[2]
      sd <- if (t == "KPSS") !b$reject[2] else b$reject[2]
      o <- if (sl) "I(0)" else if (sd) "I(1)" else "I(2) or higher"
      ord[t] <- o
      rows[[length(rows) + 1]] <- data.frame(Variable = v, Test = t, Level = a$stat,
        Level_stars = a$stars, Level_5pct = a$cv[2], Level_lags = a$lag, Difference = b$stat,
        Difference_stars = b$stars, Difference_5pct = b$cv[2], Difference_lags = b$lag, Order = o)
    }
    tb <- table(ord)
    top <- names(tb)[tb == max(tb)]
    # ties are settled towards the higher order, the cautious choice
    pick <- c("I(2) or higher", "I(1)", "I(0)")
    pick <- pick[pick %in% top][1]
    verdict[[v]] <- data.frame(Variable = v, Conclusion = pick,
      Agreement = if (length(tests) == 1) "One test only" else if (length(tb) == 1) "All tests agree" else
        paste0("Tests disagree: ", paste(names(ord), ord, collapse = ", ")))
  }
  structure(
    list(table = do.call(rbind, rows), verdict = do.call(rbind, c(verdict, make.row.names = FALSE)),
      trend = trend, criterion = criterion, max_lag = max_lag),
    class = "cm_ur")
}

select_order <- function(Y, max_lag, criterion) {
  # Every candidate is compared on the same sample, as required for AIC/BIC.
  n <- nrow(Y)
  k <- ncol(Y) - 1
  rows <- (max_lag + 1):n
  m <- length(rows)
  lagm <- lapply(seq_len(k + 1),
    function(j) vapply(0:max_lag, function(l) Y[rows - l, j], numeric(m)))
  g <- as.matrix(expand.grid(c(list(1:max_lag), rep(list(0:max_lag), k)), KEEP.OUT.ATTRS = FALSE))
  list(g = g, m = m, y = lagm[[1]][, 1],
    X = function(o, det) do.call(cbind,
      c(list(det[rows, , drop = FALSE], lagm[[1]][, 1 + seq_len(o[1]), drop = FALSE]),
        lapply(seq_len(k), function(j) lagm[[j + 1]][, 1 + 0:o[j + 1], drop = FALSE]))))
}
info_crit <- function(rss, m, p, criterion) {
  ll <- -m / 2 * (log(2 * pi) + log(rss / m) + 1)
  q <- p + 1
  switch(criterion, AIC = -2 * ll + 2 * q, BIC = -2 * ll + log(m) * q,
    HQ = -2 * ll + 2 * log(log(m)) * q)
}

# Finite-sample critical values: the Pesaran, Shin and Smith (2001) design with
# N observations. One QR per draw gives both the F and the t statistic, because
# the tested columns are placed last.
sim_bounds <- function(case, k, N, alpha, R = 40000L, seed = the$seed) {
  fixed_seed(seed)
  n <- N - 1L
  det <- cbind(rep(1, n), if (case %in% 4:5) seq_len(n))
  p <- ncol(det) + k + 1L
  q <- k + 1L + (case %in% c(2, 4))
  tested <- (p - q + 1L):p
  f <- t <- matrix(0, R, 2)
  one <- function(X, dy) {
    m <- stats::.lm.fit(X, dy)
    e <- m$effects
    s2 <- sum(e[-seq_len(p)]^2) / (n - p)
    c(sum(e[tested]^2) / q / s2, e[p] * sign(m$qr[p, p]) / sqrt(s2))
  }
  for (i in seq_len(R)) {
    dy <- stats::rnorm(N)
    y <- cumsum(dy)
    x <- matrix(stats::rnorm(N * k), N, k)
    w <- x
    for (j in seq_len(k)) w[, j] <- cumsum(x[, j])
    a <- one(cbind(det, x[-N,], y[-N]), dy[-1])
    b <- one(cbind(det, w[-N,], y[-N]), dy[-1])
    f[i,] <- c(a[1], b[1])
    t[i,] <- c(a[2], b[2])
  }
  list(FF = apply(f, 2, quantile, 1 - alpha, names = FALSE),
    t = apply(t, 2, quantile, alpha, names = FALSE))
}

CASES <- c("Constant, no trend (Case 3, most common)" = 3,
  "Constant inside the long-run relation (Case 2)" = 2, "Constant and trend (Case 5)" = 5,
  "Trend inside the long-run relation (Case 4)" = 4)

#' ARDL model with bounds test, long-run, short-run and diagnostic results
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param fixed Variables that enter without lags.
#' @param case Deterministic case of the bounds test, 1 to 5.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param order NULL to choose lags automatically, or a vector of lags (dependent first).
#' @param small_sample Use small-sample critical values?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_ardl(dk, "LRM", c("LRY", "IBO"), max_lag = 2)
#' @export
cm_ardl <- function(x, y, xvars, fixed = character(), case = 3,
  max_lag = c("1" = 2, "4" = 4, "12" = 6)[[as.character(x$freq)]],
  criterion = c("BIC", "AIC", "HQ"), order = NULL, small_sample = FALSE, skip_extrapolated = TRUE,
  seed = 123) {
  use_seed(seed)
  criterion <- match.arg(criterion)
  max_lag <- as.integer(max_lag)
  need_series(x)
  if (length(y) != 1 || y == "") stop2("Choose a dependent variable.")
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  if (y %in% c(xvars, fixed) || any(xvars %in% fixed)) stop2(
    "Each variable can have only one role in the model.")
  if (length(xvars) > 6) stop2("Please use at most six explanatory variables.")
  if (!case %in% 2:5) stop2("Case must be 2, 3, 4 or 5.")
  vars <- c(y, xvars, fixed)
  need_num(x, vars)
  d <- x$data[, vars, drop = FALSE]
  fl <- x$flags[, vars, drop = FALSE]
  if (skip_extrapolated) d[rowSums(fl == 2) > 0,] <- NA
  ok <- which(complete.cases(d))
  if (!length(ok)) stop2("There is no period in which all chosen variables are available.")
  s <- ok[1]:ok[length(ok)]
  if (length(s) != length(ok)) {
    bad <- setdiff(s, ok)
    stop2("Some variables have gaps inside the sample (",
      paste(utils::head(labels_of(x)[bad], 6), collapse = ", "),
      "). Fill them on tab 3, or shorten the sample on tab 2.")
  }
  d <- d[s, , drop = FALSE]
  fl <- fl[s, , drop = FALSE]
  n <- nrow(d)
  k <- length(xvars)
  for (v in vars) if (var(d[[v]]) == 0) stop2(v,
    " never changes in this sample, so it cannot be used.")
  warn <- character()
  trend <- case %in% 4:5
  if (is.null(order)) {
    if (max_lag < 1) stop2("The maximum lag must be at least 1.")
    if (n - max_lag < 15) stop2("Only ", n,
      " usable periods. That is too few for this model. Lower the maximum lag or use fewer variables.")
    S <- select_order(as.matrix(d[, c(y, xvars)]), max_lag, criterion)
    if (nrow(S$g) > 60000) stop2(
      "Too many lag combinations to compare. Lower the maximum lag or use fewer variables.")
    det <- cbind(1, if (trend) seq_len(n), as.matrix(d[, fixed, drop = FALSE]))
    ic <- apply(S$g, 1, function(o) {
      X <- S$X(o, det)
      if (S$m - ncol(X) < 10) return(NA)
      f <- lm.fit(X, S$y)
      if (f$rank < ncol(X)) return(NA)
      info_crit(sum(f$residuals^2), S$m, ncol(X), criterion)
    })
    if (all(is.na(ic))) stop2("The sample is too small for this model, or some variables are exact combinations of others. Use fewer variables or lags.")
    order <- unname(S$g[which.min(ic),])
    tried <- sum(!is.na(ic))
  } else {
    order <- as.integer(order)
    tried <- NA
    if (length(order) != k + 1 || anyNA(order) || order[1] < 1 || any(order < 0)) stop2(
      "Give one lag length per variable. The dependent variable needs at least 1.")
  }
  # Undated index: one step is one period, so the trend is per period.
  D <- ts(as.matrix(d), start = 1, frequency = 1)
  rhs <- paste(c(xvars, if (trend) sprintf("trend(%s)", y)), collapse = " + ")
  fm <- as.formula(
    paste(y, "~", rhs, if (length(fixed)) paste("|", paste(fixed, collapse = " + "))))
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  m <- quiet(ARDL::ardl(fm, data = D, order = order))
  if (anyNA(coef(m))) stop2("Some variables are exact combinations of others. Remove one of them.")
  u <- quiet(ARDL::uecm(m))
  r <- quiet(ARDL::recm(u, case = case))
  N <- nobs(m)
  df <- m$df.residual
  if (df < 5) stop2(
    "Too few observations are left for this many lags. Use fewer variables or lags.")
  # bounds tests
  al <- c(.10, .05, .01)
  bnd <- function(f) {
    a <- lapply(al,
      function(p) quiet(
        f(if (identical(f, ARDL::bounds_f_test)) m else u, case = case, alpha = p, pvalue = FALSE))$tab)
    list(stat = a[[1]][1, 1],
      cv = data.frame(Level = c("10%", "5%", "1%"), Lower_I0 = vapply(a, `[`, 1, 1, 2),
        Upper_I1 = vapply(a, `[`, 1, 1, 3)))
  }
  FF <- bnd(ARDL::bounds_f_test)
  TT <- if (case %in% c(3, 5)) bnd(ARDL::bounds_t_test)
  if (small_sample) {
    z <- sim_bounds(case, k, N, al)
    FF$cv[2:3] <- z$FF
    if (!is.null(TT)) TT$cv[2:3] <- z$t
  }
  dec <- function(b, sgn = 1) {
    s <- sgn * b$stat
    if (s > sgn * b$cv$Upper_I1[2]) "yes" else if (s < sgn * b$cv$Lower_I0[2]) "no" else "unclear"
  }
  fdec <- dec(FF)
  tdec <- if (!is.null(TT)) dec(TT, -1)
  coint <- if (fdec == "yes" && (is.null(tdec) || tdec == "yes")) "yes" else if (fdec == "no") "no" else
    "unclear"
  tab <- function(cf) data.frame(Term = rownames(cf), Coefficient = cf[, 1], Std_error = cf[, 2],
    t_value = cf[, 3], p_value = cf[, 4], row.names = NULL)
  lr <- quiet(ARDL::multipliers(m))
  names(lr) <- c("Term", "Coefficient", "Std_error", "t_value", "p_value")
  lr$Term[grepl("^trend", lr$Term)] <- "Trend"
  lr$Term[lr$Term == "(Intercept)"] <- "Constant"
  # in Cases 3 and 5 the constant (and trend) are not part of the long-run relation
  lr <- lr[
    !(lr$Term == "Constant" & case != 2) & !(lr$Term == "Trend" & case != 4) & !lr$Term %in% fixed,]
  rownames(lr) <- NULL
  sr <- tab(coef(summary(r)))
  nice <- function(t) {
    t <- sub("^\\(Intercept\\)$", "Constant", t)
    t <- sub("^trend\\(.*\\)$", "Trend", t)
    t <- sub("^ect$", "ECT(-1)", t)
    t <- sub("^d\\(L\\((.+), ([0-9]+)\\)\\)$", "D.\\1(-\\2)", t)
    sub("^d\\((.+)\\)$", "D.\\1", t)
  }
  sr$Term <- nice(sr$Term)
  ect <- sr[sr$Term == "ECT(-1)",]
  # the usual p-value is not valid for the ECT; the bounds t-test is used instead
  sr$p_value[sr$Term == "ECT(-1)"] <- NA
  lev <- tab(coef(summary(m)))
  lev$Term <- sub("^L\\((.+), ([0-9]+)\\)$", "\\1(-\\2)", nice(lev$Term))
  # diagnostics on a plain lm so that every test uses the same data
  X <- stats::model.matrix(m)
  yy <- as.numeric(m$residuals + m$fitted.values)
  dd <- data.frame(y = yy, X[, colnames(X) != "(Intercept)", drop = FALSE])
  names(dd) <- c("y", paste0("x", seq_len(ncol(dd) - 1)))
  pm <- stats::lm(y ~ ., dd)
  e <- residuals(pm)
  bgl <- max(1, min(c("1" = 2, "4" = 4, "12" = 12)[[as.character(x$freq)]], df - 2))
  sk <- mean(e^3) / mean(e^2)^1.5
  ku <- mean(e^4) / mean(e^2)^2
  jb <- N / 6 * (sk^2 + (ku - 3)^2 / 4)
  e2 <- e^2
  ar <- summary(stats::lm(e2[-1] ~ e2[-N]))$r.squared * (N - 1)
  bg <- lmtest::bgtest(pm, order = bgl)
  bp <- lmtest::bptest(pm)
  rs <- tryCatch(lmtest::resettest(pm, power = 2, type = "fitted"),
    error = function(e) list(statistic = NA, p.value = NA))
  cus <- tryCatch(
    {
      z <- strucchange::efp(y ~ ., data = dd, type = "Rec-CUSUM")
      b <- strucchange::boundary(z, alpha = .05)
      v <- as.numeric(z$process)
      list(process = v, bound = as.numeric(b), ok = all(abs(v) <= as.numeric(b)))
    },
    error = function(e) NULL)
  dg <- data.frame(
    Test = c(paste0("Serial correlation (Breusch-Godfrey LM, ", bgl, " lags)"),
      "Heteroskedasticity (Breusch-Pagan)", "ARCH effects (1 lag)", "Normality (Jarque-Bera)",
      "Functional form (Ramsey RESET)"),
    Statistic = as.numeric(c(bg$statistic, bp$statistic, ar, jb, rs$statistic)),
    p_value = as.numeric(c(bg$p.value, bp$p.value, pchisq(ar, 1, lower.tail = FALSE),
      pchisq(jb, 2, lower.tail = FALSE), rs$p.value)))
  dg$Result <- ifelse(is.na(dg$p_value), "Not available",
    ifelse(dg$p_value > .05, "Pass", "Problem"))
  # warnings a careful supervisor would raise
  w <- function(...) warn <<- c(warn, paste0(...))
  ur <- lapply(c(y, xvars),
    function(v) tryCatch(
      suppressWarnings(cm_unit_roots(x_window(x, s), v, trend = abs(cor(d[[v]], seq_len(n))) > .8)$verdict$Conclusion),
      error = function(e) NA))
  names(ur) <- c(y, xvars)
  i2 <- names(ur)[vapply(ur, identical, TRUE, "I(2) or higher")]
  if (length(i2)) w(paste(i2, collapse = ", "),
    ": appears to be I(2). The bounds test is not valid with I(2) variables. Consider using growth rates.")
  if (identical(ur[[y]], "I(0)")) w("The dependent variable ", y,
    " appears to be stationary, I(0). The bounds test assumes it is I(1), so a significant F-test may not mean a real long-run relationship.")
  est <- vapply(vars, function(v) mean(fl[[v]] > 0), 1)
  est <- est[est > 0]
  if (length(est)) w("Part of the data is estimated, not observed: ",
    paste0(names(est), " ", round(100 * est), "%", collapse = ", "),
    ". Report this, and check the results without those variables or periods.")
  if (skip_extrapolated && any(x$flags[, vars] == 2)) w(
    "Extrapolated values were left out of the model, which is the recommended choice.")
  if (!skip_extrapolated && any(fl == 2)) w("The model includes extrapolated values. These follow a formula, so results partly reflect that formula, not the economy.")
  if (N / length(coef(m)) < 5) w("Only ", N, " observations for ", length(coef(m)),
    " coefficients. Results may be unreliable. Use fewer variables or lags.")
  if (!small_sample && N < 80) w("The sample is small (", N,
    "). Tick 'small-sample critical values' for a safer bounds test.")
  if (any(order == max_lag) && !is.na(tried)) w("At least one variable uses the maximum lag allowed. If the sample permits, try a higher maximum to see whether the results change.")
  if (dg$Result[1] == "Problem") w(
    "Serial correlation remains. The bounds test needs it removed: try a higher maximum lag or AIC.")
  if (dg$Result[2] == "Problem") w(
    "Heteroskedasticity is present, so the standard errors shown may be wrong.")
  if (dg$Result[5] == "Problem") w("The RESET test suggests the wrong functional form. Consider logs, if you have not used them, or an omitted variable.")
  if (!is.null(cus) && !cus$ok) w("The CUSUM line leaves its bounds, so the coefficients may have changed over time (a structural break).")
  if (ect$Coefficient >= 0) w("The error correction term is not negative, so there is no adjustment back to a long-run relationship.")
  if (ect$Coefficient < -1) w(
    "The error correction term is below -1, meaning the adjustment overshoots.",
    if (ect$Coefficient <= -2) " Below -2 the model is unstable.")
  if (coint != "yes") w("Cointegration is not confirmed, so do not interpret the long-run coefficients as an equilibrium relationship.")
  res <- list(y = y, x = xvars, fixed = fixed, order = setNames(order, c(y, xvars)), case = case,
    criterion = criterion, tried = tried, max_lag = max_lag, sample = labels_of(x)[s][c(1, n)],
    N = N, FF = FF, TT = TT, fdec = fdec, tdec = tdec, coint = coint, long = lr, short = sr,
    level = lev, diag = dg, cusum = cus, r2 = summary(m)$r.squared, r2a = summary(m)$adj.r.squared,
    ect = ect, warnings = warn, small_sample = small_sample, model = m, orders = ur, freq = x$freq,
    est = est,
    # recursive residuals start after as many observations as there are coefficients
       fit = data.frame(Period = utils::tail(labels_of(x)[s], N),
         t = utils::tail(time_num(x)[s], N), actual = yy, fitted = as.numeric(m$fitted.values)))
  res$text <- ardl_text(res)
  structure(res, class = "cm_ardl")
}
x_window <- function(x, s) subset_rows(x, s)
num <- function(v, d = 3) formatC(v, format = "f", digits = d)
pnum <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "<0.001", num(p)))

ardl_text <- function(r) {
  o <- paste0("ARDL(", paste(r$order, collapse = ", "), ")")
  a <- paste0("The selected model is ", o, ", estimated on ", r$N, " observations.")
  cv <- r$FF$cv[2,]
  b <- paste0("The bounds F-statistic is ", num(r$FF$stat), ". At the 5% level the bounds are ",
    num(cv$Lower_I0), " and ", num(cv$Upper_I1), ". ",
    switch(r$fdec,
      yes = "The statistic is above the upper bound, which points to a long-run relationship.",
      no = "The statistic is below the lower bound, so there is no evidence of a long-run relationship.",
      unclear = "The statistic falls between the bounds, so the test is inconclusive."),
    if (!is.null(r$TT)) paste0(" The bounds t-statistic is ", num(r$TT$stat), " (5% bounds ",
      num(r$TT$cv$Lower_I0[2]), " and ", num(r$TT$cv$Upper_I1[2]), "), which ",
      switch(r$tdec, yes = "supports cointegration.", no = "does not support cointegration.",
        unclear = "is inconclusive."),
      if (r$fdec == "yes" && r$tdec != "yes") " Because the two tests do not agree, cointegration is not confirmed."))
  c1 <- if (r$coint == "yes") {
    sg <- r$long[r$long$p_value < .05 & r$long$Term %in% r$x,]
    ns <- setdiff(r$x, sg$Term)
    lg <- function(v) grepl("^ln_", v)
    bare <- function(v) sub("^ln_", "", v)
    # wording depends on which side is in logs
    say <- function(v, b) if (lg(v) && lg(r$y)) paste0("a 1% increase in ", bare(v),
      " is associated with a ", num(b), "% change in ", bare(r$y)) else if (lg(v)) paste0(
        "a 1% increase in ", bare(v), " is associated with a change of about ", signif(b / 100, 3),
        " in ", r$y) else if (lg(r$y)) paste0("a one-unit increase in ", v,
          " is associated with a change of about ", num(100 * (exp(b) - 1), 2), "% in ", bare(r$y)) else
      paste0("a one-unit increase in ", v, " is associated with a change of ", num(b), " in ", r$y)
    paste0(
      if (nrow(sg)) paste0("In the long run, ",
        paste(mapply(say, sg$Term, sg$Coefficient), collapse = "; "),
        ", holding the other variables constant.") else
        "None of the long-run coefficients is significant at 5%.",
      if (nrow(sg) && length(ns)) paste0(" No significant long-run effect is found for ",
        paste(ns, collapse = ", "), "."))
  }
  d <- if (r$coint == "yes" && r$ect$Coefficient < 0 && r$ect$Coefficient > -1) {
    hl <- log(.5) / log(1 + r$ect$Coefficient)
    paste0("The error correction term is ", num(r$ect$Coefficient), ": about ",
      round(-100 * r$ect$Coefficient),
      "% of any gap from the long-run path is closed each period, so half of a gap closes in roughly ",
      num(hl, 1), " periods.")
  }
  c(a, b, c1, d)
}
