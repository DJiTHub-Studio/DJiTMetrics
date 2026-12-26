#' OLS regression for time series, with robust standard errors and diagnostics
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param se Type of standard errors.
#' @param trend Include a time trend? For the Johansen test: the form of the trend.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_ols(dk, "LRM", c("LRY", "IBO"))
#' @export
cm_ols <- function(x, y, xvars, se = c("HAC", "HC1", "classic"), trend = FALSE,
  skip_extrapolated = TRUE) {
  se <- match.arg(se)
  if (is_panel(x)) stop2("These are panel data. Use the panel regression method.")
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  f <- ts_frame(x, c(y, xvars), skip_extrapolated, length(xvars) + 10)
  d <- f$d
  if (trend) d$Trend <- seq_len(f$n)
  rhs <- c(xvars, if (trend) "Trend")
  m <- stats::lm(stats::reformulate(rhs, y), d)
  if (anyNA(coef(m))) stop2("Some variables are exact combinations of others. Remove one of them.")
  V <- vcov_ts(m, se)
  cf <- coef_df(coef(m), V, m$df.residual, nice_term(names(coef(m))))
  dg <- lm_diagnostics(m, f$freq)
  s <- summary(m)
  vif <- if (length(rhs) > 1) vapply(rhs,
    function(v) 1 / (1 - summary(stats::lm(stats::reformulate(setdiff(rhs, v), v), d))$r.squared),
    1)
  dw <- sum(diff(residuals(m))^2) / sum(residuals(m)^2)
  R <- diag(length(coef(m)))[-1, , drop = FALSE]
  b <- R %*% coef(m)
  W <- drop(t(b) %*% solve(R %*% V %*% t(R)) %*% b) / nrow(R)
  w <- c(f$warn,
    order_warning(x, c(y, xvars), c("I(1)", "I(2) or higher"),
      "A regression in levels can then be spurious. Use differences, or test for cointegration (ARDL or Johansen)."),
    diag_warnings(dg, se),
    if (s$r.squared > dw) "R-squared is larger than the Durbin-Watson statistic, a classic sign of a spurious regression.",
    if (any(vif > 10)) paste0("High collinearity (VIF above 10): ",
      paste(names(vif)[vif > 10], collapse = ", "),
      ". Individual coefficients are hard to separate."))
  fd <- data.frame(t = rep(f$t, 2), y = c(d[[y]], fitted(m)),
    s = rep(c("Actual", "Fitted"), each = f$n))
  new_result(paste("OLS regression for", y),
    c(
      paste0("The model explains ", round(100 * s$r.squared), "% of the variation in ", y, " over ",
        f$n, " observations."),
      effect_text(cf, y, xvars)),
    w,
    list(
      "Regression results" = coef_table(cf,
        paste0(STAR_NOTE, " ", se_note(se, f$n), " R-squared = ", num(s$r.squared), "; adjusted = ",
          num(s$adj.r.squared), "; F = ", num(W), " (p = ",
          pnum(stats::pf(W, nrow(R), m$df.residual, lower.tail = FALSE)), "); Durbin-Watson = ",
          num(dw), "; N = ", f$n, ".")),
      "Diagnostic tests" = diag_table(dg),
      "Collinearity" = if (!is.null(vif)) tbl(data.frame(Variable = names(vif), VIF = num(vif)),
        "Values above 10 signal strong collinearity.")) |> Filter(f = Negate(is.null)),
    list("Actual and fitted values" = line_plot(fd, y) + axis_of(f),
      "Residuals" = line_plot(data.frame(t = f$t, y = residuals(m), s = "Residual"), "Residual",
        zero = TRUE) + axis_of(f)),
    cf, c(Observations = f$n, `R-squared` = s$r.squared, `Adj. R-squared` = s$adj.r.squared), y,
    f$sample, raw = list(vcov = V, diag = dg))
}

#' Instrumental variables (two-stage least squares)
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param endogenous Names of the endogenous variables.
#' @param instruments Names of the instruments.
#' @param exogenous Names of the exogenous variables.
#' @param se Type of standard errors.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_iv <- function(x, y, endogenous, instruments, exogenous = character(),
  se = c("HC1", "HAC", "classic"), skip_extrapolated = TRUE) {
  se <- match.arg(se)
  roles(y, endogenous, instruments, exogenous)
  if (!length(endogenous) || !length(instruments)) stop2(
    "Choose at least one endogenous variable and one instrument.")
  if (length(instruments) < length(endogenous)) stop2(
    "You need at least as many instruments as endogenous variables.")
  f <- ts_frame(x, c(y, endogenous, exogenous, instruments), skip_extrapolated, 20)
  d <- f$d
  n <- f$n
  Y <- d[[y]]
  W <- cbind(Constant = 1, as.matrix(d[, exogenous, drop = FALSE]))
  X <- cbind(W, as.matrix(d[, endogenous, drop = FALSE]))
  Z <- cbind(W, as.matrix(d[, instruments, drop = FALSE]))
  if (qr(Z)$rank < ncol(Z) || qr(X)$rank < ncol(X)) stop2(
    "Some variables are exact combinations of others. Remove one of them.")
  Xh <- qr.fitted(qr(Z), X)
  A <- solve(crossprod(Xh))
  b <- drop(A %*% crossprod(Xh, Y))
  u <- drop(Y - X %*% b)
  k <- ncol(X)
  s2 <- sum(u^2) / (n - k)
  g <- Xh * u
  M <- crossprod(g)
  if (se == "HAC") for (l in seq_len(nw_lag(n))) {
    G <- crossprod(g[-seq_len(l), , drop = FALSE], g[seq_len(n - l), , drop = FALSE])
    M <- M + (1 - l / (nw_lag(n) + 1)) * (G + t(G))
  }
  V <- if (se == "classic") s2 * A else n / (n - k) * A %*% M %*% A
  cf <- coef_df(b, V, n - k, colnames(X))
  fs <- t(vapply(endogenous,
    function(v) {
      a <- stats::lm.fit(Z, d[[v]])
      r <- stats::lm.fit(W, d[[v]])
      q <- length(instruments)
      FF <- (sum(r$residuals^2) - sum(a$residuals^2)) / q / (sum(a$residuals^2) / (n - ncol(Z)))
      c(FF, stats::pf(FF, q, n - ncol(Z), lower.tail = FALSE))
    },
    c(0, 0)))
  E <- vapply(endogenous, function(v) stats::lm.fit(Z, d[[v]])$residuals, numeric(n))
  r1 <- sum(stats::lm.fit(cbind(X, E), Y)$residuals^2)
  r0 <- sum(stats::lm.fit(X, Y)$residuals^2)
  q <- length(endogenous)
  wh <- (r0 - r1) / q / (r1 / (n - k - q))
  od <- length(instruments) - q
  sg <- if (od > 0) n * (1 - sum(stats::lm.fit(Z, u)$residuals^2) / sum(u^2))
  sgp <- if (od > 0) pchisq(sg, od, lower.tail = FALSE)
  whp <- stats::pf(wh, q, n - k - q, lower.tail = FALSE)
  o <- stats::lm.fit(X, Y)$coefficients
  tests <- data.frame(
    Test = c(paste0("Weak instruments, first-stage F (", endogenous, ")"),
      "Endogeneity (Wu-Hausman)", if (od > 0) "Overidentification (Sargan)"),
    Statistic = num(c(fs[, 1], wh, sg)), `p-value` = pnum(c(fs[, 2], whp, sgp)),
    Result = c(ifelse(fs[, 1] >= 10, "Pass", "Problem"),
      if (whp < .05) "IV is needed" else "OLS may be enough",
      if (od > 0) if (sgp > .05) "Pass" else "Problem"),
    check.names = FALSE)
  w <- c(f$warn,
    if (any(fs[, 1] < 10)) "Weak instruments: a first-stage F below 10 makes IV estimates unreliable. Find stronger instruments.",
    if (od > 0 && sgp < .05) "The Sargan test rejects: at least one instrument may be invalid.",
    if (od == 0) "The number of instruments equals the number of endogenous variables, so instrument validity cannot be tested. Defend it with economic reasoning.",
    order_warning(x, c(y, endogenous, exogenous), c("I(1)", "I(2) or higher"),
      "IV in levels can then be spurious. Consider differences."))
  new_result(paste("Instrumental variables (2SLS) for", y),
    c(effect_text(cf, y, c(endogenous, exogenous)),
      if (whp >= .05) "The Wu-Hausman test does not reject exogeneity, so OLS may be adequate and more precise."),
    w,
    list(
      "2SLS results" = coef_table(cf,
        paste0(STAR_NOTE, " ", se_note(se, n), " Instruments: ",
          paste(instruments, collapse = ", "), ". N = ", n, ".")),
      "Instrument tests" = tbl(tests, "A first-stage F of at least 10 is the usual rule of thumb."),
      "OLS for comparison" = tbl(
        data.frame(Variable = colnames(X), OLS = num(o, 4), `2SLS` = num(b, 4), check.names = FALSE))),
    coefs = cf, stats = c(Observations = n, `First-stage F` = min(fs[, 1])), y = y,
    sample = f$sample, raw = list(first = fs, wh = wh, sargan = sg))
}

wald <- function(R, b, V) {
  R <- matrix(R, ncol = length(b))
  r <- R %*% b
  s <- drop(t(r) %*% solve(R %*% V %*% t(R)) %*% r)
  c(stat = s, p = pchisq(s, nrow(R), lower.tail = FALSE))
}

#' Nonlinear ARDL (NARDL) with asymmetric effects of increases and decreases
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param asym Variables split into increases and decreases.
#' @param controls Names of the control variables.
#' @param case Deterministic case of the bounds test, 1 to 5.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param small_sample Use small-sample critical values?
#' @param horizon Number of periods ahead.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_nardl <- function(x, y, asym, controls = character(), case = 3,
  max_lag = c("1" = 2, "4" = 4, "12" = 6)[[as.character(x$freq)]],
  criterion = c("BIC", "AIC", "HQ"), small_sample = FALSE, horizon = 20, skip_extrapolated = TRUE,
  seed = 123) {
  use_seed(seed)
  criterion <- match.arg(criterion)
  need_series(x)
  if (!length(asym)) stop2("Choose at least one variable with asymmetric effects.")
  roles(y, asym, controls)
  f <- ts_frame(x, c(y, asym, controls), skip_extrapolated)
  z <- subset_rows(x, match(f$lab, labels_of(x)))
  pn <- character()
  for (v in asym) {
    dv <- c(0, diff(z$data[[v]]))
    fl <- z$flags[[v]]
    if (!any(dv > 0) || !any(dv < 0)) stop2(v, " never ", if (any(dv > 0)) "falls" else "rises",
      ", so asymmetric effects cannot be estimated.")
    z <- put_var(put_var(z, paste0(v, "_pos"), cumsum(pmax(dv, 0)), fl), paste0(v, "_neg"),
      cumsum(pmin(dv, 0)), fl)
    pn <- c(pn, paste0(v, c("_pos", "_neg")))
  }
  a <- cm_ardl(z, y, c(pn, controls), case = case, max_lag = max_lag, criterion = criterion,
    small_sample = small_sample, skip_extrapolated = skip_extrapolated)
  b <- coef(a$model)
  V <- stats::vcov(a$model)
  nm <- names(b)
  p <- a$order[[1]]
  phi <- b[sprintf("L(%s, %d)", y, 1:p)]
  pos <- function(v) {
    q <- a$order[[v]]
    if (q == 0) v else c(v, sprintf("L(%s, %d)", v, 1:q))
  }
  vec <- function(n, w = 1) {
    r <- setNames(rep(0, length(b)), nm)
    r[n] <- w
    r
  }
  w2 <- function(v) {
    q <- a$order[[v]]
    vec(pos(v), c(1, if (q > 0) -(0:(q - 1))))
  }
  S <- do.call(rbind,
    lapply(asym, function(v) {
      P <- paste0(v, "_pos")
      N <- paste0(v, "_neg")
      l <- wald(vec(pos(P)) - vec(pos(N)), b, V)
      s <- if (a$order[[P]] + a$order[[N]] == 0) c(NA, NA) else wald(w2(P) - w2(N), b, V)
      data.frame(Variable = v, Horizon = c("Long run", "Short run"), stat = c(l[1], s[1]),
        p = c(l[2], s[2]))
    }))
  S$Result <- ifelse(is.na(S$p), "Same as long run", ifelse(S$p < .05, "Asymmetric", "Symmetric"))
  mult <- function(b, v) {
    q <- a$order[[v]]
    be <- b[pos(v)]
    ph <- b[sprintf("L(%s, %d)", y, 1:p)]
    r <- numeric(horizon + 1)
    for (h in 0:horizon) r[h + 1] <- sum(be[1:(min(q, h) + 1)]) + if (h > 0) sum(
      ph[1:min(p, h)] * r[h + 1 - 1:min(p, h)]) else 0
    r
  }
  fixed_seed()
  B <- t(b + t(chol(V)) %*% matrix(stats::rnorm(length(b) * 1000), length(b)))
  colnames(B) <- nm
  plots <- lapply(asym, function(v) {
    P <- mult(b, paste0(v, "_pos"))
    N <- -mult(b, paste0(v, "_neg"))
    D <- apply(B, 1, function(k) mult(k, paste0(v, "_pos")) - mult(k, paste0(v, "_neg")))
    q <- apply(D, 1, quantile, c(.025, .975))
    h <- 0:horizon
    d <- data.frame(t = rep(h, 3), y = c(P, N, P + N),
      s = factor(rep(c("Increase", "Decrease", "Difference"), each = horizon + 1),
        c("Increase", "Decrease", "Difference")))
    line_plot(d, paste("Response of", y), zero = TRUE,
      band = data.frame(t = h, lo = q[1,], hi = q[2,])) + ggplot2::labs(
        x = "Periods after the change")
  })
  names(plots) <- paste("Dynamic multipliers:", asym)
  r <- as_result(a)
  L <- S[S$Horizon == "Long run",]
  r$title <- paste0("NARDL(", paste(a$order, collapse = ", "), ") for ", y)
  r$text <- sub("^The selected model is ARDL", "The selected model is NARDL", r$text)
  r$text <- c(r$text,
    vapply(seq_len(nrow(L)),
      function(i) paste0("Long-run symmetry for ", L$Variable[i],
        if (L$p[i] < .05) " is rejected: increases and decreases have different effects." else
          " is not rejected, so a standard ARDL model may be enough.",
        " (Wald = ", num(L$stat[i]), ", p = ", pnum(L$p[i]), ")"),
      ""))
  r$text <- c(r$text,
    "A coefficient on a _neg variable is the effect of a one-unit rise in that partial sum. For a decrease, reverse the sign.")
  r$tables <- append(r$tables,
    list("Asymmetry tests" = tbl(
      data.frame(Variable = S$Variable, Horizon = S$Horizon,
        Wald = ifelse(is.na(S$stat), "", num(S$stat)), `p-value` = pnum(S$p), Result = S$Result,
        check.names = FALSE),
      "The null hypothesis is symmetry.")),
    2)
  r$tables[[1]]$note <- paste(r$tables[[1]]$note,
    "k counts the positive and negative parts separately.")
  r$plots <- c(plots, r$plots)
  r$raw <- list(ardl = a, sym = S)
  r
}

lag_mat <- function(M, p) {
  n <- nrow(M)
  do.call(cbind,
    lapply(1:p, function(l) {
      z <- M[(p + 1 - l):(n - l), , drop = FALSE]
      colnames(z) <- paste0(colnames(M), ".l", l)
      z
    }))
}
pick_var_lag <- function(D, max_lag, criterion, type = "const") {
  max_lag <- min(max_lag, floor((nrow(D) - 10) / (ncol(D) + 1)))
  if (max_lag < 1) stop2("The sample is too small for this many variables.")
  s <- vars::VARselect(D, lag.max = max_lag, type = type)$selection
  as.integer(s[[c(BIC = "SC(n)", AIC = "AIC(n)", HQ = "HQ(n)")[[criterion]]]])
}

#' Granger causality, standard or Toda-Yamamoto
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Method to use. The first choice is the default.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param d_max Extra lags for Toda-Yamamoto (the highest order of integration).
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_granger(dk, c("LRM", "LRY"))
#' @export
cm_granger <- function(x, vars, method = c("toda", "standard"),
  max_lag = c("1" = 3, "4" = 6, "12" = 12)[[as.character(x$freq)]],
  criterion = c("BIC", "AIC", "HQ"), d_max = 1, skip_extrapolated = TRUE) {
  method <- match.arg(method)
  criterion <- match.arg(criterion)
  if (length(vars) < 2) stop2("Choose at least two variables.")
  f <- ts_frame(x, vars, skip_extrapolated)
  D <- as.matrix(f$d)
  p <- pick_var_lag(D, max_lag, criterion)
  d <- if (method == "toda") as.integer(d_max) else 0L
  P <- p + d
  Y <- D[-seq_len(P), , drop = FALSE]
  Z <- cbind(Constant = 1, lag_mat(D, P))
  if (nrow(Z) - ncol(Z) < 8) stop2("Too few observations for this many variables and lags.")
  out <- do.call(rbind,
    lapply(vars, function(e) {
      m <- stats::lm(Y[, e] ~ Z - 1)
      b <- coef(m)
      V <- stats::vcov(m)
      do.call(rbind,
        lapply(setdiff(vars, e), function(c0) {
          i <- match(paste0(c0, ".l", 1:p), colnames(Z))
          R <- diag(length(b))[i, , drop = FALSE]
          w <- wald(R, b, V)
          data.frame(Cause = c0, Effect = e, Chi_sq = w[[1]], df = p, p = w[[2]])
        }))
    }))
  s <- out[out$p < .05,]
  un <- if (method == "standard") order_warning(x, vars, c("I(1)", "I(2) or higher"),
    "Standard Granger tests are then unreliable. Use Toda-Yamamoto.")
  ang <- seq_along(vars) / length(vars) * 2 * pi
  new_result(if (method == "toda") "Toda-Yamamoto causality tests" else "Granger causality tests",
    c(
      if (nrow(s)) paste0("At the 5% level: ",
        paste(s$Cause, "helps predict", s$Effect, collapse = "; "), ".") else
        "No variable helps predict another at the 5% level.",
      "Granger causality means that past values improve prediction. It does not prove an economic cause."),
    c(f$warn, un,
      if (nrow(Y) / ncol(Z) < 5) "The sample is small for this many lags, so the tests have low power."),
    list("Causality tests" = tbl(
      data.frame(Cause = out$Cause, Effect = out$Effect,
        `Chi-square` = paste0(num(out$Chi_sq), stars(out$p)), df = out$df, `p-value` = pnum(out$p),
        Conclusion = ifelse(out$p < .05, "Causality", "None"), check.names = FALSE),
      paste0("Lags = ", p, " (", criterion, ")",
        if (d) paste0(" plus ", d, " extra lag(s) that are not tested"), ". ", STAR_NOTE))),
    list("Causality map" = if (nrow(s)) net_plot(s$Cause, s$Effect, rep(1, nrow(s)), vars)),
    sample = f$sample, raw = list(tests = out, p = p))
}

#' VAR model with impulse responses, variance decomposition and causality
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Variables in causal order: the first can affect the others within the same period.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param trend Include a time trend? For the Johansen test: the form of the trend.
#' @param horizon Number of periods ahead.
#' @param runs Number of bootstrap repetitions.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_var <- function(x, vars, max_lag = c("1" = 3, "4" = 6, "12" = 12)[[as.character(x$freq)]],
  criterion = c("BIC", "AIC", "HQ"), trend = FALSE, horizon = 10, runs = 300,
  skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  criterion <- match.arg(criterion)
  if (length(vars) < 2) stop2("Choose at least two variables.")
  if (length(vars) > 7) stop2("Please use at most seven variables.")
  f <- ts_frame(x, vars, skip_extrapolated, 25)
  D <- f$d
  ty <- if (trend) "both" else "const"
  p <- pick_var_lag(D, max_lag, criterion, ty)
  m <- do.call(vars::VAR, list(y = D, p = p, type = ty))
  rt <- vars::roots(m)
  st <- all(rt < 1)
  pt <- vars::serial.test(m, lags.bg = 2, type = "BG")$serial
  ir <- vars::irf(m, n.ahead = horizon, ortho = TRUE, boot = TRUE, runs = runs, seed = the$seed)
  fe <- vars::fevd(m, n.ahead = horizon)
  cf <- do.call(rbind,
    lapply(vars, function(v) {
      s <- summary(m$varresult[[v]])$coefficients
      data.frame(Equation = v, Term = nice_term(sub("^const$", "Constant", rownames(s))),
        Coefficient = paste0(num(s[, 1], 4), stars(s[, 4])), `Std. error` = num(s[, 2], 4),
        `p-value` = pnum(s[, 4]), check.names = FALSE, row.names = NULL)
    }))
  h <- unique(c(1, 5, horizon))
  h <- h[h <= horizon]
  fd <- do.call(rbind,
    lapply(vars,
      function(v) data.frame(Variable = v, Horizon = h,
        matrix(num(100 * fe[[v]][h,], 1), length(h), dimnames = list(NULL, vars)),
        check.names = FALSE)))
  new_result(paste0("VAR(", p, ") model"),
    c(
      paste0("The VAR has ", p, " lag(s), chosen by ", criterion, ", and ", f$n - p,
        " observations. ",
        if (st) "All roots lie inside the unit circle, so the model is stable." else
          "Some roots lie outside the unit circle, so the model is unstable."),
      paste0("At horizon ", horizon, ", shocks from other variables explain ",
        paste0(
          vapply(vars, function(v) paste0(round(100 * (1 - fe[[v]][horizon, v])), "% of ", v), ""),
          collapse = ", "),
        ".")),
    c(f$warn, if (!st) "The model is unstable. Do not interpret the impulse responses.",
      if (pt$p.value < .05) "Residuals are serially correlated. Try more lags.",
      order_warning(x, vars, c("I(1)", "I(2) or higher"),
        "Use differences, or a VECM if the variables are cointegrated (Johansen test)."),
      "Impulse responses depend on the order of the variables. Put the most exogenous first, and check another order."),
    list(
      "Variance decomposition (%)" = tbl(fd,
        "Cholesky decomposition in the order chosen. Each row adds to 100."),
      "Model checks" = tbl(data.frame(
        Check = c("Largest root", "Serial correlation (Breusch-Godfrey, 2 lags)"),
        Statistic = c(num(max(rt)), num(pt$statistic)), `p-value` = c("", pnum(pt$p.value)),
        Result = c(if (st) "Pass" else "Problem", if (pt$p.value > .05) "Pass" else "Problem"),
        check.names = FALSE)),
      "Coefficients" = tbl(cf, STAR_NOTE)),
    list("Impulse responses" = irf_plot(ir, vars), "Variance decomposition" = fevd_plot(fe, vars)),
    sample = f$sample, raw = list(model = m, irf = ir, p = p))
}

#' Johansen cointegration test and vector error correction model
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param trend Include a time trend? For the Johansen test: the form of the trend.
#' @param rank Number of long-run relations. NULL lets the test decide.
#' @param horizon Number of periods ahead.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_johansen(dk, c("LRM", "LRY"))
#' @export
cm_johansen <- function(x, vars, max_lag = c("1" = 3, "4" = 6, "12" = 12)[[as.character(x$freq)]],
  criterion = c("BIC", "AIC", "HQ"), trend = c("none", "const", "trend"), rank = NULL, horizon = 10,
  skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  criterion <- match.arg(criterion)
  trend <- match.arg(trend)
  if (length(vars) < 2) stop2("Choose at least two variables.")
  f <- ts_frame(x, vars, skip_extrapolated, 25)
  D <- f$d
  k <- length(vars)
  K <- max(2L, pick_var_lag(D, max_lag, criterion))
  J <- lapply(c("trace", "eigen"),
    function(t) urca::ca.jo(D, type = t, ecdet = trend, K = K, spec = "transitory"))
  g <- function(j) {
    i <- k:1
    data.frame(r = 0:(k - 1), stat = j@teststat[i], cv = j@cval[i, "5pct"])
  }
  TT <- g(J[[1]])
  E <- g(J[[2]])
  rk <- function(d) {
    h <- which(d$stat < d$cv)
    if (length(h)) d$r[h[1]] else k
  }
  r0 <- rk(TT)
  r <- if (is.null(rank) || is.na(rank)) r0 else as.integer(rank)
  tb <- data.frame(`Null: rank at most` = as.character(TT$r), Trace = num(TT$stat),
    `5% critical` = num(TT$cv), `Maximum eigenvalue` = num(E$stat), `5% critical ` = num(E$cv),
    check.names = FALSE)
  tabs <- list("Johansen tests" = tbl(tb,
    paste0("Lags in levels = ", K, " (", criterion,
      ", at least 2). Critical values from Osterwald-Lenum (1992). Reject when the statistic is above the critical value.")))
  tx <- paste0("The trace test points to ",
    if (r0 == 0) "no cointegrating relationship" else if (r0 == k) "full rank, which suggests that all variables are stationary in levels" else
      paste0(r0, " cointegrating relationship(s)"),
    " at the 5% level; the maximum eigenvalue test points to rank ", rk(E), ".")
  w <- c(f$warn, if (rk(E) != r0) "The two tests disagree on the rank. The trace test is used.",
    if (f$n / (k * K) < 10) "The sample is small, and the Johansen test then finds cointegration too often.")
  pl <- list()
  ce <- NULL
  if (r > 0 && r < k) {
    v <- urca::cajorls(J[[1]], r = r)
    b <- v$beta
    S <- summary(v$rlm)
    if (k == 1) S <- list(S)
    a <- do.call(rbind,
      lapply(seq_along(S), function(i) {
        q <- S[[i]]$coefficients
        q <- q[grepl("^ect", rownames(q)), , drop = FALSE]
        data.frame(Equation = paste0("D.", vars[i]), Term = toupper(rownames(q)),
          Coefficient = q[, 1], se = q[, 2], t = q[, 3], p = q[, 4])
      }))
    tabs[["Cointegrating vectors"]] <- tbl(
      data.frame(Variable = sub("\\.l1$", "", rownames(b)),
        matrix(num(b, 4), nrow(b), dimnames = list(NULL, paste("Vector", seq_len(r)))),
        check.names = FALSE),
      "Normalised on the first variable(s). To read a vector as an equation, move the other terms to the right and reverse their signs.")
    tabs[["Speed of adjustment"]] <- tbl(
      data.frame(Equation = a$Equation, Term = a$Term,
        Coefficient = paste0(num(a$Coefficient, 4), stars(a$p)), `Std. error` = num(a$se, 4),
        `t-statistic` = num(a$t), `p-value` = pnum(a$p), check.names = FALSE),
      STAR_NOTE)
    s <- a[a$p < .05,]
    tx <- c(tx,
      if (nrow(s)) paste0("Variables that adjust to the long-run relationship: ",
        paste(unique(sub("^D\\.", "", s$Equation)), collapse = ", "), ".") else
        "No variable adjusts significantly to the long-run relationship.")
    vv <- vars::vec2var(J[[1]], r = r)
    ir <- tryCatch(vars::irf(vv, n.ahead = horizon, boot = TRUE, runs = 200, seed = the$seed),
      error = function(e) tryCatch(vars::irf(vv, n.ahead = horizon, boot = FALSE),
        error = function(e) NULL))
    if (!is.null(ir)) pl[["Impulse responses (VECM)"]] <- irf_plot(ir, vars)
  }
  new_result("Johansen cointegration test", tx, w, tabs, pl, sample = f$sample,
    verdict = if (r0 > 0 && r0 < k) "good" else "warn",
    raw = list(trace = TT, eigen = E, K = K, rank = r0))
}

#' Structural breaks: Zivot-Andrews unit root test and Bai-Perron multiple breaks
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param model Model to estimate. The first choice is the default.
#' @param max_breaks Largest number of breaks.
#' @param trim Smallest share of the sample between breaks.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_breaks <- function(x, y, xvars = character(), model = c("both", "intercept", "trend"),
  max_breaks = 5, trim = 0.15, skip_extrapolated = TRUE) {
  model <- match.arg(model)
  roles(y, xvars)
  f <- ts_frame(x, c(y, xvars), skip_extrapolated, 25)
  z <- f$d[[y]]
  n <- f$n
  lg <- adf_lag(z, TRUE, c("1" = 2, "4" = 4, "12" = 12)[[as.character(f$freq)]], "BIC")
  za <- urca::ur.za(z, model = model, lag = lg)
  hit <- za@teststat < za@cval
  d <- f$d
  fm <- if (length(xvars)) stats::reformulate(xvars, y) else stats::reformulate("1", y)
  k <- length(xvars) + 1
  if (floor(trim * n) <= k) stop2("Segments are too short for this many variables. Use fewer variables or a larger minimum segment.")
  bp <- strucchange::breakpoints(fm, data = d, h = trim,
    breaks = min(max_breaks, floor(1 / trim) - 1))
  b <- bp$breakpoints
  nb <- if (all(is.na(b))) 0 else length(b)
  sup <- strucchange::sctest(strucchange::Fstats(fm, data = d, from = trim), type = "supF")
  ci <- if (nb) tryCatch(suppressWarnings(stats::confint(bp)$confint), error = function(e) NULL)
  seg <- if (nb) strucchange::breakfactor(bp) else factor(rep("segment1", n))
  P <- numeric(n)
  for (s in levels(seg)) {
    i <- seg == s
    P[i] <- fitted(stats::lm(fm, d[i, , drop = FALSE]))
  }
  lab <- function(i) ifelse(is.na(i) | i < 1 | i > n, "outside sample", f$lab[pmin(pmax(i, 1), n)])
  g <- line_plot(
    data.frame(t = rep(f$t, 2), y = c(z, P), s = rep(c(y, "Fitted within regimes"), each = n)), y) +
    axis_of(f)
  if (nb) g <- g + ggplot2::geom_vline(xintercept = f$t[b], colour = "grey55", linewidth = .4)
  tabs <- list(
    "Zivot-Andrews unit root test with one break" = tbl(
      data.frame(Statistic = num(za@teststat), `1%` = num(za@cval[1]), `5%` = num(za@cval[2]),
        `10%` = num(za@cval[3]), `Break after` = f$lab[za@bpoint], Lags = lg, check.names = FALSE),
      paste0("The null is a unit root without a break. Break in ",
        c(both = "level and trend", intercept = "level", trend = "trend")[[model]],
        ". Reject when the statistic is below the critical value.")),
    "Bai-Perron breaks" = tbl(
      if (nb) data.frame(Break = as.character(seq_len(nb)),
        `Last period before the break` = f$lab[b],
        `95% interval` = if (is.null(ci)) "not available" else {
          q <- paste(lab(ci[, 1]), "to", lab(ci[, 3]))
          ifelse(q == "outside sample to outside sample", "too wide to be useful", q)
        },
        check.names = FALSE) else data.frame(Break = "None", Conclusion = "BIC selects no break"),
      paste0("Breaks in ", if (length(xvars)) "the regression coefficients" else "the mean",
        ", number chosen by BIC. Andrews sup-F = ", num(sup$statistic), " (p = ", pnum(sup$p.value),
        ").")))
  new_result(paste("Structural breaks in", y),
    c(
      if (nb) paste0("Bai-Perron finds ", nb, " break(s) in ",
        if (length(xvars)) "the relationship" else "the mean", ", after ",
        paste(f$lab[b], collapse = ", "), ".") else "Bai-Perron finds no break.",
      paste0("Zivot-Andrews ",
        if (hit[2]) paste0("rejects a unit root at 5%: ", y, " is stationary around a break after ") else
          "does not reject a unit root at 5%, even allowing for a break after ",
        f$lab[za@bpoint], ".")),
    c(f$warn,
      if (!length(xvars) && !is.null(order_warning(x, y, c("I(1)", "I(2) or higher"), ""))) paste0(
        y,
        " has a unit root. Break tests on the mean of such a series find too many breaks. Test growth rates or a cointegrated regression instead.")),
    tabs, list("Series and regimes" = g), sample = f$sample, raw = list(za = za, bp = bp))
}

#' Quantile regression
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param taus Quantiles, between 0 and 1.
#' @param runs Number of bootstrap repetitions.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_quantile <- function(x, y, xvars, taus = c(.1, .25, .5, .75, .9), runs = 500,
  skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  taus <- sort(unique(taus))
  if (!length(taus) || anyNA(taus) || any(taus <= 0 | taus >= 1)) stop2(
    "Quantiles must lie between 0 and 1, for example 0.1, 0.5, 0.9.")
  pan <- is_panel(x)
  if (pan) {
    p <- panel_frame(x, c(y, xvars), skip_extrapolated)
    d <- p$d
    smp <- p$sample
    w0 <- p$warn
    u <- d$.u
  } else {
    f <- ts_frame(x, c(y, xvars), skip_extrapolated, 30)
    d <- f$d
    smp <- f$sample
    w0 <- f$warn
  }
  X <- function(d) cbind(1, as.matrix(d[, xvars, drop = FALSE]))
  if (pan) {
    # Canay (2011): remove unit effects estimated at the mean
    strip <- function(d) {
      dm <- function(v) v - stats::ave(v, d$.u)
      b <- lm.fit(as.matrix(as.data.frame(lapply(d[xvars], dm))), dm(d[[y]]))$coefficients
      r <- d[[y]] - as.matrix(d[xvars]) %*% b
      d[[y]] - stats::ave(drop(r), d$.u) + mean(r)
    }
  }
  est <- function(d) {
    Y <- if (pan) strip(d) else d[[y]]
    vapply(taus, function(q) suppressWarnings(quantreg::rq.fit.br(X(d), Y, tau = q))$coefficients,
      numeric(length(xvars) + 1))
  }
  B <- est(d)
  fixed_seed()
  bs <- if (pan) {
    ix <- split(seq_along(u), u)
    function() {
      s <- sample(length(ix), replace = TRUE)
      z <- d[unlist(ix[s]),]
      z$.u <- rep(seq_along(s), lengths(ix[s]))
      z
    }
  } else function() d[sample(nrow(d), replace = TRUE),]
  A <- replicate(runs, tryCatch(est(bs()), error = function(e) B * NA))
  se <- apply(A, 1:2, sd, na.rm = TRUE)
  tm <- c("Constant", xvars)
  long <- do.call(rbind,
    lapply(seq_along(taus),
      function(j) data.frame(Tau = taus[j], Term = tm, Coefficient = B[, j], Std_error = se[, j])))
  long$t_value <- long$Coefficient / long$Std_error
  long$p_value <- 2 * stats::pnorm(-abs(long$t_value))
  wide <- data.frame(Variable = as.vector(rbind(tm, "")), check.names = FALSE)
  for (q in taus) {
    s <- long[long$Tau == q,]
    wide[[paste0("Q", 100 * q)]] <- as.vector(
      rbind(paste0(num(s$Coefficient, 4), stars(s$p_value)), paste0("(", num(s$Std_error, 4), ")")))
  }
  ols <- if (pan) NULL else coef(stats::lm(stats::reformulate(xvars, y), d))
  eq <- NULL
  if (length(taus) > 1) eq <- do.call(rbind,
    lapply(xvars, function(v) {
      i <- match(v, tm)
      dd <- B[i, length(taus)] - B[i, 1]
      s <- sd(A[i, length(taus),] - A[i, 1,], na.rm = TRUE)
      data.frame(Variable = v, diff = dd, p = 2 * stats::pnorm(-abs(dd / s)))
    }))
  G <- long[long$Term != "Constant",]
  G$Term <- factor(G$Term, xvars)
  g <- if (length(taus) > 2) ggplot2::ggplot(G, ggplot2::aes(.data$Tau, .data$Coefficient)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$Coefficient - 1.96 * .data$Std_error,
        ymax = .data$Coefficient + 1.96 * .data$Std_error),
      fill = PAL[1], alpha = .15) + ggplot2::geom_line(colour = PAL[1], linewidth = .8) +
    ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::facet_wrap(~Term, scales = "free_y") +
    theme_cm() + ggplot2::labs(x = "Quantile", y = "Coefficient")
  if (!is.null(g) && !pan) g <- g + ggplot2::geom_hline(
    data = data.frame(Term = factor(xvars, xvars), o = ols[xvars]),
    ggplot2::aes(yintercept = .data$o), colour = PAL[2], linewidth = .7)
  md <- long[long$Tau == taus[which.min(abs(taus - .5))],]
  new_result(paste0(if (pan) "Panel quantile regression for " else "Quantile regression for ", y),
    c(effect_text(md, y, xvars, paste0("At the ", 100 * md$Tau[1], "th percentile, ")),
      if (!is.null(eq)) vapply(seq_len(nrow(eq)),
        function(i) paste0("The effect of ", eq$Variable[i],
          if (eq$p[i] < .05) " differs" else " does not differ significantly",
          " between the lowest and highest quantile (p = ", pnum(eq$p[i]), ")."),
        "")),
    c(w0,
      if (!pan) order_warning(x, c(y, xvars), c("I(1)", "I(2) or higher"),
        "Quantile regression in levels can then be spurious. Use returns or growth rates."),
      if (nrow(d) * min(taus, 1 - taus) < 10) "Fewer than about 10 observations lie beyond the most extreme quantile, so its estimate is unreliable."),
    list("Quantile regression" = tbl(wide,
      paste0(STAR_NOTE, " Bootstrap standard errors in parentheses (", runs, " replications",
        if (pan) ", resampling whole units", "). N = ", nrow(d), ".",
        if (pan) " Unit effects removed with the Canay (2011) two-step method."))),
    list("Coefficients across quantiles" = g), transform(md[, -1], row.names = NULL),
    c(Observations = nrow(d)), y, smp, raw = list(long = long, ols = ols, eq = eq))
}

#' Quantile-on-quantile regression (Sim and Zhou, 2015)
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvar Name of the explanatory variable.
#' @param bandwidth Bandwidth of the kernel.
#' @param step Distance between quantiles.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_qq <- function(x, y, xvar, bandwidth = 0.05, step = 0.05, skip_extrapolated = TRUE) {
  roles(y, xvar)
  if (length(xvar) != 1) stop2("Choose one explanatory variable.")
  if (is.na(bandwidth) || bandwidth <= 0 || bandwidth > .5) stop2(
    "The bandwidth must be above 0 and at most 0.5.")
  if (is.na(step) || step < .02 || step > .25) stop2(
    "The quantile step must be between 0.02 and 0.25.")
  f <- ts_frame(x, c(y, xvar), skip_extrapolated, 50)
  Y <- f$d[[y]]
  X <- f$d[[xvar]]
  q <- round(seq(step, 1 - step + 1e-9, step), 4)
  Fn <- rank(X, ties.method = "max") / f$n
  L <- lapply(q, function(tau) {
    xc <- X - quantile(X, tau, names = FALSE)
    w <- stats::dnorm((Fn - tau) / bandwidth)
    w <- w / max(w)
    k <- w > 1e-8
    Z <- cbind(1, xc)[k,] * w[k]
    vapply(q,
      function(th) suppressWarnings(quantreg::rq.fit.br(Z, Y[k] * w[k], tau = th))$coefficients,
      c(0, 0))
  })
  S <- vapply(L, function(m) m[2,], numeric(length(q)))
  dimnames(S) <- list(q, q)
  qr1 <- vapply(q,
    function(th) suppressWarnings(quantreg::rq.fit.br(cbind(1, X), Y, tau = th))$coefficients[2], 1)
  av <- rowMeans(S)
  cr <- cor(av, qr1)
  G <- expand.grid(theta = q, tau = q)
  G$b <- as.vector(S)
  lim <- max(abs(quantile(G$b, c(.01, .99))))
  hm <- ggplot2::ggplot(G,
    ggplot2::aes(.data$tau, .data$theta, fill = pmax(pmin(.data$b, lim), -lim))) +
    ggplot2::geom_raster() + div_scale(lim, "Slope") + ggplot2::coord_equal(expand = FALSE) +
    theme_cm() + ggplot2::theme(legend.title = ggplot2::element_text(), legend.position = "right") +
    ggplot2::labs(x = paste("Quantiles of", xvar), y = paste("Quantiles of", y))
  mx <- which(S == max(S), arr.ind = TRUE)[1,]
  mn <- which(S == min(S), arr.ind = TRUE)[1,]
  pick <- q[vapply(c(.1, .25, .5, .75, .9), function(v) which.min(abs(q - v)), 1L)]
  pk <- match(unique(pick), q)
  new_result(paste("Quantile-on-quantile regression:", y, "on", xvar),
    c(
      paste0("The effect of ", xvar, " on ", y, " ranges from ", num(min(S)), " to ", num(max(S)),
        ". It is highest when ", xvar, " is at its ", 100 * q[mx[2]], "th percentile and ", y,
        " at its ", 100 * q[mx[1]], "th percentile, and lowest when they are at the ",
        100 * q[mn[2]], "th and ", 100 * q[mn[1]], "th."),
      paste0("Slopes are positive in ", round(100 * mean(S > 0)), "% of quantile pairs."),
      paste0("Averaged over the quantiles of ", xvar, ", the results ",
        if (cr > .8) "follow" else "differ from", " ordinary quantile regression (correlation ",
        num(cr, 2), ")",
        if (cr > .8) ", which supports the estimates." else ". Check the bandwidth.")),
    c(f$warn,
      order_warning(x, c(y, xvar), c("I(1)", "I(2) or higher"), "Use returns or growth rates."),
      if (f$n * bandwidth < 20) paste0("Each local estimate uses few observations (sample ", f$n,
        ", bandwidth ", bandwidth, "). Use a larger bandwidth or more data."),
      "These are point estimates without confidence bands. Try bandwidths of 0.03, 0.05 and 0.10 to check that the pattern holds."),
    list("Slopes at selected quantiles" = tbl(
      data.frame(Quantile = paste0(y, " Q", 100 * q[pk]),
        matrix(num(S[pk, pk]), length(pk), dimnames = list(NULL, paste0(xvar, " Q", 100 * q[pk]))),
        check.names = FALSE),
      paste0("Gaussian kernel, bandwidth ", bandwidth, ". N = ", f$n, "."))),
    list("Quantile-on-quantile slopes" = hm,
      "Check against quantile regression" = line_plot(
        data.frame(t = rep(q, 2), y = c(av, qr1),
          s = rep(c("QQ, averaged", "Quantile regression"), each = length(q))),
        "Slope") + ggplot2::labs(x = paste("Quantiles of", y))),
    sample = f$sample, raw = list(slopes = S, qr = qr1))
}
