# ---------------------------------------------------------------------------
# Local projections and dynamic conditional correlations
# ---------------------------------------------------------------------------
#' Local projections (Jorda, 2005) for one series or a panel
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param shock Name of the shock variable.
#' @param controls Names of the control variables.
#' @param lags Number of lags.
#' @param horizon Number of periods ahead.
#' @param cumulative Show cumulative responses?
#' @param scale Response to one unit or one standard deviation.
#' @param time_effects Include period effects?
#' @param trend Include a time trend?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_local_projections <- function(x, y, shock, controls = character(), lags = 2, horizon = 8,
  cumulative = FALSE, scale = c("unit", "sd"), time_effects = FALSE, trend = FALSE,
  skip_extrapolated = TRUE) {
  scale <- match.arg(scale)
  roles(y, shock, controls)
  if (!nzchar(shock)) stop2("Choose the shock variable.")
  vs <- c(y, shock, controls)
  pan <- is_panel(x)
  lags <- as.integer(lags)
  horizon <- as.integer(horizon)
  if (is.null(x$time)) stop2("This method needs a time column.")
  if (pan) {
    p <- panel_frame(x, vs, skip_extrapolated, 40)
    D <- as.matrix(x$data[vs])
    if (skip_extrapolated) D[rowSums(as.matrix(x$flags[vs]) == 2) > 0,] <- NA
    id <- match(x$ent, units_of(x))
    TT <- n_periods(x)
    smp <- p$sample
    wrn <- p$warn
  } else {
    f <- ts_frame(x, vs, skip_extrapolated, 30)
    D <- as.matrix(f$d)
    TT <- nrow(D)
    id <- rep(1, TT)
    smp <- f$sample
    wrn <- f$warn
  }
  by <- function(v, fn) unlist(lapply(split(v, id), fn), use.names = FALSE)
  L <- function(v, j) by(v, function(z) lagv(z, j))
  tm <- rep(seq_len(TT), max(id))
  X <- cbind(D[, shock], if (length(controls)) D[, controls],
    if (lags) do.call(cbind,
      lapply(1:lags, function(j) vapply(vs, function(v) L(D[, v], j), numeric(nrow(D))))))
  y1 <- L(D[, y], 1)
  s <- if (scale == "sd") sd(D[, shock], na.rm = TRUE) else 1
  R <- lapply(0:horizon, function(h) {
    Y <- L(D[, y], -h) - if (cumulative) y1 else 0
    ok <- complete.cases(Y, X)
    Z <- X[ok, , drop = FALSE]
    Yo <- Y[ok]
    n <- length(Yo)
    if (pan) {
      g <- id[ok]
      keep <- g %in% which(tabulate(g, max(id)) > 1)
      Z <- Z[keep, , drop = FALSE]
      Yo <- Yo[keep]
      g <- g[keep]
      if (time_effects) {
        tt <- factor(tm[ok][keep])
        if (nlevels(tt) > 1) Z <- cbind(Z, stats::model.matrix(~tt)[, -1])
      }
      dm <- function(v) v - stats::ave(v, g)
      Z <- apply(Z, 2, dm)
      Yo <- dm(Yo)
      q <- qr(Z)
      if (length(Yo) < ncol(Z) + max(g) + 5) return(NULL)
      if (abs(qr.R(q)[1, 1]) < 1e-9) return(NULL)
      r <- q$rank
      Z <- Z[, sort(q$pivot[1:r]), drop = FALSE]
      m <- lm.fit(Z, Yo)
      G <- length(unique(g))
      n <- length(Yo)
      M <- rowsum(Z * m$residuals, g)
      Bd <- chol2inv(m$qr$qr)
      V <- Bd %*% crossprod(M) %*% Bd * G / (G - 1) * (n - 1) / (n - r)
      c(m$coefficients[1], sqrt(V[1, 1]), n, G - 1)
    } else {
      if (trend) Z <- cbind(Z, tm[ok])
      if (n < ncol(Z) + 10) return(NULL)
      m <- stats::lm(Yo ~ Z)
      if (anyNA(coef(m))) return(NULL)
      V <- sandwich::NeweyWest(m, lag = h + 1, prewhite = FALSE, adjust = TRUE)
      c(coef(m)[2], sqrt(V[2, 2]), n, n - ncol(Z) - 1)
    }
  })
  ok <- !vapply(R, is.null, TRUE)
  if (!ok[1]) stop2("Too few observations for this many lags and controls.")
  last <- if (all(ok)) length(ok) else which(!ok)[1] - 1
  A <- do.call(rbind, R[1:last])
  h <- 0:(last - 1)
  b <- A[, 1] * s
  se <- A[, 2] * s
  pv <- 2 * pt(-abs(b / se), A[, 4])
  cv <- stats::qt(.975, A[, 4])
  G <- data.frame(h = h, b = b, lo = b - cv * se, hi = b + cv * se,
    lo2 = b - stats::qt(.95, A[, 4]) * se, hi2 = b + stats::qt(.95, A[, 4]) * se)
  sig <- pv < .05
  pk <- which.max(abs(b))
  un <- if (scale == "sd") "One standard deviation" else "One unit"
  unr <- if (!pan) order_warning(x, setdiff(vs, NULL), c("I(1)", "I(2) or higher"),
    if (cumulative) "Check that the shock is a change or a surprise, not a trending level." else
      "Consider the cumulative response, and use a shock that is a change or a surprise.")
  new_result(paste0("Local projections: response of ", y, " to ", shock),
    c(
      paste0(un, " more of ", shock, " is followed by the largest change in ", y, " after ", h[pk],
        " period(s): ", signif(b[pk], 3), if (sig[pk]) "." else ", which is not significant at 5%."),
      if (any(sig)) paste0("The response is significant at 5% at horizon(s) ",
        paste(h[sig], collapse = ", "), ".") else "The response is not significant at any horizon.",
      if (cumulative) "The response is the total change since the period before the shock."),
    c(wrn, unr,
      if (last <= horizon) paste0("Only ", last - 1,
        " periods ahead could be estimated with this sample."),
      if (pan && length(unique(id)) < 30) paste0("Only ", length(unique(id)),
        " units. Clustered standard errors need about 30 or more."),
      if (pan && TT < 20) "With few periods, unit effects and lags of the dependent variable cause some bias.",
      "The result shows cause and effect only if the shock is unexpected and not driven by the dependent variable."),
    list("Response by horizon" = tbl(
      data.frame(`Periods ahead` = as.character(h), Response = paste0(num(b, 4), stars(pv)),
        `Std. error` = num(se, 4), `p-value` = pnum(pv), `Lower 95%` = num(G$lo, 4),
        `Upper 95%` = num(G$hi, 4), N = as.character(A[, 3]), check.names = FALSE),
      paste0(STAR_NOTE, " One regression per horizon, with ", lags, " lag(s) of ",
        paste(vs, collapse = ", "), ". ",
        if (pan) paste0("Unit effects", if (time_effects) " and time effects",
          "; standard errors clustered by unit.") else
          "Newey-West standard errors with one more lag than the horizon."))),
    list("Impulse response" = ggplot2::ggplot(G, ggplot2::aes(.data$h, .data$b)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = PAL[1],
          alpha = .13) + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo2, ymax = .data$hi2),
            fill = PAL[1], alpha = .15) + ggplot2::geom_line(colour = PAL[1], linewidth = .9) +
        ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::scale_x_continuous(
          breaks = function(l) unique(round(pretty(l, 6)))) + theme_cm() + ggplot2::labs(
            x = "Periods after the shock",
            y = paste0("Response of ", y, if (cumulative) " (cumulative)"),
            caption = "Shaded: 90% and 95% intervals")),
    data.frame(Term = paste0("h = ", h), Coefficient = b, Std_error = se, t_value = b / se,
      p_value = pv),
    c(Observations = A[1, 3]), y, smp, raw = list(table = A, h = h))
}

#' DCC-GARCH: correlations that change over time, hedge ratios and portfolio weights
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the return series, two to eight.
#' @param model Volatility model for each series.
#' @param ar Number of autoregressive terms in the mean.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_dcc <- function(x, vars, model = c("garch", "gjr"), ar = 0, skip_extrapolated = TRUE) {
  model <- match.arg(model)
  need_pkg(OPTIONAL$`DCC-GARCH`, "DCC-GARCH")
  if (length(vars) < 2) stop2("Choose at least two variables.")
  if (length(vars) > 8) stop2("Please use at most eight variables.")
  f <- ts_frame(x, vars, skip_extrapolated, 200)
  k <- length(vars)
  D <- f$d[vars]
  ar <- as.integer(ar)
  n <- f$n
  ms <- rugarch::multispec(replicate(k, garch_spec(model, "normal", ar)))
  sp <- rmgarch::dccspec(ms, dccOrder = c(1, 1), distribution = "mvnorm")
  u <- tryCatch(hush(rmgarch::dccfit(sp, D)),
    error = function(e) stop2("The model could not be estimated for these series: ",
      conditionMessage(e)))
  if (u@mfit$convergence != 0) stop2(
    "The model did not converge. Use other series or a longer sample.")
  mc <- u@mfit$matcoef
  H <- unname(as.matrix(rugarch::sigma(u)))^2
  E <- unname(as.matrix(rugarch::residuals(u)))
  RR <- rmgarch::rcor(u)
  j2 <- mc[c("[Joint]dcca1", "[Joint]dccb1"), , drop = FALSE]
  p <- unname(j2[, 1])
  cf <- data.frame(Term = c("DCC alpha (news)", "DCC beta (persistence)"), Coefficient = p,
    Std_error = unname(j2[, 2]), t_value = unname(j2[, 3]), p_value = unname(j2[, 4]))
  pr <- which(upper.tri(diag(k)), arr.ind = TRUE)
  off <- seq_len(nrow(pr))
  R <- vapply(off, function(m) RR[pr[m, 1], pr[m, 2],], numeric(n))
  nm <- paste(vars[pr[, 1]], "and", vars[pr[, 2]])
  ft <- f
  ft$t <- utils::tail(f$t, n)
  ft$lab <- utils::tail(f$lab, n)
  up <- function(v, w) unname(mc[paste0("[", v, "].", w), 1])
  pn <- c("omega", "alpha1", "beta1", if (model == "gjr") "gamma1")
  gm <- t(vapply(vars, function(v) up(v, pn), numeric(length(pn))))
  gt <- data.frame(Variable = vars, apply(gm, 2, num, 4) |> matrix(k),
    Persistence = num(gm[, 2] + gm[, 3] + if (model == "gjr") gm[, 4] / 2 else 0))
  names(gt)[1 + seq_along(pn)] <- c("Omega", "Alpha", "Beta", if (model == "gjr") "Gamma")
  ST <- do.call(rbind,
    lapply(seq_along(off), function(m) {
      i <- pr[m, 1]
      j <- pr[m, 2]
      hij <- R[, m] * sqrt(H[, i] * H[, j])
      w <- pmin(pmax((H[, j] - hij) / (H[, i] - 2 * hij + H[, j]), 0), 1)
      b <- hij / H[, j]
      e <- E[, c(i, j)]
      po <- w * e[, 1] + (1 - w) * e[, 2]
      he <- e[, 1] - b * e[, 2]
      data.frame(Pair = nm[m], w = mean(w), hp = 1 - var(po) / var(e[, 1]), b = mean(b),
        hh = 1 - var(he) / var(e[, 1]))
    }))
  C <- data.frame(Pair = nm, Average = num(colMeans(R)), Lowest = num(apply(R, 2, min)),
    Highest = num(apply(R, 2, max)), `Last period` = num(R[n,]), check.names = FALSE)
  pers <- sum(p)
  D <- do.call(rbind,
    lapply(seq_along(off), function(m) data.frame(t = ft$t, y = R[, m], s = nm[m])))
  D$s <- factor(D$s, nm)
  mx <- which.max(colMeans(R))
  rg <- which.max(apply(R, 2, function(z) diff(range(z))))
  chg <- !is.na(cf$p_value[1]) && cf$p_value[1] < .05
  P <- list(ggplot2::ggplot(D, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_line(
    colour = PAL[1], linewidth = .5) + ggplot2::facet_wrap(~s,
      ncol = multi_layout(length(off))[["cols"]]) + theme_cm() + axis_of(ft) +
      ggplot2::labs(y = "Conditional correlation"))
  names(P) <- "Correlations over time"
  attr(P[[1]], "cm_height") <- multi_layout(length(off))[["height"]]
  ll <- as.numeric(rugarch::likelihood(u))
  arw <- vapply(seq_len(k),
    function(i) stats::Box.test(E[, i] / sqrt(H[, i]), 10, "Ljung")$p.value < .05, TRUE)
  new_result(paste0("DCC-GARCH for ", paste(vars, collapse = ", ")),
    c(
      if (chg) "The correlations change significantly over time." else
        "There is no significant evidence that the correlations change over time.",
      paste0("On average the strongest correlation is between ", nm[mx], " (",
        num(mean(R[, mx]), 2), "). The correlation between ", nm[rg], " moves most, from ",
        num(min(R[, rg]), 2), " to ", num(max(R[, rg]), 2), "."),
      if (chg && pers < 1) paste0("A shock to the correlations loses half its effect in about ",
        max(1, round(log(.5) / log(pers))), " periods.")),
    c(f$warn,
      order_warning(x, vars, c("I(1)", "I(2) or higher"),
        "DCC models need returns, not prices. Create log returns on tab 2 (Transform)."),
      if (any(arw)) paste0("Autocorrelation remains in ", paste(vars[arw], collapse = ", "),
        ". Add AR terms."),
      if (n < 500) "Fewer than 500 observations. DCC estimates are often imprecise.",
      if (pers > .99) "Persistence of the correlations is close to 1. A structural break can cause this.",
      if (anyNA(cf$Std_error)) "Standard errors could not be computed, usually because one value is at its limit.",
      "Hedge ratios and weights use the same data for fitting and testing, and ignore trading costs. They describe the past and are not investment advice."),
    list(
      "Correlation model" = coef_table(cf,
        paste0(STAR_NOTE,
          " Robust standard errors that account for both estimation steps. Alpha + beta = ",
          num(pers), "; log-likelihood = ", num(ll, 2), "; N = ", n, ".")),
      "Volatility models (first step)" = tbl(gt,
        paste0(if (model == "gjr") "GJR-GARCH(1,1)" else "GARCH(1,1)",
          " with normal errors, for each series.")),
      "Correlations" = tbl(C),
      "Hedging and portfolio weights" = tbl(
        data.frame(Pair = nm, `Weight of the first` = num(ST$w, 2),
          `Risk reduction, portfolio` = paste0(num(100 * ST$hp, 1), "%"),
          `Hedge ratio` = num(ST$b, 2), `Risk reduction, hedge` = paste0(num(100 * ST$hh, 1), "%"),
          check.names = FALSE),
        "Weight: average minimum-variance share of the first variable, between 0 and 1. Hedge ratio: average short position in the second variable for each unit of the first. Risk reduction: fall in variance compared with holding only the first.")),
    P, cf, c(Observations = n, `Log-likelihood` = ll), sample = f$sample,
    raw = list(par = p, R = R, H = H, E = E, ll = ll, hedge = ST))
}
