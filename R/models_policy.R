# ---- policy evaluation: difference-in-differences, synthetic control, RDD ----
is_dummy <- function(z) all(z[!is.na(z)] %in% 0:1) && length(unique(z[!is.na(z)])) == 2
cluster_vcov <- function(X, e, g) {
  g <- as.integer(factor(g))
  G <- max(g)
  n <- nrow(X)
  A <- chol2inv(qr.R(qr(X)))
  G / (G - 1) * (n - 1) / (n - ncol(X)) * A %*% crossprod(rowsum(X * e, g)) %*% A
}

# first treated period of each unit; Inf for units never treated
first_treated <- function(x, treat, start) {
  z <- x$data[[treat]]
  if (!is_dummy(z)) stop2(treat, " must contain only 0 and 1, with both present.")
  M <- as_wide(x, treat)
  l <- period_labels(x)
  const <- apply(M, 2, function(v) length(unique(v[!is.na(v)])) <= 1)
  if (nzchar(start)) {
    s <- match(start, l)
    if (is.na(s)) stop2("Choose a first treated period that is in the data.")
    if (!all(const)) stop2(treat,
      " changes over time, so it already shows when treatment starts. Leave the first treated period empty.")
    return(ifelse(apply(M, 2, max, na.rm = TRUE) == 1, s, Inf))
  }
  if (all(const)) stop2(treat,
    " never changes within a unit. It marks the treated group, so choose the first treated period as well.")
  g <- apply(M, 2, function(v) {
    w <- which(v == 1)
    if (length(w)) w[1] else Inf
  })
  off <- vapply(seq_len(ncol(M)),
    function(i) is.finite(g[i]) && any(M[g[i]:nrow(M), i] == 0, na.rm = TRUE), TRUE)
  if (any(off)) stop2("Treatment switches off again in ",
    paste(utils::head(colnames(M)[off], 3), collapse = ", "),
    ". These methods need treatment that stays on once it starts.")
  g
}

# Callaway and Sant'Anna (2021) with the did package. Y: periods x units, g: first treated period (Inf = never)
cs_fit <- function(Y, g, X3, notyet, leads, lags) {
  n <- ncol(Y)
  TT <- nrow(Y)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n), y = as.vector(Y),
    g = rep(ifelse(is.finite(g), g, 0), each = TT))
  xf <- ~1
  if (!is.null(X3)) {
    k <- dim(X3)[3]
    for (i in seq_len(k)) d[[paste0("x", i)]] <- as.vector(X3[, , i])
    xf <- stats::reformulate(paste0("x", seq_len(k)))
  }
  go <- function(m) hush(did::att_gt(yname = "y", tname = "t", idname = "id", gname = "g",
    xformla = xf, data = d, control_group = if (notyet) "notyettreated" else "nevertreated",
    base_period = "universal", est_method = m, bstrap = FALSE, cband = FALSE))
  est <- "dr"
  a <- tryCatch(go("dr"), error = function(e) NULL)
  if (is.null(a) || anyNA(a$att)) {
    est <- "reg"
    a <- tryCatch(go("reg"),
      error = function(e) stop2("No group-time effect can be estimated. There may be no untreated units to compare with, or too few units for the controls."))
  }
  ag <- function(type, ...) hush(
    did::aggte(a, type = type, na.rm = TRUE, bstrap = FALSE, cband = FALSE, ...))
  list(fit = a, est = est, R = data.frame(g = a$group, t = a$t, att = a$att), simple = ag("simple"),
    dynamic = ag("dynamic", min_e = -leads, max_e = lags), group = ag("group"))
}

# Goodman-Bacon (2021) weights: how much of the two-way estimate comes from each kind of comparison
bacon <- function(Y, g) {
  TT <- nrow(Y)
  n <- length(g)
  gs <- sort(unique(g))
  nk <- vapply(gs, function(a) mean(g == a), 1)
  Db <- ifelse(is.finite(gs), (TT - gs + 1) / TT, 0)
  M <- vapply(gs, function(a) rowMeans(Y[, g == a, drop = FALSE]), numeric(TT))
  R <- list()
  add <- function(k, w, b) R[[length(R) + 1]] <<- data.frame(type = k, w = w, b = b)
  did <- function(i, j, pre, post) (mean(M[post, i]) - mean(M[pre, i])) -
    (mean(M[post, j]) - mean(M[pre, j]))
  for (i in seq_along(gs)) for (j in seq_along(gs)) if (i < j) {
    nij <- nk[i] / (nk[i] + nk[j])
    if (is.infinite(gs[j])) {
      if (gs[i] > 1) add("Treated against never treated",
        (nk[i] + nk[j])^2 * nij * (1 - nij) * Db[i] * (1 - Db[i]),
        did(i, j, 1:(gs[i] - 1), gs[i]:TT))
    } else {
      mu <- 1 - Db[i] + Db[j]
      if (gs[i] > 1) add("Earlier against later treated",
        ((nk[i] + nk[j]) * (1 - Db[j]))^2 * nij * (1 - nij) * (Db[i] - Db[j]) / (1 - Db[j]) *
          (1 - Db[i]) / (1 - Db[j]),
        did(i, j, 1:(gs[i] - 1), gs[i]:(gs[j] - 1)))
      if (Db[i] > 0) add(
        if (gs[i] > 1) "Later against already treated" else "Later against always treated",
        ((nk[i] + nk[j]) * Db[i])^2 * nij * (1 - nij) * Db[j] / Db[i] * (Db[i] - Db[j]) / Db[i],
        did(j, i, gs[i]:(gs[j] - 1), gs[j]:TT))
    }
  }
  R <- do.call(rbind, R)
  R$w <- R$w / sum(R$w)
  R
}

event_plot <- function(E, ylab, note) ggplot2::ggplot(E, ggplot2::aes(.data$e, .data$est)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4) +
  ggplot2::geom_vline(xintercept = -.5, colour = "grey60", linetype = 2, linewidth = .4) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = .data$e, y = .data$lo, yend = .data$hi, colour = .data$s), linewidth = .9,
    na.rm = TRUE) + ggplot2::geom_point(ggplot2::aes(colour = .data$s), size = 2.6) +
  ggplot2::scale_colour_manual(
    values = c("Before treatment" = "#8b93a0", "After treatment" = PAL[1])) +
  ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 8)))) + theme_cm() +
  ggplot2::labs(x = "Periods relative to the first treated period", y = ylab, caption = note)

#' Difference-in-differences for panels, including staggered adoption
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param treat Name of a 0/1 variable that turns to 1 when a unit is treated, or of a 0/1 group
#'   variable together with \code{start}.
#' @param start First treated period, only when \code{treat} marks the group.
#' @param controls Names of the control variables.
#' @param estimator "cs" (Callaway and Sant'Anna) or "twfe" (two-way fixed effects).
#' @param comparison Compare with units never treated or not yet treated.
#' @param leads Periods to show before treatment.
#' @param lags Periods to show after treatment.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' po <- cm_set_time(cm_example("policy"), "Year", "State")
#' if (requireNamespace("did", quietly = TRUE)) {
#'   cm_did(po, "Enrolment", "Policy")
#' }
#' @export
cm_did <- function(x, y, treat, start = "", controls = character(), estimator = c("cs", "twfe"),
  comparison = c("never", "notyet"), leads = 5, lags = 5, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  estimator <- match.arg(estimator)
  comparison <- match.arg(comparison)
  need_panel(x)
  if (estimator == "cs") need_pkg("did", "Difference-in-differences")
  roles(y, treat, controls)
  need_num(x, c(y, treat, controls))
  l <- period_labels(x)
  g <- first_treated(x, treat, start)
  if (all(is.infinite(g))) stop2("No unit is ever treated.")
  if (all(is.finite(g)) && length(unique(g)) == 1) stop2(
    "All units are treated at the same time, so there is no comparison group.")
  use <- c(y, controls)
  fl <- x$flags[, c(y, controls), drop = FALSE]
  W <- lapply(use, function(v) {
    m <- as_wide(x, v)
    if (skip_extrapolated) m[matrix(x$flags[[v]], nrow(m)) == 2] <- NA
    m
  })
  names(W) <- use
  Y <- W[[y]]
  per <- rowSums(!is.na(Y)) > 0
  warn <- estimated_warning(fl)
  leads <- max(1L, as.integer(leads))
  lags <- max(0L, as.integer(lags))
  nt <- sum(is.finite(g))
  stag <- length(unique(g[is.finite(g)])) > 1
  # two-way fixed effects on all available rows
  d <- data.frame(y = x$data[[y]], D = as.numeric(match(labels_of(x), l) >= g[x$ent]),
    x$data[, controls, drop = FALSE], .u = x$ent, .t = x$idx, e = match(labels_of(x), l) - g[x$ent])
  if (skip_extrapolated) d$y[rowSums(fl == 2) > 0] <- NA
  d <- d[complete.cases(d[c("y", controls)]),]
  two <- function(rhs, dd) {
    m <- plm::plm(stats::reformulate(rhs, "y"),
      plm::pdata.frame(dd, index = c(".u", ".t"), row.names = FALSE), model = "within",
      effect = "twoways")
    V <- plm::vcovHC(m, method = "arellano", type = "sss", cluster = "group")
    list(b = coef(m), V = V)
  }
  nu <- length(unique(d$.u))
  tw <- two(c("D", controls), d)
  twc <- coef_df(tw$b, tw$V, nu - 1, c("Effect of treatment (ATT)", controls))
  ev <- d
  ev$e[!is.finite(ev$e)] <- -1
  ev$e <- pmin(pmax(ev$e, -leads), lags)
  ks <- setdiff(sort(unique(ev$e)), -1)
  en <- paste0("e", ifelse(ks < 0, "m", "p"), abs(ks))
  for (i in seq_along(ks)) ev[[en[i]]] <- as.numeric(ev$e == ks[i])
  te <- tryCatch(two(c(en, controls), ev), error = function(e) NULL)
  if (!is.null(te)) {
    en <- en[en %in% names(te$b)]
    ks <- as.integer(sub("p", "", sub("m", "-", sub("^e", "", en))))
    se <- sqrt(diag(te$V))[en]
    tq <- stats::qt(.975, nu - 1)
    E1 <- data.frame(e = ks, est = te$b[en], lo = te$b[en] - tq * se, hi = te$b[en] + tq * se,
      se = se)
    pr <- en[ks < 0]
    pre1 <- if (length(pr)) wald(diag(length(te$b))[match(pr, names(te$b)), , drop = FALSE], te$b,
      te$V)
  }
  full <- colSums(is.na(Y[per, , drop = FALSE])) == 0
  for (v in controls) full <- full & colSums(is.na(W[[v]][per, , drop = FALSE])) == 0
  Yb <- Y[per, full, drop = FALSE]
  gb <- g[full]
  off <- which(per)[1] - 1
  gb <- gb - off
  first <- gb <= 1
  drop1 <- sum(first)
  ba <- NULL
  if (stag && !length(controls) && sum(full) > 2 && length(unique(gb)) > 1) {
    bg <- pmax(gb, 1)
    ba <- bacon(Yb, bg)
  }
  cs <- NULL
  if (estimator == "cs") {
    Yb <- Yb[, !first, drop = FALSE]
    gb <- gb[!first]
    if (comparison == "never" && !any(is.infinite(gb))) stop2(
      "No unit is never treated. Choose 'not yet treated' units as the comparison group.")
    if (!any(is.finite(gb))) stop2(
      "All treated units are treated from the first period, so there is nothing to compare with.")
    X3 <- if (length(controls)) {
      a <- array(0, c(nrow(Yb), ncol(Yb), length(controls)))
      for (i in seq_along(controls)) a[, , i] <- W[[controls[i]]][per, full, drop = FALSE][, !first]
      a
    }
    cs <- cs_fit(Yb, gb, X3, comparison == "notyet", leads, lags)
    dy <- cs$dynamic
    ke <- which(dy$egt != -1 & !is.na(dy$se.egt))
    es <- dy$egt[ke]
    est <- dy$att.egt[ke]
    se <- dy$se.egt[ke]
    psi <- as.matrix(dy$inf.function$dynamic.inf.func.e)[, ke, drop = FALSE]
    fixed_seed()
    n <- length(gb)
    mam <- (1 + sqrt(5)) / 2
    B <- vapply(1:999,
      function(i) {
        v <- ifelse(stats::runif(n) < (sqrt(5) + 1) / (2 * sqrt(5)), 1 - mam, mam)
        max(abs(colMeans(psi * v)) / se)
      },
      1)
    cr <- quantile(B[is.finite(B)], .95, names = FALSE)
    E2 <- data.frame(e = es, est = est, lo = est - cr * se, hi = est + cr * se, se = se)
    k <- which(es < -1 + 0 & es < 0)
    pre2 <- if (length(k)) {
      S <- crossprod(psi[, k, drop = FALSE]) / n^2
      tryCatch(
        {
          s <- drop(t(est[k]) %*% solve(S) %*% est[k])
          c(stat = s, p = pchisq(s, length(k), lower.tail = FALSE))
        },
        error = function(e) NULL)
    }
    G <- data.frame(g = cs$group$egt, est = cs$group$att.egt, se = cs$group$se.egt)
    G$n <- vapply(G$g, function(a) sum(gb == a), 1L)
    cf <- data.frame(Term = "Effect of treatment (ATT)", Coefficient = cs$simple$overall.att,
      Std_error = cs$simple$overall.se)
    cf$t_value <- cf$Coefficient / cf$Std_error
    cf$p_value <- 2 * stats::pnorm(-abs(cf$t_value))
  } else {
    cf <- twc
    if (is.null(te)) stop2(
      "The event study could not be estimated. Use fewer periods before and after.")
    E2 <- E1
    pre2 <- pre1
  }
  E2 <- rbind(E2, data.frame(e = -1, est = 0, lo = NA, hi = NA, se = NA))
  E2 <- E2[order(E2$e),]
  E2$s <- ifelse(E2$e < 0, "Before treatment", "After treatment")
  TT <- list("Effect of treatment" = coef_table(cf,
    paste0(STAR_NOTE,
      if (estimator == "cs") paste0(
        " Callaway and Sant'Anna (2021), group-size weighted average of all effects after treatment; comparison group: ",
        if (comparison == "never") "never treated" else "not yet treated", " units",
        if (length(controls)) paste0("; controls measured in the period before treatment, ",
          if (cs$est == "dr") "doubly robust estimator" else "regression adjustment"),
        ".") else " Unit and period fixed effects, standard errors clustered by unit.")))
  zt <- E2$est / E2$se
  TT[["Effects by period relative to treatment"]] <- tbl(
    data.frame(Period = ifelse(E2$e > 0, paste0("+", E2$e), E2$e),
      Effect = paste0(num(E2$est, 4), stars(2 * stats::pnorm(-abs(zt)))),
      `Std. error` = ifelse(is.na(E2$se), "", num(E2$se, 4)),
      `95% interval` = ifelse(is.na(E2$lo), "reference",
        paste0("[", num(E2$lo, 4), ", ", num(E2$hi, 4), "]")),
      check.names = FALSE),
    paste0("Period 0 is the first treated period. ",
      if (estimator == "cs") "Intervals are simultaneous: they hold for all periods together." else
        paste0("The first and last period also include all earlier and later ones.")))
  if (!is.null(pre2)) TT[["Parallel trends check"]] <- tbl(
    data.frame(Test = "All effects before treatment are zero", `Chi-square` = num(pre2[[1]]),
      `p-value` = pnum(pre2[[2]]), Result = if (pre2[[2]] > .05) "Pass" else "Problem",
      check.names = FALSE),
    "A pass supports the parallel trends assumption but does not prove it.")
  if (estimator == "cs") {
    if (stag) TT[["Effects by treatment group"]] <- tbl(
      data.frame(`First treated` = l[G$g + off], Units = as.character(G$n),
        Effect = paste0(num(G$est, 4), stars(2 * stats::pnorm(-abs(G$est / G$se)))),
        `Std. error` = num(G$se, 4), check.names = FALSE),
      STAR_NOTE)
    TT[["Two-way fixed effects, for comparison"]] <- coef_table(twc,
      "Standard errors clustered by unit.")
  }
  bad <- 0
  if (!is.null(ba)) {
    a <- stats::aggregate(cbind(w, wb = w * b) ~ type, ba, sum)
    a <- a[order(-a$w),]
    bad <- sum(a$w[grepl("^Later", a$type)])
    TT[["Where the two-way estimate comes from (Goodman-Bacon)"]] <- tbl(
      data.frame(Comparison = a$type, Weight = paste0(num(100 * a$w, 1), "%"),
        `Average effect` = num(a$wb / a$w, 4), check.names = FALSE),
      "Comparisons with already treated units can bias the two-way estimate when effects change over time.")
  }
  mm <- {
    c0 <- if (stag) lapply(sort(unique(g)), function(a) which(g == a)) else list(
      which(is.finite(g)), which(is.infinite(g) | (is.finite(g) & stag)))
    nm <- if (stag) {
      u <- sort(unique(g))
      ifelse(is.finite(u), paste("First treated", l[pmin(u, length(l))]), "Never treated")
    } else c("Treated", "Not treated")
    if (length(nm) > 8) {
      c0 <- list(which(is.finite(g)), which(is.infinite(g)))
      nm <- c("Treated at some point", "Never treated")
      nm <- nm[lengths(c0) > 0]
      c0 <- c0[lengths(c0) > 0]
    }
    tn <- time_num(x)[seq_along(l)]
    dd <- do.call(rbind,
      lapply(seq_along(c0),
        function(i) data.frame(t = tn, y = rowMeans(Y[, c0[[i]], drop = FALSE], na.rm = TRUE),
          s = nm[i])))
    dd$s <- factor(dd$s, nm)
    h <- line_plot(dd[is.finite(dd$y),], paste("Average of", y)) + axis_of(
      list(t = tn, lab = l, dated = x$dated))
    if (!stag) h + ggplot2::geom_vline(xintercept = tn[min(g)] - (tn[2] - tn[1]) / 2, linetype = 2,
      colour = "grey50", linewidth = .5) else h
  }
  sgn <- cf$p_value[1] < .05
  new_result(paste0("Difference-in-differences for ", y),
    c(
      paste0("Treatment ",
        if (sgn) paste0(if (cf$Coefficient[1] > 0) "raised " else "lowered ", y, " by ",
          num(abs(cf$Coefficient[1])), " on average (p = ", pnum(cf$p_value[1]), ").") else
          paste0("has no significant average effect on ", y, " (estimate ", num(cf$Coefficient[1]),
            ", p = ", pnum(cf$p_value[1]), ").")),
      paste0(nt, " of ", length(g), " units are treated, ",
        if (stag) paste0("in ", length(unique(g[is.finite(g)])), " waves.") else paste0(
          "all from ", l[min(g)], ".")),
      if (!is.null(pre2)) if (pre2[[2]] > .05) "Before treatment, the groups moved in parallel, which supports the design." else
        "The groups were already moving apart before treatment, so the estimate may not be causal."),
    c(warn,
      if (!is.null(pre2) && pre2[[2]] <= .05) "The parallel trends check fails. Add controls, use another comparison group, or try synthetic control.",
      if (is.null(pre2)) "There are too few periods before treatment to check parallel trends.",
      if (estimator == "twfe" && stag) paste0(
        "Units are treated at different times. Two-way fixed effects can be biased",
        if (bad > 0) paste0(": ", round(100 * bad),
          "% of the estimate comes from comparisons with already treated units"),
        ". Use Callaway and Sant'Anna."),
      if (estimator == "cs" && drop1) paste0(drop1,
        " unit(s) treated from the first period were dropped, because they have no earlier period."),
      if (estimator == "cs" && any(!full)) paste0(sum(!full),
        " unit(s) with missing values were dropped. Fill gaps on tab 3 if this matters."),
      if (nt < 10 || sum(!is.finite(g)) < 10) paste0("Few units are treated or untreated (", nt,
        " and ", sum(!is.finite(g)),
        " never treated). Standard errors are then unreliable. With one or a few treated units, use synthetic control."),
      if (length(controls)) "Controls must not be affected by the treatment themselves."),
    TT,
    list(
      "Event study" = event_plot(E2, paste("Effect on", y),
        if (estimator == "cs") "Simultaneous 95% intervals" else "95% intervals"),
      "Average outcome by group" = mm),
    cf, c(Observations = nrow(d), Units = nu, `Treated units` = nt), y, l[range(which(per))],
    verdict = if (is.null(pre2) || pre2[[2]] <= .05) "warn" else "good",
    raw = list(cs = cs, event = E2, twfe = twc, bacon = ba, pre = pre2))
}

#' Simple difference-in-differences: two groups, two periods (also for survey data)
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param group Name of the 0/1 variable for the treated group.
#' @param post Name of the 0/1 variable for the time after treatment.
#' @param controls Names of the control variables.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_did_simple <- function(x, y, group, post, controls = character(), skip_extrapolated = TRUE) {
  roles(y, group, post, controls)
  v <- c(y, group, post, controls)
  need_num(x, v)
  d <- x$data[, v, drop = FALSE]
  if (skip_extrapolated) d[rowSums(x$flags[, v, drop = FALSE] == 2) > 0,] <- NA
  ok <- complete.cases(d)
  d <- d[ok, , drop = FALSE]
  for (z in c(group, post)) if (!is_dummy(d[[z]])) stop2(z,
    " must contain only 0 and 1, with both present.")
  M <- tapply(d[[y]], list(d[[group]], d[[post]]), mean)
  N <- table(d[[group]], d[[post]])
  if (length(M) < 4 || anyNA(M)) stop2(
    "All four combinations of group and period need observations.")
  if (nrow(d) < length(v) + 6) stop2("Too few observations.")
  X <- cbind(Constant = 1, d[[group]], d[[post]], d[[group]] * d[[post]],
    as.matrix(d[, controls, drop = FALSE]))
  colnames(X) <- c("Constant", group, post, "Effect of treatment (ATT)", controls)
  q <- qr(X)
  if (q$rank < ncol(X)) stop2(
    "Some variables are exact combinations of others. Remove one of them.")
  b <- qr.coef(q, d[[y]])
  e <- drop(d[[y]] - X %*% b)
  cl <- is_panel(x)
  V <- if (cl) cluster_vcov(X, e, x$ent[ok]) else {
    A <- chol2inv(qr.R(q))
    nrow(X) / (nrow(X) - ncol(X)) * A %*% crossprod(X * e) %*% A
  }
  cf <- coef_df(b, V, if (cl) length(unique(x$ent[ok])) - 1 else nrow(X) - ncol(X), colnames(X))
  cf <- cf[c(4, 2, 3, if (length(controls)) 5:ncol(X), 1),]
  rownames(cf) <- NULL
  a <- cf[1,]
  T4 <- data.frame(Group = c("Treated group", "Comparison group", "Difference"),
    Before = num(c(M["1", "0"], M["0", "0"], M["1", "0"] - M["0", "0"])),
    After = num(c(M["1", "1"], M["0", "1"], M["1", "1"] - M["0", "1"])),
    Change = num(c(M["1", "1"] - M["1", "0"], M["0", "1"] - M["0", "0"],
      M["1", "1"] - M["1", "0"] - M["0", "1"] + M["0", "0"])))
  g <- data.frame(t = rep(0:1, 3),
    y = c(M["1",], M["0",], M["1", "0"], M["1", "0"] + M["0", "1"] - M["0", "0"]),
    s = factor(
      rep(c("Treated group", "Comparison group", "Treated without treatment (assumed)"), each = 2),
      c("Treated group", "Comparison group", "Treated without treatment (assumed)")))
  new_result(paste0("Simple difference-in-differences for ", y),
    paste0("Treatment ",
      if (a$p_value < .05) paste0(if (a$Coefficient > 0) "raised " else "lowered ", y, " by ",
        num(abs(a$Coefficient)), " on average (p = ", pnum(a$p_value), ").") else paste0(
          "has no significant effect on ", y, " (estimate ", num(a$Coefficient), ", p = ",
          pnum(a$p_value), ").")),
    c(estimated_warning(x$flags[ok, v, drop = FALSE]),
      "With only two periods, the parallel trends assumption cannot be tested. Defend it with earlier data or reasoning.",
      if (min(N) < 30) paste0("The smallest group has only ", min(N), " observations."),
      if (!cl) "If the treatment was given to whole villages, schools or states, standard errors should be clustered at that level. These are not."),
    list(
      "Averages" = tbl(T4,
        "The bottom right number is the difference-in-differences without controls."),
      "Regression results" = coef_table(cf,
        paste0(STAR_NOTE,
          if (cl) " Standard errors clustered by unit." else " White (HC1) robust standard errors.",
          " N = ", nrow(d), "."))),
    list("Averages before and after" = line_plot(g, y) + ggplot2::geom_point(size = 2.5) +
        ggplot2::scale_x_continuous(breaks = 0:1, labels = c("Before", "After"),
          limits = c(-.15, 1.15))),
    cf, c(Observations = nrow(d)), y, raw = list(means = M))
}

# Weights from the Synth package. Its automatic scaling of the rows is undone through custom.v,
# so that all periods before treatment count equally.
synth_weights <- function(A, b) {
  v <- apply(cbind(A, b), 1, stats::var)
  k <- v > 1e-12 & apply(A, 1, sd) > 0
  if (sum(k) < 1) return(rep(1 / ncol(A), ncol(A)))
  A <- A[k, , drop = FALSE]
  b <- matrix(b[k], ncol = 1)
  go <- function(...) hush(Synth::synth(X1 = b, X0 = A, Z1 = b, Z0 = A, custom.v = v[k], ...))
  r <- tryCatch(go(Margin.ipop = 1e-6, Sigf.ipop = 8, Bound.ipop = 1), error = function(e) go())
  w <- pmax(as.numeric(r$solution.w), 0)
  w / sum(w)
}

#' Synthetic control for one treated unit
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param unit Name of the treated unit.
#' @param start First treated period.
#' @param predictors Further predictors besides the outcome before treatment.
#' @param exclude Units to leave out of the comparison group.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_synth <- function(x, y, unit, start, predictors = character(), exclude = character(),
  skip_extrapolated = TRUE) {
  need_panel(x)
  need_pkg(OPTIONAL$`Synthetic control`, "Synthetic control")
  need_num(x, c(y, predictors))
  roles(y, predictors)
  us <- units_of(x)
  if (length(unit) != 1 || !unit %in% us) stop2("Choose the treated unit.")
  l <- period_labels(x)
  s <- match(start, l)
  if (is.na(s)) stop2("Choose a first treated period that is in the data.")
  Y <- as_wide(x, y)
  if (skip_extrapolated) Y[matrix(x$flags[[y]], nrow(Y)) == 2] <- NA
  if (all(is.na(Y[, unit]))) stop2(unit, " has no data for ", y, ".")
  per <- which(!is.na(Y[, unit]))
  per <- min(per):max(per)
  if (anyNA(Y[per, unit])) stop2(unit, " has gaps in ", y, ". Fill them on tab 3 first.")
  pre <- per[per < s]
  post <- per[per >= s]
  if (length(pre) < 5) stop2("At least five periods before treatment are needed.")
  if (!length(post)) stop2("There are no periods after treatment.")
  don <- setdiff(us, c(unit, exclude))
  ok <- don[colSums(is.na(Y[per, don, drop = FALSE])) == 0]
  if (length(predictors)) {
    P <- t(vapply(predictors,
      function(v) colMeans(as_wide(x, v)[pre, , drop = FALSE], na.rm = TRUE), numeric(length(us))))
    dimnames(P) <- list(predictors, us)
    if (any(!is.finite(P[, unit]))) stop2(unit,
      " has no data before treatment for one of the predictors.")
    ok <- ok[colSums(!is.finite(P[, ok, drop = FALSE])) == 0]
    P <- P / apply(P[, c(unit, ok), drop = FALSE], 1, function(v) max(sd(v), 1e-12)) *
      sd(Y[pre, c(unit, ok)])
  }
  if (length(ok) < 3) stop2("At least three other units with complete data are needed.")
  fit <- function(u, dn) {
    A <- Y[pre, dn, drop = FALSE]
    b <- Y[pre, u]
    if (length(predictors)) {
      A <- rbind(A, sqrt(length(pre) / length(predictors)) * P[, dn, drop = FALSE])
      b <- c(b, sqrt(length(pre) / length(predictors)) * P[, u])
    }
    w <- synth_weights(unname(A), unname(b))
    names(w) <- dn
    gap <- Y[per, u] - drop(Y[per, dn, drop = FALSE] %*% w)
    i <- per < s
    list(w = w, gap = gap, pre = sqrt(mean(gap[i]^2)), post = sqrt(mean(gap[!i]^2)))
  }
  m <- fit(unit, ok)
  pl <- lapply(ok, function(u) fit(u, setdiff(ok, u)))
  names(pl) <- ok
  ratio <- vapply(c(list(m), pl), function(z) z$post / max(z$pre, 1e-12), 1)
  p <- mean(ratio >= ratio[1])
  eff <- mean(m$gap[per >= s])
  tn <- time_num(x)[seq_along(l)][per]
  sy <- Y[per, unit] - m$gap
  ax <- list(t = tn, lab = l[per], dated = x$dated)
  vl <- ggplot2::geom_vline(
    xintercept = tn[match(s, per)] - (if (length(tn) > 1) tn[2] - tn[1] else 1) / 2, linetype = 2,
    colour = "grey50", linewidth = .5)
  poor <- m$pre > .25 * sd(Y[pre, unit]) && m$pre > .1 * abs(mean(Y[pre, unit]))
  g1 <- line_plot(
    data.frame(t = rep(tn, 2), y = c(Y[per, unit], sy),
      s = factor(rep(c(unit, paste("Synthetic", unit)), each = length(tn)),
        c(unit, paste("Synthetic", unit)))),
    y) + vl + axis_of(ax)
  show <- vapply(pl, function(z) z$pre <= 5 * max(m$pre, 1e-12), TRUE)
  G <- do.call(rbind,
    lapply(names(pl)[show], function(u) data.frame(t = tn, y = pl[[u]]$gap, u = u)))
  g2 <- ggplot2::ggplot(data.frame(t = tn, y = m$gap), ggplot2::aes(.data$t, .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4)
  if (!is.null(G)) g2 <- g2 + ggplot2::geom_line(data = G, ggplot2::aes(group = .data$u),
    colour = "#c9ced6", linewidth = .4)
  g2 <- g2 + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + vl + theme_cm() + axis_of(ax) +
    ggplot2::labs(y = paste("Gap in", y),
      caption = paste0("Blue: ", unit, ". Grey: placebo tests on other units",
        if (any(!show)) " with a reasonable fit before treatment", "."))
  w <- sort(m$w[m$w > .001], decreasing = TRUE)
  i <- per >= s
  TT <- list(
    "Effect of treatment" = tbl(
      data.frame(
        Measure = c("Average effect after treatment", "Effect in the last period",
          "Fit before treatment (RMSPE)", "Ratio of errors, after to before", "Placebo p-value"),
        Value = c(num(eff), num(m$gap[length(m$gap)]), num(m$pre), num(ratio[1], 2), num(p))),
      paste0("The p-value is the share of units, ", length(ratio),
        " in all, whose ratio is at least as large. Its smallest possible value here is ",
        num(1 / length(ratio)), ".")),
    "Weights of the synthetic unit" = tbl(data.frame(Unit = names(w), Weight = num(w)),
      "Units with weights below 0.001 are not shown."),
    "Effect by period" = tbl(data.frame(Period = l[per][i], Actual = sig(Y[per, unit][i]),
      Synthetic = sig(sy[i]), Effect = sig(m$gap[i]))))
  if (length(predictors)) {
    Q <- vapply(predictors,
      function(v) {
        z <- colMeans(as_wide(x, v)[pre, , drop = FALSE], na.rm = TRUE)
        c(z[[unit]], sum(z[ok] * m$w), mean(z[ok]))
      },
      numeric(3))
    TT[["Balance before treatment"]] <- tbl(data.frame(Variable = predictors, Treated = sig(Q[1,]),
      Synthetic = sig(Q[2,]), `Average of others` = sig(Q[3,]), check.names = FALSE))
  }
  new_result(paste0("Synthetic control: ", unit),
    c(
      paste0("After ", start, ", ", y, " in ", unit, " was on average ", num(abs(eff)),
        if (eff > 0) " higher" else " lower", " than in its synthetic version."),
      paste0("The placebo p-value is ", num(p), ", so the effect is ",
        if (p <= .1) "unusual compared with units that were not treated." else
          "not unusual compared with units that were not treated."),
      paste0("The synthetic unit is built mainly from ",
        paste0(utils::head(names(w), 4), " (", num(utils::head(w, 4), 2), ")", collapse = ", "),
        ".")),
    c(estimated_warning(x$flags[, c(y, predictors), drop = FALSE]),
      if (poor) "The synthetic unit does not follow the treated unit closely before treatment, so do not rely on the effect.",
      if (length(pre) < 10) "There are few periods before treatment. Ten or more are advisable.",
      if (length(ratio) < 20) paste0("With ", length(ok),
        " comparison units, the p-value cannot fall below ", num(1 / length(ratio)), "."),
      if (length(ok) < length(don)) paste0("Left out because of missing data: ",
        paste(utils::head(setdiff(don, ok), 8), collapse = ", "), "."),
      "Leave out units that had a similar policy or were affected by this one."),
    TT, list("Actual and synthetic outcome" = g1, "Gap and placebo tests" = g2),
    stats = c(`Average effect` = eff, `Placebo p` = p), y = y, sample = l[range(per)],
    verdict = if (poor || p > .1) "warn" else "good",
    raw = list(w = m$w, gap = m$gap, ratio = ratio, p = p))
}

#' Regression discontinuity, sharp or fuzzy
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param running Name of the running variable.
#' @param cutoff Cutoff value.
#' @param treat Name of the treatment variable, for a fuzzy design.
#' @param controls Names of the control variables.
#' @param order Order of the local polynomial.
#' @param kernel Kernel.
#' @param bandwidth Bandwidth. 0 chooses it from the data.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_rdd <- function(x, y, running, cutoff = 0, treat = "", controls = character(), order = 1,
  kernel = c("triangular", "epanechnikov", "uniform"), bandwidth = 0, skip_extrapolated = TRUE) {
  kernel <- match.arg(kernel)
  need_pkg(OPTIONAL$`Regression discontinuity`, "Regression discontinuity")
  treat <- treat[nzchar(treat)]
  roles(y, running, treat, controls)
  v <- c(y, running, treat, controls)
  need_num(x, v)
  d <- x$data[, v, drop = FALSE]
  if (skip_extrapolated) d[rowSums(x$flags[, v, drop = FALSE] == 2) > 0,] <- NA
  ok <- complete.cases(d)
  d <- d[ok, , drop = FALSE]
  Y <- d[[y]]
  X <- d[[running]]
  if (is.na(cutoff)) stop2("Type the cutoff.")
  nl <- sum(X < cutoff)
  nr <- sum(X >= cutoff)
  if (min(nl, nr) < 20) stop2(
    "At least 20 observations are needed on each side of the cutoff. There are ", nl, " below and ",
    nr, " at or above it.")
  fz <- length(treat) > 0
  Fz <- if (fz) d[[treat]]
  cl <- if (is_panel(x)) x$ent[ok]
  Z <- if (length(controls)) as.matrix(d[, controls, drop = FALSE])
  if (fz && abs(mean(Fz[X >= cutoff]) - mean(Fz[X < cutoff])) == 1) {
    fz <- FALSE
    Fz <- NULL
    perfect <- TRUE
  } else perfect <- FALSE
  est <- function(Y = d[[y]], cc = cutoff, h = if (bandwidth > 0) bandwidth, p = order, fuzzy = Fz,
    Z0 = Z, sub = NULL) {
    a <- list(y = Y, x = X, c = cc, p = p, kernel = substr(kernel, 1, 3))
    if (!is.null(h)) a$h <- h
    if (!is.null(fuzzy)) a$fuzzy <- fuzzy
    if (!is.null(Z0)) a$covs <- Z0
    if (!is.null(cl)) a$cluster <- cl
    if (!is.null(sub)) {
      for (n in c("y", "x")) a[[n]] <- a[[n]][sub]
      if (!is.null(fuzzy)) a$fuzzy <- fuzzy[sub]
      if (!is.null(Z0)) a$covs <- Z0[sub, , drop = FALSE]
      if (!is.null(cl)) a$cluster <- cl[sub]
    }
    r <- suppressMessages(suppressWarnings(do.call(rdrobust::rdrobust, a)))
    list(b = r$coef[1, 1], se = r$se[1, 1], p = r$pv[1, 1], pr = r$pv[3, 1], lo = r$ci[3, 1],
      hi = r$ci[3, 2], h = r$bws[1, 1], hr = r$bws[1, 2], bb = r$bws[2, 1], n = sum(r$N_h),
      nn = r$N_h, t1 = if (!is.null(fuzzy)) r$tau_T[1], p1 = if (!is.null(fuzzy)) r$pv_T[3],
      z1 = if (!is.null(fuzzy)) r$z_T[1])
  }
  m <- tryCatch(est(),
    error = function(e) stop2("The model could not be estimated: ", conditionMessage(e)))
  if (!is.finite(m$b) || !is.finite(m$pr)) stop2("Too few different values of ", running,
    " near the cutoff. Choose a wider bandwidth.")
  tryE <- function(...) tryCatch(est(...), error = function(e) NULL)
  row <- function(n, r) if (is.null(r) || !is.finite(r$b)) data.frame(Check = n, Bandwidth = "",
    Effect = "not available", `Robust p-value` = "", `Robust 95% interval` = "", N = "",
    check.names = FALSE) else data.frame(Check = n, Bandwidth = sig(r$h),
      Effect = paste0(num(r$b), stars(r$pr)), `Robust p-value` = pnum(r$pr),
      `Robust 95% interval` = paste0("[", num(r$lo), ", ", num(r$hi), "]"), N = as.character(r$n),
      check.names = FALSE)
  den <- tryCatch(
    suppressWarnings(suppressMessages({
      z <- rddensity::rddensity(X, c = cutoff)
      c(z$test$t_jk, z$test$p_jk)
    })),
    error = function(e) c(NA, NA))
  mult <- c(.5, .75, 1, 1.25, 1.5, 2)
  S <- lapply(mult, function(k) tryE(h = m$h * k))
  Tb <- do.call(rbind,
    c(list(row("Main result", m)),
      lapply(seq_along(mult)[mult != 1], function(i) row(paste0("Bandwidth x ", mult[i]), S[[i]])),
      list(row(if (order == 1) "Quadratic instead of linear" else "Linear instead of higher order",
        tryE(p = if (order == 1) 2 else 1))),
      if (!is.null(Z)) list(row("Without controls", tryE(Z0 = NULL)))))
  q1 <- quantile(X[X < cutoff], .5, names = FALSE)
  q2 <- quantile(X[X >= cutoff], .5, names = FALSE)
  pc <- list(
    row(paste0("False cutoff at ", sig(q1), " (below only)"),
      tryE(cc = q1, h = NULL, fuzzy = NULL, sub = X < cutoff)),
    row(paste0("False cutoff at ", sig(q2), " (above only)"),
      tryE(cc = q2, h = NULL, fuzzy = NULL, sub = X >= cutoff)))
  bal <- if (!is.null(Z)) lapply(controls,
    function(v) row(paste0("Jump in ", v), tryE(Y = d[[v]], h = NULL, fuzzy = NULL, Z0 = NULL)))
  Pc <- do.call(rbind, c(pc, bal))
  sigp <- sum(vapply(c(pc, bal),
    function(r) nzchar(r[[4]]) && (r[[4]] == "<0.001" || as.numeric(sub("<", "", r[[4]])) < .05),
    TRUE))
  cf <- data.frame(Term = "Effect at the cutoff", Coefficient = m$b, Std_error = m$se,
    t_value = m$b / m$se, p_value = m$pr)
  TT <- list("Effect at the cutoff" = tbl(
    data.frame(Estimate = paste0(num(m$b, 4), stars(m$pr)), `Std. error` = num(m$se, 4),
      `Robust p-value` = pnum(m$pr),
      `Robust 95% interval` = paste0("[", num(m$lo, 4), ", ", num(m$hi, 4), "]"),
      Bandwidth = sig(m$h), `N used (below, above)` = paste(m$nn, collapse = ", "),
      check.names = FALSE),
    paste0(STAR_NOTE, " Local ", c("linear", "quadratic", "cubic")[order], " regression with ",
      kernel, " weights and ", if (bandwidth > 0) "a chosen" else "an MSE-optimal",
      " bandwidth. The p-value and interval are bias-corrected and robust (Calonico, Cattaneo and Titiunik, 2014), so the interval is not centred on the estimate.",
      if (!is.null(cl)) " Clustered by unit.")))
  if (fz) TT[["First stage"]] <- tbl(
    data.frame(`Jump in treatment` = num(m$t1), `Robust p-value` = pnum(m$p1),
      `F-statistic` = num(m$z1^2, 1), check.names = FALSE),
    "How much the chance of treatment jumps at the cutoff. An F-statistic above 10 is a common minimum.")
  TT[["Manipulation test"]] <- tbl(
    data.frame(Test = paste("Density of", running, "is continuous at the cutoff"),
      Statistic = if (is.na(den[1])) "" else num(den[1]), `p-value` = pnum(den[2]),
      Result = if (is.na(den[2])) "Not available" else if (den[2] > .05) "Pass" else "Problem",
      check.names = FALSE),
    "Cattaneo, Jansson and Ma (2020). A problem suggests that units could choose their side of the cutoff.")
  TT[["Results under other choices"]] <- tbl(Tb, STAR_NOTE)
  TT[["Placebo checks"]] <- tbl(Pc, "None of these should be significant.")
  # binned means with a separate curve on each side
  span <- if (max(X) - cutoff > 0) c(max(min(X), cutoff - 3 * m$h), min(max(X), cutoff + 3 * m$h)) else
    range(X)
  nb <- function(n) max(8, min(30, round(sqrt(n))))
  bins <- function(i, lo, hi) {
    z <- X[i]
    k <- nb(sum(i))
    br <- seq(lo, hi, length.out = k + 1)
    b <- findInterval(z, br, all.inside = TRUE)
    a <- data.frame(x = tapply(z, b, mean), y = tapply(Y[i], b, mean), n = as.numeric(table(b)))
    a
  }
  L <- X >= span[1] & X < cutoff
  Rr <- X >= cutoff & X <= span[2]
  Bn <- rbind(bins(L, span[1], cutoff), bins(Rr, cutoff, span[2]))
  fitl <- function(i, lo, hi) {
    z <- X[i] - cutoff
    dg <- min(3, length(unique(z)) - 1)
    f <- stats::lm(Y[i] ~ stats::poly(z, dg, raw = TRUE))
    xs <- seq(lo, hi, length.out = 100)
    data.frame(x = xs, y = drop(cbind(1, outer(xs - cutoff, 1:dg, `^`)) %*% coef(f)))
  }
  Fl <- rbind(cbind(fitl(L, span[1], cutoff), s = "a"), cbind(fitl(Rr, cutoff, span[2]), s = "b"))
  g1 <- ggplot2::ggplot(Bn, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_vline(
    xintercept = cutoff, linetype = 2, colour = "grey50", linewidth = .5) +
    ggplot2::geom_point(colour = "#7a8794", size = 2) + ggplot2::geom_line(data = Fl,
      ggplot2::aes(group = .data$s), colour = PAL[1], linewidth = 1) + theme_cm() +
    ggplot2::labs(x = running, y = y,
      caption = "Points: averages within bins. Lines: cubic fit on each side.")
  H <- do.call(rbind,
    lapply(seq_along(mult),
      function(i) if (!is.null(S[[i]]) && is.finite(S[[i]]$b)) data.frame(x = S[[i]]$h,
        y = S[[i]]$b, lo = S[[i]]$lo, hi = S[[i]]$hi, m = mult[i] == 1)))
  g2 <- ggplot2::ggplot(H, ggplot2::aes(.data$x, .data$y, colour = .data$m)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$x, y = .data$lo, yend = .data$hi),
      linewidth = .9) + ggplot2::geom_point(size = 2.8) + ggplot2::scale_colour_manual(
        values = c(`TRUE` = PAL[2], `FALSE` = PAL[1]), guide = "none") + theme_cm() +
    ggplot2::labs(x = "Bandwidth", y = "Effect at the cutoff",
      caption = "Robust 95% intervals. Orange: main result.")
  rg <- X >= span[1] & X <= span[2]
  bw <- diff(span) / 40
  g3 <- ggplot2::ggplot(data.frame(x = X[rg], s = ifelse(X[rg] < cutoff, "Below", "Above")),
    ggplot2::aes(.data$x, fill = .data$s)) + ggplot2::geom_histogram(
      breaks = c(rev(seq(cutoff, span[1] - bw, by = -bw)), seq(cutoff + bw, span[2] + bw, by = bw)),
      colour = "white", linewidth = .3) + ggplot2::scale_fill_manual(
        values = c(Below = "#9aa3ae", Above = PAL[1])) + theme_cm() + ggplot2::labs(x = running,
          y = "Number of observations")
  sgn <- m$pr < .05
  dp <- is.na(den[2]) || den[2] > .05
  new_result(paste0(if (fz) "Fuzzy" else "Sharp", " regression discontinuity for ", y),
    c(
      paste0("At the cutoff of ", sig(cutoff), ", ", if (fz) "treatment " else "crossing it ",
        if (sgn) paste0(if (m$b > 0) "raises " else "lowers ", y, " by ", num(abs(m$b)),
          " (robust p = ", pnum(m$pr), ").") else paste0("has no significant effect on ", y,
            " (estimate ", num(m$b), ", robust p = ", pnum(m$pr), ").")),
      paste0("The estimate compares ", m$nn[1], " observations just below with ", m$nn[2],
        " just above the cutoff",
        if (abs(m$h - m$hr) < 1e-8) paste0(", within ", sig(m$h), " of it"), "."),
      if (!is.na(den[2])) if (dp) "There is no sign that units manipulated their position around the cutoff." else
        "The number of units jumps at the cutoff, so units may have chosen their side."),
    c(estimated_warning(x$flags[ok, v, drop = FALSE]),
      if (!dp) "The manipulation test fails. The design is then doubtful.",
      if (sigp) paste0(sigp,
        " placebo check(s) are significant. Investigate them before relying on the result."),
      if (fz && m$z1^2 < 10) "The jump in treatment is weak (F below 10), so the fuzzy estimate is unreliable.",
      if (perfect) paste0(treat, " follows the cutoff perfectly, so a sharp design was used."),
      if (min(m$nn) < 50) "Fewer than 50 observations are used on one side of the cutoff.",
      if (length(unique(X)) < 50) paste0(running, " takes only ", length(unique(X)),
        " different values. Standard errors can then be too small."),
      "The effect holds for units near the cutoff only. It may differ for others."),
    TT,
    list("Regression discontinuity plot" = g1, "Effect under other bandwidths" = g2,
      "Observations around the cutoff" = g3),
    cf, c(Observations = m$n, Bandwidth = m$h), y, verdict = if (dp) "good" else "warn",
    raw = list(main = m, density = den, sens = S))
}
