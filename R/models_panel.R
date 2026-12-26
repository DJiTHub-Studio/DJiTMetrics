panel_frame <- function(x, vars, skip_extrapolated = TRUE, min_n = 20) {
  need_panel(x)
  need_num(x, vars)
  d <- x$data[, vars, drop = FALSE]
  fl <- x$flags[, vars, drop = FALSE]
  if (skip_extrapolated) d[rowSums(fl == 2) > 0,] <- NA
  ok <- complete.cases(d)
  if (sum(ok) < min_n) stop2("Only ", sum(ok), " rows have all chosen variables. At least ", min_n,
    " are needed.")
  for (v in vars) if (var(d[[v]][ok]) == 0) stop2(v, " never changes, so it cannot be used.")
  d <- cbind(d, .u = x$ent, .t = x$idx)[ok,]
  n <- tapply(d$.t, d$.u, length)
  l <- period_labels(x)[match(range(d$.t), unique(x$idx))]
  list(d = d, N = length(n), TT = range(n), n = nrow(d),
    balanced = length(unique(n)) == 1 && length(unique(d$.t)) == n[1], sample = l,
    warn = estimated_warning(fl[ok, , drop = FALSE]),
    gaps = any(tapply(d$.t, d$.u, function(z) any(diff(z) != 1))))
}
size_text <- function(p) paste0(p$N, " units, ",
  if (p$TT[1] == p$TT[2]) p$TT[1] else paste(p$TT, collapse = " to "), " periods each, ", p$n,
  " observations")
pd <- function(p) plm::pdata.frame(p$d, index = c(".u", ".t"), row.names = FALSE)
SE_PANEL <- c("Clustered by unit" = "cluster", "Driscoll-Kraay (units affect each other)" = "dk",
  "Ordinary" = "classic")
panel_vcov <- function(m, se, nT) switch(se, classic = stats::vcov(m),
  cluster = plm::vcovHC(m, method = "arellano", type = "sss", cluster = "group"),
  dk = plm::vcovSCC(m, type = "HC0", maxlag = floor(4 * (nT / 100)^(2 / 9))))

#' Panel regression: pooled, fixed effects, two-way fixed effects or random effects
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param model "auto" lets the Hausman test choose.
#' @param se Standard errors clustered by unit, Driscoll-Kraay ("dk") or classic.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' gr <- cm_set_time(cm_example("investment"), "Year", "Firm")
#' cm_panel(gr, "Investment", c("Value", "Capital"))
#' @export
cm_panel <- function(x, y, xvars, model = c("auto", "fe", "twfe", "re", "pooled"),
  se = c("cluster", "dk", "classic"), skip_extrapolated = TRUE) {
  model <- match.arg(model)
  se <- match.arg(se)
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  p <- panel_frame(x, c(y, xvars), skip_extrapolated)
  D <- pd(p)
  fm <- stats::reformulate(xvars, y)
  nT <- length(unique(p$d$.t))
  within0 <- vapply(xvars,
    function(v) max(tapply(p$d[[v]], p$d$.u, function(z) diff(range(z)))) == 0, TRUE)
  if (any(within0) && model %in% c("fe", "twfe")) stop2(paste(xvars[within0], collapse = ", "),
    " does not change over time within units, so fixed effects cannot estimate it. Use random effects.")
  P <- plm::plm(fm, D, model = "pooling")
  FF <- plm::plm(fm, D, model = "within")
  R <- tryCatch(plm::plm(fm, D, model = "random"), error = function(e) NULL)
  hs <- if (!is.null(R)) tryCatch(plm::phtest(FF, R), error = function(e) NULL)
  fF <- plm::pFtest(FF, P)
  lm <- plm::plmtest(P, type = "bp")
  auto <- model == "auto"
  if (auto) model <- if (fF$p.value > .05 && lm$p.value > .05) "pooled" else if (
    is.null(hs) || is.null(R) || hs$p.value < .05) "fe" else "re"
  if (model == "re" && is.null(R)) stop2(
    "Random effects could not be estimated for these data. Use fixed effects.")
  m <- switch(model, pooled = P, fe = FF, re = R,
    twfe = plm::plm(fm, D, model = "within", effect = "twoways"))
  V <- panel_vcov(m, se, nT)
  df <- if (se == "cluster") p$N - 1 else if (se == "dk") nT - 1 else m$df.residual
  cf <- coef_df(coef(m), V, df, nice_term(names(coef(m))))
  r2 <- summary(m)$r.squared[[1]]
  bg <- tryCatch(plm::pbgtest(FF, order = 1), error = function(e) NULL)
  cd <- tryCatch(plm::pcdtest(FF, test = "cd"), error = function(e) NULL)
  bp <- lmtest::bptest(stats::lm(fm, p$d))
  nm <- c(pooled = "Pooled OLS", fe = "Fixed effects", twfe = "Two-way fixed effects",
    re = "Random effects")[[model]]
  TT <- data.frame(
    Test = c("Unit effects exist? F-test, fixed effects against pooled",
      "Unit effects exist? Breusch-Pagan LM, random effects against pooled",
      "Fixed or random? Hausman", "Serial correlation (Breusch-Godfrey)",
      "Heteroskedasticity (Breusch-Pagan)", "Cross-sectional dependence (Pesaran CD)"),
    stat = c(fF$statistic, lm$statistic, if (is.null(hs)) NA else hs$statistic,
      if (is.null(bg)) NA else bg$statistic, bp$statistic, if (is.null(cd)) NA else cd$statistic),
    p = c(fF$p.value, lm$p.value, if (is.null(hs)) NA else hs$p.value,
      if (is.null(bg)) NA else bg$p.value, bp$p.value, if (is.null(cd)) NA else cd$p.value))
  h <- !is.na(TT$p) & TT$p < .05
  TT$Result <- ifelse(is.na(TT$p), "Not available",
    ifelse(h,
      c("Unit effects matter", "Unit effects matter", "Prefer fixed effects", "Problem", "Problem",
        "Problem"),
      c("Pooled OLS is enough", "Pooled OLS is enough", "Random effects acceptable", "Pass", "Pass",
        "Pass")))
  w <- c(p$warn,
    if (model == "pooled" && any(h[1:2])) "Unit effects matter, so pooled OLS is likely biased.",
    if (model == "re" && h[3]) "The Hausman test rejects random effects. Fixed effects are safer.",
    if (se == "classic" && any(h[4:5])) "Serial correlation or heteroskedasticity is present, so ordinary standard errors are too small. Use clustered ones.",
    if (se != "dk" && h[6]) "Units affect each other (cross-sectional dependence). Use Driscoll-Kraay standard errors if you have 20 or more periods, or CS-ARDL.",
    if (se == "cluster" && p$N < 30) paste0("Only ", p$N,
      " units. Clustered standard errors need about 30 or more to be reliable."),
    if (se == "dk" && nT < 20) "Driscoll-Kraay standard errors need a longer panel, about 20 periods or more.",
    if (nT >= 20) "The panel is long. Test the variables for unit roots, because regressions in levels can be spurious.")
  new_result(paste0(nm, " regression for ", y),
    c(paste0("The model uses ", size_text(p), "."),
      if (auto) paste0(nm, " was chosen from the tests below."), effect_text(cf, y, xvars)),
    w,
    list(
      "Regression results" = coef_table(cf,
        paste0(STAR_NOTE, " ",
          c(classic = "Ordinary", cluster = "Unit-clustered", dk = "Driscoll-Kraay")[[se]],
          " standard errors. ", if (model %in% c("fe", "twfe")) "Within " else "", "R-squared = ",
          num(r2), "; N = ", p$n, ".")),
      "Which model? And diagnostic tests" = tbl(
        data.frame(Test = TT$Test, Statistic = ifelse(is.na(TT$stat), "", num(TT$stat)),
          `p-value` = pnum(TT$p), Result = TT$Result, check.names = FALSE),
        "Decisions at the 5% level. Serial correlation and dependence are tested on the fixed effects model.")),
    list("Coefficients" = coef_plot(cf[cf$Term != "Constant",])), cf,
    c(Observations = p$n, Units = p$N, `R-squared` = r2), y, p$sample,
    raw = list(tests = TT, model = model))
}

cips_block <- function(M, trend, lag) {
  TT <- nrow(M)
  N <- ncol(M)
  b <- rowMeans(M)
  db <- c(NA, diff(b))
  lb <- c(NA, b[-TT])
  st <- apply(M, 2, function(z) {
    d <- c(NA, diff(z))
    X <- cbind(1, l = c(NA, z[-TT]), lb, db)
    if (trend) X <- cbind(X, seq_len(TT))
    if (lag) for (j in seq_len(lag)) X <- cbind(X, c(rep(NA, j), d[seq_len(TT - j)]),
      c(rep(NA, j), db[seq_len(TT - j)]))
    ok <- complete.cases(X, d)
    f <- summary(stats::lm(d[ok] ~ X[ok,] - 1))
    f$coefficients[2, 3]
  })
  tr <- if (trend) c(-6.42, 1.70) else c(-6.19, 2.61)
  mean(pmin(pmax(st, tr[1]), tr[2]))
}
# simulated critical values for this N and T under a common-factor unit root
cips_cv <- function(N, TT, trend, lag, R = 400) {
  fixed_seed()
  s <- replicate(R, {
    f <- stats::rnorm(TT + 20)
    M <- apply(matrix(stats::rnorm((TT + 20) * N), TT + 20), 2, function(e) cumsum(e + f))[-(1:20),]
    tryCatch(cips_block(M, trend, lag), error = function(e) NA)
  })
  quantile(s, c(.01, .05, .1), na.rm = TRUE, names = FALSE)
}

#' Panel unit root tests
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param tests Tests to run.
#' @param trend Include a time trend? For the Johansen test: the form of the trend.
#' @param max_lag Largest number of lags to try.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_panel_unit_roots <- function(x, vars, tests = c("LLC", "IPS", "Fisher", "CIPS"), trend = FALSE,
  max_lag = 1, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  need_panel(x)
  need_num(x, vars)
  if (!length(tests)) stop2("Choose at least one test.")
  rows <- list()
  note <- character()
  verd <- list()
  cvs <- list()
  for (v in vars) {
    M <- as_wide(x, v)
    if (skip_extrapolated) M[matrix(x$flags[[v]], nrow(M)) == 2] <- NA
    g <- vapply(seq_len(ncol(M)), function(i) runs_na(M[, i])$inner > 0, TRUE)
    if (any(g)) stop2(v, " has gaps inside some units (",
      paste(utils::head(colnames(M)[g], 3), collapse = ", "), "). Fill them on tab 3 first.")
    keep <- colSums(!is.na(M)) > 0
    M <- M[, keep, drop = FALSE]
    per <- rowSums(is.na(M)) == 0
    if (sum(per) < 10) {
      full <- colSums(is.na(M)) == 0
      if (sum(full) < 2 || nrow(M) < 10) stop2(v,
        ": these tests need at least 10 periods observed for all units.")
      M <- M[, full, drop = FALSE]
      note <- c(note, paste0(v, ": used the ", sum(full), " units with complete data."))
    } else if (!all(per)) {
      M <- M[per, , drop = FALSE]
      note <- c(note, paste0(v, ": used the ", sum(per), " periods observed for all units."))
    }
    vt <- apply(M, 2, var) == 0
    if (any(vt)) stop2(v, " never changes in ",
      paste(utils::head(colnames(M)[vt], 3), collapse = ", "), ". Drop those units.")
    TT <- nrow(M)
    ml <- min(max_lag, max(0, floor(TT / 3) - 3))
    ord <- c()
    one <- function(M, t, tr) {
      D <- as.data.frame(M)
      if (t == "CIPS") {
        k <- paste(ncol(M), nrow(M), tr, ml)
        if (is.null(cvs[[k]])) cvs[[k]] <<- cips_cv(ncol(M), nrow(M), tr, ml)
        s <- cips_block(M, tr, ml)
        cv <- cvs[[k]]
        return(list(s = s, p = NA, r = s < cv[2],
          st = if (s < cv[1]) "***" else if (s < cv[2]) "**" else if (s < cv[3]) "*" else ""))
      }
      r <- suppressWarnings(plm::purtest(D,
        test = c(LLC = "levinlin", IPS = "ips", Fisher = "madwu")[[t]],
        exo = if (tr) "trend" else "intercept", lags = "SIC", pmax = max(ml, 0)))
      q <- r$statistic
      list(s = as.numeric(q$statistic), p = as.numeric(q$p.value), r = q$p.value < .05,
        st = stars(q$p.value))
    }
    for (t in tests) {
      a <- tryCatch(one(M, t, trend),
        error = function(e) stop2(t, " test for ", v, " failed: ", conditionMessage(e)))
      b <- one(diff(M), t, FALSE)
      o <- if (a$r) "I(0)" else if (b$r) "I(1)" else "I(2) or higher"
      ord[t] <- o
      rows[[length(rows) + 1]] <- data.frame(Variable = v, Test = t, Level = paste0(num(a$s), a$st),
        p1 = pnum(a$p), D = paste0(num(b$s), b$st), p2 = pnum(b$p), Order = o)
    }
    tb <- table(ord)
    pk <- c("I(2) or higher", "I(1)", "I(0)")
    pk <- pk[pk %in% names(tb)[tb == max(tb)]][1]
    if ("CIPS" %in% tests) {
      C <- cor(diff(M))
      cd <- sqrt(2 * nrow(diff(M)) / (ncol(M) * (ncol(M) - 1))) * sum(C[upper.tri(C)])
      if (abs(cd) > 1.96) pk <- ord[["CIPS"]]
    } else cd <- NA
    verd[[v]] <- data.frame(Variable = v, Conclusion = pk,
      Reason = if (!is.na(cd) && abs(cd) > 1.96) "CIPS used, because units are correlated" else
        if (length(unique(ord)) == 1) "All tests agree" else paste(names(ord), ord, collapse = ", "))
  }
  R <- do.call(rbind, rows)
  names(R)[c(4, 5, 6)] <- c("p-value", "First difference", "p-value ")
  E <- do.call(rbind, c(verd, make.row.names = FALSE))
  i2 <- E$Variable[grepl("I\\(2", E$Conclusion)]
  new_result("Panel unit root tests", paste0(E$Variable, " appears to be ", E$Conclusion, "."),
    c(note,
      if (length(i2)) paste0(paste(i2, collapse = ", "),
        " may be I(2). Do not use in PMG or CS-ARDL."),
      if (!"CIPS" %in% tests) "LLC, IPS and Fisher assume that units are independent. If they are correlated, use CIPS."),
    list(
      "Order of integration" = tbl(E,
        "CIPS decides when Pesaran's CD test finds dependence between units. Otherwise the majority of tests decides."),
      "Panel unit root tests" = tbl(R,
        paste0(STAR_NOTE, " The null is a unit root in all units. Level tests include a constant",
          if (trend) " and trend", ". CIPS critical values are simulated for this panel size."))),
    verdict = if (length(i2)) "warn" else "good", raw = list(verdict = E, table = R))
}

#' Cross-sectional dependence and slope homogeneity
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' gr <- cm_set_time(cm_example("investment"), "Year", "Firm")
#' cm_dependence(gr, "Investment", c("Value", "Capital"))
#' @export
cm_dependence <- function(x, y, xvars = character(), skip_extrapolated = TRUE) {
  vs <- c(y, xvars)
  roles(y, xvars)
  p <- panel_frame(x, vs, skip_extrapolated)
  w <- list()
  W <- function(v) tapply(v, list(p$d$.t, p$d$.u), mean)
  cd <- function(M) {
    M <- as.matrix(M)
    N <- ncol(M)
    s <- 0
    r <- c()
    for (i in 1:(N - 1)) for (j in (i + 1):N) {
      ok <- !is.na(M[, i]) & !is.na(M[, j])
      if (sum(ok) > 3 && sd(M[ok, i]) > 0 && sd(M[ok, j]) > 0) {
        q <- cor(M[ok, i], M[ok, j])
        s <- s + sqrt(sum(ok)) * q
        r <- c(r, q)
      }
    }
    if (!length(r)) stop2("Units do not overlap enough in time.")
    z <- sqrt(1 / length(r)) * s
    c(cd = z, p = 2 * stats::pnorm(-abs(z)), rho = mean(r), abs = mean(abs(r)))
  }
  T1 <- do.call(rbind,
    lapply(vs, function(v) {
      q <- cd(W(p$d[[v]]))
      data.frame(Variable = v, CD = q[[1]], p = q[[2]], rho = q[[3]], abs = q[[4]])
    }))
  tabs <- list("Pesaran CD test" = tbl(
    data.frame(Variable = T1$Variable, `CD statistic` = paste0(num(T1$CD), stars(T1$p)),
      `p-value` = pnum(T1$p), `Average correlation` = num(T1$rho),
      `Average absolute correlation` = num(T1$abs), check.names = FALSE),
    "The null is independence between units (weak dependence)."))
  D <- NULL
  w <- p$warn
  if (length(xvars)) {
    L <- split(p$d, p$d$.u)
    k <- length(xvars)
    L <- Filter(function(d) nrow(d) > k + 2 && all(vapply(d[xvars], var, 1) > 0), L)
    N <- length(L)
    if (N > 2) {
      dm <- function(d) list(X = scale(as.matrix(d[xvars]), TRUE, FALSE), y = d[[y]] - mean(d[[y]]))
      Q <- lapply(L, dm)
      fe <- solve(Reduce(`+`, lapply(Q, function(q) crossprod(q$X))),
        Reduce(`+`, lapply(Q, function(q) crossprod(q$X, q$y))))
      G <- lapply(Q, function(q) {
        Ti <- length(q$y)
        s <- sum((q$y - q$X %*% fe)^2) / (Ti - 1)
        XX <- crossprod(q$X)
        list(A = XX / s, b = crossprod(q$X, q$y) / s, bi = solve(XX, crossprod(q$X, q$y)), TT = Ti)
      })
      wf <- solve(Reduce(`+`, lapply(G, `[[`, "A")), Reduce(`+`, lapply(G, `[[`, "b")))
      S <- sum(vapply(G, function(g) {
          d <- g$bi - wf
          drop(t(d) %*% g$A %*% d)
        },
        1))
      Tb <- mean(vapply(G, `[[`, 1, "TT"))
      de <- sqrt(N) * (S / N - k) / sqrt(2 * k)
      da <- sqrt(N) * (S / N - k) / sqrt(2 * k * (Tb - k - 1) / (Tb + 1))
      D <- c(de, da)
      pv <- 2 * stats::pnorm(-abs(D))
      tabs[["Slope homogeneity (Pesaran and Yamagata, 2008)"]] <- tbl(
        data.frame(Test = c("Delta", "Adjusted delta"), Statistic = paste0(num(D), stars(pv)),
          `p-value` = pnum(pv), Result = ifelse(pv < .05, "Slopes differ", "Slopes are similar"),
          check.names = FALSE),
        "The null is that all units share the same slopes.")
    } else w <- c(w, "Too few units with enough periods for the slope homogeneity test.")
  }
  dep <- T1$Variable[T1$p < .05]
  het <- !is.null(D) && 2 * stats::pnorm(-abs(D[2])) < .05
  new_result("Cross-sectional dependence and slope tests",
    c(
      if (length(dep)) paste0("Units are correlated in: ", paste(dep, collapse = ", "),
        ". Use CIPS unit root tests, Driscoll-Kraay standard errors or CS-ARDL.") else
        "There is no evidence that units are correlated.",
      if (!is.null(D)) if (het) "Slopes differ between units. Mean group or CS-ARDL estimators are safer than fixed effects." else
        "Slopes are similar across units, so pooled estimators are acceptable."),
    w, tabs, sample = p$sample, raw = list(cd = T1, delta = D))
}

#' Dynamic panel GMM (Arellano-Bond difference or Blundell-Bond system)
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param type Difference or system GMM.
#' @param steps One or two steps.
#' @param y_lags Lags of the dependent variable.
#' @param endogenous Names of endogenous explanatory variables.
#' @param max_instrument_lag Largest lag used as an instrument.
#' @param time_effects Include period effects?
#' @param collapse Collapse the instruments to limit their number?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_gmm <- function(x, y, xvars, type = c("difference", "system"), steps = c("twosteps", "onestep"),
  y_lags = 1, endogenous = character(), max_instrument_lag = 4, time_effects = TRUE,
  collapse = TRUE, skip_extrapolated = TRUE) {
  type <- match.arg(type)
  steps <- match.arg(steps)
  roles(y, xvars)
  endogenous <- intersect(endogenous, xvars)
  p <- panel_frame(x, c(y, xvars), skip_extrapolated)
  if (p$gaps) stop2("Some units have gaps between years. Fill them on tab 3 first.")
  if (p$TT[2] < 4) stop2("GMM needs at least four periods.")
  D <- pd(p)
  y_lags <- as.integer(y_lags)
  mx <- max(2, min(as.integer(max_instrument_lag), length(unique(p$d$.t)) - 2))
  ex <- setdiff(xvars, endogenous)
  fm <- stats::as.formula(paste0(y, " ~ ",
    paste(c(sprintf("lag(%s, 1:%d)", y, y_lags), xvars), collapse = " + "), " | ",
    paste(sprintf("lag(%s, 2:%d)", c(y, endogenous), mx), collapse = " + "),
    if (length(ex)) paste(" |", paste(ex, collapse = " + "))))
  m <- tryCatch(
    suppressWarnings(plm::pgmm(fm, D, effect = if (time_effects) "twoways" else "individual",
      model = steps, transformation = if (type == "system") "ld" else "d", collapse = collapse)),
    error = function(e) stop2("The GMM model could not be estimated (", conditionMessage(e),
      "). Use fewer variables, turn off year effects, or lower the instrument lags."))
  s <- summary(m, robust = TRUE, time.dummies = FALSE)
  C <- s$coefficients
  cf <- data.frame(
    Term = sub("^lag\\((.+), (?:1:)?([0-9]+)\\)([0-9]*)$", "\\1(-\\2\\3)", rownames(C), perl = TRUE),
    Coefficient = C[, 1], Std_error = C[, 2], t_value = C[, 3], p_value = C[, 4], row.names = NULL)
  if (y_lags > 1) cf$Term[1:y_lags] <- paste0(y, "(-", 1:y_lags, ")") else cf$Term[1] <-
    paste0(y, "(-1)")
  ni <- ncol(m$W[[1]])
  a1 <- tryCatch(plm::mtest(m, order = 1, vcov = plm::vcovHC(m)), error = function(e) NULL)
  a2 <- tryCatch(plm::mtest(m, order = 2, vcov = plm::vcovHC(m)), error = function(e) NULL)
  sg <- s$sargan
  g <- function(z, w) if (is.null(z)) NA else as.numeric(z[[w]])
  TT <- data.frame(
    Test = c("AR(1) in differences", "AR(2) in differences",
      if (steps == "twosteps") "Overidentification (Hansen J)" else "Overidentification (Sargan)"),
    stat = c(g(a1, "statistic"), g(a2, "statistic"), g(sg, "statistic")),
    p = c(g(a1, "p.value"), g(a2, "p.value"), g(sg, "p.value")))
  TT$Result <- ifelse(is.na(TT$p), "Not available",
    c(if (is.na(TT$p[1]) || TT$p[1] < .1) "As expected" else "Unusual",
      if (is.na(TT$p[2]) || TT$p[2] > .05) "Pass" else "Problem",
      if (is.na(TT$p[3]) || TT$p[3] > .05) "Pass" else "Problem"))
  rho <- sum(cf$Coefficient[1:y_lags])
  lr <- if (length(xvars) && rho < 1) data.frame(Variable = xvars,
    `Long-run effect` = num(cf$Coefficient[match(xvars, cf$Term)] / (1 - rho), 4),
    check.names = FALSE)
  TT$stat <- ifelse(is.na(TT$stat), "", num(TT$stat))
  TT$p <- pnum(TT$p)
  names(TT)[2:3] <- c("Statistic", "p-value")
  new_result(paste0(if (type == "system") "System" else "Difference", " GMM for ", y),
    c(paste0("The model uses ", p$N, " units and ", ni, " instruments."),
      paste0("The lagged dependent variable has a coefficient of ", num(rho), ", so ",
        if (rho > .8) "the series is highly persistent." else if (rho > 0) "past values carry over in part." else
          "there is little persistence."),
      effect_text(cf, y, xvars, "In the short run, ")),
    c(p$warn,
      if (ni > p$N) "There are more instruments than units. This weakens the Hansen test. Lower the instrument lags or keep 'collapse' on.",
      if (length(a2) && a2$p.value < .05) "Second-order serial correlation is present, so the instruments are not valid. Add another lag of the dependent variable.",
      if (length(sg) && sg$p.value < .05) "The overidentification test rejects the instruments.",
      if (steps == "twosteps" && length(sg) && sg$p.value > .99) "A Hansen p-value close to 1 is a sign of too many instruments.",
      if (p$N < 30) "GMM is designed for many units and few periods. With few units, the results are unreliable.",
      if (p$TT[2] > 15) "The panel is long for GMM. Consider PMG or CS-ARDL."),
    Filter(Negate(is.null),
      list(
        "GMM results" = coef_table(cf,
          paste0(STAR_NOTE,
            if (steps == "twosteps") " Two-step with Windmeijer-corrected" else
              " One-step with robust",
            " standard errors. ", if (time_effects) "Year effects included. ", ni, " instruments",
            if (collapse) " (collapsed)", ".")),
        "Validity tests" = tbl(TT, "AR(1) is normally present. AR(2) should not be."),
        "Long-run effects" = if (!is.null(lr)) tbl(lr,
          "Short-run coefficient divided by one minus the lagged dependent coefficients."))),
    list(), cf, c(Observations = p$n, Units = p$N, Instruments = ni), y, p$sample,
    raw = list(coef = cf, tests = TT))
}

# ---- panel ARDL: pooled mean group, mean group, dynamic fixed effects, CS-ARDL ----
pardl_data <- function(p, y, xs, pl, ql, csa = 0L) {
  d <- p$d
  av <- NULL
  if (csa >= 0) av <- lapply(c(y, xs), function(v) tapply(d[[v]], d$.t, mean))
  lapply(split(d, d$.u), function(u) {
    u <- u[order(u$.t),]
    n <- nrow(u)
    L <- function(v, l) if (l) c(rep(NA, min(l, n)), v[seq_len(max(0, n - l))]) else v
    D <- function(v) c(NA, v[-1] - v[-n])
    Y <- u[[y]]
    W <- cbind(Constant = rep(1, n))
    if (pl > 1) for (j in 1:(pl - 1)) W <- cbind(W, L(D(Y), j))
    if (pl > 1) colnames(W)[-1] <- sprintf("D.%s(-%d)", y, 1:(pl - 1))
    for (v in xs) if (ql > 0) for (j in 0:(ql - 1)) {
      W <- cbind(W, L(D(u[[v]]), j))
      colnames(W)[ncol(W)] <- if (j) sprintf("D.%s(-%d)", v, j) else paste0("D.", v)
    }
    H <- NULL
    if (csa >= 0) for (i in seq_along(av)) for (j in 0:csa) H <- cbind(H,
      av[[i]][match(u$.t - j, as.numeric(names(av[[i]])))])
    X <- as.matrix(u[xs])
    if (ql > 0) X <- rbind(NA, X[-n, , drop = FALSE])
    colnames(X) <- xs
    A <- list(dy = D(Y), ly = L(Y, 1), X = X, W = W, H = H)
    ok <- complete.cases(A$dy, A$ly, X, W, if (is.null(H)) rep(0, n) else H)
    list(dy = A$dy[ok], ly = A$ly[ok], X = X[ok, , drop = FALSE], W = W[ok, , drop = FALSE],
      H = if (!is.null(H)) H[ok, , drop = FALSE], n = sum(ok))
  })
}
ols_u <- function(y, X) {
  q <- qr(X)
  if (q$rank < ncol(X)) return(NULL)
  b <- qr.coef(q, y)
  e <- y - X %*% b
  list(b = b, V = sum(e^2) / (length(y) - ncol(X)) * chol2inv(qr.R(q)), rss = sum(e^2))
}

#' Panel ARDL: PMG, MG, DFE and CS-ARDL
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param estimator Estimator to use.
#' @param p Lags of the dependent variable.
#' @param q Lags of the explanatory variables.
#' @param csa_lags Lags of the cross-section averages. NULL chooses them.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_panel_ardl <- function(x, y, xvars, estimator = c("PMG", "MG", "DFE", "CS-ARDL"), p = 1, q = 1,
  csa_lags = NULL, skip_extrapolated = TRUE) {
  estimator <- match.arg(estimator)
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  f <- panel_frame(x, c(y, xvars), skip_extrapolated)
  if (f$gaps) stop2("Some units have gaps between periods. Fill them on tab 3 first.")
  p <- as.integer(p)
  q <- as.integer(q)
  if (p < 1 || q < 0) stop2(
    "Use at least 1 lag of the dependent variable and 0 or more lags of the others.")
  k <- length(xvars)
  cs <- estimator == "CS-ARDL"
  if (is.null(csa_lags) || is.na(csa_lags)) csa_lags <- floor(length(unique(f$d$.t))^(1 / 3))
  L <- pardl_data(f, y, xvars, p, q, if (cs) as.integer(csa_lags) else -1L)
  np <- 1 + k + p + k * q + if (cs) (k + 1) * (csa_lags + 1) else 0
  ok <- vapply(L, function(d) d$n >= np + 3, TRUE)
  drp <- names(L)[!ok]
  L <- L[ok]
  N <- length(L)
  if (N < 3) stop2("Too few periods per unit for this model. Each unit needs at least ",
    np + 3 + max(p, q), " periods. Use fewer variables or lags.")
  n <- vapply(L, `[[`, 1L, "n")
  W0 <- colnames(L[[1]]$W)
  w <- c(f$warn,
    if (length(drp)) paste0("Dropped units with too few periods: ",
      paste(utils::head(drp, 8), collapse = ", "), if (length(drp) > 8) " and others", "."))
  # unit by unit
  U <- lapply(L, function(d) {
    Z <- cbind(d$ly, d$X, d$W, d$H)
    m <- ols_u(d$dy, Z)
    if (is.null(m)) stop2("Some variables are exact combinations of others in one of the units.")
    ph <- m$b[1]
    c(-m$b[2:(k + 1)] / ph, ph, m$b[(k + 2):(k + 1 + length(W0))])
  })
  U <- do.call(rbind, U)
  colnames(U) <- c(xvars, "ECT", W0)
  mg <- colMeans(U)
  Vmg <- crossprod(scale(U, TRUE, FALSE)) / (N * (N - 1))
  indiv <- NULL
  ll <- NA
  hz <- NULL
  if (estimator %in% c("MG", "CS-ARDL")) {
    th <- mg[1:k]
    Vt <- Vmg[1:k, 1:k, drop = FALSE]
    sr <- coef_df(mg[-(1:k)], Vmg[-(1:k), -(1:k), drop = FALSE])
    indiv <- U
  } else if (estimator == "DFE") {
    dm <- function(v) v - mean(v)
    Z <- do.call(rbind,
      lapply(L, function(d) apply(cbind(ECT = d$ly, d$X, d$W[, -1, drop = FALSE]), 2, dm)))
    Yy <- unlist(lapply(L, function(d) dm(d$dy)))
    g <- rep(seq_len(N), n)
    qz <- qr(Z)
    b <- qr.coef(qz, Yy)
    e <- drop(Yy - Z %*% b)
    A <- chol2inv(qr.R(qz))
    S <- rowsum(Z * e, g)
    V <- N / (N - 1) * (sum(n) - 1) / (sum(n) - N - ncol(Z)) * A %*% crossprod(S) %*% A
    th <- -b[2:(k + 1)] / b[1]
    J <- cbind(-th / b[1], diag(-1 / b[1], k))
    Vt <- J %*% V[1:(k + 1), 1:(k + 1)] %*% t(J)
    i <- setdiff(seq_along(b), 2:(k + 1))
    sr <- coef_df(b[i], V[i, i, drop = FALSE], N - 1)
    names(th) <- xvars
  } else {
    # Pesaran, Shin and Smith (1999): back-substitution until the likelihood stops changing
    Q <- lapply(L, function(d) {
      q <- qr(d$W)
      r <- function(z) qr.resid(q, z)
      list(dy = r(d$dy), ly = r(d$ly), X = r(d$X), n = d$n)
    })
    con <- function(th) {
      v <- lapply(Q, function(d) {
        ec <- d$ly - d$X %*% th
        ph <- sum(ec * d$dy) / sum(ec^2)
        s <- sum((d$dy - ph * ec)^2) / d$n
        c(ph, s)
      })
      do.call(rbind, v)
    }
    LL <- function(c) -sum(n / 2 * (log(2 * pi * c[, 2]) + 1))
    best <- NULL
    for (s in list(apply(U[, 1:k, drop = FALSE], 2, median), mg[1:k], {
      X <- do.call(rbind, lapply(Q, `[[`, "X"))
      lm.fit(X, unlist(lapply(Q, `[[`, "ly")))$coefficients
    })) {
      th <- s
      c0 <- con(th)
      l0 <- LL(c0)
      for (it in 1:2000) {
        A <- Reduce(`+`,
          lapply(seq_len(N), function(i) c0[i, 1]^2 / c0[i, 2] * crossprod(Q[[i]]$X)))
        B <- Reduce(`+`,
          lapply(seq_len(N),
            function(i) c0[i, 1] / c0[i, 2] * crossprod(Q[[i]]$X, Q[[i]]$dy - c0[i, 1] * Q[[i]]$ly)))
        nw <- -solve(A, B)
        c1 <- con(nw)
        l1 <- LL(c1)
        dl <- abs(l1 - l0)
        th <- nw
        c0 <- c1
        l0 <- l1
        if (dl < 1e-10) break
      }
      o <- stats::optim(drop(th), function(z) -LL(con(z)), method = "BFGS",
        control = list(reltol = 1e-14))
      if (-o$value > l0) {
        th <- o$par
        c0 <- con(th)
        l0 <- -o$value
      }
      if (is.null(best) || l0 > best$l) best <- list(th = drop(th), c = c0, l = l0)
    }
    th <- best$th
    c0 <- best$c
    ll <- best$l
    names(th) <- xvars
    # information matrix for (theta, phi_1..phi_N), short-run terms partialled out
    I <- matrix(0, k + N, k + N)
    for (i in seq_len(N)) {
      d <- Q[[i]]
      ec <- d$ly - d$X %*% th
      f0 <- c0[i, 1]
      s <- c0[i, 2]
      I[1:k, 1:k] <- I[1:k, 1:k] + f0^2 / s * crossprod(d$X)
      I[1:k, k + i] <- I[k + i, 1:k] <- -f0 / s * crossprod(d$X, ec)
      I[k + i, k + i] <- sum(ec^2) / s
    }
    Vt <- solve(I)[1:k, 1:k, drop = FALSE]
    G <- do.call(rbind,
      lapply(seq_len(N), function(i) {
        d <- L[[i]]
        Z <- cbind(d$ly - d$X %*% th, d$W)
        qr.coef(qr(Z), d$dy)
      }))
    colnames(G) <- c("ECT", W0)
    rownames(G) <- names(L)
    sr <- coef_df(colMeans(G), crossprod(scale(G, TRUE, FALSE)) / (N * (N - 1)))
    indiv <- cbind(matrix(th, N, k, byrow = TRUE, dimnames = list(NULL, xvars)), G)
    dd <- mg[1:k] - th
    Vd <- Vmg[1:k, 1:k, drop = FALSE] - Vt
    H <- tryCatch(drop(t(dd) %*% solve(Vd) %*% dd), error = function(e) NA)
    hz <- if (is.na(H) || H < 0) c(NA, NA) else c(H, pchisq(H, k, lower.tail = FALSE))
  }
  long <- coef_df(th, Vt, if (estimator == "DFE") N - 1 else Inf, xvars)
  sr$Term <- nice_term(sub("^ECT$", "ECT(-1)", sr$Term))
  ec <- sr[sr$Term == "ECT(-1)",]
  lr <- transform(long, Term = paste("LR:", long$Term))
  es <- if (!is.null(indiv)) indiv[, "ECT"]
  conv <- ec$Coefficient < 0 && ec$p_value < .05
  tabs <- list(
    "Long-run coefficients" = coef_table(long,
      paste0(STAR_NOTE,
        if (estimator == "PMG") " Long-run coefficients are the same for all units." else
          if (estimator == "DFE") " Unit-clustered standard errors." else
          " Averages of unit-specific estimates.")),
    "Short-run coefficients" = coef_table(sr,
      paste0(if (estimator == "DFE") "Common to all units. " else "Averages across units. ",
        "ECT(-1) is the speed of adjustment. N = ", sum(n),
        if (!is.na(ll)) paste0("; log-likelihood = ", num(ll)),
        if (cs) paste0(". Cross-section averages with ", csa_lags,
          " lag(s) are included but not shown"),
        ".")))
  if (!is.null(hz)) tabs[["PMG or MG? Hausman test"]] <- tbl(
    data.frame(Statistic = if (is.na(hz[1])) "Not available" else num(hz[1]),
      `p-value` = pnum(hz[2]),
      Result = if (is.na(hz[2])) "Not available" else if (hz[2] > .05) "PMG is acceptable" else
        "Prefer MG",
      check.names = FALSE),
    "The null is that all units share the same long-run coefficients.")
  if (!is.null(es) && N <= 60) tabs[["Speed of adjustment by unit"]] <- tbl(
    data.frame(Unit = names(L), `ECT(-1)` = num(es), check.names = FALSE))
  sm <- f$sample
  nm <- if (cs) "CS-ARDL" else paste0("Panel ARDL (", estimator, ")")
  new_result(paste0(nm, " for ", y),
    c(
      paste0("The model uses ", N, " units and ", sum(n), " observations, with ", p, " lag(s) of ",
        y, " and ", q, " of the other variables."),
      if (conv) paste0("The error correction term is ", num(ec$Coefficient),
        " and significant, so there is a stable long-run relationship: ",
        if (ec$Coefficient >= -1) paste0("about ", round(-100 * ec$Coefficient),
          "% of a gap is closed each period.") else
          "a value below -1 means that adjustment overshoots.") else
        "The error correction term is not negative and significant, so a long-run relationship is not supported.",
      if (conv) effect_text(long, y, xvars, "In the long run, ")),
    c(w, if (!conv) "Do not interpret the long-run coefficients.",
      if (!is.null(hz) && !is.na(hz[2]) && hz[2] <= .05) "The Hausman test rejects a common long run. Use MG.",
      if (!cs) "PMG, MG and DFE assume that units are independent. Check with the dependence test, and use CS-ARDL if they are not.",
      if (cs && min(n) < 30) "CS-ARDL uses many coefficients per unit and works best with 30 or more periods.",
      if (!is.null(es) && any(es > 0)) paste0(sum(es > 0),
        " unit(s) have a positive error correction term, meaning no adjustment."),
      "The variables must not be I(2). Check with the panel unit root tests."),
    tabs,
    Filter(Negate(is.null),
      list("Speed of adjustment by unit" = if (!is.null(es)) bar_plot(names(L), es,
        "Error correction term"))),
    rbind(lr, ec), c(Observations = sum(n), Units = N), y, sm,
    verdict = if (conv) "good" else "warn",
    raw = list(long = long, short = sr, ll = ll, hausman = hz, units = indiv))
}
