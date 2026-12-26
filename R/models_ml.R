# ---------------------------------------------------------------------------
# Forecasting and machine learning prediction
# Rules followed here: every method is judged on data it has not seen, simple
# benchmarks are always included, and the winner is checked on further data
# that played no part in choosing it.
# ---------------------------------------------------------------------------
sc_fit <- function(X) {
  m <- colMeans(X)
  s <- apply(X, 2, sd)
  s[!is.finite(s) | s == 0] <- 1
  list(m = m, s = s)
}
sc_do <- function(X, k) sweep(sweep(X, 2, k$m), 2, k$s, "/")
knn_pred <- function(X, y, N, ks) {
  ks <- pmin(ks, nrow(X))
  a <- rowSums(X^2)
  out <- matrix(0, nrow(N), length(ks))
  for (i in seq_len(nrow(N))) {
    o <- order(a - 2 * drop(X %*% N[i,]))[seq_len(max(ks))]
    m <- cumsum(y[o]) / seq_along(o)
    out[i,] <- m[ks]
  }
  out
}
xgb_fit <- function(X, y, cls, depth, n, eta = .05) {
  d <- xgboost::xgb.DMatrix(X, label = y, nthread = 1)
  xgboost::xgb.train(
    params = list(objective = if (cls) "binary:logistic" else "reg:squarederror", max_depth = depth,
      eta = eta, subsample = .8, colsample_bytree = .8, min_child_weight = if (cls) 1 else 3,
      nthread = 1),
    data = d, nrounds = n, verbose = 0)
}
xgb_pred <- function(m, N) as.numeric(stats::predict(m, xgboost::xgb.DMatrix(N, nthread = 1)))

# packages behind each learning method
ML_PKG <- c(lasso = "glmnet", ridge = "glmnet", enet = "glmnet", tree = "rpart", rf = "ranger",
  gbm = "gbm", xgb = "xgboost", svm = "e1071", nnet = "nnet")
need_ml <- function(methods, forecasting = FALSE) {
  p <- ML_PKG[names(ML_PKG) %in% setdiff(methods, if (forecasting) "nnet")]
  need_pkg(unique(unname(p)), "The chosen machine learning methods")
}

# ---- forecasting -----------------------------------------------------------------
FCM <- c("Naive (last value)" = "naive", "Seasonal naive (same season last year)" = "snaive",
  "Random walk with drift" = "drift", "Exponential smoothing (ETS)" = "ets",
  "ARIMA (automatic)" = "arima", "Theta" = "theta", "Linear regression on past values" = "linear",
  "Lasso" = "lasso", "Random forest" = "rf", "Gradient boosting" = "gbm", "XGBoost" = "xgb",
  "Support vector machine" = "svm", "Nearest neighbours" = "knn", "Neural network" = "nnet")
FC_ML <- c("linear", "lasso", "rf", "gbm", "xgb", "svm", "knn")
# one regression per horizon: only values known on the forecast date are used
fc_features <- function(z, P, freq, d, L, idx) {
  n <- length(z)
  u <- if (d) c(NA, diff(z)) else z
  FF <- vapply(0:(L - 1), function(j) lagv(u, j), numeric(n))
  colnames(FF) <- paste0(if (d) "change" else "value", ", lag ", 1:L)
  if (length(P)) for (v in colnames(P)) {
    q <- P[, v]
    G <- vapply(0:1, function(j) lagv(q, j), numeric(n))
    colnames(G) <- paste0(v, ", lag ", 1:2)
    FF <- cbind(FF, G)
  }
  FF
}
fc_learn <- function(m, X, y, x0) {
  s <- apply(X, 2, sd) > 1e-12
  if (!any(s)) return(mean(y))
  X <- X[, s, drop = FALSE]
  x0 <- x0[, s, drop = FALSE]
  k <- sc_fit(X)
  Z <- sc_do(X, k)
  z0 <- sc_do(x0, k)
  n <- nrow(X)
  my <- mean(y)
  sy <- sd(y)
  if (sy < 1e-12) return(my)
  w <- (y - my) / sy
  p <- switch(m,
    linear = {
      q <- qr(cbind(1, Z))
      b <- qr.coef(q, w)
      b[is.na(b)] <- 0
      sum(c(1, z0) * b)
    },
    lasso = if (ncol(Z) < 2) { sum(z0 * stats::coef(stats::lm(w ~ Z))[-1]) } else {
      f <- glmnet::glmnet(Z, w, nlambda = 60)
      r <- colSums((w - stats::predict(f, Z))^2)
      i <- which.min(n * log(r / n) + f$df * log(n))
      stats::predict(f, z0)[i]
    },
    rf = stats::predict(
      ranger::ranger(x = as.data.frame(Z), y = w, num.trees = 300, min.node.size = 3,
        num.threads = 1, seed = the$seed),
      as.data.frame(z0), num.threads = 1)$predictions,
    gbm = {
      mn <- max(2, min(10, floor(n * .7 / 4) - 1))
      f <- gbm::gbm.fit(as.data.frame(Z), w, distribution = "gaussian", n.trees = 150,
        interaction.depth = 2, shrinkage = .05, bag.fraction = .7, n.minobsinnode = mn,
        verbose = FALSE, keep.data = FALSE)
      stats::predict(f, as.data.frame(z0), n.trees = 150)
    },
    xgb = xgb_pred(xgb_fit(Z, w, FALSE, 2, 120), z0),
    svm = stats::predict(
      e1071::svm(Z, w, scale = FALSE, cost = 1, gamma = 1 / ncol(Z), epsilon = .1), z0),
    knn = knn_pred(Z, w, z0, max(3, round(sqrt(n) * .8)))[1, 1])
  my + sy * as.numeric(p)[1]
}
fc_one <- function(z, h, freq, m, P = NULL, sea = NULL) {
  n <- length(z)
  tz <- ts(z, frequency = freq)
  if (m == "naive") return(rep(z[n], h))
  if (m == "snaive") return(z[n - freq + ((seq_len(h) - 1) %% freq) + 1])
  if (m == "drift") return(z[n] + seq_len(h) * (z[n] - z[1]) / (n - 1))
  if (m == "ets") return(as.numeric(forecast::forecast(forecast::ets(tz), h = h)$mean))
  if (m == "arima") return(as.numeric(forecast::forecast(forecast::auto.arima(tz), h = h)$mean))
  if (m == "theta") return(as.numeric(forecast::thetaf(tz, h = h)$mean))
  if (m == "nnet") {
    fixed_seed()
    return(as.numeric(
      forecast::forecast(suppressWarnings(forecast::nnetar(tz, repeats = 15)), h = h)$mean))
  }
  fixed_seed()
  d <- tryCatch(forecast::ndiffs(z, max.d = 1), error = function(e) 1)
  L <- if (freq == 12) 6 else if (freq == 4) 5 else if (n > 300) 5 else 3
  L <- max(1, min(L, floor(n / 8)))
  FF <- fc_features(z, P, freq, d, L)
  vapply(seq_len(h),
    function(j) {
      y <- lagv(z, -j) - if (d) z else 0
      X <- FF
      if (freq > 1 && n > 4 * freq) {
        sn <- (sea + j - 1) %% freq + 1
        S <- vapply(2:freq, function(q) as.numeric(sn == q), numeric(n))
        colnames(S) <- paste("season", 2:freq)
        X <- cbind(X, S)
      }
      ok <- complete.cases(X, y)
      if (sum(ok) < 12 || (m == "linear" && sum(ok) < ncol(X) + 6)) stop2("too few observations")
      fc_learn(m, X[ok, , drop = FALSE], y[ok], X[n, , drop = FALSE]) + if (d) z[n] else 0
    },
    1)
}
fc_run <- function(z, h, freq, methods, tests, P = NULL, sea = NULL, minn = 0, tick = NULL) {
  n <- length(z)
  lo <- max(minn, 15, 2 * freq + 5)
  cuts <- seq(max(lo, n - h - tests + 1), n - h)
  if (n - h < lo) stop2("The series is too short. At least ", lo + h,
    " observed values are needed to forecast ", h, " period(s) ahead. Forecast fewer periods.")
  E <- array(NA_real_, c(length(cuts), h, length(methods)), list(NULL, NULL, methods))
  bad <- character()
  for (m in methods) {
    r <- lapply(cuts,
      function(k) tryCatch(
        suppressWarnings(
          fc_one(z[1:k], h, freq, m, if (!is.null(P)) P[1:k, , drop = FALSE], sea[1:k])),
        error = function(e) conditionMessage(e)))
    g <- vapply(r, function(q) is.numeric(q) && all(is.finite(q)), TRUE)
    if (!all(g)) {
      bad[m] <- if (is.character(r[[which(!g)[1]]])) r[[which(!g)[1]]] else "no finite forecast"
      next
    }
    for (i in seq_along(cuts)) E[i, , m] <- r[[i]] - z[cuts[i] + seq_len(h)]
    if (!is.null(tick)) tick(m)
  }
  ok <- setdiff(methods, names(bad))
  FF <- vapply(ok,
    function(m) tryCatch(suppressWarnings(fc_one(z, h, freq, m, P, sea)),
      error = function(e) rep(NA_real_, h)),
    numeric(h))
  FF <- matrix(FF, h, dimnames = list(NULL, ok))
  g <- colSums(!is.finite(FF)) == 0
  ok <- ok[g]
  list(E = E[, , ok, drop = FALSE], FF = FF[, g, drop = FALSE], cuts = cuts, bad = bad)
}
rmse_all <- function(E) apply(E, 3, function(e) sqrt(mean(e^2)))
# Diebold-Mariano test with the small-sample correction of Harvey, Leybourne and Newbold (1997)
dm_test <- function(e1, e2, h) {
  d <- rowMeans(e1^2) - rowMeans(e2^2)
  n <- length(d)
  if (n < 6 || sd(d) < 1e-14) return(c(NA, NA))
  g <- function(k) sum((d[(k + 1):n] - mean(d)) * (d[1:(n - k)] - mean(d))) / n
  v <- g(0) + if (h > 1 && n > h) 2 * sum(vapply(1:(h - 1), g, 1)) else 0
  if (v <= 0) v <- g(0)
  s <- mean(d) / sqrt(v / n) * sqrt(max((n + 1 - 2 * h + h * (h - 1) / n) / n, 1 / n))
  c(s, 2 * pt(-abs(s), n - 1))
}

#' Forecast with classical and machine learning methods, compared on past dates
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param horizon Number of periods ahead.
#' @param predictors Names of the predictors.
#' @param methods Forecasting methods to compare.
#' @param tests Number of past periods used to test the forecasts.
#' @param average Add the average of all methods?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_forecast <- function(x, y, horizon = 4, predictors = character(),
  methods = c("naive", "snaive", "drift", "ets", "arima", "theta", "linear", "lasso", "rf", "gbm",
    "svm", "nnet"),
  tests = 16, average = TRUE, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  roles(y, predictors)
  if (is.null(x$time)) stop2("Forecasting needs a time column.")
  methods <- match.arg(methods, unname(FCM), several.ok = TRUE)
  need_ml(methods, TRUE)
  h <- as.integer(horizon)
  if (h < 1 || h > 60) stop2("Choose between 1 and 60 periods ahead.")
  tests <- as.integer(tests)
  if (tests < 4) stop2("At least 4 test dates are needed.")
  methods <- union("naive", methods)
  freq <- if (x$dated) x$freq else 1
  if (freq == 1) methods <- setdiff(methods, "snaive")
  base <- "naive"
  lab <- function(m) ifelse(m == "avg", "Average of the methods",
    sub(" \\(.*", "", names(FCM)[match(m, FCM)]))
  need_num(x, c(y, predictors))
  if (is_panel(x)) return(
    fc_panel(x, y, h, predictors, methods, tests, average, skip_extrapolated, lab, freq))
  f <- ts_frame(x, c(y, predictors), skip_extrapolated, 20)
  z <- f$d[[y]]
  n <- f$n
  if (n > 1500) {
    cut <- n - 1500
    z <- z[-seq_len(cut)]
  } else cut <- 0
  nn <- length(z)
  P <- if (length(predictors)) {
    M <- as.matrix(f$d[predictors])
    M <- M[(cut + 1):n, , drop = FALSE]
    apply(M, 2,
      function(q) if (tryCatch(forecast::ndiffs(q, max.d = 1), error = function(e) 1)) c(NA,
        diff(q)) else q)
  }
  ix <- x$idx[match(f$lab, labels_of(x))][(cut + 1):n]
  sea <- if (freq > 1) ix %% freq + 1
  if (nn > 600) tests <- min(tests, 20)
  tk <- shiny::getDefaultReactiveDomain()
  tick <- if (!is.null(tk)) function(m) shiny::setProgress(detail = paste(lab(m), "done"),
    session = tk)
  r <- fc_run(z, h, freq, methods, tests, P, sea, 0, tick)
  E <- r$E
  FF <- r$FF
  ms <- colnames(FF)
  if (average && length(setdiff(ms, c("naive", "snaive"))) >= 2) {
    k <- setdiff(ms, c("naive", "snaive"))
    A <- apply(E[, , k, drop = FALSE], 1:2, mean)
    E <- array(c(E, A), c(dim(E)[1:2], length(ms) + 1), list(NULL, NULL, c(ms, "avg")))
    FF <- cbind(FF, avg = rowMeans(FF[, k, drop = FALSE]))
    ms <- c(ms, "avg")
  }
  nt <- length(r$cuts)
  R <- rmse_all(E)
  mae <- apply(E, 3, function(e) mean(abs(e)))
  ac <- vapply(r$cuts, function(k) z[k + seq_len(h)], numeric(h))
  ac <- t(matrix(ac, h))
  pos <- all(z > 0)
  mape <- if (pos) apply(E, 3, function(e) 100 * mean(abs(e / ac)))
  dm <- t(vapply(ms,
    function(m) if (m == base) c(NA, NA) else dm_test(E[, , m, drop = TRUE] |> matrix(nt),
      matrix(E[, , base], nt), h),
    numeric(2)))
  o <- order(R)
  best <- ms[o[1]]
  # honest check: choose on the earlier dates, judge on the later ones
  half <- floor(nt / 2)
  chk <- if (half >= 4) {
    a <- rmse_all(E[1:half, , , drop = FALSE])
    b <- rmse_all(E[(half + 1):nt, , , drop = FALSE])
    w <- ms[which.min(a)]
    list(w = w, r = b[[w]], n = b[[base]])
  }
  eb <- matrix(E[, , best], nt)
  se <- cummax(sqrt(colMeans(eb^2)))
  q <- stats::qt(.975, max(nt - 1, 3)) * sqrt(1 + 1 / nt)
  lo <- FF[, best] - q * se
  hi <- FF[, best] + q * se
  li <- max(ix) + seq_len(h)
  lb <- if (x$dated) period_label(li, x$freq) else paste0("+", seq_len(h))
  tn <- if (x$dated) li / x$freq else li
  acc <- data.frame(Method = lab(ms[o]), RMSE = sig(R[o]), MAE = sig(mae[o]), check.names = FALSE)
  if (pos) acc[["Error (%)"]] <- num(mape[o], 2)
  acc[["Compared with naive"]] <- paste0(ifelse(R[o] <= R[[base]], "", "+"),
    num(100 * (R[o] / R[[base]] - 1), 1), "%")
  acc[["Compared with naive"]][ms[o] == base] <- "benchmark"
  acc[["Difference p-value"]] <- ifelse(is.na(dm[o, 2]), "", pnum(dm[o, 2]))
  FT <- data.frame(Period = lb, `Best method` = sig(FF[, best]), `Lower 95%` = sig(lo),
    `Upper 95%` = sig(hi), check.names = FALSE)
  FA <- if (h <= 6) {
    M <- matrix(sig(t(FF[, ms[o], drop = FALSE])), length(ms))
    colnames(M) <- lb
    data.frame(Method = lab(ms[o]), M, check.names = FALSE)
  } else {
    k5 <- utils::head(ms[o], 5)
    data.frame(Period = lb, matrix(sig(FF[, k5]), h, dimnames = list(NULL, lab(k5))),
      check.names = FALSE)
  }
  gain <- 1 - R[[best]] / R[[base]]
  sgn <- !is.na(dm[best, 2]) && dm[best, 2] * (length(ms) - 1) < .05
  sh <- max(1, nn - max(40, 5 * h, 6 * freq) + 1):nn
  tt <- time_num(x)[match(f$lab, labels_of(x))][(cut + 1):n]
  H <- data.frame(t = tt[sh], y = z[sh], s = "Observed")
  C <- data.frame(t = c(tt[nn], tn), y = c(z[nn], FF[, best]), s = "Forecast", lo = c(z[nn], lo),
    hi = c(z[nn], hi))
  ax <- if (x$dated) ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 7)))) else
    ggplot2::scale_x_continuous()
  g1 <- ggplot2::ggplot(H, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_ribbon(data = C,
    ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = PAL[2], alpha = .18) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$s), linewidth = .8) +
    ggplot2::geom_line(data = C, ggplot2::aes(colour = .data$s), linewidth = .9) +
    ggplot2::geom_point(data = C[-1,], ggplot2::aes(colour = .data$s), size = 1.8) +
    ggplot2::scale_colour_manual(values = c(Observed = PAL[1], Forecast = PAL[2])) + theme_cm() +
    ax + ggplot2::labs(x = NULL, y = y,
      caption = paste0(lab(best), ". Shaded: 95% interval, from errors on past dates"))
  top <- utils::head(ms[o], 5)
  G <- do.call(rbind,
    lapply(top, function(m) data.frame(t = c(tt[nn], tn), y = c(z[nn], FF[, m]), s = lab(m))))
  G$s <- factor(G$s, lab(top))
  H2 <- H[utils::tail(seq_len(nrow(H)), max(15, 3 * h)),]
  g2 <- ggplot2::ggplot(G, ggplot2::aes(.data$t, .data$y, colour = .data$s)) +
    ggplot2::geom_line(data = H2, colour = "#8b93a0", linewidth = .8) +
    ggplot2::geom_line(linewidth = .9) + ggplot2::scale_colour_manual(values = PAL) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2)) + theme_cm() + ax +
    ggplot2::labs(x = NULL, y = y,
      caption = "The five methods with the smallest errors. Grey: observed")
  g3 <- bar_plot(lab(ms), R, "Typical error on past dates (RMSE)", lab(base)) +
    ggplot2::labs(caption = "Shorter is better. Blue: the naive benchmark")
  P1 <- list("Forecast" = g1, "Forecasts by method" = g2, "Accuracy of the methods" = g3)
  TT <- list(
    "Forecast" = tbl(FT,
      paste0("Method: ", lab(best), ". Intervals come from the errors made on ", nt,
        " past dates, so they include model error, but not breaks that have never happened before.")),
    "Accuracy on past dates" = tbl(acc,
      paste0("Each method forecast 1 to ", h, " period(s) ahead from ", nt,
        " past dates, using only data known at the time. RMSE and MAE are typical errors. The p-value tests whether the errors differ from the naive forecast (Diebold-Mariano, corrected for small samples). When many methods compete, one can look good by luck, so read the check on unseen dates too.")),
    "Forecasts by all methods" = tbl(FA,
      if (h <= 6) "Ordered from the smallest error on past dates." else
        "The five methods with the smallest errors on past dates."))
  if (any(c("rf", "gbm", "xgb", "lasso", "linear") %in% ms) && length(predictors) &&
      is_installed("ranger")) {
    fixed_seed()
    d <- tryCatch(forecast::ndiffs(z, max.d = 1), error = function(e) 1)
    X <- fc_features(z, P, freq, d, if (freq > 1) freq + 1 else 3)
    yy <- lagv(z, -1) - if (d) z else 0
    ok <- complete.cases(X, yy)
    D <- as.data.frame(X[ok,])
    im <- ranger::ranger(x = D, y = yy[ok], num.trees = 500, importance = "permutation",
      num.threads = 1, seed = the$seed)$variable.importance
    im <- pmax(im, 0)
    if (sum(im) > 0) {
      im <- sort(100 * im / sum(im), decreasing = TRUE)
      im <- utils::head(im, 10)
      P1[["Which past values help most"]] <- bar_plot(names(im), as.numeric(im),
        "Share of importance (%), random forest, one period ahead")
    }
  }
  new_result(paste0("Forecast of ", y),
    c(
      paste0("The most accurate method on past dates is ", lab(best),
        if (best != base) paste0(". Its typical error is ", num(100 * abs(gain), 0), "% ",
          if (gain >= 0) "smaller" else "larger", " than that of the naive forecast",
          if (sgn) ", and the difference is significant at 5%, allowing for the number of methods tried." else
            ". Allowing for the number of methods tried, this is not significant at 5%.") else
          ". No other method beats repeating the last value."),
      paste0("Forecast for ", lb[h], ": ", sig(FF[h, best]), " (95% interval ", sig(lo[h]), " to ",
        sig(hi[h]), ")."),
      if (!is.null(chk)) paste0("Check on unseen dates: ", lab(chk$w), ", chosen on the first ",
        half, " test dates, had an error ",
        if (abs(chk$r / chk$n - 1) < .005) "equal to" else paste0(
          num(100 * abs(chk$r / chk$n - 1), 0), "% ",
          if (chk$r < chk$n) "smaller than" else "larger than"),
        " that of the naive forecast on the last ", nt - half, ".")),
    c(f$warn,
      if (length(r$bad)) paste0("Left out: ",
        paste0(lab(names(r$bad)), " (", r$bad, ")", collapse = "; "), "."),
      if (!is.null(chk) && chk$r > chk$n && best != base) "The method that looked best early on did not beat the naive forecast later. Do not rely on the ranking alone.",
      if (nn < 60 && any(FC_ML[-1] %in% ms)) paste0("Only ", nn,
        " observations. Machine learning usually needs more data than this, and simple methods often forecast better."),
      if (nt < 8) paste0("Only ", nt, " test dates were possible, so the ranking is uncertain."),
      if (h > nn / 5) "You are forecasting far ahead for a series this short. The later values are very uncertain.",
      if (cut) "Only the last 1,500 observations were used, to save time.",
      if (length(predictors)) "Predictors improve a forecast only if their past values carry information. This is not evidence of cause and effect."),
    TT, P1, NULL, c(Observations = nn, `Test dates` = nt), y, f$sample,
    verdict = if (best != base && sgn) "good" else "warn",
    raw = list(FF = FF, E = E, best = best, lo = lo, hi = hi, rmse = R, dm = dm, check = chk))
}
fc_panel <- function(x, y, h, predictors, methods, tests, average, skip, lab, freq) {
  us <- units_of(x)
  if (length(us) > 60) stop2(
    "Forecasting works for up to 60 units at a time. Keep fewer units on tab 2.")
  tests <- min(tests, 8L)
  if (length(us) > 15) methods <- setdiff(methods,
    if (length(us) > 30) c("nnet", "gbm", "xgb") else "nnet")
  R <- list()
  bad <- character()
  for (u in us) {
    z1 <- one_unit(x, u)
    r <- tryCatch(
      {
        f <- suppressWarnings(ts_frame(z1, c(y, predictors), skip, 15))
        P <- if (length(predictors)) apply(as.matrix(f$d[predictors]), 2,
          function(q) if (tryCatch(forecast::ndiffs(q, max.d = 1), error = function(e) 1)) c(NA,
            diff(q)) else q)
        ix <- z1$idx[match(f$lab, labels_of(z1))]
        q <- fc_run(f$d[[y]], h, freq, methods, tests, P, if (freq > 1) ix %% freq + 1)
        q$z <- f$d[[y]]
        q$ix <- ix
        q$sc <- mean(abs(diff(f$d[[y]])))
        q
      },
      error = function(e) conditionMessage(e))
    if (is.character(r) || r$sc == 0) bad[u] <- if (is.character(r)) r else "never changes" else
      R[[u]] <- r
  }
  if (length(R) < 1) stop2(bad[[1]])
  ms <- Reduce(intersect, lapply(R, function(r) colnames(r$FF)))
  if (average && length(setdiff(ms, c("naive", "snaive"))) >= 2) {
    k <- setdiff(ms, c("naive", "snaive"))
    R <- lapply(R, function(r) {
      E <- r$E[, , ms, drop = FALSE]
      A <- apply(E[, , k, drop = FALSE], 1:2, mean)
      r$E <- array(c(E, A), c(dim(E)[1:2], length(ms) + 1), list(NULL, NULL, c(ms, "avg")))
      r$FF <- cbind(r$FF[, ms, drop = FALSE], avg = rowMeans(r$FF[, k, drop = FALSE]))
      r
    })
    ms <- c(ms, "avg")
  }
  S <- vapply(R,
    function(r) apply(r$E[, , ms, drop = FALSE], 3, function(e) sqrt(mean(e^2))) / r$sc,
    numeric(length(ms)))
  S <- matrix(S, length(ms), dimnames = list(ms, names(R)))
  av <- rowMeans(S)
  o <- order(av)
  best <- ms[o[1]]
  win <- rowMeans(S <= S[rep("naive", length(ms)), , drop = FALSE])
  FT <- do.call(rbind,
    lapply(names(R), function(u) {
      r <- R[[u]]
      e <- matrix(r$E[, , best], ncol = h)
      se <- cummax(sqrt(colMeans(e^2)))
      nt <- nrow(e)
      q <- stats::qt(.975, max(nt - 1, 3)) * sqrt(1 + 1 / nt)
      li <- max(r$ix) + seq_len(h)
      data.frame(u = u, l = if (x$dated) period_label(li, x$freq) else paste0("+", seq_len(h)),
        t = if (x$dated) li / x$freq else li, f = r$FF[, best], lo = r$FF[, best] - q * se,
        hi = r$FF[, best] + q * se)
    }))
  sh <- names(R)[seq_len(min(12, length(R)))]
  H <- do.call(rbind,
    lapply(sh, function(u) {
      r <- R[[u]]
      data.frame(u = u, t = if (x$dated) r$ix / x$freq else r$ix, y = r$z)
    }))
  H$u <- factor(H$u, sh)
  C <- FT[FT$u %in% sh,]
  C$u <- factor(C$u, sh)
  g <- ggplot2::ggplot(H, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_ribbon(data = C,
    ggplot2::aes(x = .data$t, ymin = .data$lo, ymax = .data$hi), inherit.aes = FALSE, fill = PAL[2],
    alpha = .18) + ggplot2::geom_line(colour = PAL[1], linewidth = .7) +
    ggplot2::geom_line(data = C, ggplot2::aes(y = .data$f), colour = PAL[2], linewidth = .9) +
    ggplot2::facet_wrap(~u, scales = "free_y", ncol = multi_layout(length(sh))[["cols"]]) +
    ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 3)))) + theme_cm(11) +
    ggplot2::labs(x = NULL, y = y,
      caption = paste0("Orange: forecast with 95% interval (", lab(best), ")",
        if (length(R) > 12) ". First 12 units"))
  attr(g, "cm_height") <- multi_layout(length(sh))[["height"]]
  nt <- min(vapply(R, function(r) length(r$cuts), 1L))
  new_result(paste0("Forecast of ", y, " for ", length(R), " units"),
    c(
      paste0("Averaged over units, the most accurate method on past dates is ", lab(best),
        ". It beats or equals the naive forecast in ", round(100 * win[[best]]), "% of units."),
      "Each unit is forecast from its own past."),
    c(
      if (length(bad)) paste0("Left out: ",
        paste0(names(bad)[seq_len(min(4, length(bad)))], " (", bad[seq_len(min(4, length(bad)))],
          ")", collapse = "; "),
        "."),
      if (best == "naive") "No method beats repeating the last value.",
      paste0("The ranking rests on ", nt,
        " or more test dates per unit. Short series give uncertain intervals.")),
    list(
      "Accuracy on past dates" = tbl(
        data.frame(Method = lab(ms[o]), `Scaled error` = num(av[o]),
          `Units where it beats or equals naive` = paste0(round(100 * win[o]), "%"),
          check.names = FALSE),
        "Scaled error: RMSE divided by the average change from one period to the next, averaged over units. Smaller is better."),
      "Forecasts" = tbl(
        data.frame(Unit = FT$u, Period = FT$l, Forecast = sig(FT$f), `Lower 95%` = sig(FT$lo),
          `Upper 95%` = sig(FT$hi), check.names = FALSE),
        paste0("Method: ", lab(best), "."))),
    list("Forecasts by unit" = g,
      "Accuracy of the methods" = bar_plot(lab(ms), av, "Scaled error on past dates", lab("naive"))),
    NULL, c(Units = length(R)), y, period_labels(x)[c(1, n_periods(x))],
    raw = list(S = S, best = best, forecasts = FT))
}

# ---- machine learning prediction ---------------------------------------------------
MLM <- c("Ridge" = "ridge", "Lasso" = "lasso", "Elastic net" = "enet", "Decision tree" = "tree",
  "Random forest" = "rf", "Gradient boosting" = "gbm", "XGBoost" = "xgb",
  "Support vector machine" = "svm", "Nearest neighbours" = "knn", "Neural network" = "nnet")
# every learner returns predictions on new data for a set of settings, one column each
ml_grid <- function(m, p, n) switch(m, base = 1, ridge = , lasso = , enet = 1:50,
  tree = c(.1, .03, .01, .003, .001), rf = unique(pmax(1, round(c(sqrt(p), p / 3, p / 1.5)))),
  gbm = expand.grid(t = c(50, 150, 300, 600), d = c(1, 3)),
  xgb = expand.grid(t = c(50, 150, 300), d = c(2, 4)),
  svm = expand.grid(c = c(.25, 1, 4, 16), g = c(.3, 1, 3)),
  knn = unique(pmin(c(3, 5, 9, 15, 25, 45), max(3, floor(n / 3)))),
  nnet = expand.grid(s = c(2, 5), d = c(.01, .1, 1)))
ml_preds <- function(m, X, y, N, cls, at = NULL, lam = NULL) {
  p <- ncol(X)
  n <- nrow(X)
  g <- ml_grid(m, p, n)
  k <- if (is.data.frame(g)) nrow(g) else length(g)
  if (is.null(at)) at <- seq_len(k)
  out <- matrix(NA_real_, nrow(N), length(at))
  my <- if (cls) 0 else mean(y)
  sy <- if (cls) 1 else sd(y)
  w <- (y - my) / sy
  if (m == "base") {
    f <- suppressWarnings(
      stats::glm.fit(cbind(1, X), w, family = if (cls) stats::binomial() else stats::gaussian()))
    b <- f$coefficients
    b[is.na(b)] <- 0
    e <- drop(cbind(1, N) %*% b)
    out[, 1] <- if (cls) stats::plogis(e) else e
  } else if (m %in% c("ridge", "lasso", "enet")) {
    f <- glmnet::glmnet(X, w, family = if (cls) "binomial" else "gaussian",
      alpha = c(ridge = 0, enet = .5, lasso = 1)[[m]], lambda = lam)
    out <- as.matrix(stats::predict(f, N, s = lam[at], type = "response"))
  } else if (m == "tree") {
    D <- as.data.frame(X)
    f <- rpart::rpart(w ~ ., data = cbind(w = if (cls) factor(w, 0:1) else w, D),
      method = if (cls) "class" else "anova",
      control = rpart::rpart.control(cp = min(g[at]), minsplit = 15, xval = 0))
    for (i in seq_along(at)) {
      q <- stats::predict(rpart::prune(f, cp = g[at[i]]), as.data.frame(N))
      out[, i] <- if (cls) q[, "1"] else q
    }
  } else if (m == "rf") for (i in seq_along(at)) {
    f <- ranger::ranger(x = as.data.frame(X), y = if (cls) factor(w, 0:1) else w, num.trees = 400,
      mtry = min(p, g[at[i]]), min.node.size = if (cls) 5 else 5, probability = cls,
      num.threads = 1, seed = the$seed)
    q <- stats::predict(f, as.data.frame(N), num.threads = 1)$predictions
    out[, i] <- if (cls) q[, "1"] else q
  } else if (m == "gbm") {
    mn <- max(2, min(10, floor(n * .6 / 4) - 1))
    for (d in unique(g$d[at])) {
      i <- which(g$d[at] == d)
      f <- gbm::gbm.fit(as.data.frame(X), w, distribution = if (cls) "bernoulli" else "gaussian",
        n.trees = max(g$t[at[i]]), interaction.depth = d, shrinkage = .05, bag.fraction = .6,
        n.minobsinnode = mn, verbose = FALSE, keep.data = FALSE)
      out[, i] <- as.matrix(
        stats::predict(f, as.data.frame(N), n.trees = g$t[at[i]], type = "response"))
    }
  } else if (m == "xgb") for (i in seq_along(at)) out[, i] <- xgb_pred(
    xgb_fit(X, w, cls, g$d[at[i]], g$t[at[i]]), N) else if (m == "svm") for (i in seq_along(at)) {
    if (cls) {
      f <- e1071::svm(X, factor(w, 0:1), scale = FALSE, cost = g$c[at[i]], gamma = g$g[at[i]] / p)
      dv <- function(Z) {
        v <- attr(stats::predict(f, Z, decision.values = TRUE), "decision.values")
        as.numeric(v) * if (startsWith(colnames(v)[1], "1")) 1 else -1
      }
      a <- dv(X)
      pl <- suppressWarnings(
        stats::glm.fit(cbind(1, a), w, family = stats::binomial())$coefficients)
      out[, i] <- stats::plogis(pl[1] + pl[2] * dv(N))
    } else out[, i] <- stats::predict(
      e1071::svm(X, w, scale = FALSE, cost = g$c[at[i]], gamma = g$g[at[i]] / p), N)
  } else if (m == "knn") out <- knn_pred(X, w, N, g[at]) else if (m == "nnet") for (
    i in seq_along(at)) out[, i] <- rowMeans(vapply(1:5,
      function(r) as.numeric(stats::predict(
        nnet::nnet(X, w, size = g$s[at[i]], decay = g$d[at[i]], linout = !cls, entropy = cls,
          maxit = 250, trace = FALSE, MaxNWts = 1e5),
        N)),
      numeric(nrow(N))))
  matrix(out * sy + my, nrow(N))
}
ml_loss <- function(y, p, cls) if (cls) {
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  -(y * log(p) + (1 - y) * log(1 - p))
} else (y - p)^2
ml_setting <- function(m, i, p, n, lam) {
  g <- ml_grid(m, p, n)
  if (m %in% c("ridge", "lasso", "enet")) paste0("penalty ", signif(lam[i], 2)) else
    switch(m, base = "", tree = paste0("complexity ", g[i]),
      rf = paste0(g[i], " variable(s) per split"), gbm = paste0(g$t[i], " trees, depth ", g$d[i]),
      xgb = paste0(g$t[i], " trees, depth ", g$d[i]),
      svm = paste0("cost ", g$c[i], ", gamma ", signif(g$g[i] / p, 2)),
      knn = paste0(g[i], " neighbours"), nnet = paste0(g$s[i], " hidden units, decay ", g$d[i]))
}

#' Predict an outcome with machine learning
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the predictors.
#' @param categories Columns with groups, turned into 0/1 variables.
#' @param methods Methods to compare.
#' @param split How to separate the test data.
#' @param group Variable whose groups stay together.
#' @param test_share Share of the data kept for the final test.
#' @param folds Number of folds in cross-validation.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_ml <- function(x, y, xvars, categories = character(),
  methods = c("ridge", "lasso", "enet", "tree", "rf", "gbm", "svm", "knn", "nnet"),
  split = c("auto", "random", "time", "group"), group = "", test_share = .25, folds = 5,
  skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  split <- match.arg(split)
  methods <- match.arg(methods, unname(MLM), several.ok = TRUE)
  need_ml(methods)
  xvars <- setdiff(xvars, categories)
  roles(y, xvars, categories)
  if (!length(c(xvars, categories))) stop2("Choose at least one predictor.")
  need_num(x, c(y, xvars))
  if (test_share < .1 || test_share > .5) stop2(
    "Keep between 10% and 50% of the rows for the final check.")
  pan <- is_panel(x)
  if (split == "auto") split <- if (nzchar(group)) "group" else if (pan) "group" else if (
    !is.null(x$time)) "time" else "random"
  if (split == "time" && is.null(x$time)) stop2("Splitting by time needs a time column.")
  if (split == "group" && !nzchar(group) && !pan) stop2("Choose the group column.")
  d <- x$data[unique(c(y, xvars, categories))]
  if (skip_extrapolated) d[rowSums(x$flags[c(y, xvars)] == 2) > 0, y] <- NA
  g <- if (split == "group") as.character(if (nzchar(group)) x$data[[group]] else x$ent) else NULL
  tm <- x$idx
  X <- as.matrix(d[xvars])
  src <- xvars
  for (v in categories) {
    z <- trimws(as.character(d[[v]]))
    z[z == ""] <- NA
    lv <- sort(unique(z[!is.na(z)]))
    if (length(lv) < 2) stop2(v, " has only one group.")
    if (length(lv) > 40) stop2(v, " has too many groups (", length(lv), ").")
    M <- vapply(lv, function(l) as.numeric(z == l), numeric(nrow(d)))
    colnames(M) <- paste0(v, ": ", value_names(x, v, lv))
    X <- cbind(X, M)
    src <- c(src, rep(v, length(lv)))
  }
  cx <- complete.cases(X)
  Y <- d[[y]]
  new <- which(cx & is.na(Y))
  ok <- which(cx & !is.na(Y))
  n <- length(ok)
  if (n < 60) stop2("Only ", n,
    " complete rows. Machine learning needs at least 60 here, and usually many more.")
  if (n > 20000) stop2("Please use at most 20,000 rows for these methods.")
  lost <- nrow(d) - n - length(new)
  XN <- X[new, , drop = FALSE]
  Xa <- X[ok, , drop = FALSE]
  Ya <- Y[ok]
  g <- g[ok]
  tm <- tm[ok]
  cls <- identical(as.numeric(sort(unique(Ya))), c(0, 1))
  if (length(unique(Ya)) < 2) stop2(y, " never changes.")
  if (cls && min(table(Ya)) < 20) stop2("The smaller group of ", y, " has only ", min(table(Ya)),
    " rows. At least 20 are needed.")
  p <- ncol(X)
  fixed_seed()
  # rows for the final check never influence tuning or the choice of method
  if (split == "time") {
    u <- sort(unique(tm))
    cu <- u[max(1, floor(length(u) * (1 - test_share)))]
    te <- tm > cu
  } else if (split == "group") {
    u <- unique(g)
    if (length(u) < 8) stop2("At least 8 groups are needed to keep whole groups aside. You have ",
      length(u), ". Choose another way to split.")
    te <- g %in% sample(u, max(2, round(length(u) * test_share)))
  } else if (cls) {
    te <- logical(n)
    for (k in 0:1) {
      i <- which(Ya == k)
      te[sample(i, round(length(i) * test_share))] <- TRUE
    }
  } else te <- seq_len(n) %in% sample(n, round(n * test_share))
  if (sum(te) < 10 || sum(!te) < 40 ||
      (cls && (length(unique(Ya[te])) < 2 || length(unique(Ya[!te])) < 2))) stop2(
        "The split leaves too few rows on one side. Change the share kept for the final check.")
  A <- Xa[!te, , drop = FALSE]
  keep <- apply(A, 2, sd) > 1e-12
  if (!any(keep)) stop2("The predictors never change in the training rows.")
  src <- src[keep]
  k0 <- sc_fit(A[, keep, drop = FALSE])
  A <- sc_do(A[, keep, drop = FALSE], k0)
  B <- sc_do(Xa[te, keep, drop = FALSE], k0)
  ya <- Ya[!te]
  yb <- Ya[te]
  na <- nrow(A)
  p <- ncol(A)
  FF <- as.integer(folds)
  fo <- if (split == "time") {
    r <- match(tm[!te], sort(unique(tm[!te])))
    cut(r / max(r), c(0, seq(.4, 1, length.out = FF + 1)), labels = FALSE) - 1L
  } else if (split == "group") {
    gg <- g[!te]
    u <- unique(gg)
    FF <- min(FF, length(u))
    sample(rep_len(seq_len(FF), length(u)))[match(gg, u)]
  } else if (cls) {
    q <- integer(na)
    for (k in 0:1) {
      i <- which(ya == k)
      q[i] <- sample(rep_len(seq_len(FF), length(i)))
    }
    q
  } else sample(rep_len(seq_len(FF), na))
  fit_at <- function(f) if (split == "time") fo < f else fo != f
  mt <- c("base", setdiff(methods, if (p < 2) c("ridge", "lasso", "enet")))
  mt <- unique(mt)
  lab <- function(m) ifelse(m == "base",
    if (cls) "Logit (benchmark)" else "Linear regression (benchmark)",
    ifelse(m == "avg", "Average of the best three", names(MLM)[match(m, MLM)]))
  bad <- character()
  Rk <- list()
  tk <- shiny::getDefaultReactiveDomain()
  for (m in mt) {
    r <- tryCatch(
      {
        lam <- NULL
        if (m %in% c("ridge", "lasso", "enet")) {
          lam <- glmnet::glmnet(A, if (cls) ya else (ya - mean(ya)) / sd(ya),
            family = if (cls) "binomial" else "gaussian",
            alpha = c(ridge = 0, enet = .5, lasso = 1)[[m]], nlambda = 50,
            lambda.min.ratio = if (m == "ridge") 1e-5 else 1e-3)$lambda
          if (length(lam) < 50) lam <- exp(seq(log(max(lam)), log(min(lam)), length.out = 50))
        }
        L <- 0
        N <- 0
        oof <- NULL
        for (f in seq_len(FF)) {
          tr <- fit_at(f)
          va <- fo == f
          if (!any(va) || sum(tr) < 15 || (cls && length(unique(ya[tr])) < 2)) next
          s1 <- sc_fit(A[tr, , drop = FALSE])
          P <- suppressWarnings(ml_preds(m, sc_do(A[tr, , drop = FALSE], s1), ya[tr],
            sc_do(A[va, , drop = FALSE], s1), cls, NULL, lam))
          L <- L + colSums(ml_loss(ya[va], P, cls))
          N <- N + sum(va)
        }
        if (N == 0) stop2("no usable folds")
        i <- which.min(L)
        P <- suppressWarnings(ml_preds(m, A, ya,
          rbind(B, A, if (length(new)) sc_do(XN[, keep, drop = FALSE], k0)), cls, i, lam))
        if (any(!is.finite(P)) || !is.finite(L[i])) stop2("no finite predictions")
        list(cv = L[i] / N, i = i, lam = lam, te = P[seq_len(nrow(B)), 1],
          tr = P[nrow(B) + seq_len(na), 1], nw = if (length(new)) P[-seq_len(nrow(B) + na), 1])
      },
      error = function(e) conditionMessage(e))
    if (is.character(r)) bad[m] <- r else Rk[[m]] <- r
    if (!is.null(tk)) shiny::setProgress(detail = paste(lab(m), "done"), session = tk)
  }
  if (!length(Rk)) stop2("No method could be estimated: ", bad[[1]])
  ms <- names(Rk)
  cv <- vapply(Rk, `[[`, 1, "cv")
  lr <- setdiff(ms, "base")
  if (length(lr) >= 3) {
    t3 <- lr[order(cv[lr])][1:3]
    mn <- function(k) rowMeans(vapply(Rk[t3], `[[`, numeric(length(Rk[[t3[1]]][[k]])), k))
    Rk$avg <- list(cv = NA, i = 1, te = mn("te"), tr = mn("tr"), nw = if (length(new)) {
      q <- vapply(Rk[t3], `[[`, numeric(length(new)), "nw")
      rowMeans(matrix(q, length(new)))
    })
  }
  all <- names(Rk)
  best <- ms[which.min(cv)]
  if (cls) {
    met <- function(yy, q) c(auc_of(yy, q), mean((q >= .5) == yy), mean(ml_loss(yy, q, TRUE)))
    g0 <- mean(ya)
    ref <- mean(ml_loss(yb, rep(g0, length(yb)), TRUE))
    mj <- max(mean(yb), 1 - mean(yb))
  } else {
    met <- function(yy, q) c(1 - sum((yy - q)^2) / sum((yy - mean(ya))^2), sqrt(mean((yy - q)^2)),
      mean(abs(yy - q)))
  }
  TE <- vapply(Rk, function(r) met(yb, r$te), numeric(3))
  TR <- vapply(Rk, function(r) met(ya, r$tr), numeric(3))
  o <- order(ifelse(all == "avg", Inf, cv[all]))
  tun <- vapply(all,
    function(m) if (m == "avg") "" else ml_setting(m, Rk[[m]]$i, p, na, Rk[[m]]$lam), "")
  sh <- function(z) if (cls) num(z) else sig(z)
  PT <- data.frame(Method = lab(all[o]),
    `Tuning error` = ifelse(all[o] == "avg", "",
      if (cls) num(cv[all[o]]) else sig(sqrt(cv[all[o]]))),
    a = num(TE[1, o]), b = if (cls) paste0(num(100 * TE[2, o], 1), "%") else sig(TE[2, o]),
    c = if (cls) num(TE[3, o]) else sig(TE[3, o]), d = num(TR[1, o]), Settings = tun[o],
    check.names = FALSE)
  names(PT)[3:6] <- if (cls) c("AUC, final check", "Correct, final check", "Log loss, final check",
    "AUC, training") else c("R-squared, final check", "RMSE, final check", "MAE, final check",
      "R-squared, training")
  # is the chosen method better than the simple benchmark on the unseen rows?
  lo <- ml_loss(yb, Rk$base$te, cls) - ml_loss(yb, Rk[[best]]$te, cls)
  bg <- if (split == "group") factor(g[te]) else if (split == "time") factor(tm[te]) else
    factor(seq_along(yb))
  bs <- split(lo, bg)
  fixed_seed()
  bt <- replicate(1000, mean(unlist(bs[sample(length(bs), replace = TRUE)], use.names = FALSE)))
  ci <- quantile(bt, c(.025, .975), names = FALSE)
  enough <- length(bs) >= 10
  better <- enough && ci[1] > 0
  worse <- enough && ci[2] < 0
  rel <- 100 * mean(lo) / mean(ml_loss(yb, Rk$base$te, cls))
  im <- NULL
  PD <- NULL
  {
    m <- best
    i <- Rk[[m]]$i
    vs <- unique(src)
    fixed_seed()
    rp <- 5
    idx <- if (nrow(B) > 600) sort(sample(nrow(B), 600)) else seq_len(nrow(B))
    Bs <- B[idx, , drop = FALSE]
    ys <- yb[idx]
    L <- list(Bs)
    for (v in vs) for (r in 1:rp) {
      Z <- Bs
      q <- sample(nrow(Bs))
      Z[, src == v] <- Bs[q, src == v]
      L[[length(L) + 1]] <- Z
    }
    im0 <- NULL
    num1 <- vs[vs %in% xvars]
    bk <- A[if (na > 200) sample(na, 200) else seq_len(na), , drop = FALSE]
    GR <- list()
    for (v in num1) {
      j <- which(src == v)
      q <- A[, j]
      gr <- if (length(unique(q)) <= 6) sort(unique(q)) else unique(
        quantile(q, seq(.05, .95, length.out = 15), names = FALSE))
      GR[[v]] <- gr
    }
    nB <- nrow(Bs)
    PG <- do.call(rbind, L)
    P1 <- suppressWarnings(ml_preds(m, A, ya, PG, cls, i, Rk[[m]]$lam))[, 1]
    l0 <- mean(ml_loss(ys, P1[1:nB], cls))
    pos <- nB
    imv <- vapply(vs,
      function(v) {
        s <- mean(vapply(1:rp,
          function(r) {
            q <- mean(ml_loss(ys, P1[pos + 1:nB], cls))
            pos <<- pos + nB
            q
          },
          1))
        s - l0
      },
      1)
    im <- sort(imv, decreasing = TRUE)
    tp <- utils::head(intersect(names(im), num1), 4)
    if (length(tp)) {
      ZZ <- do.call(rbind,
        lapply(tp,
          function(v) do.call(rbind,
            lapply(GR[[v]], function(a) {
              Z <- bk
              Z[, src == v] <- a
              Z
            }))))
      P2 <- suppressWarnings(ml_preds(m, A, ya, ZZ, cls, i, Rk[[m]]$lam))[, 1]
      pos <- 0
      PD <- do.call(rbind,
        lapply(tp, function(v) {
          j <- which(src == v)
          do.call(rbind,
            lapply(GR[[v]], function(a) {
              q <- mean(P2[pos + seq_len(nrow(bk))])
              pos <<- pos + nrow(bk)
              data.frame(v = v, x = a * k0$s[j] + k0$m[j], y = q)
            }))
        }))
      PD$v <- factor(PD$v, tp)
    }
  }
  TT <- list("Accuracy" = tbl(PT,
    paste0(
      if (split == "random") "Rows were kept aside at random. " else if (split == "time") "The latest periods were kept aside, and tuning used only earlier periods to predict later ones. " else
        "Whole groups were kept aside, so no group appears in both parts. ",
      na, " rows for training and tuning, ", length(yb), " for the final check. ",
      if (cls) paste0(
        "AUC: 0.5 is guessing, 1 is perfect. Always guessing the larger group is right in ",
        num(100 * mj, 1), "% of the final check rows.") else
        "R-squared here is out of sample: 0 means no better than the training average, and it can be negative.")))
  ipos <- pmax(im, 0)
  if (sum(ipos) > 0) TT[["Which predictors matter"]] <- tbl(
    data.frame(Predictor = names(im), Importance = paste0(num(100 * ipos / sum(ipos), 1), "%"),
      check.names = FALSE),
    paste0(lab(best),
      ": how much the error on unseen rows grows when the predictor is shuffled, as a share of the total. Predictors that move together share their importance."))
  if ("lasso" %in% ms && p > 1) {
    f <- glmnet::glmnet(A, if (cls) ya else ya, family = if (cls) "binomial" else "gaussian",
      alpha = 1, lambda = Rk$lasso$lam * if (cls) 1 else sd(ya))
    b <- as.matrix(stats::coef(f))[-1, Rk$lasso$i]
    q <- order(-abs(b))
    q <- q[abs(b[q]) > 0]
    if (length(q)) TT[["Lasso selection"]] <- tbl(
      data.frame(Variable = colnames(A)[q], `Effect of one standard deviation` = num(b[q], 4),
        check.names = FALSE),
      paste0(length(q), " of ", p, " variables are kept", if (cls) " (logit scale)",
        ". Lasso estimates are shrunk and have no valid ordinary p-values."))
  }
  if (length(new)) {
    q <- Rk[[best]]$nw
    w <- utils::head(seq_along(new), 50)
    id <- if (pan) paste(x$ent[new], labels_of(x)[new]) else labels_of(x)[new]
    TT[["Predictions where the outcome is missing"]] <- tbl(
      data.frame(Row = id[w], Prediction = if (cls) num(q[w]) else sig(q[w])),
      paste0(length(new), " rows have predictors but no ", y,
        if (length(new) > 50) "; the first 50 are shown", ". Method: ", lab(best), "."))
  }
  PL <- list()
  PL[["Accuracy on unseen data"]] <- bar_plot(lab(all), TE[1,],
    if (cls) "Area under the ROC curve, final check" else "R-squared, final check", lab("base")) +
    ggplot2::labs(caption = "Longer is better. Blue: the simple benchmark")
  if (sum(ipos) > 0) PL[["Which predictors matter"]] <- bar_plot(names(utils::head(im, 15)),
    utils::head(ipos / sum(ipos) * 100, 15), "Share of importance (%)")
  if (!is.null(PD)) PL[["Effect of each predictor"]] <- ggplot2::ggplot(PD,
    ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_line(colour = PAL[1], linewidth = .9) +
    ggplot2::geom_point(colour = PAL[1], size = 1.6) + ggplot2::facet_wrap(~v, scales = "free_x",
      ncol = 2) + theme_cm() + ggplot2::labs(x = NULL,
        y = if (cls) "Average predicted probability" else paste("Average predicted", y),
        caption = "Partial dependence, from the 5th to the 95th percentile")
  if (!cls) {
    G <- data.frame(a = yb, b = Rk[[best]]$te)
    PL[["Actual and predicted"]] <- ggplot2::ggplot(G, ggplot2::aes(.data$b, .data$a)) +
      ggplot2::geom_abline(colour = "grey60", linetype = "dashed") + ggplot2::geom_point(
        colour = PAL[1], alpha = if (nrow(G) > 300) .35 else .6, size = 1.8) + theme_cm() +
      ggplot2::labs(x = "Predicted", y = "Actual",
        caption = "Final check rows only. On the dashed line the prediction is exact")
  } else {
    G <- do.call(rbind,
      lapply(unique(c(best, "base")), function(m) {
        q <- order(-Rk[[m]]$te)
        data.frame(s = lab(m), a = c(0, cumsum(yb[q] == 0) / sum(yb == 0)),
          b = c(0, cumsum(yb[q] == 1) / sum(yb == 1)))
      }))
    G$s <- factor(G$s, unique(G$s))
    PL[["ROC curve"]] <- ggplot2::ggplot(G, ggplot2::aes(.data$a, .data$b, colour = .data$s)) +
      ggplot2::geom_abline(colour = "grey60", linetype = "dashed") + ggplot2::geom_step(
        linewidth = .9) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::coord_equal() +
      theme_cm() + ggplot2::labs(x = "False alarms", y = "Correct",
        caption = "Final check rows only")
  }
  s1 <- TE[1, best]
  ov <- TR[1, best] - s1
  new_result(paste0("Machine learning prediction of ", y),
    c(
      paste0(lab(best), " was chosen during tuning. On rows it had never seen, ",
        if (cls) paste0("its AUC is ", num(s1), " and it is right in ", num(100 * TE[2, best], 1),
          "% of cases.") else if (s1 > 0) paste0("it explains ", num(100 * s1, 0),
            "% of the variation in ", y, ".") else paste0("it predicts ", y,
              " no better than the average.")),
      if (best != "base") paste0("Compared with the simple benchmark, its error is ",
        num(abs(rel), 0), "% ", if (rel >= 0) "smaller" else "larger",
        if (better) ", and this gain is reliable (95% interval above zero)." else if (worse) ", so the simple model is better here." else
          if (!enough) paste0(". Only ", length(bs),
            " groups or periods were kept aside, which is too few to say whether this is reliable.") else
          ". This difference could be chance, so the simple model is a reasonable choice.") else
        "No machine learning method did better than the simple benchmark during tuning.",
      if (sum(ipos) > 0) paste0("The most useful predictor",
        if (length(im) > 1 && im[2] > 0) "s are " else " is ",
        paste(names(utils::head(im[im > 0], 3)), collapse = ", "), ".")),
    c(estimated_warning(x$flags[ok, c(y, xvars), drop = FALSE]),
      if (length(bad)) paste0("Left out: ",
        paste0(lab(names(bad)), " (", bad, ")", collapse = "; "), "."),
      if (na < 200) paste0("Only ", na,
        " training rows. Machine learning is unstable in small samples, and results can change with the split."),
      if (ov > .25) "The chosen method fits the training rows much better than new rows (overfitting). Only the final check figures are meaningful.",
      if (cls && min(mean(ya), 1 - mean(ya)) < .15) "One outcome is rare. Read the AUC, not the percentage correct.",
      if (lost > .1 * nrow(d)) paste0(lost, " rows were left out because predictors are missing."),
      if (split == "random" && !is.null(x$time)) "The data have a time order, but rows were kept aside at random. Accuracy can look too good. Splitting by time is safer.",
      if (pan && split == "random") "The same units can appear in both parts, so accuracy can look too good.",
      "Prediction is not cause and effect. Importance shows what helps to predict, not what would happen if you changed it."),
    TT, PL, NULL, c(Observations = n, `Final check rows` = length(yb)), y,
    if (!is.null(x$time)) period_labels(x)[c(1, n_periods(x))],
    verdict = if (better && best != "base") "good" else "warn",
    raw = list(cv = cv, test = TE, train = TR, best = best, pred = lapply(Rk, `[[`, "te"),
      y_test = yb, importance = im, ci = ci))
}
