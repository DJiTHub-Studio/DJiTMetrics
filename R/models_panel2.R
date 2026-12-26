# ---------------------------------------------------------------------------
# Panel cointegration (Pedroni, Kao, Westerlund), panel VAR and method of
# moments quantile regression
# ---------------------------------------------------------------------------
lrv <- function(u, k) {
  n <- length(u)
  g <- sum(u^2) / n
  if (k > 0) for (j in seq_len(k)) g <- g + 2 * (1 - j / (k + 1)) * sum(
    u[(j + 1):n] * u[1:(n - j)]) / n
  g
}
lrv_m <- function(U, k) {
  n <- nrow(U)
  G <- crossprod(U) / n
  if (k > 0) for (j in seq_len(k)) {
    A <- crossprod(U[(j + 1):n, , drop = FALSE], U[1:(n - j), , drop = FALSE]) / n
    G <- G + (1 - j / (k + 1)) * (A + t(A))
  }
  G
}
ols_e <- function(X, y) qr.resid(qr(X), y)
lagv <- function(z, k = 1) if (k == 0) z else if (k > 0) c(rep(NA, min(k, length(z))),
  utils::head(z, -k)) else c(utils::tail(z, k), rep(NA, -k))

# Moments. Rows: no terms, constant, constant and trend. Columns: 1 to 7 regressors.
# Two or more regressors: Pedroni (1999), Table 2. One regressor: simulated from the same formulas
# (100,000 draws, 1,500 periods); the same program reproduces his two-regressor values.
PED_M <- list(
  v = rbind(c(4.0, 6.982, 10.402, 14.254, 18.198, 22.169, 26.12),
    c(8.625, 11.754, 15.197, 18.91, 22.715, 26.603, 30.457),
    c(17.976, 21.162, 24.556, 28.046, 31.738, 35.537, 39.231)),
  rho = rbind(c(-2.763, -6.388, -10.191, -14.136, -18.042, -21.985, -25.889),
    c(-6.016, -9.495, -13.256, -17.163, -21.013, -24.944, -28.795),
    c(-10.591, -14.011, -17.6, -21.287, -25.13, -28.981, -32.756)),
  t = rbind(c(-1.004, -1.662, -2.156, -2.571, -2.926, -3.244, -3.533),
    c(-1.732, -2.177, -2.567, -2.93, -3.241, -3.531, -3.795),
    c(-2.297, -2.648, -2.967, -3.262, -3.545, -3.806, -4.047)),
  grho = rbind(c(-5.827, -9.889, -13.865, -17.834, -21.805, -25.75, -29.627),
    c(-9.082, -12.938, -16.888, -20.841, -24.775, -28.72, -32.538),
    c(-13.718, -17.359, -21.116, -24.93, -28.849, -32.716, -36.494)),
  gt = rbind(c(-1.386, -1.992, -2.44, -2.819, -3.151, -3.45, -3.723),
    c(-2.028, -2.453, -2.827, -3.157, -3.452, -3.726, -3.976),
    c(-2.535, -2.872, -3.179, -3.464, -3.737, -3.986, -4.217)))
PED_V <- list(
  v = rbind(c(28.196, 81.145, 140.804, 182.45, 217.784, 256.53, 277.429),
    c(61.046, 104.546, 151.094, 190.661, 231.864, 270.451, 293.431),
    c(124.026, 160.249, 198.167, 239.425, 276.997, 310.982, 348.217)),
  rho = rbind(c(25.853, 64.288, 89.962, 103.176, 120.787, 132.499, 143.561),
    c(31.493, 57.61, 81.772, 99.331, 119.546, 134.341, 144.615),
    c(44.972, 64.219, 83.815, 103.905, 124.613, 138.227, 154.378)),
  t = rbind(c(1.575, 1.559, 1.286, 1.028, .928, .82, .75),
    c(0.936, .964, .923, .843, .8, .75, .685), c(0.681, .69, .686, .688, .686, .654, .638)),
  grho = rbind(c(26.787, 41.943, 57.801, 72.097, 88.611, 103.371, 117.059),
    c(36.197, 51.49, 67.123, 81.835, 98.278, 113.131, 126.059),
    c(51.68, 66.387, 81.832, 97.362, 113.145, 127.989, 140.756)),
  gt = rbind(c(0.787, .649, .6, .567, .559, .544, .53), c(0.667, .618, .585, .56, .553, .542, .525),
    c(0.569, .555, .548, .543, .538, .53, .518)))
pedroni <- function(Y, X, det, K, lags) {
  TT <- nrow(Y)
  N <- ncol(Y)
  m <- length(X)
  S <- matrix(0, N, 9)
  for (i in 1:N) {
    Z <- do.call(cbind, lapply(X, function(z) z[, i]))
    D <- if (det == 1) Z else if (det == 2) cbind(1, Z) else cbind(1, seq_len(TT), Z)
    e <- ols_e(D, Y[, i])
    L <- lrv(ols_e(diff(Z), diff(Y[, i])), K)
    e1 <- e[-TT]
    de <- diff(e)
    mu <- e[-1] - e1 * sum(e1 * e[-1]) / sum(e1^2)
    s2 <- mean(mu^2)
    w2 <- lrv(mu, K)
    la <- (w2 - s2) / 2
    # augmented version: lagged changes are removed first
    if (lags > 0) {
      r <- (lags + 1):(TT - 1)
      W <- vapply(1:lags, function(j) de[r - j], numeric(length(r)))
      q <- qr(as.matrix(W))
      a1 <- qr.resid(q, e1[r])
      ad <- qr.resid(q, de[r])
    } else {
      a1 <- e1
      ad <- de
    }
    u <- ad - a1 * sum(a1 * ad) / sum(a1^2)
    su <- mean(u^2)
    S[i,] <- c(L, sum(e1^2), sum(e1 * de) - (TT - 1) * la, w2, sum(a1^2), sum(a1 * ad), su, s2, la)
  }
  L <- S[, 1]
  A <- sum(S[, 2] / L)
  B <- sum(S[, 3] / L)
  st <- c(v = TT^2 * N^1.5 / A, rho = TT * sqrt(N) * B / A, pp = B / sqrt(mean(S[, 4] / L) * A),
    adf = sum(S[, 6] / L) / sqrt(mean(S[, 7] / L) * sum(S[, 5] / L)),
    grho = TT / sqrt(N) * sum(S[, 3] / S[, 2]), gpp = sum(S[, 3] / sqrt(S[, 4] * S[, 2])) / sqrt(N),
    gadf = sum(S[, 6] / sqrt(S[, 7] * S[, 5])) / sqrt(N))
  k <- c("v", "rho", "t", "t", "grho", "gt", "gt")
  mu <- vapply(k, function(z) PED_M[[z]][det, m], 1)
  v <- vapply(k, function(z) PED_V[[z]][det, m], 1)
  z <- (st - mu * sqrt(N)) / sqrt(v)
  data.frame(
    Test = c("Panel v", "Panel rho", "Panel PP", "Panel ADF", "Group rho", "Group PP", "Group ADF"),
    stat = unname(z), p = unname(c(stats::pnorm(-z[1]), stats::pnorm(z[-1]))))
}
kao <- function(Y, X, K, lags) {
  TT <- nrow(Y)
  N <- ncol(Y)
  dm <- function(M) sweep(M, 2, colMeans(M))
  y <- as.vector(dm(Y))
  Z <- vapply(X, function(M) as.vector(dm(M)), numeric(TT * N))
  E <- matrix(ols_e(Z, y), TT)
  W <- lapply(1:N,
    function(i) cbind(diff(Y[, i]), vapply(X, function(M) diff(M[, i]), numeric(TT - 1))))
  mw <- colMeans(do.call(rbind, W))
  W <- lapply(W, function(w) sweep(w, 2, mw))
  Sg <- Reduce(`+`, lapply(W, function(w) crossprod(w) / nrow(w))) / N
  Om <- Reduce(`+`, lapply(W, lrv_m, K)) / N
  cv <- function(M) M[1, 1] - drop(
    M[1, -1, drop = FALSE] %*% solve(M[-1, -1, drop = FALSE]) %*% M[-1, 1, drop = FALSE])
  sv <- cv(Sg)
  s0 <- cv(Om)
  R <- do.call(rbind,
    lapply(1:N, function(i) {
      e <- E[, i]
      d <- c(NA, diff(e))
      cbind(e, lagv(e), if (lags) vapply(1:lags, function(j) lagv(d, j), numeric(TT)))
    }))
  R <- R[complete.cases(R), , drop = FALSE]
  m <- lm.fit(R[, -1, drop = FALSE], R[, 1])
  se <- sqrt(sum(m$residuals^2) / (nrow(R) - ncol(R) + 1) * chol2inv(m$qr$qr)[1, 1])
  t <- (m$coefficients[1] - 1) / se
  z <- unname(
    (t + sqrt(6 * N) * sqrt(sv) / (2 * sqrt(s0))) / sqrt(s0 / (2 * sv) + 3 * sv / (10 * s0)))
  data.frame(Test = "Kao ADF", stat = z, p = stats::pnorm(z))
}

# Moments for Westerlund (2007): same layout, rows none, constant, constant and trend
WES_M <- list(
  Gt = rbind(c(-.9763, -1.3816, -1.7093, -1.9789, -2.1985, -2.4262),
    c(-1.7776, -2.0349, -2.2332, -2.4453, -2.6462, -2.8358),
    c(-2.3664, -2.5284, -2.7040, -2.8639, -3.0146, -3.1710)),
  Ga = rbind(c(-3.8022, -5.8239, -7.8108, -9.8791, -11.7239, -13.8581),
    c(-7.1423, -9.1249, -10.9667, -12.9561, -14.9752, -17.0673),
    c(-12.0116, -13.6324, -15.5262, -17.3648, -19.2533, -21.2479)),
  Pt = rbind(c(-.5105, -.9370, -1.3169, -1.6167, -1.8815, -2.1256),
    c(-1.4476, -1.7131, -1.9206, -2.1484, -2.3730, -2.5765),
    c(-2.1124, -2.2876, -2.4633, -2.6275, -2.7858, -2.9537)),
  Pa = rbind(c(-1.0263, -2.4988, -4.2699, -6.1141, -8.0317, -10.0074),
    c(-4.2303, -5.8650, -7.4599, -9.3057, -11.3152, -13.3180),
    c(-8.9326, -10.4874, -12.1672, -13.8889, -15.6815, -17.6515)))
WES_V <- list(
  Gt = rbind(c(1.0823, 1.0981, 1.0489, 1.0576, 1.0351, 1.0409),
    c(.8071, .8481, .8886, .9119, .9083, .9236), c(.6603, .7070, .7586, .8228, .8477, .8599)),
  Ga = rbind(c(20.6868, 29.9016, 39.0109, 50.5741, 58.9595, 69.5967),
    c(29.6336, 39.3428, 49.4880, 58.7035, 67.9499, 79.1093),
    c(46.2420, 53.7428, 64.5591, 74.7403, 84.7990, 94.0024)),
  Pt = rbind(c(1.3624, 1.7657, 1.7177, 1.6051, 1.4935, 1.4244),
    c(.9885, 1.0663, 1.1168, 1.1735, 1.1684, 1.1589), c(.7649, .8137, .8857, .9985, .9918, .9898)),
  Pa = rbind(c(8.3827, 24.0223, 39.8827, 53.4518, 63.2406, 76.6757),
    c(19.7090, 31.2637, 42.9975, 57.4844, 69.4374, 81.0384),
    c(37.5948, 45.6890, 57.9985, 74.1258, 81.3934, 91.2392)))
wes_design <- function(y, Z, det, p, q) {
  TT <- length(y)
  dy <- c(NA, diff(y))
  W <- if (det > 1) cbind(rep(1, TT), if (det == 3) seq_len(TT))
  W <- cbind(W, apply(Z, 2, lagv))
  if (p) W <- cbind(W, vapply(1:p, function(j) lagv(dy, j), numeric(TT)))
  nd <- ncol(W)
  for (v in seq_len(ncol(Z))) {
    dx <- c(NA, diff(Z[, v]))
    W <- cbind(W, vapply(-q:p, function(j) lagv(dx, j), numeric(TT)))
  }
  list(dy = dy, ly = lagv(y), W = W, nd = nd)
}
wes_stats <- function(Y, X, det, p, q, K) {
  N <- ncol(Y)
  TT <- nrow(Y)
  a <- se <- a1 <- numeric(N)
  top <- bot <- s2 <- 0
  kp <- (det > 1) + (det > 2) + length(X) + p + length(X) * (p + q + 1)
  Tn <- TT - p - q - 1 - kp - 1
  if (Tn < 3) return(NULL)
  for (i in 1:N) {
    Z <- vapply(X, function(z) z[, i], numeric(TT))
    d <- wes_design(Y[, i], Z, det, p, q)
    ok <- complete.cases(d$dy, d$ly, d$W)
    M <- cbind(d$ly, d$W)
    f <- lm.fit(M[ok,], d$dy[ok])
    if (f$rank < ncol(M)) return(NULL)
    b <- f$coefficients
    rss <- sum(f$residuals^2)
    a[i] <- b[1]
    se[i] <- sqrt(rss / (sum(ok) - ncol(M)) * chol2inv(f$qr$qr)[1, 1])
    u <- drop(d$dy - M[, 1:(1 + d$nd), drop = FALSE] %*% b[1:(1 + d$nd)])
    u <- u[!is.na(u)]
    w <- d$dy[!is.na(d$dy)]
    if (det == 3) w <- w - mean(w)
    a1[i] <- sqrt(lrv(u, K) / lrv(w, K))
    r1 <- qr(d$W[ok, , drop = FALSE])
    ry <- qr.resid(r1, d$ly[ok])
    rd <- qr.resid(r1, d$dy[ok])
    top <- top + sum(ry * rd) / a1[i]
    bot <- bot + sum(ry^2)
    s2 <- s2 + rss / Tn / a1[i]^2
  }
  ap <- top / bot
  c(Gt = mean(a / se), Ga = mean(Tn * a / a1), Pt = ap / (sqrt(s2 / N) / sqrt(bot)), Pa = Tn * ap)
}
wes_boot <- function(Y, X, det, p, q, K, B) {
  fixed_seed()
  TT <- nrow(Y)
  N <- ncol(Y)
  k <- length(X)
  # model under no cointegration; rows (periods) are drawn for all units together, which keeps the links between units
  FF <- lapply(1:N, function(i) {
    Z <- vapply(X, function(z) z[, i], numeric(TT))
    dy <- c(NA, diff(Y[, i]))
    W <- if (det > 1) cbind(rep(1, TT), if (det == 3) seq_len(TT))
    if (p) W <- cbind(W, vapply(1:p, function(j) lagv(dy, j), numeric(TT)))
    nd <- (det > 1) + (det > 2)
    for (v in 1:k) {
      dx <- c(NA, diff(Z[, v]))
      W <- cbind(W, vapply(-q:p, function(j) lagv(dx, j), numeric(TT)))
    }
    ok <- complete.cases(dy, W)
    f <- lm.fit(W[ok, , drop = FALSE], dy[ok])
    b <- f$coefficients
    b[is.na(b)] <- 0
    e <- rep(NA, TT)
    e[ok] <- f$residuals - mean(f$residuals)
    list(phi = if (p) b[nd + 1:p], g = matrix(b[-seq_len(nd + p)], q + p + 1), e = e)
  })
  dX <- lapply(X, function(M) {
    d <- diff(M)
    sweep(d, 2, colMeans(d))
  })
  E <- vapply(FF, `[[`, numeric(TT), "e")
  rows <- which(complete.cases(E))
  n <- TT + 30
  out <- matrix(NA, B, 4)
  for (b in 1:B) {
    r <- sample(rows, n + q + p, TRUE)
    Yb <- matrix(0, TT, N)
    Xb <- lapply(1:k, function(v) matrix(0, TT, N))
    for (i in 1:N) {
      V <- vapply(1:k, function(v) dX[[v]][r - 1, i], numeric(length(r)))
      u <- E[r, i]
      for (v in 1:k) for (j in -q:p) {
        z <- lagv(V[, v], j)
        z[is.na(z)] <- 0
        u <- u + FF[[i]]$g[j + q + 1, v] * z
      }
      if (p) u <- as.numeric(stats::filter(u, FF[[i]]$phi, "recursive"))
      s <- (length(r) - q - TT + 1):(length(r) - q)
      Yb[, i] <- cumsum(u[s])
      for (v in 1:k) Xb[[v]][, i] <- cumsum(V[s, v])
    }
    z <- wes_stats(Yb, Xb, det, p, q, K)
    if (!is.null(z)) out[b,] <- z
  }
  out[complete.cases(out), , drop = FALSE]
}

# the statistics come from the Westerlund package; wes_stats() repeats them quickly inside the bootstrap
wes_original <- function(Y, X, det, p, q, K) {
  if (is.null(wes_stats(Y, X, det, p, q, K))) return(NULL)
  TT <- nrow(Y)
  N <- ncol(Y)
  d <- data.frame(id = rep(seq_len(N), each = TT), t = rep(seq_len(TT), N), y = as.vector(Y))
  xn <- paste0("x", seq_along(X))
  for (j in seq_along(X)) d[[xn[j]]] <- as.vector(X[[j]])
  r <- hush(Westerlund::westerlund_test(d, "y", xn, "id", "t", constant = det > 1, trend = det > 2,
    lags = p, leads = q, lrwindow = K, bootstrap = -1))
  z <- unlist(r$test_stats)
  names(z) <- sub(".*(G[ta]|P[ta]).*", "\\1", names(z))
  z[c("Gt", "Ga", "Pt", "Pa")]
}

#' Panel cointegration tests: Pedroni, Kao and Westerlund
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param tests Tests to run.
#' @param deterministic 1 none, 2 constant, 3 constant and trend.
#' @param lags Number of lags.
#' @param leads Number of leads.
#' @param demean Remove period averages first?
#' @param runs Bootstrap runs for Westerlund p-values that allow for links between units (0 = none).
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_panel_coint <- function(x, y, xvars, tests = c("Pedroni", "Kao", "Westerlund"),
  deterministic = 2, lags = 1, leads = 0, demean = FALSE, runs = 200, skip_extrapolated = TRUE,
  seed = 123) {
  use_seed(seed)
  need_panel(x)
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  if (length(xvars) > 6) stop2("These tests allow at most six explanatory variables.")
  if (!length(tests)) stop2("Choose at least one test.")
  if ("Westerlund" %in% tests) need_pkg("Westerlund", "The Westerlund tests")
  need_num(x, c(y, xvars))
  lags <- as.integer(lags)
  leads <- as.integer(leads)
  det <- as.integer(deterministic)
  p <- panel_frame(x, c(y, xvars), skip_extrapolated)
  L <- lapply(c(y, xvars), function(v) {
    M <- as_wide(x, v)
    if (skip_extrapolated) M[matrix(x$flags[[v]], nrow(M)) == 2] <- NA
    M
  })
  miss <- Reduce(`|`, lapply(L, is.na))
  full <- colSums(!miss) == nrow(miss)
  note <- NULL
  per <- rowSums(miss) == 0
  if (!all(per) && sum(per) >= 15 && all(diff(which(per)) == 1)) {
    L <- lapply(L, function(M) M[per, , drop = FALSE])
    note <- paste0("Used the ", sum(per), " periods observed for all units.")
  } else if (!all(full)) {
    if (sum(full) < 2) stop2("These tests need the same periods for every unit. Shorten the sample on tab 2 or fill gaps on tab 3.")
    L <- lapply(L, function(M) M[, full, drop = FALSE])
    note <- paste0("Used the ", sum(full), " units with complete data.")
  }
  TT <- nrow(L[[1]])
  N <- ncol(L[[1]])
  if (TT < 15) stop2("These tests need at least 15 periods. You have ", TT, ".")
  if (N < 2) stop2("At least two units are needed.")
  for (j in seq_along(L)) {
    fl <- apply(L[[j]], 2, function(z) diff(range(z))) == 0
    if (any(fl)) stop2(c(y, xvars)[j], " never changes in ",
      paste(utils::head(colnames(L[[j]])[fl], 3), collapse = ", "),
      ". Leave out that variable or those units.")
  }
  if (demean) L <- lapply(L, function(M) M - rowMeans(M))
  Y <- L[[1]]
  X <- L[-1]
  K <- floor(4 * (TT / 100)^(2 / 9))
  tab <- list()
  if (TT - lags * 2 - leads < 10) stop2("Too many lags for this number of periods.")
  if ("Pedroni" %in% tests) tab$Pedroni <- pedroni(Y, X, det, K, lags)
  if ("Kao" %in% tests) tab$Kao <- kao(Y, X, K, lags)
  wb <- NULL
  if ("Westerlund" %in% tests) {
    w <- wes_original(Y, X, det, lags, leads, K)
    if (is.null(w)) {
      note <- c(note,
        "Westerlund tests need more periods for this many variables and lags, so they were left out.")
      if (length(tests) == 1) stop2(
        "Too few periods for the Westerlund tests with this many variables and lags.")
    } else {
      m <- length(X)
      g <- names(w)
      mu <- vapply(g, function(z) WES_M[[z]][det, m], 1)
      v <- vapply(g, function(z) WES_V[[z]][det, m], 1)
      z <- ifelse(g == "Pt", w - sqrt(N) * mu, sqrt(N) * (w - mu)) / sqrt(v)
      if (runs > 0) {
        bs <- wes_boot(Y, X, det, lags, leads, K, runs)
        wb <- if (nrow(bs) > runs / 2) vapply(1:4,
          function(j) (sum(bs[, j] <= w[j]) + 1) / (nrow(bs) + 1), 1)
      }
      tab$Westerlund <- data.frame(
        Test = c("Gt (some units)", "Ga (some units)", "Pt (whole panel)", "Pa (whole panel)"),
        stat = unname(z), p = unname(stats::pnorm(z)), raw = unname(w))
      if (!is.null(wb)) tab$Westerlund$boot <- wb
    }
  }
  U <- vapply(seq_len(N),
    function(i) ols_e(cbind(1, vapply(X, function(M) M[, i], numeric(TT))), Y[, i]), numeric(TT))
  C <- cor(diff(U))
  cd <- sqrt(2 * TT / (N * (N - 1))) * sum(C[upper.tri(C)])
  cdp <- 2 * stats::pnorm(-abs(cd))
  R <- do.call(rbind,
    lapply(names(tab),
      function(n) data.frame(Family = n, tab[[n]][c("Test", "stat", "p")],
        use = if (!is.null(tab[[n]]$boot)) tab[[n]]$boot else tab[[n]]$p)))
  linked <- cdp < .05 && !demean && !is.null(wb)
  rej <- tapply(R$use < .05, factor(R$Family, names(tab)), mean)
  if (linked) rej <- rej["Westerlund"]
  yes <- names(rej)[rej > .5]
  no <- names(rej)[rej <= .5]
  T1 <- data.frame(Family = R$Family, Test = R$Test, Statistic = paste0(num(R$stat), stars(R$p)),
    `p-value` = pnum(R$p), check.names = FALSE)
  if (!is.null(wb)) {
    T1[["Bootstrap p-value"]] <- ""
    T1[["Bootstrap p-value"]][R$Family == "Westerlund"] <- pnum(wb)
  }
  new_result(paste0("Panel cointegration tests for ", y),
    c(
      if (linked) paste0(
        "Units affect each other, so the conclusion uses only the Westerlund bootstrap p-values. ",
        if (length(yes)) "Most of them support a long-run relationship (cointegration)." else
          "Most of them do not support a long-run relationship.") else if (
            length(yes) && !length(no)) "The tests agree that the variables move together in the long run (cointegration)." else
        if (!length(yes)) "The tests find no long-run relationship (no cointegration)." else
        paste0("The tests disagree. Cointegration is supported by ", paste(yes, collapse = " and "),
          ", but not by ", paste(no, collapse = " and "), "."),
      if ("Pedroni" %in% tests) paste0(sum(tab$Pedroni$p < .05),
        " of 7 Pedroni statistics reject no cointegration at 5%."),
      paste0("Variables: ", paste(c(y, xvars), collapse = ", "), "; ", N, " units and ", TT,
        " periods.")),
    c(p$warn, note,
      if (cdp < .05 && !demean) paste0("Units affect each other (CD = ", num(cd, 2),
        "). Pedroni and Kao assume they do not, and can then find cointegration that does not exist. ",
        if (!is.null(wb)) "Rely on the bootstrap p-values of Westerlund." else
          "Use Westerlund with bootstrap p-values, or tick the option that removes common movements."),
      if (TT <= 60 && "Pedroni" %in% tests) "With 60 or fewer periods, Pedroni's PP statistics reject too often (about 20% of the time instead of 5% in simulations). Rely more on the ADF versions.",
      if (N < 5) "With fewer than five units, consider a separate cointegration test for each.",
      "Check first that all variables are I(1). These tests assume it."),
    list("Panel cointegration tests" = tbl(T1,
      paste0("The null is no cointegration in all tests. ", STAR_NOTE, " ",
        c("No constant", "Constant", "Constant and trend")[det], "; ", lags, " lag(s)",
        if ("Westerlund" %in% names(tab)) paste0(", ", leads, " lead(s)"), "; Bartlett bandwidth ",
        K, ". ", if ("Westerlund" %in% names(tab)) "Westerlund statistics are standardised. ",
        if (!is.null(wb)) paste0("Bootstrap p-values (", runs,
          " runs) allow units to affect each other. "),
        if ("Kao" %in% tests) "Kao always uses unit constants and no trend."))),
    list("Test statistics" = {
      G <- R
      G$Test <- factor(paste(G$Family, G$Test, sep = ": "),
        rev(paste(G$Family, G$Test, sep = ": ")))
      G$Test <- factor(sub("Kao: Kao", "Kao:", as.character(G$Test)),
        rev(sub("Kao: Kao", "Kao:",
          levels(factor(paste(R$Family, R$Test, sep = ": "), paste(R$Family, R$Test, sep = ": "))))))
      G$s <- factor(ifelse(G$p < .05, "Rejects no cointegration (5%)", "Does not reject"),
        c("Rejects no cointegration (5%)", "Does not reject"))
      G$one <- ifelse(G$Test == "Pedroni: Panel v", -G$stat, G$stat)
      ggplot2::ggplot(G, ggplot2::aes(.data$one, .data$Test, colour = .data$s)) +
        ggplot2::geom_vline(xintercept = stats::qnorm(.05), colour = "grey50", linetype = "dashed") +
        ggplot2::geom_point(size = 3) + ggplot2::scale_colour_manual(
          values = c("Rejects no cointegration (5%)" = PAL[1], "Does not reject" = "#9aa3ae"),
          drop = FALSE) + theme_cm() + ggplot2::labs(x = "Standardised statistic", y = NULL,
            caption = paste0("Left of the dashed line: cointegration at 5%, by the usual p-values",
              if ("Pedroni" %in% tests) ". Panel v has its sign reversed"))
    }),
    sample = p$sample, verdict = if (length(yes) && !length(no)) "good" else "warn",
    raw = list(tab = tab, cd = c(cd, cdp)))
}

# ---- panel VAR ----------------------------------------------------------------
# forward orthogonal deviations, matched with lagged levels as instruments
# moving-average form of a VAR, for impulse responses
wold <- function(B, H) {
  k <- nrow(B)
  p <- ncol(B) / k
  Ph <- list(diag(k))
  if (H > 1) for (h in 1:(H - 1)) {
    M <- matrix(0, k, k)
    for (j in 1:min(h, p)) M <- M + Ph[[h - j + 1]] %*% B[, (j - 1) * k + 1:k, drop = FALSE]
    Ph[[h + 1]] <- M
  }
  Ph
}
pvar_data <- function(x, D, p, L, times) {
  TT <- n_periods(x)
  us <- units_of(x)
  k <- ncol(D)
  out <- lapply(seq_along(us), function(i) {
    A <- D[(i - 1) * TT + 1:TT, , drop = FALSE]
    if (times) A <- A
    lg <- do.call(cbind, lapply(1:p, function(j) apply(A, 2, lagv, j)))
    M <- cbind(A, lg)
    ok <- complete.cases(M)
    Z <- do.call(cbind, lapply(1:L, function(j) apply(A, 2, lagv, j)))
    FF <- matrix(NA, TT, ncol(M))
    idx <- which(ok)
    for (h in seq_along(idx)) {
      r <- idx[-seq_len(h)]
      n <- length(r)
      if (n) FF[idx[h],] <- sqrt(n / (n + 1)) * (M[idx[h],] - colMeans(M[r, , drop = FALSE]))
    }
    q <- complete.cases(FF, Z)
    if (!any(q)) return(NULL)
    list(Y = FF[q, 1:k, drop = FALSE], X = FF[q, -(1:k), drop = FALSE], Z = Z[q, , drop = FALSE],
      u = rep(i, sum(q)), t = which(q))
  })
  out <- Filter(Negate(is.null), out)
  list(Y = do.call(rbind, lapply(out, `[[`, "Y")), X = do.call(rbind, lapply(out, `[[`, "X")),
    Z = do.call(rbind, lapply(out, `[[`, "Z")), u = unlist(lapply(out, `[[`, "u")),
    t = unlist(lapply(out, `[[`, "t")))
}
pvar_gmm <- function(d, two = NULL) {
  k <- ncol(d$Y)
  m <- ncol(d$X)
  l <- ncol(d$Z)
  XZ <- crossprod(d$X, d$Z)
  W <- solve(crossprod(d$Z))
  A <- XZ %*% W
  B <- t(solve(A %*% t(XZ), A %*% crossprod(d$Z, d$Y)))
  E <- d$Y - d$X %*% t(B)
  mom <- function(E) {
    G <- do.call(cbind, lapply(1:k, function(j) d$Z * E[, j]))
    rowsum(G, d$u)
  }
  Om <- crossprod(mom(E))
  H <- kronecker(diag(k), XZ)
  P <- kronecker(diag(k), W)
  J <- NA
  over <- l > m
  if (is.null(two)) two <- over
  if (two && over) {
    P <- tryCatch(solve(Om), error = function(e) MASS::ginv(Om))
    b <- solve(H %*% P %*% t(H), H %*% P %*% as.vector(crossprod(d$Z, d$Y)))
    B <- t(matrix(b, m))
    E <- d$Y - d$X %*% t(B)
    Om2 <- crossprod(mom(E))
    V <- solve(H %*% P %*% t(H))
    s <- as.vector(crossprod(d$Z, E))
    J <- drop(t(s) %*% P %*% s)
  } else {
    Q <- solve(H %*% P %*% t(H))
    V <- Q %*% H %*% P %*% Om %*% P %*% t(H) %*% Q
  }
  list(B = B, V = V, E = E, S = crossprod(E) / nrow(E), J = J, df = k * (l - m), n = nrow(E),
    N = length(unique(d$u)))
}

#' Panel vector autoregression by GMM
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Variables in causal order: the first can affect the others within the same period.
#' @param lags Number of lags, or 0 to choose by the MBIC criterion.
#' @param instrument_lags Number of lags used as instruments.
#' @param time_effects Include period effects?
#' @param horizon Number of periods ahead.
#' @param runs Number of bootstrap repetitions.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_pvar <- function(x, vars, lags = 1, instrument_lags = 1, time_effects = TRUE, horizon = 10,
  runs = 300, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  need_panel(x)
  if (length(vars) < 2) stop2("Choose at least two variables.")
  if (length(vars) > 6) stop2("Please use at most six variables.")
  p0 <- panel_frame(x, vars, skip_extrapolated, 40)
  lags <- as.integer(lags)
  L <- as.integer(instrument_lags)
  k <- length(vars)
  D <- as.matrix(x$data[vars])
  fl <- as.matrix(x$flags[vars])
  if (skip_extrapolated) D[rowSums(fl == 2) > 0,] <- NA
  D[!complete.cases(D),] <- NA
  if (time_effects) D <- apply(D, 2,
    function(z) z - stats::ave(z, x$idx, FUN = function(q) mean(q, na.rm = TRUE)))
  sel <- NULL
  TT <- n_periods(x)
  if (lags == 0) {
    mx <- min(3L, floor((max(p0$TT) - 3) / 2))
    if (mx < 1) stop2("The panel is too short to choose the lag length. Set one lag.")
    L <- mx + 1L
    keep <- pvar_data(x, D, mx, L, FALSE)
    sel <- do.call(rbind,
      lapply(1:mx, function(p) {
        d <- pvar_data(x, D, p, L, FALSE)
        s <- paste(d$u, d$t) %in% paste(keep$u, keep$t)
        d <- list(Y = d$Y[s,], X = d$X[s, , drop = FALSE], Z = d$Z[s, , drop = FALSE], u = d$u[s],
          t = d$t[s])
        f <- pvar_gmm(d)
        data.frame(Lags = p, J = f$J, p = pchisq(f$J, f$df, lower.tail = FALSE),
          MBIC = f$J - f$df * log(f$n), MAIC = f$J - 2 * f$df,
          MQIC = f$J - 2 * f$df * log(log(f$n)))
      }))
    lags <- sel$Lags[which.min(sel$MBIC)]
  }
  if (L < lags) L <- lags
  d <- pvar_data(x, D, lags, L, FALSE)
  if (is.null(d$Y) || nrow(d$Y) < 30) stop2(
    "Too few usable rows for this many lags. Use fewer lags.")
  f <- tryCatch(pvar_gmm(d),
    error = function(e) stop2("The model could not be estimated. Some variables may be exact combinations of others, or the panel may be too short."))
  tm <- paste0(rep(vars, lags), " (-", rep(1:lags, each = k), ")")
  comp <- function(B) if (lags == 1) B else rbind(B,
    cbind(diag(k * (lags - 1)), matrix(0, k * (lags - 1), k)))
  rt <- sort(Mod(eigen(comp(f$B), only.values = TRUE)$values), decreasing = TRUE)
  st <- all(rt < 1)
  b <- as.vector(t(f$B))
  se <- sqrt(diag(f$V))
  pv <- 2 * stats::pnorm(-abs(b / se))
  cf <- data.frame(Equation = rep(vars, each = k * lags), Term = rep(tm, k),
    Coefficient = paste0(num(b, 4), stars(pv)), `Std. error` = num(se, 4), `p-value` = pnum(pv),
    check.names = FALSE)
  all <- data.frame(Term = paste0(rep(vars, each = k * lags), ": ", rep(tm, k)), Coefficient = b,
    Std_error = se, t_value = b / se, p_value = pv)
  gr <- do.call(rbind,
    lapply(1:k, function(e) {
      one <- function(js, nm) {
        i <- as.vector(outer(js, (0:(lags - 1)) * k, `+`)) + (e - 1) * k * lags
        R <- diag(length(b))[i, , drop = FALSE]
        w <- wald(R, b, f$V)
        data.frame(Cause = nm, Effect = vars[e], stat = w[[1]], df = length(i), p = w[[2]])
      }
      rbind(do.call(rbind, lapply(setdiff(1:k, e), function(j) one(j, vars[j]))),
        if (k > 2) one(setdiff(1:k, e), "All together"))
    }))
  ch <- t(chol(f$S))
  H <- horizon
  theta <- function(B) {
    Ph <- wold(B, H + 1)
    vapply(Ph, function(P) P %*% ch, matrix(0, k, k))
  }
  I0 <- theta(f$B)
  fixed_seed()
  R <- chol(f$V + diag(1e-14 * max(diag(f$V)), nrow(f$V)))
  dr <- vapply(seq_len(runs),
    function(r) {
      bb <- b + drop(stats::rnorm(length(b)) %*% R)
      as.vector(theta(t(matrix(bb, k * lags))))
    },
    numeric(k * k * (H + 1)))
  q <- apply(dr, 1, quantile, c(.025, .975), na.rm = TRUE)
  lo <- array(q[1,], dim(I0))
  hi <- array(q[2,], dim(I0))
  mk <- function(A) setNames(lapply(1:k, function(i) {
    z <- t(A[, i,])
    colnames(z) <- vars
    z
  }),
    vars)
  ir <- list(irf = mk(I0), Lower = mk(lo), Upper = mk(hi))
  cum <- apply(I0^2, 1:2, cumsum)
  fe <- setNames(
    lapply(1:k, function(v) {
      z <- cum[1:H, v,]
      z <- z / rowSums(z)
      colnames(z) <- vars
      z
    }),
    vars)
  h <- unique(c(1, 5, H))
  h <- h[h <= H]
  fd <- do.call(rbind,
    lapply(vars,
      function(v) data.frame(Variable = v, Horizon = h,
        matrix(num(100 * fe[[v]][h,], 1), length(h), dimnames = list(NULL, vars)),
        check.names = FALSE)))
  s <- gr[gr$p < .05 & gr$Cause != "All together",]
  ur <- tryCatch(suppressWarnings(cm_panel_unit_roots(x, vars, tests = "IPS")$raw$verdict),
    error = function(e) NULL)
  nonst <- if (!is.null(ur)) ur$Variable[ur$Conclusion != "I(0)"]
  jp <- if (!is.na(f$J)) pchisq(f$J, f$df, lower.tail = FALSE)
  T1 <- list("Coefficients" = tbl(cf,
    paste0("GMM with forward orthogonal deviations, which remove unit effects. Lags 1 to ", L,
      " of the levels are the instruments. Standard errors clustered by unit. ",
      if (time_effects) "Common time effects removed. " else "", "N = ", f$n, ", units = ", f$N,
      ".",
      if (!is.null(jp)) paste0(" Hansen J = ", num(f$J), " (p = ", pnum(jp), ").") else
        " The model is exactly identified, so there is no Hansen test.")))
  if (!is.null(sel)) T1[["Choice of lag length"]] <- tbl(
    data.frame(Lags = as.character(sel$Lags), `Hansen J` = num(sel$J), `p-value` = pnum(sel$p),
      MBIC = num(sel$MBIC, 2), MAIC = num(sel$MAIC, 2), MQIC = num(sel$MQIC, 2),
      check.names = FALSE),
    "Andrews and Lu (2001) criteria. The lowest MBIC is chosen.")
  T1[["Panel Granger causality"]] <- tbl(
    data.frame(Cause = gr$Cause, Effect = gr$Effect,
      `Chi-square` = paste0(num(gr$stat), stars(gr$p)), df = as.character(gr$df),
      `p-value` = pnum(gr$p), Conclusion = ifelse(gr$p < .05, "Causality", "None"),
      check.names = FALSE),
    STAR_NOTE)
  T1[["Variance decomposition (%)"]] <- tbl(fd,
    "Share of the forecast error variance explained by shocks to each column variable.")
  T1[["Stability"]] <- tbl(
    data.frame(Root = as.character(seq_along(rt)), Modulus = num(rt),
      Result = ifelse(rt < 1, "Pass", "Problem")),
    "The model is stable when all values are below 1.")
  new_result(paste0("Panel VAR(", lags, ") for ", paste(vars, collapse = ", ")),
    c(paste0("The model uses ", f$N, " units and ", f$n, " observations."),
      if (nrow(s)) paste0("At the 5% level: ",
        paste(s$Cause, "helps predict", s$Effect, collapse = "; "), ".") else
        "No variable helps predict another at the 5% level.",
      if (st) "The model is stable, so the impulse responses can be interpreted." else
        "The model is not stable, so the impulse responses should not be used."),
    c(p0$warn, if (!st) "At least one root is 1 or more. Use growth rates or differences.",
      if (length(nonst)) paste0(paste(nonst, collapse = ", "),
        " may have a unit root. Lagged levels are then weak instruments; use differences or growth rates."),
      if (f$N < 30) paste0("Only ", f$N, " units. This estimator is designed for many units."),
      if (!is.null(jp) && jp < .05) "The Hansen test rejects the instruments. Try another lag length.",
      if (rt[1] > .95 && st) "One root is close to 1. Lagged levels may be weak instruments.",
      "Impulse responses depend on the order of the variables. Try another order as a check."),
    T1,
    list("Impulse responses" = irf_plot(ir, vars), "Variance decomposition" = fevd_plot(fe, vars)),
    all, c(Observations = f$n, Units = f$N), sample = p0$sample,
    raw = list(B = f$B, V = f$V, S = f$S, irf = I0, J = f$J, granger = gr, roots = rt))
}

# ---- method of moments quantile regression (Machado and Santos Silva, 2019) ----
mmqr_fit <- function(y, X, g, taus) {
  w <- function(v) v - stats::ave(v, g)
  Xw <- apply(X, 2, w)
  b <- lm.fit(Xw, w(y))
  if (b$rank < ncol(X)) return(NULL)
  b <- b$coefficients
  a <- drop(y - X %*% b)
  al <- stats::ave(a, g)
  R <- a - al
  aR <- abs(R)
  cR <- 2 * R * ((R >= 0) - mean(R >= 0))
  gm <- lm.fit(Xw, w(cR))$coefficients
  dl <- stats::ave(drop(cR - X %*% gm), g)
  s <- drop(dl + X %*% gm)
  ok <- s > 0
  q <- quantile(R[ok] / s[ok], taus, type = 1, names = FALSE)
  list(loc = b, scale = gm, q = q, B = b + outer(gm, q), neg = mean(!ok))
}

#' Panel quantile regression with unit effects, by the method of moments
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param taus Quantiles, between 0 and 1.
#' @param runs Number of bootstrap repetitions.
#' @param time_effects Include period effects?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_mmqr <- function(x, y, xvars, taus = c(.1, .25, .5, .75, .9), runs = 300, time_effects = FALSE,
  skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  roles(y, xvars)
  if (!length(xvars)) stop2("Choose at least one explanatory variable.")
  taus <- sort(unique(taus))
  if (any(taus <= 0 | taus >= 1)) stop2(
    "Quantiles must be between 0 and 1, for example 0.1, 0.5, 0.9.")
  p <- panel_frame(x, c(y, xvars), skip_extrapolated, 30)
  d <- p$d
  n <- table(d$.u)
  d <- d[d$.u %in% names(n)[n > 1],]
  k <- length(xvars)
  X <- as.matrix(d[xvars])
  if (time_effects) {
    tt <- factor(d$.t)
    X <- cbind(X, stats::model.matrix(~tt)[, -1])
  }
  f <- mmqr_fit(d[[y]], X, d$.u, taus)
  if (is.null(f)) stop2("Some variables do not change within units, or are exact combinations of others. Leave them out.")
  us <- unique(d$.u)
  at <- split(seq_len(nrow(d)), factor(d$.u, us))
  fixed_seed()
  K <- k * (length(taus) + 2)
  bs <- matrix(NA, runs, K)
  for (r in seq_len(runs)) {
    s <- sample(length(us), replace = TRUE)
    i <- unlist(at[s], use.names = FALSE)
    g <- rep(seq_along(s), lengths(at[s]))
    z <- tryCatch(mmqr_fit(d[[y]][i], X[i, , drop = FALSE], g, taus), error = function(e) NULL)
    if (!is.null(z)) bs[r,] <- c(z$B[1:k,], z$loc[1:k], z$scale[1:k])
  }
  se <- matrix(apply(bs, 2, sd, na.rm = TRUE), k)
  est <- cbind(f$B[1:k, , drop = FALSE], f$loc[1:k], f$scale[1:k])
  pv <- 2 * stats::pnorm(-abs(est / se))
  cn <- c(paste0("Q", 100 * taus), "Location", "Scale")
  T1 <- data.frame(Variable = as.vector(rbind(xvars, "")))
  for (j in seq_along(cn)) T1[[cn[j]]] <- as.vector(
    rbind(paste0(num(est[, j], 4), stars(pv[, j])), paste0("(", num(se[, j], 4), ")")))
  J <- length(taus)
  cf <- data.frame(Term = as.vector(outer(xvars, paste0(" [Q", 100 * taus, "]"), paste0)),
    Coefficient = as.vector(est[, 1:J]), Std_error = as.vector(se[, 1:J]))
  cf$t_value <- cf$Coefficient / cf$Std_error
  cf$p_value <- as.vector(pv[, 1:J])
  mid <- which.min(abs(taus - .5))
  G <- data.frame(tau = rep(taus, each = k), v = factor(rep(xvars, J), xvars),
    b = as.vector(est[, 1:J]), s = as.vector(se[, 1:J]))
  L <- data.frame(v = factor(xvars, xvars), b = f$loc[1:k])
  sc <- pv[, J + 2] < .05
  new_result(paste0("Panel quantile regression (MMQR) for ", y),
    c(
      paste0("The model uses ", length(us), " units and ", nrow(d),
        " observations, with unit effects", if (time_effects) " and time effects", "."),
      effect_text(data.frame(Term = xvars, Coefficient = est[, mid], p_value = pv[, mid]), y, xvars,
        paste0("At the ", 100 * taus[mid], "th percentile, ")),
      if (any(sc)) paste0("The effect changes across the distribution for ",
        paste0(xvars[sc], ifelse(est[sc, J + 2] > 0, " (rises", " (falls"), " with the quantile)",
          collapse = ", "),
        ".") else "No effect changes significantly across the distribution."),
    c(p$warn,
      if (length(us) < 30) paste0("Only ", length(us),
        " units. Bootstrap standard errors by unit are then approximate."),
      if (f$neg > .01) paste0(round(100 * f$neg, 1),
        "% of the estimated scales are negative, so the model may not fit these data well."),
      if (stats::median(n) < 20) "The panel has fewer than about 20 periods. Estimates at low and high quantiles are then pulled towards the average, so differences across quantiles can look too small."),
    list("Quantile regression results" = tbl(T1,
      paste0(STAR_NOTE,
        " Standard errors in parentheses, from a bootstrap that draws whole units (",
        sum(!is.na(bs[, 1])),
        " runs). Location is the average effect. Scale shows how the effect changes with the quantile. N = ",
        nrow(d), "."))),
    list("Coefficients across quantiles" = ggplot2::ggplot(G, ggplot2::aes(.data$tau, .data$b)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4) +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = .data$b - 1.96 * .data$s, ymax = .data$b + 1.96 * .data$s),
          fill = PAL[1], alpha = .15) + ggplot2::geom_hline(data = L,
            ggplot2::aes(yintercept = .data$b), colour = PAL[2], linewidth = .7,
            linetype = "dashed") + ggplot2::geom_line(colour = PAL[1], linewidth = .8) +
        ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::facet_wrap(~v, scales = "free_y") +
        theme_cm() + ggplot2::labs(x = "Quantile", y = "Coefficient",
          caption = "Dashed: average (fixed effects) estimate")),
    cf, c(Observations = nrow(d), Units = length(us)), y, p$sample, raw = f)
}
