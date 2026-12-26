# ---- wavelets (Morlet, omega0 = 6; Torrence and Compo 1998, Grinsted et al. 2004) ----
wt_scales <- function(n, dj = 1 / 12, s0 = 2) s0 * 2^(0:floor(log2(n / s0) / dj) * dj)
FOURIER <- 4 * pi / (6 + sqrt(2 + 36))
cwt <- function(z, sc) {
  n <- length(z)
  N <- 2^ceiling(log2(n) + 1)
  f <- stats::fft(c(z - mean(z), rep(0, N - n)))
  k <- 2 * pi * c(0:(N / 2), -((N / 2 - 1):1)) / N
  t(vapply(sc,
    function(s) (stats::fft(f * sqrt(2 * pi * s) * pi^-.25 * exp(-(s * k - 6)^2 / 2) * (k > 0),
      inverse = TRUE) / N)[1:n],
    complex(n)))
}
wt_smooth <- function(W, sc, dj) {
  n <- ncol(W)
  N <- 2^ceiling(log2(n))
  k <- 2 * pi * c(0:(N / 2), -((N / 2 - 1):1)) / N
  cx <- is.complex(W)
  S <- t(vapply(seq_along(sc),
    function(i) {
      r <- (stats::fft(exp(-.5 * sc[i]^2 * k^2) * stats::fft(c(W[i,], rep(0, N - n))),
        inverse = TRUE) / N)[1:n]
      if (cx) r else Re(r) + 0i
    },
    complex(n)))
  d0 <- .6 / (dj * 2)
  w <- c(d0 %% 1, rep(1, 2 * round(d0) - 1), d0 %% 1)
  w <- w / sum(w)
  h <- (length(w) - 1) / 2
  m <- nrow(S)
  P <- rbind(matrix(0, h, n), S, matrix(0, h, n))
  R <- matrix(0i, m, n)
  for (j in seq_along(w)) R <- R + w[j] * P[seq_len(m) + j - 1, , drop = FALSE]
  if (cx) R else Re(R)
}
wt_coh <- function(a, b, sc, dj) {
  A <- cwt(a / sd(a), sc)
  B <- cwt(b / sd(b), sc)
  C <- A * Conj(B) / sc
  SC <- wt_smooth(C, sc, dj)
  list(
    R2 = pmin(Mod(SC)^2 / (wt_smooth(Mod(A)^2 / sc, sc, dj) * wt_smooth(Mod(B)^2 / sc, sc, dj)), 1),
    phase = Arg(SC))
}

#' Wavelet coherence between two series
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvar Name of the second variable.
#' @param simulations Number of simulations for the significance test.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_wavelet <- function(x, y, xvar, simulations = 100, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  roles(y, xvar)
  if (length(xvar) != 1) stop2("Choose one second variable.")
  f <- ts_frame(x, c(y, xvar), skip_extrapolated, 40)
  a <- f$d[[xvar]]
  b <- f$d[[y]]
  n <- f$n
  if (n > 5000) stop2("Please use at most 5,000 observations for wavelets.")
  dj <- 1 / 12
  sc <- wt_scales(n)
  per <- sc * FOURIER
  W <- wt_coh(a, b, sc, dj)
  coi <- FOURIER / sqrt(2) * pmin(seq_len(n) - .5, n - seq_len(n) + .5)
  inside <- outer(per, coi, "<=")
  sg <- NULL
  if (simulations >= 20) {
    fixed_seed()
    ar <- function(z) {
      r <- cor(z[-1], z[-n])
      min(max(r, 0), .98)
    }
    ra <- ar(a)
    rb <- ar(b)
    nn <- min(n, 1000)
    s2 <- sc[sc <= max(wt_scales(nn))]
    sim <- function(r) as.numeric(stats::filter(stats::rnorm(nn + 100), r, "recursive"))[-(1:100)]
    ins <- outer(s2 * FOURIER, FOURIER / sqrt(2) * pmin(seq_len(nn) - .5, nn - seq_len(nn) + .5),
      "<=")
    Q <- replicate(simulations, {
      r <- wt_coh(sim(ra), sim(rb), s2, dj)$R2
      r[!ins] <- NA
      r[, seq(1, nn, length.out = 60)]
    })
    q <- apply(Q, 1, quantile, .95, na.rm = TRUE)
    q[!is.finite(q)] <- max(q[is.finite(q)])
    sg <- c(q, rep(q[length(q)], length(sc) - length(s2)))
  }
  keep <- rowSums(inside) > 0
  tt <- unique(round(seq(1, n, length.out = min(n, 500))))
  G <- expand.grid(p = which(keep), i = tt)
  G$R2 <- W$R2[cbind(G$p, G$i)]
  G$t <- f$t[G$i]
  G$y <- log2(per)[G$p]
  G$sig <- if (is.null(sg)) 0 else G$R2 / sg[G$p]
  yr <- range(log2(per[keep]))
  C <- data.frame(t = f$t, lo = pmax(pmin(log2(pmax(coi, 1e-3)), yr[2]), yr[1]), hi = yr[2])
  br <- ceiling(yr[1]):floor(yr[2])
  dt <- if (n > 1) min(diff(f$t)) * (n - 1) / (length(tt) - 1) else 1
  # arrows: right = in phase, left = opposite, up/down = one series leads
  ii <- unique(round(seq(1, n, length.out = 26)))
  jj <- which(keep)[seq(2, sum(keep), by = 5)]
  Ar <- expand.grid(p = jj, i = ii)
  Ar$R2 <- W$R2[cbind(Ar$p, Ar$i)]
  Ar$ph <- W$phase[cbind(Ar$p, Ar$i)]
  Ar$in0 <- inside[cbind(Ar$p, Ar$i)]
  Ar <- Ar[Ar$in0 & Ar$R2 > if (is.null(sg)) .6 else sg[Ar$p],]
  ax <- diff(range(f$t)) / 45
  ay <- diff(yr) / 28
  g <- ggplot2::ggplot(G, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_tile(
    ggplot2::aes(fill = .data$R2), width = dt * 1.6, height = dj * 1.02) + seq_scale("Coherence",
      limits = c(0, 1))
  if (!is.null(sg)) g <- g + ggplot2::geom_contour(ggplot2::aes(z = .data$sig), breaks = 1,
    colour = "black", linewidth = .4)
  g <- g + ggplot2::geom_ribbon(data = C,
    ggplot2::aes(x = .data$t, ymin = .data$lo, ymax = .data$hi), inherit.aes = FALSE,
    fill = "white", alpha = .6)
  if (nrow(Ar)) g <- g + ggplot2::geom_segment(
    data = data.frame(x = f$t[Ar$i], y = log2(per)[Ar$p], dx = cos(Ar$ph) * ax / 2,
      dy = -sin(Ar$ph) * ay / 2),
    ggplot2::aes(x = .data$x - .data$dx, y = .data$y - .data$dy, xend = .data$x + .data$dx,
      yend = .data$y + .data$dy),
    inherit.aes = FALSE, linewidth = .35, arrow = ggplot2::arrow(length = ggplot2::unit(1.3, "mm")))
  g <- g + ggplot2::scale_y_reverse(breaks = br, labels = 2^br, expand = c(0, 0)) + theme_cm() +
    axis_of(f) + ggplot2::labs(y = "Period (cycle length)") + ggplot2::theme(
      legend.position = "right", legend.title = ggplot2::element_text(),
      panel.grid = ggplot2::element_blank())
  bn <- cut(per, c(0, 4, 8, 16, 32, 64, Inf), c("2-4", "4-8", "8-16", "16-32", "32-64", "over 64"))
  TT <- do.call(rbind,
    lapply(levels(bn), function(l) {
      i <- which(bn == l & keep)
      if (!length(i)) return(NULL)
      M <- inside[i, , drop = FALSE]
      if (!sum(M)) return(NULL)
      ph <- W$phase[i, , drop = FALSE][M]
      S <- if (is.null(sg)) NA else mean((W$R2[i, , drop = FALSE] > sg[i])[M])
      data.frame(band = l, coh = mean(W$R2[i, , drop = FALSE][M]), sig = S,
        inph = mean(cos(ph) > 0))
    }))
  top <- TT[which.max(TT$coh),]
  new_result(paste("Wavelet coherence:", y, "and", xvar),
    c(
      paste0("Co-movement is strongest at cycles of ", top$band, " periods (average coherence ",
        num(top$coh, 2), "), and is ",
        if (top$inph > .6) "mostly in the same direction." else if (top$inph < .4) "mostly in opposite directions." else
          "of mixed direction."),
      "Dark areas show strong co-movement at that time and cycle length. Black outlines mark significance at 5%. Results in the faded area near the edges are unreliable.",
      paste0(
        "Arrows pointing right mean the series move together, left opposite. Arrows pointing up mean ",
        xvar, " leads by up to half a cycle when in phase.")),
    c(f$warn,
      order_warning(x, c(y, xvar), c("I(1)", "I(2) or higher"),
        "Wavelets allow this, but returns or growth rates usually give clearer results."),
      if (simulations > 0 && simulations < 300) paste0("Significance uses ", simulations,
        " simulations. Use 300 or more for the final version of a paper.")),
    list("Average coherence by cycle length" = tbl(
      data.frame(`Cycle length (periods)` = TT$band, Coherence = num(TT$coh),
        `Share significant` = ifelse(is.na(TT$sig), "", paste0(round(100 * TT$sig), "%")),
        `Share in phase` = paste0(round(100 * TT$inph), "%"), check.names = FALSE),
      "Only the reliable region, outside the edge area, is used. Even unrelated series are significant about 5% of the time.")),
    list("Wavelet coherence" = g), sample = f$sample,
    raw = list(R2 = W$R2, phase = W$phase, period = per))
}

# ---- connectedness ----------------------------------------------------------
# The decompositions and the TVP-VAR come from the R package ConnectednessApproach (Gabauer).
# VARs are fitted by least squares and quantile VARs with the quantreg package.
need_conn <- function() need_pkg(OPTIONAL$Connectedness, "Connectedness")
var_fit <- function(D, p) {
  Z <- cbind(1, lag_mat(D, p))
  Y <- D[-seq_len(p), , drop = FALSE]
  m <- lm.fit(Z, Y)
  list(B = unname(t(m$coefficients[-1, , drop = FALSE])),
    S = unname(crossprod(m$residuals)) / nrow(Y))
}
qvar_fit <- function(D, p, tau) {
  Z <- cbind(1, lag_mat(D, p))
  Y <- D[-seq_len(p), , drop = FALSE]
  FF <- lapply(seq_len(ncol(D)), function(i) {
    f <- suppressWarnings(quantreg::rq.fit.br(Z, Y[, i], tau = tau))
    list(b = f$coefficients[-1], e = Y[, i] - drop(Z %*% f$coefficients))
  })
  list(B = unname(t(vapply(FF, `[[`, numeric(ncol(Z) - 1), "b"))),
    S = unname(crossprod(E <- vapply(FF, `[[`, numeric(nrow(Y)), "e"))) / nrow(Y),
    Sc = unname(crossprod(scale(E, TRUE, FALSE))) / nrow(Y))
}
as_zoo <- function(D) zoo::zoo(D, as.Date("1970-01-01") + seq_len(nrow(D)))
conn_check_window <- function(window, n, k, p) if (window >= n - 10 || window < 5 * k * p) stop2(
  "The window must be shorter than the sample (", n, ") and at least ", 5 * k * p, " periods here.")
# coefficients B (k x kp) and covariance S for every date
conn_paths <- function(D, method, p, window, k1, k2) {
  n <- nrow(D)
  k <- ncol(D)
  if (method == "static") return(list(fits = list(var_fit(D, p)), at = NULL))
  if (method == "rolling") {
    conn_check_window(window, n, k, p)
    at <- window:n
    return(list(fits = lapply(at, function(e) var_fit(D[(e - window + 1):e, , drop = FALSE], p)),
      at = at))
  }
  if (k * k * p > 200) stop2(
    "Too many variables and lags for the TVP-VAR. Use fewer variables or a lower maximum lag.")
  if (k1 >= 1 || k2 >= 1) stop2("The forgetting factors must be below 1 for the TVP-VAR.")
  z <- as_zoo(D)
  m <- hush(ConnectednessApproach::TVPVAR(z,
    list(l = c(k1, k2), nlag = p, prior = ConnectednessApproach::BayesPrior(z, nlag = p))))
  list(
    fits = lapply(seq_len(n),
      function(e) list(B = matrix(m$B_t[, , e], k), S = matrix(m$Q_t[, , e], k))),
    at = seq_len(n))
}
conn_arrays <- function(fits, vars, w = "S") {
  k <- length(vars)
  n <- length(fits)
  dt <- as.character(as.Date("1970-01-01") + seq_len(n))
  list(Phi = array(unlist(lapply(fits, `[[`, "B")), c(k, ncol(fits[[1]]$B), n)),
    Sigma = array(unlist(lapply(fits, `[[`, w)), c(k, k, n), list(vars, vars, dt)))
}
# shares of forecast error variance (k x k x dates), generalised or extended joint
conn_shares <- function(fits, vars, H, joint = FALSE, w = "S") {
  a <- conn_arrays(fits, vars, w)
  r <- hush(if (joint) ConnectednessApproach::ExtendedJointConnectedness(a$Phi, a$Sigma, H) else
      ConnectednessApproach::TimeConnectedness(a$Phi, a$Sigma, H))
  unname(r$CT)
}
short_horizon <- function(expr) tryCatch(expr, error = function(e) {
  if (grepl("partition", conditionMessage(e))) stop2(
    "The forecast horizon is too short for these band limits. Use a longer horizon (published papers use 100) or smaller limits.")
  stop(e)
})
# the same, split by cycle length (k x k x bands x dates)
conn_bands <- function(fits, vars, H, bands) {
  a <- conn_arrays(fits, vars)
  r <- hush(short_horizon(ConnectednessApproach::FrequencyConnectedness(a$Phi, a$Sigma, H,
    partition = c(pi, pi / bands, 0))))
  aperm(unname(r$CT)[, , , -1, drop = FALSE], c(1, 2, 4, 3))
}

conn_stats <- function(C, vars) {
  k <- length(vars)
  A <- 100 * apply(C, 1:2, mean)
  dimnames(A) <- list(vars, vars)
  from <- rowSums(A) - diag(A)
  to <- colSums(A) - diag(A)
  off <- apply(C, 3, function(m) {
    diag(m) <- 0
    m <- 100 * m
    c(sum(m) / k, colSums(m) - rowSums(m))
  })
  list(A = A, from = from, to = to, net = to - from, tci = sum(from) / k, path = off[1,],
    nets = off[-1, , drop = FALSE])
}
conn_table <- function(s, vars) {
  k <- length(vars)
  A <- s$A
  npt <- vapply(1:k, function(j) sum(A[, j] > A[j,]), 1)
  tab <- data.frame(Variable = c(vars, "TO others", "NET", "Pairs dominated"),
    rbind(matrix(num(A, 2), k), num(s$to, 2), num(s$net, 2), as.character(npt)),
    `FROM others` = c(num(s$from, 2), "", paste("TCI", num(s$tci, 2)), ""), check.names = FALSE)
  names(tab)[1 + 1:k] <- vars
  tab
}
conn_net <- function(s, vars) {
  e <- which(upper.tri(s$A), arr.ind = TRUE)
  v <- (t(s$A) - s$A)[e]
  a <- vars[e[, 1]]
  b <- vars[e[, 2]]
  net_plot(ifelse(v > 0, a, b), ifelse(v > 0, b, a), abs(v), vars, s$net)
}
at_axis <- function(f, at) {
  f$t <- f$t[at]
  f$lab <- f$lab[at]
  f
}
tci_plot <- function(ft, y, lab = "Total connectedness index (%)") ggplot2::ggplot(
  data.frame(t = ft$t, y = y), ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_area(fill = PAL[1],
    alpha = .15) + ggplot2::geom_line(colour = PAL[1], linewidth = .7) + theme_cm() + axis_of(ft) +
  ggplot2::labs(y = lab)
nets_plot <- function(ft, M, vars) {
  k <- length(vars)
  N <- data.frame(t = rep(ft$t, each = k), v = factor(rep(vars, length(ft$t)), vars),
    y = as.vector(M))
  ggplot2::ggplot(N, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_area(
    data = transform(N, y = pmax(N$y, 0)), fill = PAL[1], alpha = .8) +
    ggplot2::geom_area(data = transform(N, y = pmin(N$y, 0)), fill = PAL[8], alpha = .8) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .3) + ggplot2::facet_wrap(~v,
      ncol = if (k > 4) 3 else 2) + theme_cm() + axis_of(ft, if (k > 4) 4 else 5) + ggplot2::labs(
        y = "Net connectedness (above 0: transmitter)")
}
roles_text <- function(net, vars) {
  o <- order(-net)
  g <- function(z) if (length(z)) paste(z, collapse = ", ") else "none"
  paste0("Net transmitters of shocks: ", g(vars[o][net[o] > 0]), ". Net receivers: ",
    g(rev(vars[o][net[o] <= 0])), ".")
}
conn_setup <- function(x, vars, skip, max_lag, criterion, k1 = .99, k2 = .96, most = 12) {
  need_conn()
  if (length(vars) < 2) stop2("Choose at least two variables.")
  if (length(vars) > most) stop2("Please use at most ", most, " variables.")
  if (any(c(k1, k2) <= 0 | c(k1, k2) > 1)) stop2(
    "The forgetting factors must be above 0 and at most 1.")
  f <- ts_frame(x, vars, skip, 50)
  D <- as.matrix(f$d)
  list(f = f, D = D, k = length(vars), n = f$n,
    p = if (length(vars) > 20) 1L else pick_var_lag(D, max_lag, criterion))
}
STATN <- "Connectedness models need stationary data. Use returns or differences."
START <- "The first few TVP-VAR estimates depend on the starting values. Do not interpret them."
conn_name <- function(m, w) c(static = "static", rolling = paste0("rolling window of ", w),
  tvp = "TVP-VAR")[[m]]
EST <- c("TVP-VAR (no window needed)" = "tvp", "Rolling window" = "rolling", "Static" = "static")

#' Connectedness: Diebold-Yilmaz or extended joint, static, rolling or TVP-VAR
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Time-varying ("tvp"), rolling window or whole sample ("static").
#' @param measure "generalised" (Diebold and Yilmaz) or "joint" (extended joint connectedness).
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param horizon Number of periods ahead.
#' @param window Window length in periods.
#' @param kappa1 Forgetting factor for the coefficients, below 1.
#' @param kappa2 Forgetting factor for the variances, below 1.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' st <- cm_set_time(cm_example("stocks"), "Day")
#' if (requireNamespace("ConnectednessApproach", quietly = TRUE)) {
#'   cm_connectedness(st, c("DAX", "SMI", "CAC"), method = "static")
#' }
#' @export
cm_connectedness <- function(x, vars, method = c("tvp", "rolling", "static"),
  measure = c("generalised", "joint"), max_lag = 5, criterion = c("BIC", "AIC", "HQ"), horizon = 10,
  window = 200, kappa1 = .99, kappa2 = .96, skip_extrapolated = TRUE) {
  method <- match.arg(method)
  measure <- match.arg(measure)
  criterion <- match.arg(criterion)
  s <- conn_setup(x, vars, skip_extrapolated, max_lag, criterion, kappa1, kappa2)
  f <- s$f
  k <- s$k
  if (measure == "joint" && k < 3) stop2("Joint connectedness needs at least three variables.")
  m <- conn_paths(s$D, method, s$p, window, kappa1, kappa2)
  C <- conn_shares(m$fits, vars, horizon, measure == "joint")
  r <- conn_stats(C, vars)
  P <- list("Net pairwise network" = conn_net(r, vars))
  tc <- if (length(m$at)) r$path
  if (length(tc)) {
    ft <- at_axis(f, m$at)
    P <- c(list("Total connectedness over time" = tci_plot(ft, tc)), P,
      list("Net transmitters and receivers over time" = nets_plot(ft, r$nets, vars)))
  }
  new_result(
    paste0(if (measure == "joint") "Joint connectedness (" else "Connectedness (",
      conn_name(method, window), ")"),
    c(
      paste0("On average, ", num(r$tci, 1),
        "% of the forecast error variance in the system comes from spillovers between variables."),
      roles_text(r$net, vars),
      if (length(tc)) paste0("Total connectedness ranges from ", num(min(tc), 1), "% to ",
        num(max(tc), 1), "%, with its peak at ", f$lab[m$at][which.max(tc)], ".")),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN),
      if (method == "tvp") START),
    list("Average connectedness table (%)" = tbl(conn_table(r, vars),
      paste0("Rows receive, columns transmit. Lags = ", s$p, " (", criterion, "), horizon = ",
        horizon, ", ", if (measure == "joint") "extended joint" else "generalised",
        " variance decomposition",
        if (method == "tvp") paste0(", forgetting factors ", kappa1, " and ", kappa2),
        ". TCI is the average of FROM others."))),
    P, stats = c(Observations = f$n, TCI = r$tci), sample = f$sample,
    raw = list(table = r$A, tci = tc, net = r$net, C = C))
}

#' Quantile connectedness (QVAR), static and rolling, at low, middle and high quantiles
#'
#' The usual formula uses quantile residuals as they are. Away from the median
#' their mean is not zero, and this alone creates connectedness, even between
#' unrelated series. Every result therefore comes with a benchmark from shuffled
#' (unrelated) series and with a version based on centred residuals.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param taus Quantiles, usually low, middle and high.
#' @param method Method to use. The first choice is the default.
#' @param residuals "standard" (as in published papers) or "centred".
#' @param curve Also calculate a curve over many quantiles?
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param horizon Number of periods ahead.
#' @param window Window length in periods.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_connect_quantile <- function(x, vars, taus = c(.05, .5, .95), method = c("rolling", "static"),
  residuals = c("standard", "centred"), curve = TRUE, max_lag = 2,
  criterion = c("BIC", "AIC", "HQ"), horizon = 10, window = 200, skip_extrapolated = TRUE,
  seed = 123) {
  use_seed(seed)
  method <- match.arg(method)
  criterion <- match.arg(criterion)
  residuals <- match.arg(residuals)
  taus <- sort(unique(taus))
  if (!length(taus) || length(taus) > 5 || anyNA(taus) || any(taus <= 0 | taus >= 1)) stop2(
    "Give one to five quantiles between 0 and 1, for example 0.05, 0.5, 0.95.")
  s <- conn_setup(x, vars, skip_extrapolated, max_lag, criterion)
  f <- s$f
  k <- s$k
  p <- s$p
  N <- if (method == "rolling") window else f$n
  cen <- residuals == "centred"
  if (method == "rolling") conn_check_window(window, f$n, k, p)
  one <- function(D, q, ce) conn_shares(list(qvar_fit(D, p, q)), vars, horizon,
    w = if (ce) "Sc" else "S")
  at <- window:f$n
  # benchmark: each series shuffled on its own, so any link between them is destroyed
  fixed_seed()
  bench <- function(q, R = 10) mean(replicate(R, {
    i <- vapply(1:k, function(j) sample.int(f$n, N), integer(N))
    conn_stats(
      one(matrix(s$D[cbind(as.vector(i), rep(1:k, each = N))], N, dimnames = list(NULL, vars)), q,
        cen),
      vars)$tci
  }))
  ql <- paste0("Q", 100 * taus)
  fits <- lapply(taus,
    function(q) if (method == "rolling") lapply(at,
      function(e) qvar_fit(s$D[(e - window + 1):e, , drop = FALSE], p, q)) else list(
        qvar_fit(s$D, p, q)))
  path <- function(FF, w) conn_stats(conn_shares(FF, vars, horizon, w = w), vars)
  R <- lapply(fits, path, if (cen) "Sc" else "S")
  A <- lapply(fits, path, if (cen) "S" else "Sc")
  names(R) <- names(A) <- ql
  g <- function(L) vapply(L, `[[`, 1, "tci")
  tci <- g(R)
  alt <- g(A)
  std <- if (cen) alt else tci
  cnt <- if (cen) tci else alt
  be <- vapply(taus, bench, 1)
  TT <- list("Total connectedness by quantile" = tbl(
    data.frame(Quantile = ql, `Standard method` = num(std, 2), `Centred residuals` = num(cnt, 2),
      `Unrelated series (benchmark)` = num(be, 2), check.names = FALSE),
    paste0("Total connectedness index in %",
      if (method == "rolling") ", average over rolling windows", ". The benchmark applies the ",
      if (cen) "centred" else "standard",
      " method to the same series after shuffling each one separately, which destroys any real link.")))
  for (q in ql) TT[[paste0("Connectedness table at ", q, " (%)")]] <- tbl(conn_table(R[[q]], vars),
    paste0("Rows receive, columns transmit. Quantile VAR with ", p, " lag(s), horizon ", horizon,
      ", ", residuals, " residuals",
      if (method == "rolling") paste0(", average over rolling windows of ", window), "."))
  P <- list()
  if (method == "rolling") {
    ft <- at_axis(f, at)
    P[["Total connectedness over time by quantile"]] <- line_plot(
      data.frame(t = rep(ft$t, length(ql)), y = unlist(lapply(R, `[[`, "path")),
        s = factor(rep(ql, each = length(ft$t)), ql)),
      "Total connectedness index (%)") + axis_of(ft)
    if (length(ql) > 1) P[["Relative tail dependence"]] <- line_plot(
      data.frame(t = ft$t, y = R[[length(R)]]$path - R[[1]]$path, s = "RTD"),
      paste0("TCI at ", ql[length(ql)], " minus TCI at ", ql[1]), zero = TRUE) + axis_of(ft)
  }
  if (curve) {
    gq <- c(.05, seq(.1, .9, .1), .95)
    Z <- lapply(gq, function(q) {
      z <- qvar_fit(s$D, p, q)
      list(S = conn_stats(conn_shares(list(z), vars, horizon), vars),
        Sc = conn_stats(conn_shares(list(z), vars, horizon, w = "Sc"), vars))
    })
    y1 <- vapply(Z, function(z) z$S$tci, 1)
    y2 <- vapply(Z, function(z) z$Sc$tci, 1)
    cs0 <- cen
    cen <- FALSE
    y3 <- vapply(gq, bench, 1, R = 4)
    cen <- cs0
    nm <- c("Standard method", "Centred residuals", "Unrelated series, standard method")
    P[["Total connectedness across quantiles"]] <- line_plot(
      data.frame(t = rep(gq, 3), y = c(y1, y2, y3), s = factor(rep(nm, each = length(gq)), nm)),
      "Total connectedness index (%)") + ggplot2::geom_point(size = 1.8) + ggplot2::labs(
        x = "Quantile")
    H <- data.frame(q = rep(gq, each = k), v = factor(rep(vars, length(gq)), rev(vars)),
      y = unlist(lapply(Z, function(z) z[[if (cen) "Sc" else "S"]]$net)))
    P[["Net connectedness across quantiles"]] <- ggplot2::ggplot(H,
      ggplot2::aes(factor(.data$q), .data$v, fill = .data$y)) + ggplot2::geom_tile(
        colour = "white", linewidth = .6) + div_scale(max(abs(H$y)), "NET") + theme_cm() +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "right",
        legend.title = ggplot2::element_text()) + ggplot2::labs(x = "Quantile", y = NULL)
  }
  for (q in ql) P[[paste("Net pairwise network at", q)]] <- conn_net(R[[q]], vars)
  md <- which.min(abs(taus - .5))
  hi <- length(taus)
  tails <- hi > 1 && taus[1] < .3 && taus[hi] > .7 && abs(taus[md] - .5) < .2
  new_result(
    paste0("Quantile connectedness (",
      if (method == "rolling") paste0("rolling window of ", window) else "static", ")"),
    c(
      paste0("With the standard method, total connectedness is ",
        paste0(num(std, 1), "% at ", ql, collapse = ", "), ". With centred residuals it is ",
        paste0(num(cnt, 1), "% at ", ql, collapse = ", "), "."),
      if (tails) {
        up <- cnt[c(1, hi)] - cnt[md]
        if (all(up > 2)) "Connectedness is higher in both tails than at the middle, and this holds with centred residuals too." else
          if (all(up < -2)) "With centred residuals, connectedness is lower in both tails than at the middle. The rise in the tails under the standard method is therefore not evidence of stronger spillovers." else
          if (all(abs(up) <= 2)) "With centred residuals, the tails do not differ from the middle. The rise in the tails under the standard method is therefore not evidence of stronger spillovers." else
          paste0("With centred residuals, connectedness is ",
            if (up[1] > up[2]) "higher in the lower tail than in the upper tail." else
              "higher in the upper tail than in the lower tail.")
      },
      vapply(ql, function(q) paste0("At ", q, ": ", roles_text(R[[q]]$net, vars)), "")),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN),
      if (!cen && any(be > 10)) paste0("The standard method finds connectedness of ",
        paste0(num(be[be > 10], 1), "% at ", ql[be > 10], collapse = " and "),
        " even between unrelated series, because quantile residuals do not average zero away from the median. Do not read the higher values in the tails as contagion without the centred version."),
      if (N * min(taus, 1 - taus) < 3 * (k * p + 1)) paste0(
        "The most extreme quantile is estimated from about ", round(N * min(taus, 1 - taus)),
        " observations beyond it, for ", k * p + 1,
        " coefficients per equation. Use a longer window or less extreme quantiles.")),
    TT, P, stats = c(Observations = f$n), sample = f$sample,
    raw = list(tci = tci, standard = std, centred = cnt, bench = be, roll = R, p = p))
}

#' Frequency connectedness (Barunik and Krehlik), static, rolling or TVP-VAR
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param bands Cycle lengths, in periods, that separate the bands, for example c(5, 20).
#' @param method Method to use. The first choice is the default.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param horizon Number of periods ahead.
#' @param window Window length in periods.
#' @param kappa1 Forgetting factor for the coefficients, below 1.
#' @param kappa2 Forgetting factor for the variances, below 1.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_connect_frequency <- function(x, vars, bands = c(5, 20), method = c("tvp", "rolling", "static"),
  max_lag = 5, criterion = c("BIC", "AIC", "HQ"), horizon = 100, window = 200, kappa1 = .99,
  kappa2 = .96, skip_extrapolated = TRUE) {
  method <- match.arg(method)
  criterion <- match.arg(criterion)
  bands <- sort(unique(bands))
  if (!length(bands) || length(bands) > 4 || anyNA(bands) || any(bands <= 2)) stop2(
    "Give one to four cycle lengths above 2, for example 5, 20.")
  if (horizon < 2 * max(bands)) stop2(
    "The horizon must be at least twice the longest cycle length (", 2 * max(bands), ").")
  s <- conn_setup(x, vars, skip_extrapolated, max_lag, criterion, kappa1, kappa2)
  f <- s$f
  k <- s$k
  nb <- length(bands) + 1
  m <- conn_paths(s$D, method, s$p, window, kappa1, kappa2)
  Q <- conn_bands(m$fits, vars, horizon, bands)
  bn <- c(paste0("Up to ", bands[1], " periods"),
    if (nb > 2) paste0(bands[-length(bands)], " to ", bands[-1], " periods"),
    paste0("Over ", bands[length(bands)], " periods"))
  R <- lapply(1:nb, function(b) conn_stats(array(Q[, , b,], c(k, k, dim(Q)[4])), vars))
  names(R) <- bn
  tci <- vapply(R, `[[`, 1, "tci")
  TT <- list("Total connectedness by cycle length" = tbl(
    data.frame(Band = c(bn, "Total"), TCI = num(c(tci, sum(tci)), 2),
      Share = paste0(num(100 * c(tci, sum(tci)) / sum(tci), 1), "%"), check.names = FALSE),
    "Bands add up to the total. As in the original package, the lengths count half cycles: 5 periods is half of a full cycle of 10."))
  for (b in bn) TT[[paste0("Connectedness, ", tolower(substr(b, 1, 1)), substring(b, 2), " (%)")]] <-
    tbl(conn_table(R[[b]], vars),
      paste0("Rows receive, columns transmit. Lags = ", s$p, ", horizon = ", horizon, "."))
  P <- list()
  if (length(m$at)) {
    ft <- at_axis(f, m$at)
    d <- data.frame(t = rep(ft$t, nb), y = unlist(lapply(R, `[[`, "path")),
      s = factor(rep(bn, each = length(ft$t)), bn))
    P[["Total connectedness by cycle length over time"]] <- ggplot2::ggplot(d,
      ggplot2::aes(.data$t, .data$y, fill = .data$s)) + ggplot2::geom_area(colour = "white",
        linewidth = .2) + ggplot2::scale_fill_manual(values = PAL) + theme_cm() + axis_of(ft) +
      ggplot2::labs(y = "Connectedness index (%)")
  }
  for (b in bn) P[[paste0("Net pairwise network: ", b)]] <- conn_net(R[[b]], vars)
  top <- which.max(tci)
  new_result(paste0("Frequency connectedness (", conn_name(method, window), ")"),
    c(
      paste0("Total connectedness is ", num(sum(tci), 1), "%. Most of it (",
        round(100 * tci[top] / sum(tci)), "%) comes from cycles of ",
        tolower(substr(bn[top], 1, 1)), substring(bn[top], 2),
        if (top == 1) ", so shocks are transmitted and absorbed quickly." else if (top == nb) ", so shocks have lasting effects." else
          "."),
      vapply(bn, function(b) paste0(b, ": ", roles_text(R[[b]]$net, vars)), "")),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN),
      if (method == "tvp") START),
    TT, P, stats = c(Observations = f$n, TCI = sum(tci)), sample = f$sample,
    raw = list(bands = R, C = Q))
}

#' Asymmetric connectedness: spillovers of good and bad news
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Method to use. The first choice is the default.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param horizon Number of periods ahead.
#' @param window Window length in periods.
#' @param kappa1 Forgetting factor for the coefficients, below 1.
#' @param kappa2 Forgetting factor for the variances, below 1.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_connect_asymmetric <- function(x, vars, method = c("tvp", "rolling", "static"), max_lag = 5,
  criterion = c("BIC", "AIC", "HQ"), horizon = 10, window = 200, kappa1 = .99, kappa2 = .96,
  skip_extrapolated = TRUE) {
  method <- match.arg(method)
  criterion <- match.arg(criterion)
  s <- conn_setup(x, vars, skip_extrapolated, max_lag, criterion, kappa1, kappa2)
  f <- s$f
  k <- s$k
  if (any(colMeans(s$D > 0) < .1 | colMeans(s$D < 0) < .1)) stop2(
    "Each variable needs both positive and negative values. Use returns or changes.")
  L <- list("Good news (positive changes)" = pmax(s$D, 0),
    "Bad news (negative changes)" = pmin(s$D, 0))
  R <- lapply(L, function(d) {
    m <- conn_paths(d, method, s$p, window, kappa1, kappa2)
    c(conn_stats(conn_shares(m$fits, vars, horizon), vars), list(at = m$at))
  })
  tci <- vapply(R, `[[`, 1, "tci")
  d <- tci[1] - tci[2]
  TT <- list("Total connectedness" = tbl(
    data.frame(Part = c(names(L), "Difference"), TCI = num(c(tci, d), 2))))
  for (n in names(L)) TT[[paste0(n, ": connectedness table (%)")]] <- tbl(conn_table(R[[n]], vars),
    paste0("Rows receive, columns transmit. Lags = ", s$p, ", horizon = ", horizon, "."))
  P <- list()
  if (length(R[[1]]$at)) {
    ft <- at_axis(f, R[[1]]$at)
    P[["Good and bad connectedness over time"]] <- line_plot(
      data.frame(t = rep(ft$t, 2), y = c(R[[1]]$path, R[[2]]$path),
        s = factor(rep(names(L), each = length(ft$t)), names(L))),
      "Total connectedness index (%)") + axis_of(ft)
    P[["Asymmetry over time"]] <- line_plot(
      data.frame(t = ft$t, y = R[[1]]$path - R[[2]]$path, s = "d"),
      "Good minus bad (percentage points)", zero = TRUE) + axis_of(ft)
  }
  for (n in names(L)) P[[paste0("Net pairwise network: ", n)]] <- conn_net(R[[n]], vars)
  new_result(paste0("Asymmetric connectedness (", conn_name(method, window), ")"),
    c(
      paste0("Total connectedness is ", num(tci[1], 1), "% for good news and ", num(tci[2], 1),
        "% for bad news. ",
        if (abs(d) < 1) "The two are similar." else if (d < 0) "Bad news spreads more strongly." else
          "Good news spreads more strongly."),
      if (length(R[[1]]$at)) paste0("Bad news dominates in ",
        round(100 * mean(R[[2]]$path > R[[1]]$path)), "% of the periods.")),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN),
      if (method == "tvp") START,
      "The difference between good and bad connectedness is descriptive. No significance test is applied."),
    TT, P, stats = c(Observations = f$n), sample = f$sample, raw = list(parts = R))
}

#' R-squared connectedness: contemporaneous and lagged spillovers
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param method Method to use. The first choice is the default.
#' @param lags 1 to include lagged spillovers, 0 for the same period only.
#' @param window Window length in periods.
#' @param correlation Type of correlation.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_connect_r2 <- function(x, vars, method = c("rolling", "static"), lags = 1, window = 200,
  correlation = c("pearson", "spearman"), skip_extrapolated = TRUE) {
  method <- match.arg(method)
  correlation <- match.arg(correlation)
  lags <- as.integer(lags)
  if (is.na(lags) || lags < 0 || lags > 5) stop2("Use 0 to 5 lags.")
  s <- conn_setup(x, vars, skip_extrapolated, 1, "BIC")
  f <- s$f
  k <- s$k
  Z <- stats::embed(s$D, lags + 1)
  n <- nrow(Z)
  w <- if (method == "static") n else window - lags
  if (w > n || w < 3 * ncol(Z)) stop2("The window must be shorter than the sample and at least ",
    3 * ncol(Z) + lags, " periods here.")
  st <- seq_len(n - w + 1)
  g <- hush(ConnectednessApproach::R2Connectedness(as_zoo(s$D),
    window.size = if (method == "static") NULL else window, nlag = lags, method = correlation))$CT
  g <- unname(g)
  A <- function(i) array(g[, , , i], c(k, k, length(st)))
  lagged <- if (lags) A(2) else 0
  R <- list(Overall = conn_stats(A(1) + lagged, vars), Contemporaneous = conn_stats(A(1), vars),
    Lagged = if (lags) conn_stats(A(2), vars))
  if (!lags) R <- R[1]
  tci <- vapply(R, `[[`, 1, "tci")
  TT <- list("Total connectedness" = tbl(data.frame(Part = names(R), TCI = num(tci, 2)),
    "Average share of each variable's variation (R-squared, %) explained by the other variables."))
  for (r in names(R)) TT[[paste0(r, " connectedness table (%)")]] <- tbl(conn_table(R[[r]], vars),
    "Rows receive, columns transmit. The diagonal holds the variable's own lags.")
  P <- list()
  if (method == "rolling") {
    ft <- at_axis(f, (window):f$n)
    P[["R-squared connectedness over time"]] <- line_plot(
      data.frame(t = rep(ft$t, length(R)), y = unlist(lapply(R, `[[`, "path")),
        s = factor(rep(names(R), each = length(ft$t)), names(R))),
      "Total connectedness index (%)") + axis_of(ft)
    P[["Net transmitters and receivers over time"]] <- nets_plot(ft, R[[1]]$nets, vars)
  }
  P[["Net pairwise network"]] <- conn_net(R[[1]], vars)
  new_result(
    paste0("R-squared connectedness (",
      if (method == "static") "static" else paste0("rolling window of ", window), ")"),
    c(
      paste0("On average, the other variables explain ", num(tci[1], 1),
        "% of each variable's variation",
        if (lags) paste0(": ", num(tci[2], 1), "% in the same period and ", num(tci[3], 1),
          "% with a lag"),
        "."),
      roles_text(R[[1]]$net, vars)),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN)), TT, P,
    stats = c(Observations = f$n, TCI = tci[[1]]), sample = f$sample, raw = list(parts = R))
}

# ---- time-varying Granger causality (Shi, Phillips and Hurn, 2018, 2020) ----
# Wald statistics for many windows at once. S holds running sums of cross-products,
# and a Cholesky factorisation is done for all windows in parallel.
wald_windows <- function(S, q, r, a, b) {
  m <- q + 1
  id <- matrix(0L, m, m)
  id[upper.tri(id, TRUE)] <- seq_len(m * (m + 1) / 2)
  A <- S[b + 1, , drop = FALSE] - S[a, , drop = FALSE]
  L <- vector("list", ncol(A))
  for (j in 1:m) for (i in 1:j) {
    v <- A[, id[i, j]]
    if (i > 1) for (h in 1:(i - 1)) v <- v - L[[id[h, i]]] * L[[id[h, j]]]
    L[[id[i, j]]] <- if (i == j) sqrt(pmax(v, 1e-14)) else v / L[[id[i, i]]]
  }
  e <- 0
  for (i in (q - r + 1):q) e <- e + L[[id[i, m]]]^2
  e * (b - a + 1 - q) / L[[id[m, m]]]^2
}
run_sums <- function(X, y) {
  M <- cbind(X, y)
  m <- ncol(M)
  ij <- which(upper.tri(diag(m), TRUE), arr.ind = TRUE)
  rbind(0, apply(M[, ij[, 1], drop = FALSE] * M[, ij[, 2], drop = FALSE], 2, cumsum))
}
tv_stats <- function(D, eff, cau, p, d, w, trend) {
  D <- scale(D)
  D[is.na(D)] <- 0
  P <- p + d
  Z <- lag_mat(D, P)
  n <- nrow(Z)
  nm <- as.vector(outer(colnames(D), 1:P, paste, sep = ".l"))
  ts <- paste0(cau, ".l", 1:p)
  X <- cbind(1, if (trend) seq_len(n) / n, Z[, setdiff(nm, ts), drop = FALSE],
    Z[, ts, drop = FALSE])
  q <- ncol(X)
  S <- run_sums(X, D[-seq_len(P), eff])
  e <- w:n
  fe <- wald_windows(S, q, p, rep(1, length(e)), e)
  ro <- wald_windows(S, q, p, e - w + 1, e)
  re <- if (n < 260) {
    a <- unlist(lapply(e, function(t) 1:(t - w + 1)))
    b <- rep(e, e - w + 1)
    W <- wald_windows(S, q, p, a, b)
    as.numeric(tapply(W, b, max))
  } else vapply(e, function(t) max(wald_windows(S, q, p, 1:(t - w + 1), rep(t, t - w + 1))), 1)
  cbind(Forward = fe, Rolling = ro, Recursive = re)
}

#' Time-varying Granger causality with forward, rolling and recursive evolving windows
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param cause The two variables; both directions are tested.
#' @param effect The two variables; both directions are tested.
#' @param controls Names of the control variables.
#' @param max_lag Largest number of lags to try.
#' @param criterion Information criterion that chooses the lags: BIC, AIC or HQ.
#' @param d_max Highest order of integration, for the Toda-Yamamoto correction.
#' @param window Minimum window length, 0 for automatic.
#' @param control Number of periods over which the false-alarm rate is controlled.
#' @param trend Include a time trend?
#' @param bootstrap Type of bootstrap.
#' @param runs Number of bootstrap repetitions.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_tv_granger <- function(x, cause, effect, controls = character(), max_lag = 6,
  criterion = c("BIC", "AIC", "HQ"), d_max = 1, window = 0,
  control = c("1" = 5, "4" = 8, "12" = 12)[[as.character(x$freq)]], trend = FALSE,
  bootstrap = c("wild", "residual"), runs = 499, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  criterion <- match.arg(criterion)
  bootstrap <- match.arg(bootstrap)
  roles(cause, effect, controls)
  if (length(cause) != 1 || length(effect) != 1) stop2("Choose one cause and one effect.")
  v <- c(cause, effect, controls)
  f <- ts_frame(x, v, skip_extrapolated, 40)
  D <- as.matrix(f$d)
  p <- pick_var_lag(D, max_lag, criterion)
  d <- as.integer(d_max)
  P <- p + d
  n <- f$n - P
  q <- 1 + trend + length(v) * P
  w <- as.integer(window)
  auto <- is.na(w) || w <= 0
  if (auto) w <- max(floor(n * (.01 + 1.8 / sqrt(n))), q + 12L, 2L * q)
  if (w < q + 5) stop2("The window is too short for this model. Use at least ", q + 5,
    " periods, or fewer lags or controls.")
  if (w > .8 * n) stop2("The sample is too short: this model needs windows of ", w, " of the ", n,
    " usable periods. Use fewer lags or controls.")
  control <- max(1L, min(as.integer(control), n - w))
  runs <- max(99L, as.integer(runs))
  per <- f$lab[P + (w:n)]
  tt <- f$t[P + (w:n)]
  one <- function(ca, ef) {
    W <- tv_stats(D, ef, ca, p, d, w, trend)
    k <- length(v)
    Z <- cbind(1, if (trend) seq_len(f$n - p), lag_mat(D, p))
    Y <- D[-seq_len(p),]
    B <- matrix(0, ncol(Z), k)
    dimnames(B) <- list(colnames(Z), v)
    keep <- !colnames(Z) %in% paste0(ca, ".l", 1:p)
    for (j in v) if (j == ef) B[keep, j] <- lm.fit(Z[, keep], Y[, j])$coefficients else B[, j] <-
      lm.fit(Z, Y[, j])$coefficients
    E <- Y - Z %*% B
    E <- scale(E, TRUE, FALSE)
    m <- w + control - 1 + P
    fixed_seed()
    M <- vapply(seq_len(runs),
      function(i) {
        e <- if (bootstrap == "wild") {
          b0 <- sample.int(max(1, nrow(E) - m + 1), 1)
          id <- (b0 - 1 + seq_len(m) - 1) %% nrow(E) + 1
          E[id, , drop = FALSE] * sample(c(-1, 1), m, TRUE)
        } else E[sample.int(nrow(E), m, TRUE), , drop = FALSE]
        G <- matrix(0, m + p, k, dimnames = list(NULL, v))
        G[1:p,] <- D[1:p,]
        for (t in (p + 1):(m + p)) G[t,] <- c(1, if (trend) t - p,
          as.vector(t(G[t - 1:p, , drop = FALSE]))) %*% B + e[t - p,]
        s <- tv_stats(G[-(1:p), , drop = FALSE], ef, ca, p, d, w, trend)
        apply(s, 2, max)
      },
      numeric(3))
    cv <- apply(M, 1, quantile, c(.9, .95, .99), names = FALSE)
    mx <- apply(W, 2, max)
    full <- {
      D0 <- scale(D)
      Zl <- lag_mat(D0, P)
      nm <- colnames(Zl)
      tsn <- paste0(ca, ".l", 1:p)
      X <- cbind(1, if (trend) seq_len(n) / n, Zl[, setdiff(nm, tsn), drop = FALSE],
        Zl[, tsn, drop = FALSE])
      wald_windows(run_sums(X, D0[-seq_len(P), ef]), q, p, 1, n)
    }
    ep <- lapply(1:3, function(j) {
      r <- rle(W[, j] > cv[2, j])
      e <- cumsum(r$lengths)
      s <- e - r$lengths + 1
      data.frame(s = s[r$values], e = e[r$values])
    })
    list(W = W, cv = cv, max = mx, full = full, ep = ep)
  }
  R <- list(one(cause, effect), one(effect, cause))
  nm <- c(paste(cause, "to", effect), paste(effect, "to", cause))
  names(R) <- nm
  wn <- c("Forward expanding", "Rolling", "Recursive evolving")
  T1 <- do.call(rbind,
    lapply(nm,
      function(i) data.frame(Direction = c(i, "", ""), Window = wn,
        `Largest Wald` = paste0(num(R[[i]]$max),
          ifelse(R[[i]]$max > R[[i]]$cv[3,], "***",
            ifelse(R[[i]]$max > R[[i]]$cv[2,], "**", ifelse(R[[i]]$max > R[[i]]$cv[1,], "*", "")))),
        `10%` = num(R[[i]]$cv[1,]), `5%` = num(R[[i]]$cv[2,]), `1%` = num(R[[i]]$cv[3,]),
        `Share of periods with causality` = paste0(
          round(100 * colMeans(sweep(R[[i]]$W, 2, R[[i]]$cv[2,], ">"))), "%"),
        check.names = FALSE)))
  E <- do.call(rbind,
    lapply(nm,
      function(i) do.call(rbind,
        lapply(3:2, function(j) {
          e <- R[[i]]$ep[[j]]
          if (!nrow(e)) return(
            data.frame(Direction = i, Window = wn[j], From = "None", To = "", Periods = ""))
          if (nrow(e) > 10) e <- e[sort(order(-(e$e - e$s))[1:10]),]
          data.frame(Direction = c(i, rep("", nrow(e) - 1)),
            Window = c(wn[j], rep("", nrow(e) - 1)), From = per[e$s], To = per[e$e],
            Periods = as.character(e$e - e$s + 1))
        }))))
  ft <- list(t = tt, lab = per, dated = f$dated)
  P1 <- lapply(nm, function(i) {
    z <- R[[i]]
    G <- data.frame(t = rep(tt, 3), y = as.vector(z$W), s = factor(rep(wn, each = length(tt)), wn),
      cv = rep(z$cv[2,], each = length(tt)), c9 = rep(z$cv[1,], each = length(tt)))
    st <- if (length(tt) > 1) min(diff(tt)) / 2 else .5
    B <- do.call(rbind,
      lapply(1:3, function(j) {
        e <- z$ep[[j]]
        if (nrow(e)) data.frame(s = factor(wn[j], wn), a = tt[e$s] - st, b = tt[e$e] + st)
      }))
    g <- ggplot2::ggplot(G, ggplot2::aes(.data$t, .data$y))
    if (!is.null(B)) g <- g + ggplot2::geom_rect(data = B,
      ggplot2::aes(xmin = .data$a, xmax = .data$b, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
      fill = "#cfe2fa", alpha = .8)
    g + ggplot2::geom_line(colour = PAL[1], linewidth = .7) + ggplot2::geom_line(
      ggplot2::aes(y = .data$cv), colour = PAL[8], linetype = 2, linewidth = .6) +
      ggplot2::geom_line(ggplot2::aes(y = .data$c9), colour = "grey55", linetype = 3,
        linewidth = .6) + ggplot2::facet_wrap(~s, ncol = 1, scales = "free_y") + theme_cm() +
      axis_of(ft) + ggplot2::labs(y = "Wald statistic",
        caption = "Dashed: 5% critical value. Dotted: 10%. Shaded: causality at 5%.")
  })
  names(P1) <- paste("Time-varying causality:", nm)
  say <- function(i) {
    z <- R[[i]]
    e <- z$ep[[3]]
    if (!nrow(e)) return(paste0("No evidence that ", sub(" to ", " helps predict ", i),
      " at any time (recursive evolving window, 5% level)."))
    l <- which.max(e$e - e$s)
    paste0(sub(" to ", " helps predict ", i), " in ", round(100 * mean(z$W[, 3] > z$cv[2, 3])),
      "% of the periods tested (recursive evolving window, 5% level). The longest episode runs from ",
      per[e$s[l]], " to ", per[e$e[l]], ".")
  }
  new_result(paste0("Time-varying Granger causality: ", cause, " and ", effect),
    c(say(nm[1]), say(nm[2]),
      "Each date marks the end of a window, so causality shown at a date reflects the data up to then."),
    c(f$warn,
      if (d == 0) order_warning(x, v, c("I(1)", "I(2) or higher"),
        "Set the highest order of integration to 1 or 2."),
      if (n < 80) "The sample is short for this method, so it may miss changes in causality.",
      if (w > n / 2) "The window covers more than half of the sample, so little variation over time can be seen.",
      if (runs < 499) "Use at least 499 bootstrap runs for the final version of a paper.",
      "The recursive evolving window is best at finding when causality begins, but it can stay significant after causality has ended, because earlier data remain in its windows. Use the rolling window to judge the end.",
      paste0("False alarms are controlled over ", control,
        " periods, not over the whole sample. Do not rely on isolated or very short episodes.")),
    list(
      "Tests over the whole period" = tbl(T1,
        paste0("LA-VAR with ", p, " lag(s) (", criterion, ") plus ", d,
          " untested lag(s); minimum window ", w, if (auto) " (automatic)", "; ",
          if (bootstrap == "wild") "wild" else "residual", " bootstrap critical values, ", runs,
          " runs, controlling false alarms over ", control, " periods. ", STAR_NOTE)),
      "When causality is present (5% level)" = tbl(E,
        "At most the 10 longest episodes per window type are listed.")),
    P1, stats = c(Observations = f$n), sample = f$sample,
    raw = list(res = R, p = p, w = w, periods = per))
}

# ---- GARCH ------------------------------------------------------------------
num_grad <- function(f, x, h) vapply(seq_along(x),
  function(i) {
    a <- b <- x
    a[i] <- a[i] + h[i]
    b[i] <- b[i] - h[i]
    (f(a) - f(b)) / (2 * h[i])
  },
  f(x))

# specification shared by the GARCH and DCC methods
garch_spec <- function(model, dist, ar) rugarch::ugarchspec(
  variance.model = list(model = c(garch = "sGARCH", gjr = "gjrGARCH", egarch = "eGARCH")[[model]],
    garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(ar, 0), include.mean = TRUE),
  distribution.model = if (dist == "t") "std" else "norm")

#' Volatility models: GARCH, GJR-GARCH and EGARCH
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param model Model to estimate. The first choice is the default.
#' @param dist Distribution of the errors.
#' @param ar Number of autoregressive terms in the mean.
#' @param horizon Number of periods ahead.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' st <- cm_set_time(cm_example("stocks"), "Day")
#' if (requireNamespace("rugarch", quietly = TRUE)) {
#'   cm_garch(st, "DAX")
#' }
#' @export
cm_garch <- function(x, y, model = c("garch", "gjr", "egarch"), dist = c("t", "normal"), ar = 0,
  horizon = 10, skip_extrapolated = TRUE) {
  model <- match.arg(model)
  dist <- match.arg(dist)
  need_pkg(OPTIONAL$`GARCH models`, "GARCH models")
  f <- ts_frame(x, y, skip_extrapolated, 200)
  z <- f$d[[y]]
  ar <- as.integer(ar)
  if (ar < 0 || ar > 10) stop2("The number of AR terms must be between 0 and 10.")
  as3 <- model != "garch"
  sp <- garch_spec(model, dist, ar)
  u <- tryCatch(hush(rugarch::ugarchfit(sp, z, solver = "hybrid")), error = function(e) NULL)
  if (is.null(u) || u@fit$convergence != 0) stop2(
    "The model could not be estimated for this series. Try another model or normal errors.")
  # rugarch calls the size effect gamma and the sign effect alpha in the EGARCH model
  o <- c("mu", if (ar) paste0("ar", seq_len(ar)), "omega",
    if (model == "egarch") c("gamma1", "beta1", "alpha1") else c("alpha1", "beta1",
      if (as3) "gamma1"),
    if (dist == "t") "shape")
  b <- u@fit$coef
  at <- match(o, names(b))
  pw <- unname(b[at])
  V <- u@fit$robust.cvar
  V <- if (is.matrix(V)) V[at, at] else matrix(NA_real_, length(o), length(o))
  diag(V)[!is.finite(diag(V)) | diag(V) < 0] <- NA
  tm <- c("Mean constant", if (ar) paste0("AR(", 1:ar, ")"), "Omega", "Alpha (news)",
    "Beta (persistence)", if (as3) "Gamma (asymmetry)", if (dist == "t") "Degrees of freedom")
  cf <- coef_df(pw, V, Inf, tm)
  e <- as.numeric(rugarch::residuals(u))
  h <- as.numeric(rugarch::sigma(u))^2
  s <- e / sqrt(h)
  pers <- as.numeric(rugarch::persistence(u))
  if (model == "gjr") pers <- pw[ar + 3] + pw[ar + 4] + pw[ar + 5] / 2
  ll <- as.numeric(rugarch::likelihood(u))
  sc <- 1
  FF <- as.numeric(rugarch::sigma(rugarch::ugarchforecast(u, n.ahead = horizon)))^2
  lb <- stats::Box.test(s, 10, "Ljung")
  l2 <- stats::Box.test(s^2, 10, "Ljung")
  r2 <- stats::Box.test((z - mean(z))^2, 10, "Ljung")
  gm <- if (as3) cf[cf$Term == "Gamma (asymmetry)",]
  lev <- if (as3 && !is.na(gm$p_value)) if (gm$p_value >= .05) "no" else if (
    (model == "gjr") == (gm$Coefficient > 0)) "yes" else "reverse"
  k <- length(pw)
  N <- length(z)
  fr <- f
  fr$t <- utils::tail(f$t, N)
  fr$lab <- utils::tail(f$lab, N)
  nm <- c(garch = "GARCH(1,1)", gjr = "GJR-GARCH(1,1)", egarch = "EGARCH(1,1)")[[model]]
  new_result(paste(nm, "volatility model for", y),
    c(
      paste0("Volatility persistence is ", num(pers),
        if (pers < 1 && pers > 0) paste0(": a volatility shock loses half its effect in about ",
          round(log(.5) / log(pers)), " periods."),
        if (pers >= 1) "."),
      if (!is.null(lev)) c(
        yes = "Negative shocks raise volatility more than positive shocks of the same size (leverage effect).",
        no = "There is no significant difference between the volatility effects of good and bad news.",
        reverse = "Positive shocks raise volatility more than negative shocks.")[[lev]]),
    c(f$warn,
      order_warning(x, y, c("I(1)", "I(2) or higher"),
        "GARCH models need returns, not prices. Create log returns on tab 2 (Transform)."),
      if (r2$p.value > .05) "The series shows no significant volatility clustering, so a GARCH model may not be needed.",
      if (lb$p.value < .05) "Autocorrelation remains in the mean. Add AR terms.",
      if (l2$p.value < .05) "Volatility clustering remains in the residuals. Try another model.",
      if (pers > .99) "Persistence is very close to 1. A structural break in volatility can cause this.",
      if (anyNA(diag(V))) "Some standard errors could not be computed. Treat the results with care.",
      if (N < 500) "Fewer than 500 observations. GARCH estimates are often imprecise."),
    list(
      "Estimates" = coef_table(cf,
        paste0(STAR_NOTE, " Robust standard errors. ", if (dist == "t") "Student-t" else "Normal",
          " errors. Log-likelihood = ", num(ll), "; AIC = ", num(2 * k - 2 * ll), "; BIC = ",
          num(log(N) * k - 2 * ll), "; N = ", N, ".")),
      "Residual checks" = tbl(data.frame(
        Test = c("Ljung-Box, standardised residuals (10)",
          "Ljung-Box, squared standardised residuals (10)"),
        Statistic = num(c(lb$statistic, l2$statistic)), `p-value` = pnum(c(lb$p.value, l2$p.value)),
        Result = ifelse(c(lb$p.value, l2$p.value) > .05, "Pass", "Problem"), check.names = FALSE)),
      "Volatility forecast" = tbl(data.frame(`Periods ahead` = as.character(1:horizon),
        `Standard deviation` = num(sqrt(FF) * sc, 4), check.names = FALSE))),
    list("Conditional volatility" = ggplot2::ggplot(data.frame(t = fr$t, y = sqrt(h) * sc),
      ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_line(colour = PAL[1], linewidth = .5) +
        theme_cm() + axis_of(fr) + ggplot2::labs(y = "Conditional standard deviation")),
    cf, c(Observations = N, `Log-likelihood` = ll), y, f$sample,
    raw = list(par = pw, ll = ll, h = h, e = e))
}

#' Event study with a market model
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param returns Return series, one per firm.
#' @param market Name of the market return.
#' @param event The event period, as shown in the time column.
#' @param window First and last period of the event window relative to the event.
#' @param estimation Length of the estimation window.
#' @param gap Periods between the estimation and event windows.
#' @param model Model of normal returns.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_event_study <- function(x, returns, market = "", event, window = c(-5, 5), estimation = 120,
  gap = 10, model = c("market", "mean", "adjusted")) {
  model <- match.arg(model)
  need_series(x)
  if (!length(returns)) stop2("Choose at least one return series.")
  if (model != "mean" && !nzchar(market)) stop2(
    "Choose the market index, or use the mean-adjusted model.")
  if (model == "mean") market <- character()
  roles(returns, market)
  need_num(x, c(returns, market))
  l <- labels_of(x)
  e <- match(as.character(event), l)
  if (is.na(e)) stop2("The event period ", event,
    " is not in the data. For a weekend or holiday, use the next trading day.")
  window <- as.integer(window)
  estimation <- as.integer(estimation)
  gap <- as.integer(gap)
  if (length(window) != 2 || anyNA(window) || window[1] > window[2]) stop2(
    "The event window must run from a smaller to a larger number.")
  if (gap < 0 || estimation < 30) stop2(
    "Use an estimation window of at least 30 periods and a gap of 0 or more.")
  w <- (e + window[1]):(e + window[2])
  s <- (min(w, e) - gap - estimation):(min(w, e) - gap - 1)
  if (min(s) < 1 || max(w) > length(l)) stop2(
    "The windows run outside the data. The first period needed is ",
    estimation + gap - min(window[1], 0), " periods before the event.")
  L <- length(w)
  M <- if (length(market)) x$data[[market]]
  R <- lapply(returns, function(v) {
    r <- x$data[[v]]
    if (anyNA(r[c(s, w)]) || (!is.null(M) && anyNA(M[c(s, w)]))) stop2(v,
      " or the market has missing values in the windows. Fill them, or choose other windows.")
    if (model == "market") {
      Z <- cbind(1, M[s])
      f <- lm.fit(Z, r[s])
      S <- sum(f$residuals^2) / (length(s) - 2)
      W <- cbind(1, M[w])
      ar <- r[w] - drop(W %*% f$coefficients)
      C <- S * (diag(L) + W %*% solve(crossprod(Z)) %*% t(W))
      er <- f$residuals
    } else if (model == "mean") {
      S <- var(r[s])
      ar <- r[w] - mean(r[s])
      C <- S * (diag(L) + 1 / length(s))
      er <- r[s] - mean(r[s])
    } else {
      d <- r - M
      S <- sum(d[s]^2) / length(s)
      ar <- d[w]
      C <- S * diag(L)
      er <- d[s]
    }
    list(ar = ar, car = sum(ar), se = sqrt(sum(C)), C = C, er = er,
      df = length(s) - c(market = 2, mean = 1, adjusted = 0)[[model]])
  })
  N <- length(R)
  AR <- vapply(R, `[[`, numeric(L), "ar")
  AR <- matrix(AR, L)
  car <- vapply(R, `[[`, 1, "car")
  se <- vapply(R, `[[`, 1, "se")
  df <- R[[1]]$df
  ft <- data.frame(Term = returns, Coefficient = car, Std_error = se, t_value = car / se,
    p_value = 2 * pt(-abs(car / se), df))
  aar <- rowMeans(AR)
  ca <- cumsum(aar)
  # all firms share one event date, so the portfolio of residuals is used: it keeps the correlation between firms
  pr <- rowMeans(matrix(vapply(R, `[[`, numeric(length(s)), "er"), length(s)))
  sp <- sqrt(sum(pr^2) / df)
  h <- seq_len(L)
  sc <- if (model == "adjusted") sqrt(h) * sp else {
    K <- if (model == "market") {
      Z <- cbind(1, M[s])
      W <- cbind(1, M[w])
      diag(L) + W %*% solve(crossprod(Z)) %*% t(W)
    } else diag(L) + 1 / length(s)
    sp * sqrt(vapply(h, function(i) sum(K[1:i, 1:i]), 1))
  }
  ta <- ca[L] / sc[L]
  pa <- 2 * pt(-abs(ta), df)
  rel <- window[1]:window[2]
  tests <- data.frame(Test = "Portfolio t-test (allows firms to move together)",
    Statistic = num(ta), `p-value` = pnum(pa), check.names = FALSE)
  if (N > 2) {
    sr <- car / se
    bm <- sqrt(N) * mean(sr) / sd(sr)
    cs <- sqrt(N) * mean(car) / sd(car)
    ps <- sum(car > 0)
    tests <- rbind(tests,
      data.frame(
        Test = c("Cross-sectional t-test", "Boehmer-Musumeci-Poulsen (BMP)",
          paste0("Sign test (", ps, " of ", N, " positive)")),
        Statistic = c(num(cs), num(bm), ""),
        `p-value` = pnum(
          c(2 * pt(-abs(cs), N - 1), 2 * pt(-abs(bm), N - 1), stats::binom.test(ps, N)$p.value)),
        check.names = FALSE))
  }
  sdA <- sp * if (model == "adjusted") rep(1, L) else sqrt(diag(K))
  td <- aar / sdA
  pd <- 2 * pt(-abs(td), df)
  day <- data.frame(Period = l[w], Day = ifelse(rel > 0, paste0("+", rel), rel),
    AAR = paste0(num(aar, 4), stars(pd)), `t-statistic` = num(td), CAAR = num(ca, 4),
    check.names = FALSE)
  g <- data.frame(t = rel, y = ca, lo = ca - 1.96 * sc, hi = ca + 1.96 * sc)
  P <- list("Cumulative average abnormal return" = ggplot2::ggplot(g,
    ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_hline(yintercept = 0, colour = "grey60",
      linewidth = .4) + ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = .4) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = PAL[1],
        alpha = .15) + ggplot2::geom_line(colour = PAL[1], linewidth = .9) +
      ggplot2::geom_point(colour = PAL[1], size = 2) + theme_cm() +
      ggplot2::scale_x_continuous(breaks = function(z) unique(round(pretty(z)))) +
      ggplot2::labs(x = "Periods from the event", y = "CAAR with 95% band"))
  if (N > 1) P[["CAR by firm"]] <- coef_plot(ft) + ggplot2::labs(
    x = paste0("CAR [", window[1], ", ", window[2], "] with 95% interval"))
  new_result(paste0("Event study around ", event),
    c(
      paste0("The cumulative average abnormal return over [", window[1], ", ", window[2], "] is ",
        num(ca[L]), " (t = ", num(ta), ", p = ", pnum(pa), "), which is ",
        if (pa < .05) "" else "not ", "significant at 5%."),
      if (N > 1) paste0(sum(ft$p_value < .05), " of ", N,
        " series have a significant cumulative abnormal return.")),
    c(estimated_warning(x$flags[c(s, w), c(returns, market), drop = FALSE]),
      if (N > 2) "All series share the same event date. The cross-sectional, BMP and sign tests assume independent firms and can overstate significance. Rely on the portfolio test.",
      order_warning(x, returns, c("I(1)", "I(2) or higher"),
        "Event studies need returns, not prices.")),
    list("Tests of the cumulative average abnormal return" = tbl(tests),
      "CAR by series" = tbl({
          z <- coef_pretty(ft)
          names(z)[1:2] <- c("Series", "CAR")
          z
        },
        STAR_NOTE),
      "Average abnormal returns by day" = tbl(day,
        paste0(STAR_NOTE, " Expected returns from the ",
          c(market = "market model", mean = "mean-adjusted model",
            adjusted = "market-adjusted model")[[model]],
          ", estimated on ", l[s[1]], " to ", l[s[length(s)]], "."))),
    P, ft, c(Series = N, CAAR = ca[L]), sample = l[range(w)],
    raw = list(car = ft, caar = ca, t = ta))
}
