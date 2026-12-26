# Published versions of the connectedness approach. Models and measures come from the R package
# ConnectednessApproach (Gabauer). Rolling VARs use least squares and rolling quantile VARs use quantreg.
CONN_VERSIONS <- list(
  acg2020 = list(label = "TVP-VAR (Antonakakis, Chatziantoniou and Gabauer, 2020)", model = "TVP-VAR",
    conn = "time", short = "TVP-VAR connectedness",
    ref = "Antonakakis, N., Chatziantoniou, I. and Gabauer, D. (2020). Refined measures of dynamic connectedness based on time-varying parameter vector autoregressions. Journal of Risk and Financial Management, 13(4), 84."),
  bgu2021 = list(label = "TVP-VAR, extended joint (Balcilar, Gabauer and Umar, 2021)", model = "TVP-VAR",
    conn = "extended", short = "TVP-VAR extended joint connectedness",
    ref = "Balcilar, M., Gabauer, D. and Umar, Z. (2021). Crude oil futures contracts and commodity markets: New evidence from a TVP-VAR extended joint connectedness approach. Resources Policy, 73, 102219."),
  cgg2023 = list(label = "TVP-VAR, frequency (Chatziantoniou, Gabauer and Gupta, 2023)", model = "TVP-VAR",
    conn = "frequency", short = "TVP-VAR frequency connectedness",
    ref = "Chatziantoniou, I., Gabauer, D. and Gupta, R. (2023). Integration and risk transmission in the market for crude oil: New evidence from a time-varying parameter frequency connectedness approach. Resources Policy, 84, 103729."),
  dy2012 = list(label = "VAR, generalised (Diebold and Yilmaz, 2012)", model = "VAR", conn = "time",
    short = "Generalised VAR connectedness",
    ref = "Diebold, F. X. and Yilmaz, K. (2012). Better to give than to receive: Predictive directional measurement of volatility spillovers. International Journal of Forecasting, 28, 57-66."),
  dy2009 = list(label = "VAR, orthogonalised, order matters (Diebold and Yilmaz, 2009)", model = "VAR",
    conn = "orthogonal", short = "Orthogonalised VAR connectedness",
    ref = "Diebold, F. X. and Yilmaz, K. (2009). Measuring financial asset return and volatility spillovers, with application to global equity markets. The Economic Journal, 119(534), 158-171."),
  bk2018 = list(label = "VAR, frequency (Barunik and Krehlik, 2018)", model = "VAR", conn = "frequency",
    short = "VAR frequency connectedness",
    ref = "Barunik, J. and Krehlik, T. (2018). Measuring the frequency dynamics of financial connectedness and systemic risk. Journal of Financial Econometrics, 16(2), 271-296."),
  lw2021 = list(label = "VAR, joint (Lastrapes and Wiesen, 2021)", model = "VAR", conn = "joint",
    short = "Joint VAR connectedness",
    ref = "Lastrapes, W. D. and Wiesen, T. F. P. (2021). The joint spillover index. Economic Modelling, 94, 681-691."),
  cgs2021 = list(label = "Quantile VAR (Chatziantoniou, Gabauer and Stenfors, 2021)", model = "QVAR",
    conn = "time", short = "Quantile VAR connectedness",
    ref = "Chatziantoniou, I., Gabauer, D. and Stenfors, A. (2021). Interest rate swaps and the transmission mechanism of monetary policy: A quantile connectedness approach. Economics Letters, 204, 109891."),
  cagt2022 = list(label = "Quantile VAR, frequency (Chatziantoniou, Abakah, Gabauer and Tiwari, 2022)",
    model = "QVAR", conn = "frequency", short = "Quantile VAR frequency connectedness",
    ref = "Chatziantoniou, I., Abakah, E. J. A., Gabauer, D. and Tiwari, A. K. (2022). Quantile time-frequency price connectedness between green bond, green equity, sustainable investments and clean energy markets. Journal of Cleaner Production, 361, 132088."),
  cunado2023 = list(label = "Quantile VAR, extended joint (Cunado and others)", model = "QVAR",
    conn = "extended", short = "Quantile VAR extended joint connectedness",
    ref = "Cunado, J., Chatziantoniou, I., Gabauer, D., Perez de Gracia, F. and Marfatia, H. (2023). Dynamic spillovers across precious metals and oil realized volatilities: Evidence from quantile extended joint connectedness measures. Journal of Commodity Markets, 30, 100327."),
  g2020 = list(label = "DCC-GARCH, volatility (Gabauer, 2020)", model = "DCC-GARCH", conn = "time",
    short = "DCC-GARCH connectedness",
    ref = "Gabauer, D. (2020). Volatility impulse response analysis for DCC-GARCH models: The role of volatility transmission mechanisms. Journal of Forecasting, 39(5), 788-796."),
  lasso = list(label = "LASSO VAR, many variables (Gabauer and others)", model = "LASSO", conn = "time",
    short = "LASSO VAR connectedness"),
  ridge = list(label = "Ridge VAR, many variables (Gabauer and others)", model = "Ridge", conn = "time",
    short = "Ridge VAR connectedness"),
  elastic = list(label = "Elastic net VAR, many variables (Gabauer and others)", model = "Elastic",
    conn = "time", short = "Elastic net VAR connectedness"),
  lad = list(label = "LAD VAR, robust to outliers (ConnectednessApproach package)", model = "LAD",
    conn = "time", short = "LAD VAR connectedness",
    ref = "Gabauer, D. ConnectednessApproach: Connectedness Approach. R package. https://CRAN.R-project.org/package=ConnectednessApproach."))
for (i in c("lasso", "ridge", "elastic")) CONN_VERSIONS[[i]]$ref <- "Gabauer, D., Gupta, R., Marfatia, H. A. and Miller, S. M. (2024). Estimating US housing price network connectedness: Evidence from dynamic elastic net, lasso, and ridge vector autoregressive models. International Review of Economics and Finance, 89, 349-362."
rm(i)
conn_version_choices <- function() stats::setNames(names(CONN_VERSIONS),
  vapply(CONN_VERSIONS, `[[`, "", "label"))

# one model for one window, as a list with coefficients B and covariance S
conn_fit_one <- function(D, model, p, tau) {
  if (model == "VAR") return(var_fit(D, p))
  if (model == "QVAR") return(qvar_fit(D, p, tau))
  z <- as_zoo(D)
  m <- hush(if (model == "LAD") ConnectednessApproach::LADVAR(z, list(nlag = p)) else
    ConnectednessApproach::ElasticNetVAR(z, list(nlag = p, nfolds = 10, loss = "mae", n_alpha = 10,
      alpha = c(LASSO = 1, Ridge = 0, Elastic = NA)[[model]] |> (\(a) if (is.na(a)) NULL else a)())))
  k <- ncol(D)
  list(B = matrix(m$B, k), S = matrix(m$Q, k, k))
}
# measures for a set of dates; every band is one element of the list
conn_measures <- function(a, conn, H, bands, corrected, fevd = NULL) {
  r <- hush(switch(conn,
    time = if (is.null(fevd)) ConnectednessApproach::TimeConnectedness(a$Phi, a$Sigma, H,
      corrected = corrected) else ConnectednessApproach::TimeConnectedness(FEVD = fevd,
        corrected = corrected),
    orthogonal = ConnectednessApproach::TimeConnectedness(a$Phi, a$Sigma, H, generalized = FALSE,
      corrected = corrected),
    joint = ConnectednessApproach::JointConnectedness(a$Phi, a$Sigma, H),
    extended = ConnectednessApproach::ExtendedJointConnectedness(a$Phi, a$Sigma, H),
    frequency = short_horizon(ConnectednessApproach::FrequencyConnectedness(a$Phi, a$Sigma, H,
      partition = c(pi + 1e-5, pi / bands, 0), corrected = corrected))))
  if (conn != "frequency") return(list(raw = r, sets = list(Total = list(tci = r$TCI[, 1], to = r$TO,
    from = r$FROM, net = r$NET, npt = r$NPT, ct = r$CT, pci = r$PCI, inf = r$INFLUENCE,
    table = r$TABLE))))
  b <- c("Total", paste0("Up to ", bands[1], " periods"),
    if (length(bands) > 1) paste0(bands[-length(bands)], " to ", bands[-1], " periods"),
    paste0("Over ", bands[length(bands)], " periods"))
  d3 <- function(z, i) array(z[, , , i], dim(z)[1:3])
  d2 <- function(z, i) matrix(z[, , i], dim(z)[1])
  S <- lapply(seq_along(b), function(i) list(tci = r$TCI[, i], to = d2(r$TO, i), from = d2(r$FROM, i),
    net = d2(r$NET, i), npt = d2(r$NPT, i), ct = d3(r$CT, i), pci = d3(r$PCI, i),
    inf = d3(r$INFLUENCE, i), table = r$TABLE[, , i]))
  names(S) <- b
  list(raw = r, sets = S)
}
conn_version_table <- function(m) {
  nm <- rownames(m)
  nm <- c(TO = "TO others", Inc.Own = "TO, including own", NET = "NET", Net = "NET",
    NPT = "Pairs dominated", NPDC = "Pairs dominated")[nm] |>
    (\(z) ifelse(is.na(z), nm, z))()
  d <- data.frame(Variable = unname(nm), matrix(trimws(m), nrow(m)))
  names(d)[-1] <- c(colnames(m)[-ncol(m)], "FROM others")
  d
}
lines_plot <- function(ft, M, ylab, area = FALSE, ncol = NULL) {
  v <- colnames(M)
  N <- data.frame(t = rep(ft$t, length(v)), v = factor(rep(v, each = nrow(M)), v), y = as.vector(M))
  g <- ggplot2::ggplot(N, ggplot2::aes(.data$t, .data$y))
  g <- if (area) g + ggplot2::geom_area(data = transform(N, y = pmax(N$y, 0)), fill = PAL[1],
    alpha = .8) + ggplot2::geom_area(data = transform(N, y = pmin(N$y, 0)), fill = PAL[8],
      alpha = .8) + ggplot2::geom_hline(yintercept = 0, linewidth = .3) else
        g + ggplot2::geom_area(fill = PAL[1], alpha = .2) + ggplot2::geom_line(colour = PAL[1],
          linewidth = .6)
  g + ggplot2::facet_wrap(~v, ncol = if (is.null(ncol)) if (length(v) > 4) 3 else 2 else ncol) +
    theme_cm() + axis_of(ft, if (length(v) > 4 || !is.null(ncol)) 4 else 5) + ggplot2::labs(y = ylab)
}
several_tci <- function(ft, L, lab = "Total connectedness index (%)") {
  N <- data.frame(t = rep(ft$t, length(L)), v = factor(rep(names(L), each = length(ft$t)), names(L)),
    y = unlist(L, use.names = FALSE))
  ggplot2::ggplot(N, ggplot2::aes(.data$t, .data$y, colour = .data$v)) +
    ggplot2::geom_line(linewidth = .7) + ggplot2::scale_colour_manual(values = PAL) + theme_cm() +
    axis_of(ft) + ggplot2::labs(y = lab)
}
# values of a k x k x dates array for each pair, as columns
conn_pairs <- function(z, vars, net) {
  e <- which(upper.tri(diag(length(vars))), arr.ind = TRUE)
  M <- vapply(seq_len(nrow(e)), function(m) {
    i <- e[m, 1]
    j <- e[m, 2]
    if (net) 100 * (z[j, i,] - z[i, j,]) else z[i, j,]
  }, numeric(dim(z)[3]))
  M <- matrix(M, dim(z)[3])
  colnames(M) <- paste(vars[e[, 1]], if (net) "to" else "and", vars[e[, 2]])
  if (ncol(M) > 12) M <- M[, sort(order(-colMeans(abs(M)))[1:12]), drop = FALSE]
  M
}
# "Energy = Oil, Gas; Metals = Gold, Silver"
parse_groups <- function(s, vars) {
  s <- trimws(strsplit(paste(s, collapse = ";"), "[;\n]")[[1]])
  s <- s[nzchar(s)]
  if (!length(s)) return(NULL)
  if (any(!grepl("=", s))) stop2(
    "Write the groups like this: Energy = Oil, Gas; Metals = Gold, Silver")
  g <- lapply(strsplit(sub("^[^=]*=", "", s), ","), trimws)
  names(g) <- trimws(sub("=.*$", "", s))
  bad <- setdiff(unlist(g), vars)
  if (length(bad)) stop2("These names in the groups are not among the chosen variables: ",
    paste(bad, collapse = ", "), ".")
  if (length(g) < 2 || anyDuplicated(unlist(g)) || !setequal(unlist(g), vars)) stop2(
    "Use at least two groups, and put every chosen variable in exactly one of them.")
  lapply(g, match, vars)
}

#' Connectedness: the published versions, with the settings of each paper
#'
#' Runs the models and measures of the package ConnectednessApproach by David Gabauer. Each version
#' is named after the paper that introduced it. A window of w periods uses w minus the number of lags
#' observations, as in the original package, so that published results can be repeated.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @param version Published version. See the names of the choices in the window.
#' @param lags Number of lags. 0 chooses them by BIC.
#' @param horizon Number of periods ahead.
#' @param window Window length in periods. 0 uses the whole sample. Not used by the TVP-VAR and
#'   DCC-GARCH versions.
#' @param tau Quantile, for the quantile versions.
#' @param heatmap For the quantile versions: also calculate total connectedness for many quantiles?
#' @param bands Cycle lengths that separate the bands, for the frequency versions.
#' @param prior Prior of the TVP-VAR: Bayes, Minnesota or uninformative.
#' @param gamma Tightness of the Minnesota prior.
#' @param prior_n Number of first observations used for the Bayes prior. 0 uses the whole sample.
#' @param kappa1 Forgetting factor for the coefficients, below 1.
#' @param kappa2 Forgetting factor for the variances, below 1.
#' @param corrected Show the corrected total connectedness index (Chatziantoniou and Gabauer, 2021)?
#' @param groups Groups of variables, such as \code{"Energy = Oil, Gas; Metals = Gold, Silver"}.
#' @param more_plots Also draw TO, FROM, pairwise and influence plots?
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @param seed Start value for random numbers, so that results can be repeated. \code{NULL}
#'   uses the current state of R's random number generator.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' st <- cm_set_time(cm_example("stocks"), "Day")
#' if (requireNamespace("ConnectednessApproach", quietly = TRUE)) {
#'   cm_connect_versions(st, c("DAX", "SMI", "CAC", "FTSE"), "dy2012", window = 0)
#' }
#' @export
cm_connect_versions <- function(x, vars, version = "acg2020", lags = 0, horizon = 10, window = 200,
  tau = .5, heatmap = FALSE, bands = 5, prior = c("BayesPrior", "MinnesotaPrior",
    "UninformativePrior"), gamma = .1, prior_n = 0, kappa1 = .99, kappa2 = .99, corrected = FALSE,
  groups = "", more_plots = TRUE, skip_extrapolated = TRUE, seed = 123) {
  use_seed(seed)
  prior <- match.arg(prior)
  if (!version %in% names(CONN_VERSIONS)) stop2("Unknown version.")
  V <- CONN_VERSIONS[[version]]
  lags <- as.integer(lags)
  window <- as.integer(window)
  bands <- sort(unique(bands))
  if (is.na(lags) || lags < 0 || lags > 24) stop2("The number of lags must be between 0 and 24.")
  if (is.na(horizon) || horizon < 1) stop2("The horizon must be at least 1.")
  if (length(tau) != 1 || is.na(tau) || tau <= 0 || tau >= 1) stop2(
    "Type one quantile between 0 and 1.")
  if (V$conn == "frequency" && (!length(bands) || anyNA(bands) || any(bands < 2))) stop2(
    "The band limits must be 2 periods or more, for example 5 or 5, 20.")
  s <- conn_setup(x, vars, skip_extrapolated, max(lags, 5), "BIC", kappa1, kappa2,
    if (V$model %in% c("LASSO", "Ridge", "Elastic")) 60 else 20)
  G <- parse_groups(groups, vars)
  f <- s$f
  D <- s$D
  k <- s$k
  n <- s$n
  p <- if (lags) lags else s$p
  if (V$conn %in% c("joint", "extended") && k < 3) stop2(
    "Joint connectedness needs at least three variables.")
  tvp <- V$model == "TVP-VAR"
  dcc <- V$model == "DCC-GARCH"
  roll <- !tvp && !dcc && window > 0
  w <- window - p
  if (roll) conn_check_window(window, n, k, p)
  if (roll) at <- w:n else at <- seq_len(n)
  note <- NULL
  fevd <- a <- NULL
  if (tvp) {
    if (k * k * p > 200) stop2(
      "Too many variables and lags for the TVP-VAR. Use fewer variables or lags, or a LASSO VAR.")
    if (kappa1 >= 1 || kappa2 >= 1) stop2("The forgetting factors must be below 1 for the TVP-VAR.")
    z <- as_zoo(D)
    size <- if (prior_n > 0) as.integer(prior_n) - p else n
    if (prior == "BayesPrior" && (size > n || size < 2 * k * p)) stop2(
      "The number of observations for the prior must be between ", 2 * k * p + p, " and ", n, ".")
    pr <- switch(prior,
      BayesPrior = ConnectednessApproach::BayesPrior(z, size = size, nlag = p),
      MinnesotaPrior = ConnectednessApproach::MinnesotaPrior(gamma = gamma, k = k, nlag = p),
      UninformativePrior = ConnectednessApproach::UninformativePrior(k = k, nlag = p))
    m <- hush(ConnectednessApproach::TVPVAR(z, list(l = c(kappa1, kappa2), nlag = p, prior = pr)))
    a <- conn_arrays(lapply(at, function(e) list(B = matrix(m$B_t[, , e], k),
      S = matrix(m$Q_t[, , e], k))), vars)
  } else if (dcc) {
    need_pkg(OPTIONAL$`DCC-GARCH`, "DCC-GARCH connectedness")
    ms <- rugarch::multispec(replicate(k, garch_spec("garch", "normal", 0)))
    u <- tryCatch(hush(rmgarch::dccfit(rmgarch::dccspec(ms, dccOrder = c(1, 1),
      distribution = "mvnorm"), data = as_zoo(D))),
      error = function(e) stop2("The DCC-GARCH model could not be estimated: ", conditionMessage(e)))
    if (u@mfit$convergence != 0) stop2(
      "The DCC-GARCH model did not converge. Use other series or a longer sample.")
    fevd <- hush(ConnectednessApproach::VFEVD(u, nfore = horizon, standardize = FALSE)$FEVD)
    dimnames(fevd) <- list(vars, vars, as.character(as.Date("1970-01-01") + seq_len(n)))
  } else {
    fixed_seed()
    if (roll) {
      most <- c(LASSO = 200, Ridge = 200, Elastic = 40, LAD = 1000)[V$model]
      if (!is.na(most) && length(at) > most) {
        at <- unique(round(seq(w, n, length.out = most)))
        note <- paste0("This model is slow, so it was estimated for ", length(at),
          " evenly spaced windows instead of ", n - w + 1, ".")
      }
      FF <- lapply(at, function(e) conn_fit_one(D[(e - w + 1):e, , drop = FALSE], V$model, p, tau))
    } else FF <- list(conn_fit_one(D, V$model, p, tau))
    a <- conn_arrays(FF, vars)
  }
  M <- conn_measures(a, V$conn, horizon, bands, corrected, fevd)
  A <- M$sets[[1]]
  over <- length(A$tci) > 1
  ft <- if (over) at_axis(f, at)
  tci <- mean(A$tci)
  net <- colMeans(A$net)
  what <- if (corrected && !V$conn %in% c("joint", "extended"))
    "Corrected total connectedness index (%)" else "Total connectedness index (%)"
  P <- list()
  if (over) {
    if (V$conn == "extended") {
      std <- conn_measures(a, "time", horizon, bands, FALSE)$sets[[1]]$tci
      P[["Total connectedness over time"]] <- several_tci(ft,
        list("Extended joint" = A$tci, "Standard, for comparison" = std), what)
    } else if (V$conn == "frequency") P[["Total connectedness over time"]] <- several_tci(ft,
      lapply(M$sets, `[[`, "tci"), what) else
        P[["Total connectedness over time"]] <- tci_plot(ft, A$tci, what)
    # at most 12 variables per figure: those with the largest average NET
    big <- sort(order(-abs(net))[seq_len(min(12, k))])
    nm <- function(z) {
      colnames(z) <- vars
      z[, big, drop = FALSE]
    }
    P[["Net transmitters and receivers over time"]] <- lines_plot(ft, nm(A$net),
      "NET (above 0: transmitter)", TRUE)
    if (V$conn == "frequency") for (b in names(M$sets)[-1]) P[[paste0("Net connectedness: ",
      tolower(b))]] <- lines_plot(ft, nm(M$sets[[b]]$net), "NET (above 0: transmitter)", TRUE)
    if (more_plots) {
      P[["Connectedness TO others"]] <- lines_plot(ft, nm(A$to), "TO others (%)")
      P[["Connectedness FROM others"]] <- lines_plot(ft, nm(A$from), "FROM others (%)")
      if (!is.null(A$pci)) {
        P[["Net pairwise connectedness (NPDC)"]] <- lines_plot(ft, conn_pairs(A$ct, vars, TRUE),
          "Above 0: the first variable dominates", TRUE, 3)
        P[["Pairwise connectedness index (PCI)"]] <- lines_plot(ft, conn_pairs(A$pci, vars, FALSE),
          "PCI (%)", ncol = 3)
        P[["Net influence index (INF)"]] <- lines_plot(ft, conn_pairs(A$inf, vars, FALSE), "INF (%)",
          ncol = 3)
      }
    }
  }
  if (V$conn != "joint") P[["Net pairwise network"]] <- conn_net(conn_stats(A$ct, vars), vars)
  tn <- paste0("Rows receive, columns transmit. ", if (!dcc) paste0("Lags = ", p,
    if (!lags) " (BIC)", ", "), "horizon = ", horizon, if (roll) paste0(", rolling window of ", window),
    if (tvp) paste0(", forgetting factors ", kappa1, " and ", kappa2, ", ",
      c(BayesPrior = "Bayes prior", MinnesotaPrior = paste("Minnesota prior with gamma", gamma),
        UninformativePrior = "uninformative prior")[[prior]],
      if (prior == "BayesPrior" && prior_n > 0) paste(" from the first", prior_n, "observations")),
    if (V$model == "QVAR") paste0(", quantile ", tau),
    ". The last cell of the NET row is the total index; two numbers are the corrected and the standard index.")
  TT <- lapply(M$sets, function(z) tbl(conn_version_table(z$table), tn))
  names(TT) <- if (length(TT) == 1) "Average connectedness table (%)" else
    paste0("Connectedness table: ", c("total", tolower(names(M$sets)[-1])), " (%)")
  if (V$conn == "frequency") TT <- c(list("Total connectedness by cycle length" = tbl(
    data.frame(Band = names(M$sets), TCI = num(vapply(M$sets, function(z) mean(z$tci), 1), 2),
      check.names = FALSE),
    "The lengths count half cycles, as in the original package.")), TT)
  if (!is.null(G)) {
    # the group functions need at least two dates, so a whole-sample result is given to them twice
    a2 <- a
    if (!over && !is.null(a)) {
      twice <- function(z, d) array(z, c(dim(z)[1:2], 2), list(d, if (is.null(d)) NULL else vars,
        c("1970-01-02", "1970-01-03")))
      a2 <- list(Phi = twice(a$Phi, NULL), Sigma = twice(a$Sigma, vars))
    }
    base <- if (V$conn == "frequency") conn_measures(a2, "time", horizon, bands, corrected)$raw else
      if (over) M$raw else conn_measures(a2, V$conn, horizon, bands, corrected)$raw
    if (is.null(base$NPDC)) stop2("Groups are not available for the joint version. Choose another one.")
    gi <- hush(ConnectednessApproach::InternalConnectedness(base, G))
    ge <- hush(ConnectednessApproach::ExternalConnectedness(base, G))
    ga <- hush(ConnectednessApproach::AggregatedConnectedness(base, G))
    TT[["Connectedness inside and between groups"]] <- tbl(data.frame(
      Part = c("Inside groups (internal)", "Between groups (external)"),
      TCI = num(c(mean(gi$TCI), mean(ge$TCI)), 2)),
      paste0("Groups: ", paste0(names(G), " (", vapply(G, function(i) paste(vars[i], collapse = ", "),
        ""), ")", collapse = "; "), "."))
    TT[["Connectedness between groups (%)"]] <- tbl(conn_version_table(ga$TABLE))
    if (over) P[["Inside and between groups over time"]] <- several_tci(ft,
      list("Inside groups" = gi$TCI[, 1], "Between groups" = ge$TCI[, 1]))
  }
  if (V$model == "QVAR" && heatmap) {
    tq <- seq(.05, .95, .1)
    e2 <- if (roll) unique(round(seq(w, n, length.out = 120))) else n
    w2 <- if (roll) w else n
    H <- vapply(tq, function(q) conn_measures(conn_arrays(lapply(e2, function(e) qvar_fit(
      D[(e - w2 + 1):e, , drop = FALSE], p, q)), vars), "time", horizon, bands, corrected)$sets[[1]]$tci,
      numeric(length(e2)))
    H <- matrix(H, length(e2))
    TT[["Total connectedness by quantile"]] <- tbl(data.frame(Quantile = tq,
      TCI = num(colMeans(H), 2)), if (roll) "Average over 120 evenly spaced windows.")
    fh <- at_axis(f, e2)
    P[["Total connectedness by quantile"]] <- if (roll) ggplot2::ggplot(
      data.frame(t = rep(fh$t, length(tq)), q = factor(rep(tq, each = length(e2))), z = as.vector(H)),
      ggplot2::aes(.data$t, .data$q, fill = .data$z)) +
        ggplot2::geom_tile(width = max(diff(fh$t)) * 1.05) + seq_scale("TCI (%)") + theme_cm() +
        axis_of(f) + ggplot2::labs(y = "Quantile") else ggplot2::ggplot(
          data.frame(q = tq, z = H[1,]), ggplot2::aes(.data$q, .data$z)) +
        ggplot2::geom_line(colour = PAL[1], linewidth = .8) + theme_cm() +
        ggplot2::labs(x = "Quantile", y = what)
  }
  r <- new_result(paste0(V$short, if (V$model == "QVAR") paste0(" at quantile ", tau)),
    c(paste0("On average, total connectedness is ", num(tci, 1), "%",
      if (corrected && !V$conn %in% c("joint", "extended")) " (corrected index)", "."),
      roles_text(net, vars),
      if (over) paste0("Total connectedness ranges from ", num(min(A$tci), 1), "% to ",
        num(max(A$tci), 1), "%, with its peak at ", ft$lab[which.max(A$tci)], "."),
      if (V$conn == "frequency") paste0("Connectedness by cycle length: ",
        paste0(tolower(names(M$sets)[-1]), " ", num(vapply(M$sets[-1], function(z) mean(z$tci), 1), 1),
          "%", collapse = "; "), "."),
      paste0("Version: ", sub(", order matters", "", V$label), ".")),
    c(f$warn, order_warning(x, vars, c("I(1)", "I(2) or higher"), STATN), if (tvp) START, note,
      if (V$conn == "orthogonal")
        "Results depend on the order of the variables. Put the most exogenous variable first, or use the generalised version.",
      if (V$conn == "frequency" && horizon < 100)
        "The split between cycle lengths is unreliable with a horizon below 100. Published papers use 100. Total connectedness is less affected.",
      if (corrected && V$conn %in% c("joint", "extended"))
        "The corrected index is not defined for the joint versions, so the standard joint index is shown.",
      if (V$model == "QVAR" && (abs(tau - .5) > .1 || heatmap))
        "At low and high quantiles, this method gives high values even for unrelated series. Compare with the benchmark in the method Quantile connectedness (QVAR)."),
    TT, P, stats = c(Observations = n, TCI = tci), sample = f$sample,
    raw = list(tci = A$tci, net = net, sets = M$sets))
  r$refs <- c(V$ref, if (corrected) "Chatziantoniou, I. and Gabauer, D. (2021). EMU risk-synchronisation and financial fragility through the prism of dynamic connectedness. The Quarterly Review of Economics and Finance, 79, 1-14.",
    if (!is.null(G)) "Chatziantoniou, I., Elsayed, A. H., Gabauer, D. and Gozgor, G. (2023). Oil price shocks and exchange rate dynamics: Evidence from decomposed and partial connectedness measures for oil importing and exporting economies. Energy Economics, 120, 106627.")
  r
}
