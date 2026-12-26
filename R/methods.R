#' Descriptive statistics and correlations
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param vars Names of the variables to use.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_summary <- function(x, vars = num_vars(x)) {
  if (!length(vars)) vars <- num_vars(x)
  vars <- utils::head(vars, 12)
  d <- cm_describe(x, vars)
  ds <- fmt_num_df(d)
  ds[[10]] <- pnum(d[[10]])
  names(ds)[8:10] <- c("Skew.", "Kurt.", "JB p")
  t <- list("Descriptive statistics" = tbl(ds,
    "Skew. is skewness, Kurt. is kurtosis and JB p is the Jarque-Bera p-value. Values below 0.05 reject normality."))
  if (is_panel(x)) t[["Variation between and within units"]] <- tbl(
    do.call(rbind,
      lapply(vars, function(v) {
        z <- x$data[[v]]
        m <- tapply(z, x$ent, mean, na.rm = TRUE)
        data.frame(Variable = v, Overall = sig(sd(z, na.rm = TRUE)),
          Between = sig(sd(m, na.rm = TRUE)),
          Within = sig(sd(z - m[x$ent] + mean(z, na.rm = TRUE), na.rm = TRUE)),
          Units = as.character(sum(!is.na(m))))
      })),
    "Standard deviations. Fixed effects models use only the within variation.")
  if (length(vars) > 1) {
    C <- cor(x$data[vars], use = "pairwise.complete.obs")
    n <- crossprod(!is.na(as.matrix(x$data[vars])))
    tt <- C * sqrt(pmax(n - 2, 1) / pmax(1 - C^2, 1e-12))
    P <- 2 * pt(-abs(tt), pmax(n - 2, 1))
    M <- matrix(paste0(num(C), stars(P)), length(vars))
    M[upper.tri(M)] <- ""
    diag(M) <- "1.000"
    t[["Correlations"]] <- tbl(
      data.frame(Variable = vars, matrix(M, length(vars), dimnames = list(NULL, vars)),
        check.names = FALSE),
      STAR_NOTE)
  }
  l <- period_labels(x)
  hi <- if (length(vars) > 1) {
    C[upper.tri(C, TRUE)] <- 0
    i <- which(abs(C) == max(abs(C)), arr.ind = TRUE)[1,]
    paste0("The strongest correlation is ", num(C[i[1], i[2]], 2), ", between ", vars[i[1]],
      " and ", vars[i[2]], ".")
  }
  new_result("Descriptive statistics",
    c(
      paste0(if (is_panel(x)) paste0(length(units_of(x)), " units over "), l[1], " to ",
        l[length(l)], "."),
      hi),
    estimated_warning(x$flags[vars]), t, list("Series" = plot_series(x, utils::head(vars, 8))),
    sample = l[c(1, length(l))])
}

# ---- registry: one entry drives the form, the help text and the report -------
iv <- function(arg, label, multi = TRUE, req = TRUE, ...) c(
  list(k = "vars", arg = arg, label = label, multi = multi, req = req), list(...))
is_ <- function(arg, label, ch, ...) c(list(k = "select", arg = arg, label = label, ch = ch),
  list(...))
icol <- function(arg, label, multi = FALSE, req = FALSE) list(k = "cols", arg = arg, label = label,
  multi = multi, req = req)
inn <- function(arg, label, def, min = 0, max = 1e4, step = 1) list(k = "num", arg = arg,
  label = label, def = def, min = min, max = max, step = step)
ic <- function(arg, label, def = FALSE) list(k = "check", arg = arg, label = label, def = def)
it <- function(arg, label, def = "", parse = "num") list(k = "text", arg = arg, label = label,
  def = def, parse = parse)
Y <- iv("y", "Dependent variable", FALSE)
XS <- iv("xvars", "Explanatory variables")
CR <- is_("criterion", "Choose lags by", c("BIC", "AIC", "HQ"))
ML <- function(d = "auto") inn("max_lag", "Maximum lag", d, 1, 24)
SK <- ic("skip_extrapolated", "Leave out extrapolated values (recommended)", TRUE)
M <- function(label, group, fn, data, inputs, what, when, read, mistake, refs, example) list(
  label = label, group = group, fn = fn, data = data, inputs = inputs, what = what, when = when,
  read = read, mistake = mistake, refs = refs, example = example)
METHODS <- list(
  summary = M("Descriptive statistics and correlations", "1. Describe and test", "cm_summary",
    "both", list(iv("vars", "Variables (empty = all)", req = FALSE)),
    "Averages, spread, shape and correlations of your variables.", "Always, before any model.",
    "Compare the mean and median, look for extreme minimum or maximum values, and check correlations between explanatory variables.",
    "Reading correlation as cause. Trending series are often highly correlated without any real link.",
    character(), "denmark"),
  unitroot = M("Unit root tests (ADF, PP, KPSS)", "1. Describe and test", "cm_unit_roots", "ts",
    list(iv("vars", "Variables"),
      list(k = "checks", arg = "tests", label = "Tests",
        ch = c("ADF", "Phillips-Perron" = "PP", "KPSS"), def = c("ADF", "PP", "KPSS")),
      is_("trend", "Level equation includes",
        c("Constant" = "FALSE", "Constant and trend" = "TRUE"), logical = TRUE),
      inn("max_lag", "Maximum ADF lags", "auto", 0, 24),
      is_("criterion", "Choose lags by", c("BIC", "AIC"))),
    "Tests whether a series returns to a stable mean (stationary) or wanders (unit root).",
    "Before every time series regression.",
    "I(0) means stationary in levels. I(1) means stationary after differencing once.",
    "Forgetting that KPSS has the opposite null hypothesis, or leaving out the trend for a clearly trending series.",
    c(
      "Dickey, D. A. and Fuller, W. A. (1979). Distribution of the estimators for autoregressive time series with a unit root. Journal of the American Statistical Association, 74, 427-431.",
      "Phillips, P. C. B. and Perron, P. (1988). Testing for a unit root in time series regression. Biometrika, 75, 335-346.",
      "Kwiatkowski, D., Phillips, P. C. B., Schmidt, P. and Shin, Y. (1992). Testing the null hypothesis of stationarity against the alternative of a unit root. Journal of Econometrics, 54, 159-178."),
    "denmark"),
  breaks = M("Structural breaks (Zivot-Andrews, Bai-Perron)", "1. Describe and test", "cm_breaks",
    "ts",
    list(iv("y", "Variable", FALSE),
      iv("xvars", "Explanatory variables (empty = breaks in the mean)", req = FALSE),
      is_("model", "Zivot-Andrews break in",
        c("Level and trend" = "both", "Level" = "intercept", "Trend" = "trend")),
      inn("max_breaks", "Maximum number of breaks", 5, 1, 8),
      inn("trim", "Minimum segment (share of sample)", .15, .05, .4, .05), SK),
    "Finds dates at which a series or relationship changed.",
    "When policy changes, crises or reforms may have shifted the data.",
    "Zivot-Andrews tests for a unit root allowing one break. Bai-Perron finds several break dates.",
    "Testing for breaks in the mean of a trending series. It then finds breaks everywhere.",
    c(
      "Zivot, E. and Andrews, D. W. K. (1992). Further evidence on the Great Crash, the oil-price shock, and the unit-root hypothesis. Journal of Business and Economic Statistics, 10, 251-270.",
      "Bai, J. and Perron, P. (2003). Computation and analysis of multiple structural change models. Journal of Applied Econometrics, 18, 1-22."),
    "denmark"),
  granger = M("Causality (Granger, Toda-Yamamoto)", "1. Describe and test", "cm_granger", "ts",
    list(iv("vars", "Variables"),
      is_("method", "Test",
        c("Toda-Yamamoto (works in levels)" = "toda",
          "Standard Granger (stationary data)" = "standard")),
      ML(), CR, inn("d_max", "Highest order of integration (Toda-Yamamoto)", 1, 0, 2), SK),
    "Tests whether past values of one variable improve the prediction of another.",
    "To study the direction of influence between variables.",
    "A p-value below 0.05 means the cause helps to predict the effect.",
    "Calling the result proof of real-world causation.",
    c(
      "Granger, C. W. J. (1969). Investigating causal relations by econometric models and cross-spectral methods. Econometrica, 37, 424-438.",
      "Toda, H. Y. and Yamamoto, T. (1995). Statistical inference in vector autoregressions with possibly integrated processes. Journal of Econometrics, 66, 225-250."),
    "denmark"),
  tvgranger = M("Time-varying Granger causality", "1. Describe and test", "cm_tv_granger", "ts",
    list(iv("cause", "First variable", FALSE), iv("effect", "Second variable", FALSE),
      iv("controls", "Control variables", req = FALSE), ML(), CR,
      inn("d_max", "Highest order of integration", 1, 0, 2),
      inn("window", "Minimum window length (0 = automatic)", 0, 0, 1000),
      inn("control", "Periods over which false alarms are controlled", "auto", 1, 250),
      is_("bootstrap", "Bootstrap",
        c("Wild (allows changing volatility)" = "wild", "Residual" = "residual")),
      inn("runs", "Bootstrap runs", 499, 99, 1999, 100), ic("trend", "Add a time trend"), SK),
    "Shows when one variable helps to predict another, not only whether it does.",
    "When the direction of influence may change with crises, policies or regimes.",
    "Causality is present where the line is above the dashed critical value. Both directions are tested.",
    "Relying on one window type, or on isolated dates that cross the line briefly.",
    c(
      "Shi, S., Phillips, P. C. B. and Hurn, S. (2018). Change detection and the causal impact of the yield curve. Journal of Time Series Analysis, 39(6), 966-987.",
      "Shi, S., Hurn, S. and Phillips, P. C. B. (2020). Causal change detection in possibly integrated systems: Revisiting the money-income relationship. Journal of Financial Econometrics, 18(1), 158-180."),
    "denmark"),
  ols = M("OLS regression", "2. Time series models", "cm_ols", "ts",
    list(Y, XS, is_("se", "Standard errors", SE_TS[c(3, 2, 1)]), ic("trend", "Add a time trend"),
      SK),
    "Estimates how the dependent variable changes with each explanatory variable, holding the others constant.",
    "When all variables are stationary, or as a starting point.",
    "The sign and size of the coefficient first, then its p-value, then the diagnostics.",
    "Running OLS on trending variables. High R-squared with a low Durbin-Watson usually means a spurious result.",
    c(
      "Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix. Econometrica, 55, 703-708.",
      "White, H. (1980). A heteroskedasticity-consistent covariance matrix estimator and a direct test for heteroskedasticity. Econometrica, 48, 817-838."),
    "denmark"),
  iv = M("Instrumental variables (2SLS)", "2. Time series models", "cm_iv", "ts",
    list(Y, iv("endogenous", "Endogenous variables"),
      iv("instruments", "Instruments (not in the model)"),
      iv("exogenous", "Exogenous controls", req = FALSE),
      is_("se", "Standard errors", SE_TS[c(2, 3, 1)]), SK),
    "Corrects for reverse causality or omitted variables with instruments.",
    "When an explanatory variable is influenced by the dependent variable.",
    "Check the first-stage F (10 or more) before reading the coefficients.",
    "Choosing instruments only because they pass the tests. You must also argue why they affect the outcome only through the endogenous variable.",
    "Wooldridge, J. M. (2010). Econometric Analysis of Cross Section and Panel Data, 2nd edition. MIT Press.",
    "denmark"),
  localproj = M("Local projections (impulse responses)", "2. Time series models",
    "cm_local_projections", "both",
    list(iv("y", "Response variable", FALSE), iv("shock", "Shock variable", FALSE),
      iv("controls", "Control variables", req = FALSE),
      inn("lags", "Lags of all variables", 2, 0, 12), inn("horizon", "Periods to follow", 8, 1, 40),
      is_("scale", "Size of the shock", c("One unit" = "unit", "One standard deviation" = "sd")),
      ic("cumulative", "Show the total change since before the shock"),
      ic("time_effects", "Year effects (panel only)"),
      ic("trend", "Add a time trend (single series only)"), SK),
    "Follows the effect of a shock over the next periods, with one regression per period.",
    "When you have a shock or policy change and want its effect over time, for one country or a panel.",
    "The line shows the response. It is significant where the shaded band does not include zero.",
    "Using a variable as a shock when it reacts to the response variable itself.",
    c(
      "Jorda, O. (2005). Estimation and inference of impulse responses by local projections. American Economic Review, 95(1), 161-182.",
      "Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix. Econometrica, 55, 703-708."),
    "denmark"),
  ardl = M("ARDL with bounds test", "2. Time series models", "cm_ardl", "ts",
    list(Y, XS, iv("fixed", "Dummies or controls without lags", req = FALSE),
      is_("case", "Constant and trend", CASES, num = TRUE), ML(), CR,
      it("order", "Set lags yourself, dependent first, e.g. 1, 0, 2 (empty = automatic)"),
      ic("small_sample", "Small-sample critical values (takes a few seconds)"), SK),
    "Estimates long-run and short-run effects together and tests for cointegration.",
    "When variables are a mix of I(0) and I(1), and in small samples.",
    "First the bounds F-test. If it is above the upper bound, read the long-run coefficients and the error correction term, which should be negative and significant.",
    "Using it with an I(2) variable, or interpreting long-run results without cointegration.",
    c(
      "Pesaran, M. H., Shin, Y. and Smith, R. J. (2001). Bounds testing approaches to the analysis of level relationships. Journal of Applied Econometrics, 16, 289-326.",
      "Natsiopoulos, K. and Tzeremes, N. G. (2022). ARDL bounds test for cointegration: Replicating the Pesaran et al. (2001) results for the UK earnings equation using R. Journal of Applied Econometrics, 37, 1079-1090."),
    "denmark"),
  nardl = M("Nonlinear ARDL (NARDL)", "2. Time series models", "cm_nardl", "ts",
    list(Y, iv("asym", "Variables with asymmetric effects"),
      iv("controls", "Other explanatory variables", req = FALSE),
      is_("case", "Constant and trend", CASES, num = TRUE), ML(), CR,
      ic("small_sample", "Small-sample critical values (takes a few seconds)"),
      inn("horizon", "Horizon of the multipliers", 20, 5, 60), SK),
    "Lets increases and decreases of a variable have different effects.",
    "When you expect asymmetry, such as oil price rises hurting more than falls help.",
    "Look at the asymmetry tests. If symmetry is rejected, compare the _pos and _neg coefficients and the multiplier chart.",
    "Claiming asymmetry because the two coefficients look different, without the Wald test.",
    "Shin, Y., Yu, B. and Greenwood-Nimmo, M. (2014). Modelling asymmetric cointegration and dynamic multipliers in a nonlinear ARDL framework. In Festschrift in Honor of Peter Schmidt, 281-314. Springer.",
    "denmark"),
  var = M("VAR with impulse responses", "2. Time series models", "cm_var", "ts",
    list(iv("vars", "Variables, most exogenous first", ordered = TRUE), ML(), CR,
      ic("trend", "Add a time trend"), inn("horizon", "Horizon", 10, 2, 60),
      inn("runs", "Bootstrap runs", 300, 50, 2000, 50), SK),
    "Models several variables together, each depending on the past of all.",
    "When every variable may influence the others and all are stationary.",
    "Impulse responses show how a shock travels. A response is significant where the shaded band excludes zero.",
    "Ignoring the order of the variables, or using I(1) variables in levels.",
    c("Sims, C. A. (1980). Macroeconomics and reality. Econometrica, 48, 1-48.",
      "Pfaff, B. (2008). VAR, SVAR and SVEC models: Implementation within R package vars. Journal of Statistical Software, 27(4)."),
    "denmark"),
  johansen = M("Johansen cointegration and VECM", "2. Time series models", "cm_johansen", "ts",
    list(iv("vars", "Variables", ordered = TRUE), ML(), CR,
      is_("trend", "In the long-run relation",
        c("Nothing extra (constant outside)" = "none", "Constant" = "const", "Trend" = "trend")),
      it("rank", "Number of relationships (empty = automatic)"),
      inn("horizon", "Horizon", 10, 2, 60), SK),
    "Finds how many long-run relationships link several I(1) variables.",
    "When all variables are I(1) and more than one may adjust.",
    "Start at rank 0 and move down until the trace statistic is below the critical value.",
    "Using it in very small samples, or with a mix of I(0) and I(1) variables.",
    c(
      "Johansen, S. (1991). Estimation and hypothesis testing of cointegration vectors in Gaussian vector autoregressive models. Econometrica, 59, 1551-1580.",
      "Osterwald-Lenum, M. (1992). A note with quantiles of the asymptotic distribution of the maximum likelihood cointegration rank test statistics. Oxford Bulletin of Economics and Statistics, 54, 461-472."),
    "denmark"),
  quantile = M("Quantile regression", "3. Quantile and wavelet methods", "cm_quantile", "both",
    list(Y, XS, it("taus", "Quantiles", "0.1, 0.25, 0.5, 0.75, 0.9"),
      inn("runs", "Bootstrap runs", 500, 50, 2000, 50), SK),
    "Estimates effects at low, middle and high levels of the dependent variable, not only the average.",
    "When effects may differ between good and bad times, or between small and large units.",
    "Compare coefficients across the columns and look at the chart.",
    "Reading Q90 as the 90th percentile of the explanatory variable. It is the 90th percentile of the dependent variable, given the explanatory variables.",
    c("Koenker, R. and Bassett, G. (1978). Regression quantiles. Econometrica, 46, 33-50.",
      "Canay, I. A. (2011). A simple approach to quantile regression for panel data. The Econometrics Journal, 14, 368-386."),
    "stocks"),
  qq = M("Quantile-on-quantile regression", "3. Quantile and wavelet methods", "cm_qq", "ts",
    list(Y, iv("xvar", "Explanatory variable", FALSE),
      inn("bandwidth", "Bandwidth", .05, .01, .5, .01),
      inn("step", "Quantile step", .05, .02, .25, .01), SK),
    "Shows how each quantile of one variable responds to each quantile of another.",
    "With long samples of returns, to see whether links differ between calm and extreme markets.",
    "Colours show the slope for each pair of quantiles. Red is positive, blue is negative.",
    "Reporting one bandwidth only, or using too few observations.",
    "Sim, N. and Zhou, H. (2015). Oil prices, US stock return, and the dependence between their quantiles. Journal of Banking and Finance, 55, 1-8.",
    "stocks"),
  wavelet = M("Wavelet coherence", "3. Quantile and wavelet methods", "cm_wavelet", "ts",
    list(iv("y", "First series", FALSE), iv("xvar", "Second series", FALSE),
      inn("simulations", "Simulations for significance (0 = none)", 100, 0, 1000, 50), SK),
    "Shows when, and at which cycle length, two series move together.",
    "When the relationship may differ between the short and the long run, and over time.",
    "Dark areas inside black outlines are strong and significant. Read the cycle length on the vertical axis.",
    "Interpreting the faded area near the edges, or arrows as proof of cause.",
    c(
      "Torrence, C. and Compo, G. P. (1998). A practical guide to wavelet analysis. Bulletin of the American Meteorological Society, 79, 61-78.",
      "Grinsted, A., Moore, J. C. and Jevrejeva, S. (2004). Application of the cross wavelet transform and wavelet coherence to geophysical time series. Nonlinear Processes in Geophysics, 11, 561-566."),
    "stocks"),
  connect = M("Connectedness (Diebold-Yilmaz, TVP-VAR, joint)", "4. Finance and spillovers",
    "cm_connectedness", "ts",
    list(iv("vars", "Variables (returns or changes)"), is_("method", "Method", EST),
      is_("measure", "Measure",
        c("Generalised (Diebold-Yilmaz)" = "generalised", "Extended joint" = "joint")),
      ML(5), CR, inn("horizon", "Forecast horizon", 10, 2, 100),
      inn("window", "Rolling window length", 200, 30, 2000),
      inn("kappa1", "Forgetting factor, coefficients", .99, .9, 1, .01),
      inn("kappa2", "Forgetting factor, variances", .96, .9, 1, .01), SK),
    "Measures how shocks spread between markets or variables.",
    "To find transmitters and receivers of risk, and how this changes in crises.",
    "TCI is the total share of spillovers. A positive NET value marks a transmitter. The joint measure avoids counting the same shock twice.",
    "Using prices instead of returns.",
    c(
      "Diebold, F. X. and Yilmaz, K. (2012). Better to give than to receive: Predictive directional measurement of volatility spillovers. International Journal of Forecasting, 28, 57-66.",
      "Antonakakis, N., Chatziantoniou, I. and Gabauer, D. (2020). Refined measures of dynamic connectedness based on time-varying parameter vector autoregressions. Journal of Risk and Financial Management, 13(4), 84.",
      "Balcilar, M., Gabauer, D. and Umar, Z. (2021). Crude oil futures contracts and commodity markets: New evidence from a TVP-VAR extended joint connectedness approach. Resources Policy, 73, 102219.",
      "Lastrapes, W. D. and Wiesen, T. F. P. (2021). The joint spillover index. Economic Modelling, 94, 681-691."),
    "stocks"),
  connectv = M("Connectedness: all published versions (Gabauer)", "4. Finance and spillovers",
    "cm_connect_versions", "ts",
    list(iv("vars", "Variables (returns or changes)", ordered = TRUE),
      is_("version", "Published version", conn_version_choices()),
      inn("lags", "Lags (0 = choose by BIC)", 0, 0, 24),
      inn("horizon", "Forecast horizon (use 100 for frequency versions)", 10, 1, 200),
      inn("window", "Rolling window length (0 = whole sample; not used by TVP-VAR and DCC)", 200, 0,
        5000),
      it("tau", "Quantile (quantile versions)", "0.5"),
      ic("heatmap", "Compare all quantiles (quantile versions)"),
      it("bands", "Band limits (frequency versions)", "5"),
      is_("prior", "Prior (TVP-VAR)", c("Bayes" = "BayesPrior", "Minnesota" = "MinnesotaPrior",
        "Uninformative" = "UninformativePrior")),
      inn("gamma", "Gamma (Minnesota prior)", .1, .001, 10, .01),
      inn("prior_n", "First observations used for the Bayes prior (0 = all)", 0, 0, 5000),
      inn("kappa1", "Forgetting factor, coefficients", .99, .9, 1, .01),
      inn("kappa2", "Forgetting factor, variances", .99, .9, 1, .01),
      ic("corrected", "Corrected total index (cTCI)"),
      it("groups", "Groups, e.g. Energy = Oil, Gas; Metals = Gold, Silver", "", "string"),
      ic("more_plots", "Draw TO, FROM, NPDC, PCI and INF plots", TRUE), SK),
    "Runs each published connectedness model with the settings and tables of the original paper.",
    "When you want to follow or repeat a specific paper, or need a setting that the simpler methods do not show.",
    "TCI is the total share of spillovers. NET above 0 marks a transmitter. NPDC compares two variables, and PCI shows how closely two variables are linked.",
    "Choosing the version after looking at the results. Choose it from your research question, and report the settings.",
    vapply(CONN_VERSIONS, `[[`, "", "ref"), "dy2012"),
  connectq = M("Quantile connectedness (QVAR)", "4. Finance and spillovers", "cm_connect_quantile",
    "ts",
    list(iv("vars", "Variables (returns or changes)"), it("taus", "Quantiles", "0.05, 0.5, 0.95"),
      is_("method", "Method", EST[2:3]),
      is_("residuals", "Residuals",
        c("Standard (as in published papers)" = "standard",
          "Centred (recommended check)" = "centred")),
      ic("curve", "Show all quantiles from 0.05 to 0.95", TRUE), ML(2), CR,
      inn("horizon", "Forecast horizon", 10, 2, 100),
      inn("window", "Rolling window length", 200, 30, 2000), SK),
    "Measures spillovers when variables are at low, normal or high levels.",
    "To compare spillovers in extreme and normal conditions.",
    "Compare each value with the benchmark for unrelated series and with the centred version. Only a rise that survives both is evidence of stronger spillovers.",
    "Reading high connectedness in the tails as contagion. The standard method gives high values there even for unrelated series.",
    c(
      "Ando, T., Greenwood-Nimmo, M. and Shin, Y. (2022). Quantile connectedness: Modeling tail behavior in the topology of financial networks. Management Science, 68(4), 2401-2431.",
      "Chatziantoniou, I., Gabauer, D. and Stenfors, A. (2021). Interest rate swaps and the transmission mechanism of monetary policy: A quantile connectedness approach. Economics Letters, 204, 109891."),
    "stocks"),
  connectf = M("Frequency connectedness (short, medium, long run)", "4. Finance and spillovers",
    "cm_connect_frequency", "ts",
    list(iv("vars", "Variables (returns or changes)"),
      it("bands", "Cycle lengths that separate the bands", "5, 20"), is_("method", "Method", EST),
      ML(5), CR, inn("horizon", "Forecast horizon", 100, 20, 300),
      inn("window", "Rolling window length", 200, 30, 2000),
      inn("kappa1", "Forgetting factor, coefficients", .99, .9, 1, .01),
      inn("kappa2", "Forgetting factor, variances", .96, .9, 1, .01), SK),
    "Splits spillovers into short-lived and long-lasting ones.",
    "To see whether shocks fade within days or have lasting effects.",
    "The bands add up to total connectedness. A large long-run band means lasting effects.",
    "Choosing bands without a reason. For daily data, 5 and 20 mean a week and a month.",
    c(
      "Barunik, J. and Krehlik, T. (2018). Measuring the frequency dynamics of financial connectedness and systemic risk. Journal of Financial Econometrics, 16(2), 271-296.",
      "Antonakakis, N., Chatziantoniou, I. and Gabauer, D. (2020). Refined measures of dynamic connectedness based on time-varying parameter vector autoregressions. Journal of Risk and Financial Management, 13(4), 84."),
    "stocks"),
  connecta = M("Asymmetric connectedness (good and bad news)", "4. Finance and spillovers",
    "cm_connect_asymmetric", "ts",
    list(iv("vars", "Variables (returns or changes)"), is_("method", "Method", EST), ML(5), CR,
      inn("horizon", "Forecast horizon", 10, 2, 100),
      inn("window", "Rolling window length", 200, 30, 2000),
      inn("kappa1", "Forgetting factor, coefficients", .99, .9, 1, .01),
      inn("kappa2", "Forgetting factor, variances", .96, .9, 1, .01), SK),
    "Measures spillovers separately for positive and negative changes.",
    "When bad news may spread more than good news.",
    "Compare the two TCI values and see when each one dominates.",
    "Treating a small difference as proof. No significance test is applied.",
    c(
      "Barunik, J., Kocenda, E. and Vacha, L. (2016). Asymmetric connectedness on the U.S. stock market: Bad and good volatility spillovers. Journal of Financial Markets, 27, 55-78.",
      "Antonakakis, N., Chatziantoniou, I. and Gabauer, D. (2020). Refined measures of dynamic connectedness based on time-varying parameter vector autoregressions. Journal of Risk and Financial Management, 13(4), 84."),
    "stocks"),
  connectr = M("R-squared connectedness (same period and lagged)", "4. Finance and spillovers",
    "cm_connect_r2", "ts",
    list(iv("vars", "Variables (returns or changes)"), is_("method", "Method", EST[2:3]),
      inn("lags", "Lags", 1, 0, 5), inn("window", "Rolling window length", 200, 30, 2000),
      is_("correlation", "Correlation",
        c("Pearson" = "pearson", "Spearman (robust to outliers)" = "spearman")),
      SK),
    "Splits how much variables explain each other into same-period and lagged parts.",
    "When you want spillovers without choosing a forecast horizon.",
    "Values are shares of R-squared. The lagged part shows delayed transmission.",
    "Comparing its size directly with VAR-based connectedness. They measure different things.",
    c(
      "Balli, F., Balli, H. O., Dang, T. H. N. and Gabauer, D. (2023). Contemporaneous and lagged R2 decomposed connectedness approach: New evidence from the energy futures market. Finance Research Letters, 57, 104168.",
      "Genizi, A. (1993). Decomposition of R2 in multiple regression with correlated regressors. Statistica Sinica, 3, 407-420."),
    "stocks"),
  garch = M("Volatility (GARCH, GJR, EGARCH)", "4. Finance and spillovers", "cm_garch", "ts",
    list(iv("y", "Return series", FALSE),
      is_("model", "Model",
        c("GARCH(1,1)" = "garch", "GJR-GARCH (bad news effect)" = "gjr",
          "EGARCH (bad news effect, logs)" = "egarch")),
      is_("dist", "Errors", c("Student-t (fat tails)" = "t", "Normal" = "normal")),
      inn("ar", "AR terms in the mean", 0, 0, 10), inn("horizon", "Forecast horizon", 10, 1, 100),
      SK),
    "Models how volatility changes and clusters over time.",
    "With daily or weekly financial returns, usually 500 observations or more.",
    "Alpha is the reaction to news and beta the persistence. Their sum near 1 means volatility fades slowly.",
    "Using annual data or prices instead of returns.",
    c(
      "Bollerslev, T. (1986). Generalized autoregressive conditional heteroskedasticity. Journal of Econometrics, 31, 307-327.",
      "Glosten, L. R., Jagannathan, R. and Runkle, D. E. (1993). On the relation between the expected value and the volatility of the nominal excess return on stocks. Journal of Finance, 48, 1779-1801.",
      "Nelson, D. B. (1991). Conditional heteroskedasticity in asset returns: A new approach. Econometrica, 59, 347-370."),
    "stocks"),
  dcc = M("DCC-GARCH (changing correlations, hedge ratios)", "4. Finance and spillovers", "cm_dcc",
    "ts",
    list(iv("vars", "Return series (2 to 8)"),
      is_("model", "Volatility model",
        c("GARCH(1,1)" = "garch", "GJR (bad news matters more)" = "gjr")),
      inn("ar", "AR terms in the mean", 0, 0, 5), SK),
    "Measures how the correlation between markets changes over time.",
    "With daily or weekly returns of two or more markets or assets.",
    "Look at the range of the correlations and the dates when they rise. Then read the hedge ratios.",
    "Using prices instead of returns, or treating hedge ratios from the past as a guarantee.",
    c(
      "Engle, R. (2002). Dynamic conditional correlation. Journal of Business and Economic Statistics, 20(3), 339-350.",
      "Kroner, K. F. and Ng, V. K. (1998). Modeling asymmetric comovements of asset returns. Review of Financial Studies, 11(4), 817-844."),
    "stocks"),
  event = M("Event study", "4. Finance and spillovers", "cm_event_study", "ts",
    list(iv("returns", "Return series"), iv("market", "Market index", FALSE, req = FALSE),
      list(k = "period", arg = "event", label = "Event period"),
      it("window", "Event window (first, last)", "-5, 5"),
      inn("estimation", "Estimation window length", 120, 30, 500),
      inn("gap", "Gap before the event window", 10, 0, 60),
      is_("model", "Expected returns",
        c("Market model" = "market", "Mean-adjusted" = "mean", "Market-adjusted" = "adjusted"))),
    "Measures the abnormal return caused by an event, such as a policy announcement.",
    "With daily returns and a clear event date.",
    "The CAAR is the total abnormal return over the window. Rely on the portfolio test when all firms share the event date.",
    "Letting the estimation window overlap other major events.",
    c(
      "MacKinlay, A. C. (1997). Event studies in economics and finance. Journal of Economic Literature, 35, 13-39.",
      "Boehmer, E., Musumeci, J. and Poulsen, A. B. (1991). Event-study methodology under conditions of event-induced variance. Journal of Financial Economics, 30, 253-272."),
    "stocks"),
  dependence = M("Cross-sectional dependence and slope tests", "1. Describe and test",
    "cm_dependence", "panel",
    list(Y, iv("xvars", "Explanatory variables (for the slope test)", req = FALSE), SK),
    "Tests whether units influence each other and whether they share the same slopes.",
    "Before choosing a panel method.",
    "If the CD test rejects, use CIPS, Driscoll-Kraay errors or CS-ARDL. If slopes differ, use mean group methods.",
    "Skipping this step. Reviewers often ask for it.",
    c(
      "Pesaran, M. H. (2021). General diagnostic tests for cross-sectional dependence in panels. Empirical Economics, 60, 13-50.",
      "Pesaran, M. H. and Yamagata, T. (2008). Testing slope homogeneity in large panels. Journal of Econometrics, 142, 50-93."),
    "investment"),
  panelur = M("Panel unit root tests (LLC, IPS, Fisher, CIPS)", "1. Describe and test",
    "cm_panel_unit_roots", "panel",
    list(iv("vars", "Variables"),
      list(k = "checks", arg = "tests", label = "Tests", ch = c("LLC", "IPS", "Fisher", "CIPS"),
        def = c("LLC", "IPS", "Fisher", "CIPS")),
      is_("trend", "Level equation includes",
        c("Constant" = "FALSE", "Constant and trend" = "TRUE"), logical = TRUE),
      inn("max_lag", "Maximum lag", 1, 0, 6), SK),
    "Tests whether panel variables are stationary.",
    "Before panel regressions with 10 or more periods.",
    "CIPS allows units to be correlated. The others assume independence.",
    "Using LLC or IPS when countries are clearly linked.",
    c(
      "Levin, A., Lin, C. F. and Chu, C. S. J. (2002). Unit root tests in panel data. Journal of Econometrics, 108, 1-24.",
      "Im, K. S., Pesaran, M. H. and Shin, Y. (2003). Testing for unit roots in heterogeneous panels. Journal of Econometrics, 115, 53-74.",
      "Maddala, G. S. and Wu, S. (1999). A comparative study of unit root tests with panel data and a new simple test. Oxford Bulletin of Economics and Statistics, 61, 631-652.",
      "Pesaran, M. H. (2007). A simple panel unit root test in the presence of cross-section dependence. Journal of Applied Econometrics, 22, 265-312."),
    "investment"),
  panelcoint = M("Panel cointegration (Pedroni, Kao, Westerlund)", "1. Describe and test",
    "cm_panel_coint", "panel",
    list(Y, XS,
      list(k = "checks", arg = "tests", label = "Tests", ch = c("Pedroni", "Kao", "Westerlund"),
        def = c("Pedroni", "Kao", "Westerlund")),
      is_("deterministic", "Long-run relation includes",
        c("Constant" = 2, "Constant and trend" = 3, "Nothing" = 1), num = TRUE),
      inn("lags", "Lags", 1, 0, 4), inn("leads", "Leads (Westerlund)", 0, 0, 3),
      ic("demean", "Remove movements common to all units"),
      inn("runs", "Bootstrap runs for Westerlund (0 = none)", 200, 0, 2000, 50), SK),
    "Tests whether panel variables move together in the long run.",
    "When the variables have unit roots, I(1), and before panel ARDL or long-run estimates.",
    "A p-value below 0.05 supports a long-run relationship. If units affect each other, rely on the bootstrap p-values.",
    "Reporting only the statistics that reject. Report all of them.",
    c(
      "Pedroni, P. (1999). Critical values for cointegration tests in heterogeneous panels with multiple regressors. Oxford Bulletin of Economics and Statistics, 61, 653-670.",
      "Pedroni, P. (2004). Panel cointegration: asymptotic and finite sample properties of pooled time series tests with an application to the PPP hypothesis. Econometric Theory, 20, 597-625.",
      "Kao, C. (1999). Spurious regression and residual-based tests for cointegration in panel data. Journal of Econometrics, 90, 1-44.",
      "Westerlund, J. (2007). Testing for error correction in panel data. Oxford Bulletin of Economics and Statistics, 69, 709-748."),
    "investment"),
  panel = M("Panel regression (pooled, fixed, random effects)", "2. Panel models", "cm_panel",
    "panel",
    list(Y, XS,
      is_("model", "Model",
        c("Choose from the tests" = "auto", "Fixed effects" = "fe",
          "Two-way fixed effects" = "twfe", "Random effects" = "re", "Pooled OLS" = "pooled")),
      is_("se", "Standard errors", SE_PANEL), SK),
    "Uses changes within units over time, or differences between them, to estimate effects.",
    "The usual first model for countries or firms over several years.",
    "Fixed effects compare each unit with itself. Look at the Hausman test for the choice.",
    "Using ordinary standard errors. They are almost always too small in panels.",
    c("Hausman, J. A. (1978). Specification tests in econometrics. Econometrica, 46, 1251-1271.",
      "Arellano, M. (1987). Computing robust standard errors for within-groups estimators. Oxford Bulletin of Economics and Statistics, 49, 431-434.",
      "Driscoll, J. C. and Kraay, A. C. (1998). Consistent covariance matrix estimation with spatially dependent panel data. Review of Economics and Statistics, 80, 549-560.",
      "Croissant, Y. and Millo, G. (2008). Panel data econometrics in R: The plm package. Journal of Statistical Software, 27(2)."),
    "investment"),
  gmm = M("Dynamic panel GMM (difference, system)", "2. Panel models", "cm_gmm", "panel",
    list(Y, XS, iv("endogenous", "Which of these are endogenous?", req = FALSE),
      is_("type", "Type",
        c("Difference (Arellano-Bond)" = "difference", "System (Blundell-Bond)" = "system")),
      is_("steps", "Steps", c("Two-step" = "twosteps", "One-step" = "onestep")),
      inn("y_lags", "Lags of the dependent variable", 1, 1, 3),
      inn("max_instrument_lag", "Deepest instrument lag", 4, 2, 10),
      ic("time_effects", "Year effects", TRUE),
      ic("collapse", "Collapse instruments (recommended)", TRUE), SK),
    "Handles a lagged dependent variable and endogenous regressors in short panels.",
    "With many units (50 or more) and few periods (under about 15).",
    "AR(2) and Hansen p-values should be above 0.05, and instruments fewer than units.",
    "Using it for 10 countries and 30 years. It needs many units.",
    c(
      "Arellano, M. and Bond, S. (1991). Some tests of specification for panel data. Review of Economic Studies, 58, 277-297.",
      "Blundell, R. and Bond, S. (1998). Initial conditions and moment restrictions in dynamic panel data models. Journal of Econometrics, 87, 115-143.",
      "Windmeijer, F. (2005). A finite sample correction for the variance of linear efficient two-step GMM estimators. Journal of Econometrics, 126, 25-51."),
    "employment"),
  pardl = M("Panel ARDL (PMG, MG, DFE, CS-ARDL)", "2. Panel models", "cm_panel_ardl", "panel",
    list(Y, XS,
      is_("estimator", "Estimator",
        c("Pooled mean group (PMG)" = "PMG", "Mean group (MG)" = "MG",
          "Dynamic fixed effects (DFE)" = "DFE", "CS-ARDL (correlated units)" = "CS-ARDL")),
      inn("p", "Lags of the dependent variable", 1, 1, 4),
      inn("q", "Lags of the other variables", 1, 0, 4),
      it("csa_lags", "Lags of cross-section averages, CS-ARDL (empty = automatic)"), SK),
    "Separates long-run and short-run effects in panels.",
    "With 20 or more periods and variables that are I(0) or I(1).",
    "The error correction term must be negative and significant. The Hausman test chooses between PMG and MG.",
    "Using PMG when units are strongly correlated. CS-ARDL is then safer.",
    c(
      "Pesaran, M. H., Shin, Y. and Smith, R. P. (1999). Pooled mean group estimation of dynamic heterogeneous panels. Journal of the American Statistical Association, 94, 621-634.",
      "Pesaran, M. H. and Smith, R. (1995). Estimating long-run relationships from dynamic heterogeneous panels. Journal of Econometrics, 68, 79-113.",
      "Chudik, A. and Pesaran, M. H. (2015). Common correlated effects estimation of heterogeneous dynamic panel data models with weakly exogenous regressors. Journal of Econometrics, 188, 393-420."),
    "investment"),
  pvar = M("Panel VAR (impulse responses, causality)", "2. Panel models", "cm_pvar", "panel",
    list(iv("vars", "Variables, in causal order", ordered = TRUE),
      inn("lags", "Lags (0 = choose by MBIC)", 1, 0, 4),
      inn("instrument_lags", "Lags used as instruments", 1, 1, 6),
      ic("time_effects", "Remove common time effects", TRUE),
      inn("horizon", "Periods to follow", 10, 3, 30),
      inn("runs", "Simulation runs for the bands", 300, 100, 2000, 100), SK),
    "Models several panel variables that affect each other.",
    "With many units and short panels, when the direction of influence is unclear.",
    "Check stability first, then causality, then the impulse responses.",
    "Using variables with unit roots in levels. The instruments are then weak.",
    c(
      "Holtz-Eakin, D., Newey, W. and Rosen, H. S. (1988). Estimating vector autoregressions with panel data. Econometrica, 56, 1371-1395.",
      "Abrigo, M. R. M. and Love, I. (2016). Estimation of panel vector autoregression in Stata. Stata Journal, 16(3), 778-804.",
      "Andrews, D. W. K. and Lu, B. (2001). Consistent model and moment selection procedures for GMM estimation with application to dynamic panel data models. Journal of Econometrics, 101, 123-164."),
    "policy"),
  mmqr = M("Panel quantile regression (MMQR)", "3. Quantile and wavelet methods", "cm_mmqr",
    "panel",
    list(Y, XS, it("taus", "Quantiles", "0.1, 0.25, 0.5, 0.75, 0.9"),
      inn("runs", "Bootstrap runs", 300, 50, 2000, 50), ic("time_effects", "Year effects"), SK),
    "Estimates effects at low, middle and high levels of the outcome, with a separate constant for each unit.",
    "When an effect may differ between, for example, low and high polluters, and unit effects matter.",
    "Compare the coefficients across quantiles. A significant scale effect means they differ.",
    "Using it with very short panels. Effects in the tails are then pulled towards the average.",
    "Machado, J. A. F. and Santos Silva, J. M. C. (2019). Quantiles via moments. Journal of Econometrics, 213(1), 145-173.",
    "investment"),
  survey = M("Survey regression (logit, probit, ordered, Tobit)", "6. Survey data", "cm_survey",
    "both",
    list(Y, iv("xvars", "Explanatory variables (numbers)", req = FALSE),
      icol("categories", "Group variables (region, education level...)", TRUE),
      is_("model", "Model", CHOICE), icol("cluster", "Cluster (village, school, household...)"),
      is_("se", "Standard errors", c("Robust" = "robust", "Ordinary" = "classic")),
      inn("limit", "Lower limit, for Tobit", 0, -1e12, 1e12, "any"), SK),
    "Explains answers such as yes/no, rankings or amounts with many zeros.",
    "With survey data, where each row is a person, household or firm.",
    "Read the average marginal effects. They are changes in probability, which odds ratios are not.",
    "Reading logit coefficients or odds ratios as changes in probability.",
    c(
      "Wooldridge, J. M. (2010). Econometric Analysis of Cross Section and Panel Data, 2nd edition. MIT Press.",
      "Hosmer, D. W., Lemeshow, S. and Sturdivant, R. X. (2013). Applied Logistic Regression, 3rd edition. Wiley.",
      "Tobin, J. (1958). Estimation of relationships for limited dependent variables. Econometrica, 26, 24-36."),
    "birthweight"),
  forecast = M("Forecasting (classical and machine learning)",
    "7. Forecasting and machine learning", "cm_forecast", "both",
    list(iv("y", "Variable to forecast", FALSE), inn("horizon", "Periods ahead", 4, 1, 60),
      iv("predictors", "Other variables whose past may help", req = FALSE),
      list(k = "checks", arg = "methods", label = "Methods", ch = FCM,
        def = setdiff(unname(FCM), c("xgb", "knn"))),
      inn("tests", "Past dates used to test the methods", 16, 4, 60),
      ic("average", "Also average the methods", TRUE), SK),
    "Lets many forecasting methods compete on your own past data and uses the best one.",
    "To predict future values of one series, or of each country or firm.",
    "Look at the accuracy table first. A method is useful only if it beats the naive forecast.",
    "Choosing a method because it is complex. For short yearly series, simple methods often win.",
    c(
      "Hyndman, R. J. and Athanasopoulos, G. (2021). Forecasting: Principles and Practice, 3rd edition. OTexts.",
      "Diebold, F. X. and Mariano, R. S. (1995). Comparing predictive accuracy. Journal of Business and Economic Statistics, 13, 253-263.",
      "Harvey, D., Leybourne, S. and Newbold, P. (1997). Testing the equality of prediction mean squared errors. International Journal of Forecasting, 13, 281-291.",
      "Makridakis, S., Spiliotis, E. and Assimakopoulos, V. (2018). Statistical and machine learning forecasting methods: concerns and ways forward. PLoS ONE, 13(3), e0194889."),
    "denmark"),
  ml = M("Machine learning prediction", "7. Forecasting and machine learning", "cm_ml", "both",
    list(iv("y", "Outcome to predict (a number, or 0/1)", FALSE),
      iv("xvars", "Predictors (numbers)", req = FALSE),
      icol("categories", "Predictors that are groups (region, sector...)", TRUE),
      list(k = "checks", arg = "methods", label = "Methods", ch = MLM,
        def = setdiff(unname(MLM), "xgb")),
      is_("split", "Keep rows aside for the final check",
        c("Automatic (recommended)" = "auto", "At random" = "random", "The latest periods" = "time",
          "Whole groups or units" = "group")),
      icol("group", "Groups that stay together"),
      inn("test_share", "Share kept aside", .25, .1, .5, .05), SK),
    "Predicts an outcome with methods that find curves and interactions by themselves.",
    "When accurate prediction is the goal, or to see which of many variables matter for prediction.",
    "Read the final check columns. They come from rows the methods never saw.",
    "Reading importance as cause and effect, or reporting accuracy on the training rows.",
    c(
      "Hastie, T., Tibshirani, R. and Friedman, J. (2009). The Elements of Statistical Learning, 2nd edition. Springer.",
      "Breiman, L. (2001). Random forests. Machine Learning, 45, 5-32.",
      "Friedman, J. H. (2001). Greedy function approximation: a gradient boosting machine. Annals of Statistics, 29, 1189-1232.",
      "Tibshirani, R. (1996). Regression shrinkage and selection via the lasso. Journal of the Royal Statistical Society B, 58, 267-288.",
      "Mullainathan, S. and Spiess, J. (2017). Machine learning: an applied econometric approach. Journal of Economic Perspectives, 31(2), 87-106."),
    "scholarship"),
  did = M("Difference-in-differences (staggered, event study)", "5. Policy evaluation", "cm_did",
    "panel",
    list(Y, iv("treat", "Treatment (0/1, turns to 1 when treated)", FALSE),
      list(k = "period", arg = "start",
        label = "First treated period, only if the variable above marks the group", opt = TRUE),
      iv("controls", "Controls", req = FALSE),
      is_("estimator", "Estimator",
        c("Callaway-Sant'Anna (recommended)" = "cs", "Two-way fixed effects" = "twfe")),
      is_("comparison", "Compare with",
        c("Never treated units" = "never", "Not yet treated units" = "notyet")),
      inn("leads", "Periods before treatment to show", 5, 1, 30),
      inn("lags", "Periods after treatment to show", 5, 0, 30), SK),
    "Compares the change in treated units with the change in untreated units.",
    "When some states, firms or countries adopt a policy and others do not, or do so later.",
    "First check that effects before treatment are near zero. Then read the average effect and how it grows over time.",
    "Using two-way fixed effects when units are treated at different times.",
    c(
      "Callaway, B. and Sant'Anna, P. H. C. (2021). Difference-in-differences with multiple time periods. Journal of Econometrics, 225(2), 200-230.",
      "Goodman-Bacon, A. (2021). Difference-in-differences with variation in treatment timing. Journal of Econometrics, 225(2), 254-277."),
    "policy"),
  did2 = M("Simple difference-in-differences (two groups, two periods)", "5. Policy evaluation",
    "cm_did_simple", "both",
    list(Y, iv("group", "Treated group (0/1)", FALSE), iv("post", "After the policy (0/1)", FALSE),
      iv("controls", "Controls", req = FALSE), SK),
    "Compares before and after, for a treated and an untreated group.",
    "With survey data collected before and after a policy.",
    "The effect is the change in the treated group minus the change in the comparison group.",
    "Ignoring that the parallel trends assumption cannot be tested with two periods.",
    "Angrist, J. D. and Pischke, J.-S. (2009). Mostly Harmless Econometrics. Princeton University Press.",
    "policy"),
  synth = M("Synthetic control (one treated unit)", "5. Policy evaluation", "cm_synth", "panel",
    list(iv("y", "Outcome", FALSE),
      list(k = "unit", arg = "unit", label = "Treated country or firm"),
      list(k = "period", arg = "start", label = "First treated period"),
      iv("predictors", "Other variables to match on", req = FALSE),
      list(k = "unit", arg = "exclude", label = "Units to leave out of the comparison",
        multi = TRUE, opt = TRUE),
      SK),
    "Builds a comparison from a weighted mix of other units.",
    "When one country or state has a reform and there are several similar units.",
    "The two lines should overlap before treatment. The gap afterwards is the effect.",
    "Trusting the effect when the lines do not match before treatment.",
    c(
      "Abadie, A., Diamond, A. and Hainmueller, J. (2010). Synthetic control methods for comparative case studies. Journal of the American Statistical Association, 105(490), 493-505.",
      "Abadie, A. (2021). Using synthetic controls: Feasibility, data requirements, and methodological aspects. Journal of Economic Literature, 59(2), 391-425."),
    "policy"),
  rdd = M("Regression discontinuity (sharp and fuzzy)", "5. Policy evaluation", "cm_rdd", "both",
    list(Y, iv("running", "Running variable (decides treatment)", FALSE),
      inn("cutoff", "Cutoff", 0, -1e12, 1e12, "any"),
      iv("treat", "Treatment received (0/1), for a fuzzy design", FALSE, req = FALSE),
      iv("controls", "Controls", req = FALSE),
      is_("order", "Regression on each side", c("Linear (recommended)" = 1, "Quadratic" = 2),
        num = TRUE),
      is_("kernel", "Weights",
        c("Triangular (recommended)" = "triangular", "Epanechnikov" = "epanechnikov",
          "Uniform" = "uniform")),
      inn("bandwidth", "Bandwidth (0 = automatic)", 0, 0, 1e12, "any"), SK),
    "Compares units just above and just below a cutoff that decides treatment.",
    "When a score, age or income limit decides who gets a programme.",
    "Look for a jump in the plot. Then read the robust p-value and the manipulation test.",
    "Using a high-order polynomial on all the data, or ignoring signs that people manipulated their score.",
    c(
      "Calonico, S., Cattaneo, M. D. and Titiunik, R. (2014). Robust nonparametric confidence intervals for regression-discontinuity designs. Econometrica, 82(6), 2295-2326.",
      "Cattaneo, M. D., Jansson, M. and Ma, X. (2020). Simple local polynomial density estimators. Journal of the American Statistical Association, 115(531), 1449-1455."),
    "scholarship"))
method_choices <- function(panel) {
  z <- METHODS[
    vapply(METHODS, function(m) m$data %in% c("both", if (panel) "panel" else "ts"), TRUE)]
  g <- vapply(z, `[[`, "", "group")
  lapply(split(names(z), g),
    function(n) setNames(as.list(n), vapply(METHODS[n], `[[`, "", "label")))
}
method_of <- function(fn) names(METHODS)[match(fn, vapply(METHODS, `[[`, "", "fn"))]

#' Run any method by name and return a standard result
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param fn Name of a DJiTMetrics function.
#' @param args List of its arguments.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_run(dk, "cm_ols", list(y = "LRM", xvars = "LRY"))
#' @export
cm_run <- function(x, fn, args) {
  if (!fn %in% vapply(METHODS, `[[`, "", "fn")) stop2("Unknown method.")
  r <- as_result(do.call(fn, c(list(x), args)))
  r$fn <- fn
  r$args <- args
  r$method <- method_of(fn)
  r$engine <- engine_of(r$method, args)
  r
}

# ---- method adviser -----------------------------------------------------------
GOALS <- c("Effect of some variables on another" = "effect",
  "Long-run and short-run relationship" = "longrun",
  "Different effects of rises and falls" = "asym", "Direction of causality" = "cause",
  "Effects at low, middle and high levels" = "dist",
  "Spillovers between markets or variables" = "spill", "Volatility and risk" = "vol",
  "Impact of a policy or programme" = "policy", "Impact of an event or announcement" = "event",
  "Co-movement over time and cycles" = "cycle", "Forecast future values" = "forecast",
  "Predict an outcome from many variables" = "predict")

#' Suggest suitable methods for the data and the research question
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param goal Aim of the study: "effect", "dynamic", "cause", "tails", "spill", "vol", "forecast" and
#'   similar.
#' @return A list with the tests run and the suggested methods, with reasons.
#' @export
cm_advise <- function(x, y, xvars = character(), goal = "effect") {
  if (!goal %in% GOALS) stop2("Unknown goal.")
  need_num(x, c(y, xvars))
  v <- c(y, xvars)
  pan <- is_panel(x)
  facts <- list()
  fa <- function(a, b, c) facts[[length(facts) + 1]] <<- data.frame(Check = a, Finding = b,
    Meaning = c)
  rec <- list()
  add <- function(m, why, level = "Good choice") rec[[length(rec) + 1]] <<- data.frame(id = m,
    Method = METHODS[[m]]$label, Fit = level, Why = why)
  gp <- vapply(v,
    function(q) if (pan) any(apply(as_wide(x, q), 2, function(z) runs_na(z)$inner > 0)) else
      runs_na(x$data[[q]])$inner > 0,
    TRUE)
  n <- sum(complete.cases(x$data[v]))
  if (any(gp)) fa("Gaps", paste(v[gp], collapse = ", "),
    "Fill the gaps on tab 3 first. The tests below may be incomplete.")
  if (goal %in% c("forecast", "predict")) {
    if (goal == "forecast") {
      if (is.null(x$time)) stop2("Forecasting needs a time column. Choose it on tab 1.")
      TT <- n_periods(x)
      fa("Length", paste(TT, "periods"),
        if (TT < 60) "Short: simple methods often forecast best." else
          "Long enough to compare simple and machine learning methods.")
      add("forecast", "Compares classical and machine learning methods on your own past data.",
        "Best fit")
      if (!pan) add("var",
        "Forecasts are not its purpose, but it shows how the variables affect each other.",
        "Possible")
    } else {
      fa("Rows", paste(n, "complete rows"),
        if (n < 200) "Few rows for machine learning. A simple regression may predict as well." else
          "Enough rows to compare the methods.")
      add("ml",
        "Compares regression, lasso, trees, forests, boosting and others on rows they have not seen.",
        "Best fit")
      add(if (pan) "panel" else if (is.null(x$time)) "survey" else "ols",
        "Use this to explain the outcome, rather than predict it.", "Good choice")
    }
    R <- do.call(rbind, rec)
    rownames(R) <- NULL
    return(list(facts = do.call(rbind, facts), methods = R))
  }
  if (is.null(x$time) && !pan) {
    u <- sort(unique(stats::na.omit(x$data[[y]])))
    fa("Type of data", paste(n, "complete rows, no time column"),
      "Each row is a separate person, household or firm.")
    bin <- identical(as.numeric(u), c(0, 1))
    rk <- !bin && length(u) <= 10 && all(u %% 1 == 0)
    fa("Dependent variable",
      if (bin) "Yes/no (0 and 1)" else if (rk) paste(length(u), "whole-number values") else
        "Many values",
      if (bin) "Logit or probit." else if (rk) "Ordered model if the values are ranked." else
        "Linear regression.")
    z0 <- mean(x$data[[y]] == min(u), na.rm = TRUE)
    if (!bin && !rk && z0 > .15) fa("Values at the limit",
      paste0(round(100 * z0), "% of rows have the lowest value"), "Consider Tobit.")
    if (goal == "policy") {
      add("rdd", "Use this if a score, age or income limit decides who is treated.", "Best fit")
      add("did2", "Use this if you have a treated and an untreated group, before and after.",
        "Good choice")
      add("survey", "Compares groups, but shows an association, not a proven effect.", "Possible")
    } else if (goal == "dist") {
      add("quantile", "Shows effects across the distribution.", "Best fit")
      add("survey", "Gives the average effect, for comparison.")
    } else {
      add("survey",
        if (bin) "The answer is yes or no: choose logit or probit." else if (rk) "Choose an ordered model if the values are ranked." else
          if (z0 > .15) "Choose Tobit, because many rows are at the lowest value." else
          "Choose linear regression with robust or clustered errors.",
        "Best fit")
      add("iv", "Use if an explanatory variable is also affected by the dependent variable.",
        "Possible")
      if (!goal %in% c("effect", "longrun", "asym")) fa("Research question",
        names(GOALS)[GOALS == goal],
        "This question needs data over time. With one survey you can study differences between people.")
    }
    R <- do.call(rbind, rec)
    rownames(R) <- NULL
    return(list(facts = do.call(rbind, facts), methods = R))
  }
  ord <- setNames(rep(NA_character_, length(v)), v)
  if (is.null(x$time) || goal == "policy") NULL else if (!pan) {
    for (q in v) ord[q] <- tryCatch(
      {
        z <- x$data[[q]]
        suppressWarnings(cm_unit_roots(x, q,
          trend = isTRUE(abs(cor(z, seq_along(z), use = "complete.obs")) > .8))$verdict$Conclusion)
      },
      error = function(e) NA_character_)
  } else {
    r <- tryCatch(cm_panel_unit_roots(x, v)$raw$verdict, error = function(e) NULL)
    if (!is.null(r)) ord[r$Variable] <- r$Conclusion
  }
  o <- ord[!is.na(ord)]
  if (length(o)) fa("Stationarity", paste(names(o), o, sep = ": ", collapse = "; "),
    if (any(o == "I(2) or higher")) "Some variables may be I(2). Difference them or use growth rates." else
      if (all(o == "I(0)")) "All stationary: ordinary regressions are safe." else if (
        all(o == "I(1)")) "All I(1): test for cointegration." else
      "A mix of I(0) and I(1): ARDL methods fit.")
  s0 <- length(o) && all(o == "I(0)")
  s1 <- length(o) == length(v) && all(o == "I(1)")
  i2 <- any(o == "I(2) or higher")
  diffs <- !s0
  if (pan) {
    N <- length(units_of(x))
    TT <- n_periods(x)
    fa("Panel size", paste0(N, " units, ", TT, " periods, ", n, " complete rows"),
      if (N > 3 * TT) "Many units, few periods: fixed effects or GMM." else if (TT >= 20) "Long panel: panel ARDL methods are possible." else
        "Medium panel: fixed effects with robust standard errors.")
    dep <- tryCatch(cm_dependence(x, y, xvars), error = function(e) NULL)
    cd <- !is.null(dep) && dep$raw$cd$p[1] < .05
    het <- !is.null(dep$raw$delta) && 2 * stats::pnorm(-abs(dep$raw$delta[2])) < .05
    if (!is.null(dep)) {
      fa("Do units affect each other?", if (cd) "Yes" else "No sign of it",
        if (cd) "Use Driscoll-Kraay errors or CS-ARDL." else "Clustered standard errors are fine.")
      if (!is.null(dep$raw$delta)) fa("Same slopes in all units?", if (het) "No" else "Yes",
        if (het) "Mean group or CS-ARDL methods." else "Pooled methods are fine.")
    }
    if (goal %in% c("longrun", "asym") && TT >= 20 && !i2) {
      add("pardl",
        if (cd) "Long panel with correlated units. Choose the CS-ARDL estimator." else if (het) "Long panel with different slopes. Choose MG, and compare with PMG." else
          "Long panel. Start with PMG and let the Hausman test decide against MG.",
        "Best fit")
      if (goal == "asym") add("panel",
        "For asymmetry, create rising and falling parts on tab 2 (Transform) and add both.",
        "Possible")
    } else if (goal == "dist") {
      add("mmqr",
        if (TT < 20) "Keeps unit effects, but tail estimates are pulled to the average in short panels." else
          "Keeps unit effects and shows effects across the distribution.",
        "Best fit")
      add("quantile", "A simpler alternative, for comparison.")
    } else if (goal %in% c("effect", "longrun", "asym")) {
      if (N >= 50 && TT <= 15) add("gmm",
        "Many units and few periods: suitable if the past of the dependent variable matters or regressors are endogenous.",
        if (goal == "effect") "Good choice" else "Best fit")
      add("panel",
        paste0("Start here. Use ", if (cd && TT >= 20) "Driscoll-Kraay" else "clustered",
          " standard errors."),
        if (goal == "effect") "Best fit" else "Good choice")
      if (TT >= 20 && !i2 && goal == "effect") add("pardl",
        "The panel is long enough to separate long-run from short-run effects.")
    }
    if (goal == "policy") {
      add("did", "Compares units that adopt a policy with those that do not, or do so later.",
        "Best fit")
      add("synth", "Use this if only one or a few units are treated.",
        if (TT >= 15) "Good choice" else "Possible")
      add("rdd", "Use this if a score or limit decides who is treated.", "Possible")
    }
    if (goal %in% c("cause", "spill")) {
      add("pvar",
        if (N < 30) "Works best with many units, so treat the results with care." else
          if (length(o) && !s0) "Shows causality and impulse responses. Use growth rates, because some variables may have unit roots." else
          "Shows causality and impulse responses.",
        if (N < 30) "Possible" else "Best fit")
      if (length(xvars)) add("localproj",
        "Follows the effect of one variable on another over time.")
    }
    if (goal == "longrun" && TT >= 15 && !s0) add("panelcoint",
      "Report this before a long-run model.", "Do first")
    if (goal %in% c("vol", "event", "cycle")) fa("Research question", names(GOALS)[GOALS == goal],
      "DJiTMetrics does this for single series only. Keep one unit on tab 2, or load one column per unit.")
    if (goal != "policy") add("dependence", "Report this before the main model.", "Do first")
    if (TT >= 10 && goal != "policy") add("panelur", "Report this before the main model.",
      "Do first")
  } else {
    fa("Sample size", paste(n, "complete periods"),
      if (n < 30) "Very small: use few variables and lags." else if (n < 80) "Small: use small-sample critical values where offered." else
        "Adequate for most methods.")
    if (goal == "effect") {
      if (s0) {
        add("ols", "All variables are stationary.", "Best fit")
        add("iv", "Use if an explanatory variable is also affected by the dependent variable.",
          "Possible")
      } else if (i2) add("ols", "Only after differencing the I(2) variables.", "Possible") else {
        add("ardl",
          "Handles variables with unit roots and gives both long-run and short-run effects.",
          "Best fit")
        add("ols", "Only with differenced variables, because levels risk spurious results.",
          "Possible")
      }
    }
    if (goal == "longrun") if (i2) add("ols",
      "No long-run method here allows I(2) variables. Use growth rates in a regression.",
      "Possible") else {
      if (!s0) add("ardl",
        if (s1) "Works with I(1) variables, and well in small samples." else
          "Works with a mix of I(0) and I(1) variables.",
        if (s1 && n >= 80) "Good choice" else "Best fit")
      if (s1) add("johansen", "All variables are I(1), and it allows several relationships.",
        if (n >= 80) "Best fit" else "Possible")
      if (s0) add("ols", "All variables are stationary, so there is no cointegration to test.",
        "Best fit")
    }
    if (goal == "asym") {
      if (!i2) add("nardl", "Tests whether rises and falls have different effects.", "Best fit") else
        add("ols", "NARDL does not allow I(2) variables. Use growth rates.", "Possible")
      add("ardl", "Estimate this too, as the symmetric benchmark.")
    }
    if (goal == "policy") {
      add("rdd", "Use this if a score, age or income limit decides who is treated.", "Best fit")
      add("did2", "Use this if you have a treated and an untreated group, before and after.",
        "Good choice")
      if (!is.null(x$time)) add("breaks",
        "With one series only, test whether it changes at the policy date. This is weaker evidence.",
        "Possible")
    }
    if (goal == "cause") {
      add("tvgranger",
        if (n < 80) "Shows when causality appears, but needs a longer sample." else
          "Shows when causality appears and disappears.",
        if (n < 80) "Possible" else "Good choice")
      add("granger",
        if (s0) "All variables are stationary: either test works." else
          "Choose Toda-Yamamoto, which works with unit roots.",
        "Best fit")
      if (s0) {
        add("var", "Adds impulse responses and variance decomposition.")
        add("localproj", "A flexible alternative for impulse responses.", "Possible")
      } else if (s1) add("johansen", "The VECM shows which variables adjust in the long run.")
    }
    if (goal == "dist") {
      add("quantile",
        if (diffs) "Use differences or returns, because some variables have unit roots." else
          "Shows effects across the distribution.",
        "Best fit")
      add("qq",
        if (n < 200) "Needs a longer sample to be reliable." else
          "Adds the quantiles of the explanatory variable.",
        if (n < 200) "Possible" else "Good choice")
    }
    if (goal == "spill") {
      add("connect",
        paste0(if (diffs) "Use returns or differences. " else "",
          if (n >= 200) "The sample is long enough for time-varying results." else
            "The sample is short, so choose the static version."),
        "Best fit")
      add("connectq",
        if (n < 300) "Needs a longer sample for extreme quantiles." else
          "Compares calm and extreme conditions.",
        if (n < 300) "Possible" else "Good choice")
      if (n >= 200) {
        add("connectf", "Separates short-lived and lasting spillovers.")
        add("connecta", "Compares good and bad news.", "Possible")
      }
      add("var", "Shows how a single shock spreads.")
      if (n >= 200) add("dcc", "Adds correlations over time and hedge ratios.")
    }
    if (goal == "vol") add("garch",
      paste0(if (n < 500) "Your sample is short for GARCH, so expect imprecise results. " else "",
        if (diffs) "Use returns, not prices." else ""),
      if (n < 200) "Possible" else "Best fit")
    if (goal == "event") add("event",
      if (n < 150) "Needs about 150 or more periods of returns." else
        "Use daily returns and a clear event date.",
      if (n < 150) "Possible" else "Best fit")
    if (goal == "cycle") add("wavelet",
      if (n < 100) "Works, but long cycles need a longer sample." else
        "Shows co-movement by time and cycle length.",
      "Best fit")
    if (!goal %in% c("event", "vol", "policy")) add("unitroot",
      "Report this before the main model.", "Do first")
    if (n >= 40 && !goal %in% c("event", "vol", "cycle", "policy")) add("breaks",
      "Check for crises or policy changes.", "Do first")
  }
  R <- do.call(rbind, rec)
  R <- R[order(match(R$Fit, c("Best fit", "Good choice", "Possible", "Do first")),
    match(R$id, c("dependence", "panelur", "unitroot", "breaks", "panelcoint"), 0)),]
  rownames(R) <- NULL
  list(facts = do.call(rbind, facts), methods = R)
}

# ---- robustness ----------------------------------------------------------------
ROBUST <- list(
  cm_survey = list("Probit" = list(model = "probit"), "Logit" = list(model = "logit"),
    "Linear" = list(model = "linear"), "Ordered probit" = list(model = "oprobit"),
    "Ordered logit" = list(model = "ologit")),
  cm_mmqr = list("With year effects" = list(time_effects = TRUE)),
  cm_local_projections = list("One lag" = list(lags = 1), "Four lags" = list(lags = 4)),
  cm_did = list("Not yet treated comparison" = list(comparison = "notyet"),
    "Two-way fixed effects" = list(estimator = "twfe"),
    "Without controls" = list(controls = character())),
  cm_rdd = list("Uniform weights" = list(kernel = "uniform"), "Quadratic" = list(order = 2),
    "Without controls" = list(controls = character())),
  cm_ols = list("White standard errors" = list(se = "HC1"),
    "Ordinary standard errors" = list(se = "classic"), "With a time trend" = list(trend = TRUE)),
  cm_iv = list("Newey-West standard errors" = list(se = "HAC")),
  cm_ardl = list("Lags by AIC" = list(criterion = "AIC", order = NULL),
    "Lags by HQ" = list(criterion = "HQ", order = NULL), "With a trend" = list(case = 5)),
  cm_nardl = list("Lags by AIC" = list(criterion = "AIC"), "Lags by HQ" = list(criterion = "HQ"),
    "With a trend" = list(case = 5)),
  cm_quantile = list("Low quantile (0.25)" = list(taus = .25),
    "High quantile (0.75)" = list(taus = .75)),
  cm_garch = list("GARCH" = list(model = "garch"), "GJR" = list(model = "gjr"),
    "Normal errors" = list(dist = "normal")),
  cm_event_study = list("Window -1 to 1" = list(window = c(-1, 1)),
    "Window -10 to 10" = list(window = c(-10, 10)), "Mean-adjusted" = list(model = "mean")),
  cm_panel = list("Fixed effects" = list(model = "fe"),
    "Two-way fixed effects" = list(model = "twfe"), "Random effects" = list(model = "re"),
    "Driscoll-Kraay errors" = list(se = "dk")),
  cm_gmm = list("One-step" = list(steps = "onestep"), "System GMM" = list(type = "system"),
    "Fewer instrument lags" = list(max_instrument_lag = 3),
    "More instrument lags" = list(max_instrument_lag = 6)),
  cm_panel_ardl = list("PMG" = list(estimator = "PMG"), "MG" = list(estimator = "MG"),
    "DFE" = list(estimator = "DFE"), "CS-ARDL" = list(estimator = "CS-ARDL")))
winsor <- function(x, v) {
  q <- quantile(x$data[[v]], c(.01, .99), na.rm = TRUE)
  x$data[[v]] <- pmin(pmax(x$data[[v]], q[1]), q[2])
  x
}

#' Re-estimate a result with other samples, lags and options
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param r A result from \code{\link{cm_run}}.
#' @return A \code{cm_result} object with the estimates under other choices.
#' @export
cm_robustness <- function(x, r) {
  if (is.null(r$fn) || is.null(ROBUST[[r$fn]])) stop2(
    "There is no robustness check for this method.")
  a <- r$args
  S <- list("Main result" = list(x, a))
  same <- function(b) isTRUE(all.equal(b[order(names(b))], a[order(names(a))]))
  alt <- ROBUST[[r$fn]]
  for (n in names(alt)) {
    b <- utils::modifyList(a, alt[[n]])
    if (
      !is.null(r$raw$model) && is.character(r$raw$model) && identical(alt[[n]]$model, r$raw$model)) next
    if (!same(b)) S[[n]] <- list(x, b)
  }
  if (r$fn != "cm_event_study" && !is.null(x$time)) {
    l <- period_labels(x)
    TT <- length(l)
    k <- max(1, round(TT * .1))
    S[["Without the first 10%"]] <- list(cm_sample(x, l[k + 1], l[TT]), a)
    S[["Without the last 10%"]] <- list(cm_sample(x, l[1], l[TT - k]), a)
    if (r$fn %in% c("cm_ols", "cm_panel", "cm_quantile", "cm_garch", "cm_iv")) {
      vs <- unlist(a[names(a) %in% c("y", "xvars", "endogenous", "exogenous", "instruments")])
      w <- x
      for (v in vs) w <- winsor(w, v)
      S[["Extreme values capped (1%, 99%)"]] <- list(w, a)
    }
  }
  R <- lapply(S,
    function(s) tryCatch(cm_run(s[[1]], r$fn, s[[2]]), error = function(e) conditionMessage(e)))
  bad <- vapply(R, is.character, TRUE)
  G <- R[!bad]
  m0 <- if (length(G)) G[[1]]$coefs
  dup <- vapply(seq_along(G), function(i) i > 1 && isTRUE(all.equal(G[[i]]$coefs, m0)), TRUE)
  same0 <- names(G)[dup]
  G <- G[!dup]
  if (length(G) < 2) stop2(if (any(bad)) paste0(
    "The alternative versions could not be estimated: ", R[bad][[1]]) else
      "All alternative versions gave the same model, so there is nothing to compare.")
  C <- compare_table(G)
  main <- G[[1]]$coefs
  key <- setdiff(main$Term[!is.na(main$p_value)], c("Constant", "Omega", "Mean constant"))
  key <- utils::head(key, 6)
  D <- do.call(rbind,
    lapply(names(G), function(n) {
      z <- G[[n]]$coefs
      z <- z[z$Term %in% key,]
      if (nrow(z)) data.frame(v = n, z[c("Term", "Coefficient", "Std_error", "p_value")])
    }))
  D$v <- factor(D$v, rev(names(G)))
  D$Term <- factor(D$Term, key)
  ver <- vapply(key,
    function(k) {
      z <- D[D$Term == k,]
      m <- z[z$v == names(G)[1],]
      if (!nrow(m)) return("")
      s <- sum(sign(z$Coefficient) == sign(m$Coefficient))
      sg <- sum(z$p_value < .05 & sign(z$Coefficient) == sign(m$Coefficient), na.rm = TRUE)
      paste0(k, ": same sign in ", s, " of ", nrow(z),
        " versions, and significant at 5% with that sign in ", sg, ".")
    },
    "")
  g <- ggplot2::ggplot(D, ggplot2::aes(.data$Coefficient, .data$v, colour = .data$v == names(G)[1])) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = .4) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$Coefficient - 1.96 * .data$Std_error,
        xend = .data$Coefficient + 1.96 * .data$Std_error, yend = .data$v),
      linewidth = .8, na.rm = TRUE) + ggplot2::geom_point(size = 2.4) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = PAL[2], `FALSE` = PAL[1]), guide = "none") +
    ggplot2::facet_wrap(~Term, scales = "free_x", ncol = min(3, length(key))) + theme_cm(11) +
    ggplot2::labs(x = "Coefficient with 95% interval", y = NULL)
  out <- new_result(paste("Robustness of:", r$title),
    c(unname(ver[ver != ""]),
      if (length(same0)) paste0(
        "These choices led to exactly the same model and are not counted: ",
        paste(same0, collapse = ", "), ".")),
    if (any(bad)) paste0("Could not be estimated: ",
      paste0(names(R)[bad], " (", unlist(R[bad]), ")", collapse = "; ")),
    list("Results under other choices" = C), list("Coefficients under other choices" = g), y = r$y,
    sample = r$sample)
  out$fn <- "cm_robustness"
  out$method <- r$method
  out
}

# ---- side-by-side tables and LaTeX ----------------------------------------------
STAR_RULES <- list(econ = c(.01, .05, .1), strict = c(.001, .01, .05), none = numeric())
star_by <- function(p, rule) {
  r <- STAR_RULES[[rule]]
  if (!length(r)) return(rep("", length(p)))
  ifelse(is.na(p), "", ifelse(p < r[1], "***", ifelse(p < r[2], "**", ifelse(p < r[3], "*", ""))))
}
star_text <- function(rule) if (rule == "econ") STAR_NOTE else if (rule == "strict") "***, ** and * mark significance at 0.1%, 1% and 5%." else
  NULL
compare_table <- function(L, digits = 4, show = "se", stars = "econ", drop = character(),
  labels = NULL, depvar = FALSE, constant = TRUE, marginal = FALSE) {
  L <- Filter(function(r) !is.null(r$coefs) && nrow(r$coefs), L)
  if (!length(L)) stop2("None of these results has coefficients to compare.")
  mg <- FALSE
  if (marginal) L <- lapply(L, function(r) {
    a <- r$raw$ame
    if (!is.null(a)) {
      mg <<- TRUE
      if (length(unique(a$Outcome)) > 1) a <- a[a$Outcome == utils::tail(unique(a$Outcome), 1),]
      r$coefs <- a[names(a) != "Outcome"]
    }
    r
  })
  tm <- unique(unlist(lapply(L, function(r) r$coefs$Term)))
  lr <- grepl("^LR: ", tm)
  co <- tm %in% c("Constant", "Mean constant")
  tm <- c(tm[lr], tm[!lr & !co], if (constant) tm[co])
  lr <- any(lr)
  tm <- setdiff(tm, drop)
  if (!length(tm)) stop2("No coefficient is left to show.")
  two <- show != "none"
  f <- function(z) num(z, digits)
  ln <- tm
  if (length(labels)) {
    for (v in names(labels)) ln <- ifelse(ln == v, labels[[v]],
      ifelse(ln == paste0("LR: ", v), paste0("LR: ", labels[[v]]), ln))
  }
  D <- data.frame(Variable = if (two) as.vector(rbind(ln, "")) else ln, check.names = FALSE)
  for (i in seq_along(L)) {
    z <- L[[i]]$coefs
    j <- match(tm, z$Term)
    a <- ifelse(is.na(j), "", paste0(f(z$Coefficient[j]), star_by(z$p_value[j], stars)))
    b <- switch(show, se = paste0("(", f(z$Std_error[j]), ")"),
      t = paste0("(", num(z$Coefficient[j] / z$Std_error[j], 2), ")"),
      p = paste0("(", num(z$p_value[j], 3), ")"),
      ci = paste0("[", f(z$Coefficient[j] - 1.96 * z$Std_error[j]), ", ",
        f(z$Coefficient[j] + 1.96 * z$Std_error[j]), "]"),
      none = NULL)
    if (two) b[is.na(j) | is.na(z$Std_error[j])] <- ""
    D[[names(L)[i]]] <- if (two) as.vector(rbind(a, b)) else a
  }
  sn <- unique(unlist(lapply(L, function(r) names(r$stats))))
  for (s in sn) {
    v <- vapply(L,
      function(r) {
        q <- r$stats[s]
        if (is.null(r$stats) || is.na(q)) "" else if (q %% 1 == 0) as.character(q) else num(q)
      },
      "")
    D <- rbind(D, setNames(data.frame(s, t(v), check.names = FALSE), names(D)))
  }
  if (depvar) {
    v <- vapply(L,
      function(r) if (is.null(r$y)) "" else {
        q <- r$y
        if (q %in% names(labels)) labels[[q]] else q
      },
      "")
    D <- rbind(setNames(data.frame("Dependent variable", t(v), check.names = FALSE), names(D)), D)
  }
  tbl(D,
    paste(
      c(
        c(se = "Standard errors in parentheses.", t = "t-statistics in parentheses.",
          p = "p-values in parentheses.", ci = "95% confidence intervals in brackets.", none = NA)[[
            show]],
        star_text(stars), if (lr) "LR marks long-run coefficients.",
        if (mg) "Average marginal effects are shown for the logit, probit, ordered and Tobit models.") |>
        (\(z) z[!is.na(z)])(),
      collapse = " "))
}

#' Put several results side by side, as in a journal table
#' @param ... Two or more results.
#' @param digits Number of decimals.
#' @param show What to show under the coefficients.
#' @param stars Rule for significance stars.
#' @param drop Terms to leave out.
#' @param labels Named vector with labels for the terms.
#' @param depvar Show the name of the dependent variable?
#' @param constant Show the constant?
#' @param marginal Show marginal effects where available?
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' a <- cm_run(dk, "cm_ols", list(y = "LRM", xvars = "LRY"))
#' b <- cm_run(dk, "cm_ols", list(y = "LRM", xvars = c("LRY", "IBO")))
#' cm_compare(a, b)
#' @export
cm_compare <- function(..., digits = 4, show = c("se", "t", "p", "ci", "none"),
  stars = c("econ", "strict", "none"), drop = character(), labels = NULL, depvar = FALSE,
  constant = TRUE, marginal = FALSE) {
  show <- match.arg(show)
  stars <- match.arg(stars)
  L <- list(...)
  if (length(L) == 1 && is.list(L[[1]]) && !inherits(L[[1]], "cm_result")) L <- L[[1]]
  if (is.null(names(L))) names(L) <- paste0("(", seq_along(L), ")")
  r <- new_result("Comparison of models", character(),
    tables = list("Models side by side" = compare_table(L, digits, show, stars, drop, labels,
      depvar, constant, marginal)))
  r$fn <- "cm_compare"
  r
}

tex <- function(s) {
  s <- as.character(s)
  s[is.na(s)] <- ""
  s <- gsub("([&%$#_{}])", "\\\\\\1", s)
  s <- gsub("<", "$<$", s, fixed = TRUE)
  s <- gsub("^-([0-9])", "$-$\\1", s)
  gsub("(\\*+)$", "$^{\\1}$", s)
}
latex_table <- function(t, cap, id) {
  d <- t$data
  c(paste0("\\begin{table}[htbp]\\centering\\small"),
    paste0("\\caption{", tex(cap), "}\\label{tab:", id, "}"), "\\begin{threeparttable}",
    paste0("\\begin{tabular}{l", strrep("r", ncol(d) - 1), "}"), "\\toprule",
    paste0(paste(tex(trimws(names(d))), collapse = " & "), " \\\\"), "\\midrule",
    apply(d, 1, function(r) paste0(paste(tex(r), collapse = " & "), " \\\\")), "\\bottomrule",
    "\\end{tabular}",
    if (!is.null(t$note)) c("\\begin{tablenotes}\\footnotesize",
      paste("\\item",
        gsub("\\*\\*\\*, \\*\\* and \\*", "$^{***}$, $^{**}$ and $^{*}$", tex(t$note))),
      "\\end{tablenotes}"),
    "\\end{threeparttable}", "\\end{table}", "")
}

#' Write all tables as LaTeX
#' @param results A list of results.
#' @param file Path of the LaTeX file to write.
#' @return The path of the file, invisibly.
#' @export
cm_latex <- function(results, file) {
  if (inherits(results, "cm_result")) results <- list(results)
  i <- 0
  o <- c("% Tables from DJiTMetrics. Add to your preamble: \\usepackage{booktabs,threeparttable}",
    "")
  for (r in results) for (n in names(r$tables)) {
    i <- i + 1
    o <- c(o, latex_table(r$tables[[n]], paste0(r$title, ": ", n), i))
  }
  writeLines(o, file, useBytes = TRUE)
  invisible(file)
}

# ---- saved projects --------------------------------------------------------------
#' Save or open a DJiTMetrics project
#' @param file Path of the project file.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param results A list of results.
#' @param code Lines of R code that repeat the work.
#' @param n Number of results so far.
#' @return The path of the file, invisibly.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' f <- tempfile(fileext = ".cmproj")
#' cm_save_project(f, dk)
#' cm_open_project(f)
#' @export
cm_save_project <- function(file, x, results = list(), code = character(), n = length(results)) {
  saveRDS(
    list(format = "djitmetrics-project",
      version = as.character(utils::packageVersion("DJiTMetrics")), saved = Sys.time(), x = x,
      results = results, code = code, n = n),
    file)
  invisible(file)
}

#' Open a saved project
#'
#' Open project files only from people you trust.
#' @param file Path of a project file.
#' @return A list with the data, results and code of the project.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' f <- tempfile(fileext = ".cmproj")
#' cm_save_project(f, dk)
#' names(cm_open_project(f))
#' @export
cm_open_project <- function(file) {
  p <- tryCatch(suppressWarnings(readRDS(file)), error = function(e) NULL)
  if (!is.list(p) || !isTRUE(p$format %in% c("djitmetrics-project", "clickmetrics-project")) || !inherits(p$x, "cm_data")) stop2(
    "This is not a DJiTMetrics project file.")
  p
}
consent_path <- function() file.path(tools::R_user_dir("DJiTMetrics", "data"), "keep_session.txt")
autosave_path <- function() file.path(tools::R_user_dir("DJiTMetrics", "data"),
  "last_session.cmproj")
