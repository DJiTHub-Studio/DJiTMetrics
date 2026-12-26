# ---------------------------------------------------------------------------
# Which R packages do the calculations, and what happens when an optional one
# is not installed
# ---------------------------------------------------------------------------

# Packages that serve one feature only. They are optional (Suggests).
OPTIONAL <- list("Difference-in-differences" = "did", "Synthetic control" = "Synth",
  "Regression discontinuity" = c("rdrobust", "rddensity"),
  "Connectedness" = c("ConnectednessApproach", "zoo"), "GARCH models" = "rugarch",
  "DCC-GARCH" = c("rugarch", "rmgarch"), "Westerlund cointegration tests" = "Westerlund",
  "Tobit" = "survival",
  "Forecasting and machine learning" = c("glmnet", "ranger", "gbm", "e1071", "nnet", "rpart",
    "xgboost"),
  "Stata, SPSS and SAS files" = "haven", "Excel download" = "writexl")
optional_packages <- function() unique(unlist(OPTIONAL, use.names = FALSE))
is_installed <- function(p) vapply(p, requireNamespace, TRUE, quietly = TRUE)

# Stops with a condition that the window recognises, so it can offer to install
need_pkg <- function(pkgs, feature) {
  miss <- pkgs[!is_installed(pkgs)]
  if (!length(miss)) return(invisible(TRUE))
  text <- paste0(feature, ": the R package", if (length(miss) > 1) "s", " ",
    paste(miss, collapse = ", "), if (length(miss) > 1) " are" else " is",
    " not installed. To install, run cm_install_packages(",
    if (length(miss) > 1) "c(", paste0("\"", miss, "\"", collapse = ", "), if (length(miss) > 1) ")", ").")
  stop(structure(class = c("cm_missing_package", "error", "condition"),
    list(message = text, call = NULL, packages = miss, feature = feature)))
}

#' Install optional packages
#'
#' Some features use a package that is not installed together with DJiTMetrics.
#' This function installs software: it calls \code{\link[utils]{install.packages}} for the
#' packages you name, and asks first. No other function installs anything. In the window,
#' DJiTMetrics always asks before it installs a package.
#' @param packages Names of the packages, by default all optional packages that are not
#'   installed yet.
#' @param ask Ask for confirmation first. In a session that is not interactive, nothing is
#'   installed unless \code{ask = FALSE}.
#' @return The names of the packages that are still missing, invisibly.
#' @examples
#' # With no names, nothing is installed
#' cm_install_packages(character())
#' @export
cm_install_packages <- function(packages = optional_packages(), ask = TRUE) {
  packages <- packages[!is_installed(packages)]
  if (!length(packages)) {
    message("Nothing to install.")
    return(invisible(character()))
  }
  if (ask) {
    if (!interactive()) stop2("Use ask = FALSE to install packages without a question.")
    question <- paste0("Install ", paste(packages, collapse = ", "), "?")
    if (!isTRUE(utils::askYesNo(question))) return(invisible(packages))
  }
  repos <- getOption("repos")
  if (is.null(repos) || identical(unname(repos["CRAN"]), "@CRAN@")) repos <- c(
    CRAN = "https://cloud.r-project.org")
  utils::install.packages(packages, repos = repos)
  invisible(packages[!is_installed(packages)])
}

# Which packages do the main calculation of each method. "own" marks code
# written for DJiTMetrics because no suitable package was found.
ENGINES <- list(unitroot = "urca", breaks = c("urca", "strucchange"), granger = "vars",
  tvgranger = "own", ols = c("sandwich", "lmtest"), iv = "sandwich", localproj = "sandwich",
  ardl = "ARDL", nardl = "ARDL", var = "vars", johansen = c("urca", "vars"), quantile = "quantreg",
  qq = "quantreg", mmqr = "own", wavelet = "own", garch = "rugarch", dcc = c("rmgarch", "rugarch"),
  event = "own", connect = "ConnectednessApproach", connectv = "ConnectednessApproach",
  connectq = c("quantreg", "ConnectednessApproach"), connectf = "ConnectednessApproach",
  connecta = "ConnectednessApproach", connectr = "ConnectednessApproach", dependence = "plm",
  panelur = "plm", panelcoint = c("Westerlund", "own"), panel = "plm", gmm = "plm", pardl = "own",
  pvar = "own", did = c("did", "plm"), did2 = "sandwich", synth = "Synth",
  rdd = c("rdrobust", "rddensity"), forecast = "forecast", ml = character(), survey = character())
engine_of <- function(method, args = list()) {
  e <- ENGINES[[method]]
  if (is.null(e)) return(character())
  if (method == "did" && identical(args$estimator, "twfe")) e <- "plm"
  if (method == "panelcoint" && !is.null(args$tests)) {
    e <- c(if ("Westerlund" %in% args$tests) "Westerlund", "own")
  }
  if (method == "connectv") {
    m <- CONN_VERSIONS[[if (is.null(args$version)) "acg2020" else args$version]]$model
    e <- c(e, c(QVAR = "quantreg", "DCC-GARCH" = "rmgarch")[m])
    e <- unname(e[!is.na(e)])
  }
  if (method == "survey") {
    e <- switch(if (is.null(args$model)) "logit" else args$model[1], tobit = "survival", ologit = ,
      oprobit = "MASS", character())
  }
  if (method %in% c("ml", "forecast")) {
    m <- args$methods
    map <- c(ridge = "glmnet", lasso = "glmnet", enet = "glmnet", tree = "rpart", rf = "ranger",
      gbm = "gbm", xgb = "xgboost", svm = "e1071", ets = "forecast", arima = "forecast",
      theta = "forecast")
    map["nnet"] <- if (method == "ml") "nnet" else "forecast"
    if (is.null(m)) m <- if (method == "ml") setdiff(unname(MLM), "xgb") else eval(
      formals(cm_forecast)$methods)
    e <- unique(unname(map[m[m %in% names(map)]]))
  }
  e
}
engine_text <- function(e) {
  p <- setdiff(e, "own")
  p <- p[is_installed(p)]
  v <- vapply(p, function(q) as.character(utils::packageVersion(q)), "")
  a <- if (length(p)) paste0("the R package", if (length(p) > 1) "s", " ",
    paste(p, v, collapse = ", "))
  b <- if ("own" %in% e) paste0("DJiTMetrics' own code, because no suitable package was found",
    if (length(p)) " for some parts")
  if (!length(c(a, b))) return("Calculated with base R.")
  paste0("Calculated with ", paste(c(a, b), collapse = ", and "), ".")
}
# Citation of a package, as plain text for the report
package_citation <- function(p) {
  z <- tryCatch(suppressWarnings(utils::citation(p)), error = function(e) NULL)
  if (is.null(z)) return(NULL)
  s <- gsub("[*_\u201c\u201d]", "", paste(format(z[1], style = "text"), collapse = " "))
  s <- gsub("<(https?://[^>]*|doi:[^>]*)>", "\\1", s)
  gsub("\\s+", " ", s)
}
# Some original packages print to the console while they work
hush <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(suppressMessages(expr)))
  out
}
