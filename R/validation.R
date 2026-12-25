# ---------------------------------------------------------------------------
# Validation centre, reviewer check and guide
# ---------------------------------------------------------------------------
VALIDATION <- list(
  list(what = "OLS regression", data = "Longley employment data, a hard test of accuracy",
    kind = "Published", source = "NIST Statistical Reference Datasets, certified values",
    tol = 1e-6,
    run = function() {
      L <- datasets::longley
      x <- quiet_time(
        new_cm(data.frame(Period = L$Year, Employed = L$Employed * 1000, Deflator = L$GNP.deflator,
          GNP = L$GNP * 1000, Unemployed = L$Unemployed * 10, Armed_forces = L$Armed.Forces * 10,
          Population = L$Population * 1000, Year = L$Year)),
        "Period")
      r <- cm_ols(x, "Employed",
        c("Deflator", "GNP", "Unemployed", "Armed_forces", "Population", "Year"), "classic")
      at <- c(1, 3, 7)
      c(r$coefs$Coefficient[at], r$coefs$Std_error[7])
    },
    names = c("Constant", "GNP", "Year", "Year, standard error"),
    ref = c(-3482258.63459582, -.0358191792925910, 1829.15146461355, 455.478499142212)),
  list(what = "Pooled and fixed effects panel regression",
    data = "Grunfeld investment data, 10 firms", kind = "Published",
    source = "Baltagi, Econometric Analysis of Panel Data", tol = 5e-3,
    run = function() {
      x <- quiet_time(cm_example("investment"), "Year", "Firm")
      f <- function(m) cm_panel(x, "Investment", c("Value", "Capital"), m, "classic")$coefs
      a <- f("pooled")
      b <- f("fe")
      c(a$Coefficient[2:3], b$Coefficient, b$Std_error)
    },
    names = c("Pooled: value", "Pooled: capital", "Fixed effects: value", "Fixed effects: capital",
      "Fixed effects: value, standard error", "Fixed effects: capital, standard error"),
    ref = c(.116, .231, .110, .310, .012, .017), digits = 3),
  list(what = "Quantile regression", data = "Engel food expenditure data", kind = "Published",
    source = "Koenker, Quantile Regression (2005) and the quantreg guide", tol = 1e-5,
    run = function() {
      e <- new.env()
      utils::data("engel", package = "quantreg", envir = e)
      cm_quantile(new_cm(e$engel), "foodexp", "income", .5, 50)$coefs$Coefficient
    },
    names = c("Median: constant", "Median: income"), ref = c(81.48225, .56018)),
  list(what = "Logit", data = "Age at first menstruation, 3,918 girls in Warsaw",
    kind = "Published", source = "Venables and Ripley, Modern Applied Statistics with S",
    tol = 1e-4,
    run = function() {
      m <- MASS::menarche
      d <- data.frame(Age = rep(m$Age, m$Total),
        Reached = unlist(lapply(seq_len(nrow(m)),
          function(i) rep(1:0, c(m$Menarche[i], m$Total[i] - m$Menarche[i])))))
      r <- cm_survey(new_cm(d), "Reached", "Age", "logit", se = "classic")$coefs
      c(r$Coefficient, r$Std_error)
    },
    names = c("Constant", "Age", "Constant, standard error", "Age, standard error"),
    ref = c(-21.22639, 1.63197, .77068, .05895)),
  list(what = "GARCH(1,1)", pk = "rugarch",
    data = "Daily Deutschmark and pound returns, 1,974 days", kind = "Published",
    source = "Fiorentini, Calzolari and Panattoni (1996), Journal of Applied Econometrics",
    tol = 5e-3,
    run = function() {
      d <- utils::read.csv(system.file("examples", "demgbp.csv", package = "DJiTMetrics"))
      cm_garch(quiet_time(new_cm(d), "Day"), "DEM_GBP", "garch", "normal", horizon = 1)$coefs$Coefficient
    },
    names = c("Mean", "Omega", "Alpha", "Beta"), ref = c(-.00619041, .0107613, .153134, .805974)),
  list(what = "Structural break date (Bai-Perron)", data = "Yearly flow of the Nile, 1871 to 1970",
    kind = "Published", source = "Cobb (1978) and later studies: break in 1898", tol = 0,
    run = function() {
      x <- quiet_time(new_cm(data.frame(Year = 1871:1970, Flow = as.numeric(datasets::Nile))),
        "Year")
      as.numeric(sub(".*after ([0-9]{4}).*", "\\1", cm_breaks(x, "Flow")$text[1]))
    },
    names = "Year of the break", ref = 1898, digits = 0),
  list(what = "Difference-in-differences (Callaway-Sant'Anna)", pk = "did",
    data = "Practice data: school policy", kind = "Settings", source = "did 2.5.1, run directly",
    tol = 1e-8,
    run = function() {
      r <- cm_did(quiet_time(cm_example("policy"), "Year", "State"), "Enrolment", "Policy")$coefs
      c(r$Coefficient[1], r$Std_error[1])
    },
    names = c("Average effect", "Standard error"), ref = c(2.701611111, .3044008207)),
  list(what = "Two-way fixed effects", data = "Grunfeld investment data", kind = "Other program",
    source = "R package fixest", tol = 1e-8,
    run = function() cm_panel(quiet_time(cm_example("investment"), "Year", "Firm"), "Investment",
      c("Value", "Capital"), "twfe", "classic")$coefs$Coefficient,
    names = c("Value", "Capital"), ref = c(.1177158551, .3579162731)),
  list(what = "Panel VAR", data = "UK employment data", kind = "Other program",
    source = "R package panelvar 0.5.6", tol = 1e-6,
    run = function() {
      x <- suppressMessages(cm_transform(quiet_time(cm_example("employment"), "Year", "Firm"),
        c("Employment", "Wage"), "log"))
      as.vector(cm_pvar(x, c("ln_Employment", "ln_Wage"), 1, 1, FALSE, 3, 100)$raw$B)
    },
    names = c("Employment on its past", "Wage on past employment", "Employment on past wage",
      "Wage on its past"),
    ref = c(1.2254088, -.3192168, -1.2077970, .8349907)),
  list(what = "Panel cointegration (Westerlund)", pk = "Westerlund",
    data = "Grunfeld investment data", kind = "Settings", source = "Westerlund 0.1.4, run directly",
    tol = 1e-8,
    run = function() cm_panel_coint(quiet_time(cm_example("investment"), "Year", "Firm"),
      "Investment", c("Value", "Capital"), "Westerlund", runs = 0)$raw$tab$Westerlund$raw,
    names = c("Gt", "Ga", "Pt", "Pa"),
    ref = c(-1.388861445, -7.623111784, -3.030236565, -4.505792409)),
  list(what = "Connectedness, generalised VAR", pk = c("ConnectednessApproach", "zoo"),
    data = "Diebold and Yilmaz (2012) data", kind = "Published",
    source = "Replication of Diebold and Yilmaz (2012) on David Gabauer's website", digits = 2, tol = 1e-2,
    run = function() c(cm_connect_versions(quiet_time(cm_example("dy2012"), "Date"),
      c("SP500", "R_10Y", "DJUBSCOM", "USDX"), "dy2012", lags = 4, window = 0)$stats[["TCI"]],
      cm_connect_versions(quiet_time(cm_example("dy2012"), "Date"),
        c("SP500", "R_10Y", "DJUBSCOM", "USDX"), "dy2012", lags = 4, window = 0,
        corrected = TRUE)$stats[["TCI"]]),
    names = c("Total connectedness (%)", "Corrected total connectedness (%)"), ref = c(12.59, 16.79)),
  list(what = "Connectedness, quantile VAR", pk = c("ConnectednessApproach", "zoo"),
    data = "Chatziantoniou, Gabauer and Stenfors (2021) data", kind = "Published",
    source = "Replication of Chatziantoniou, Gabauer and Stenfors (2021) on David Gabauer's website",
    digits = 2, tol = 1e-2, run = function() {
      r <- cm_connect_versions(quiet_time(cm_example("cgs2021"), "Date"),
        c("USD1Y", "EUR1Y", "GBP1Y", "JPY1Y"), "cgs2021", lags = 1, horizon = 20, window = 200,
        more_plots = FALSE)
      c(r$stats[["TCI"]], r$raw$net)
    }, names = c("Total connectedness (%)", "NET of USD1Y", "NET of EUR1Y", "NET of GBP1Y",
      "NET of JPY1Y"), ref = c(20.90, 2.93, .94, -.07, -3.80)),
  list(what = "Connectedness, extended joint", pk = c("ConnectednessApproach", "zoo"),
    data = "European stock returns", kind = "Settings",
    source = "ConnectednessApproach 1.0.4, run directly", tol = 1e-6,
    run = function() 100 - mean(diag(cm_connectedness(quiet_time(cm_example("stocks"), "Day"),
      c("DAX", "SMI", "CAC", "FTSE"), "static", "joint", max_lag = 1)$raw$table)),
    names = "Total connectedness (%)", ref = 57.2604838),
  list(what = "DCC-GARCH", pk = c("rugarch", "rmgarch"), data = "European stock returns",
    kind = "Other program", source = "Separate program written in Python for this check",
    tol = 1e-3,
    run = function() cm_dcc(quiet_time(cm_example("stocks"), "Day"), c("DAX", "SMI", "CAC", "FTSE"))$raw$par,
    names = c("Alpha", "Beta"), ref = c(.02732744, .91480906)))
quiet_time <- function(x, ...) suppressWarnings(suppressMessages(cm_set_time(x, ...)))

#' Run known examples and compare the results with published values and other programs
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @examples
#' \donttest{
#' cm_validate()
#' }
#' @export
cm_validate <- function() {
  have <- vapply(VALIDATION, function(v) all(is_installed(v$pk)), TRUE)
  skipped <- vapply(VALIDATION[!have], `[[`, "", "what")
  lack <- unique(unlist(lapply(VALIDATION[!have], `[[`, "pk")))
  lack <- lack[!is_installed(lack)]
  R <- do.call(rbind,
    lapply(VALIDATION[have], function(v) {
      g <- tryCatch(as.numeric(suppressWarnings(v$run())),
        error = function(e) rep(NA_real_, length(v$ref)))
      if (length(g) != length(v$ref)) g <- rep(NA_real_, length(v$ref))
      dv <- abs(g - v$ref) / pmax(abs(v$ref), 1e-12)
      if (!is.null(v$digits)) { ok <- round(g, v$digits) == v$ref } else ok <- dv <= v$tol
      data.frame(kind = v$kind, what = v$what, data = v$data, item = v$names, got = g, ref = v$ref,
        ok = ok %in% TRUE, source = v$source, d = if (is.null(v$digits)) NA else v$digits)
    }))
  f <- function(z, d) ifelse(is.na(z), "",
    ifelse(!is.na(d), formatC(z, digits = ifelse(is.na(d), 0, d), format = "f"),
      formatC(z, digits = 7, format = "g")))
  sh <- function(z, d) mapply(
    function(a, b) if (is.na(a)) "Failed" else if (is.na(b)) formatC(a, digits = 7, format = "g") else
      formatC(a, digits = b, format = "f"),
    z, d)
  one <- function(k) {
    r <- R[R$kind == k,]
    tbl(
      data.frame(Method = ifelse(duplicated(r$what), "", paste0(r$what, " (", r$source, ")")),
        Quantity = r$item, DJiTMetrics = sh(r$got, r$d), Reference = sh(r$ref, r$d),
        Result = ifelse(r$ok, "Pass", "Problem"), check.names = FALSE),
      if (k == "Published") "Reference values are taken from the publications named. Pass means the values agree at the accuracy that was published, or within 0.5% for GARCH." else
        if (k == "Settings") "These methods run the original package. The check confirms that DJiTMetrics passes your data and choices to it correctly." else
        "Reference values were computed once with the other program on the same data, and stored in DJiTMetrics.")
  }
  r <- new_result("Validation of DJiTMetrics",
    c(
      paste0(sum(R$ok), " of ", nrow(R), " values agree with their reference, across ", sum(have),
        " methods."),
      paste0("These checks ran on this computer with DJiTMetrics ",
        utils::packageVersion("DJiTMetrics"), " and ", R.version.string, "."),
      "A pass shows that the calculation is correct for this example. It does not show that a method suits your data."),
    c(
      if (length(skipped)) paste0("Not checked, because optional packages are missing (",
        paste(lack, collapse = ", "), "): ", paste(skipped, collapse = "; "), "."),
      if (!all(R$ok)) paste0("These did not agree: ", paste(unique(R$what[!R$ok]), collapse = "; "),
        ". Please report this before you use them.")),
    list("Against published results" = one("Published"),
      "Against other programs" = one("Other program"),
      "Passing your choices to the original packages" = if ("Settings" %in% R$kind) one("Settings"),
      "How every method is calculated" = tbl(
        data.frame(Method = vapply(names(ENGINES), function(m) METHODS[[m]]$label, ""),
          `Calculated by` = vapply(ENGINES,
            function(e) if (!length(e)) "Base R and the packages for the chosen methods" else
              paste(sub("^own$", "DJiTMetrics' own code", e), collapse = ", "),
            ""),
          check.names = FALSE),
        "Own code is used only where no suitable package was found. During development it was compared with other programs or tested on simulated data with known answers. Compare important results with another program before you publish.")),
    verdict = if (all(R$ok)) "good" else "warn", raw = list(table = R))
  r$tables <- Filter(Negate(is.null), r$tables)
  r$fn <- "cm_validate"
  r$method <- "validate"
  r
}

# ---- reviewer check ------------------------------------------------------------
#' List what a reviewer may ask about
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param results Named list of results from cm_run().
#' @param stale Names of results that were made before the data changed.
#' @return A data frame with the points to check before submission.
#' @export
cm_review <- function(x, results = list(), stale = character()) {
  A <- list()
  add <- function(level, topic, finding, action) A[[length(A) + 1]] <<- data.frame(Level = level,
    Topic = topic, Finding = finding, `What to do` = action, check.names = FALSE)
  res <- lapply(results, as_result)
  m <- vapply(res, function(r) if (is.null(r$method)) "" else r$method, "")
  n <- names(res)
  pan <- is_panel(x)
  dated <- !is.null(x$time)
  tt <- function(i) res[[i]]$title
  used <- unique(unlist(lapply(res,
    function(r) unlist(r$args[c("y", "vars", "xvars", "endogenous", "exogenous", "asym", "controls",
      "treat", "shock", "cause", "effect")]))))
  used <- intersect(used, num_vars(x))
  M <- c("ols", "iv", "ardl", "nardl", "var", "johansen", "localproj", "quantile", "qq", "panel",
    "gmm", "pardl", "pvar", "mmqr", "did", "did2", "rdd", "synth", "survey", "garch", "dcc",
    "tvgranger", "granger")
  main <- which(m %in% M)
  if (!length(res)) add("Important", "Results", "There are no results yet.",
    "Run at least one analysis on tab 7.")
  if (length(res) && !length(main)) add("Advice", "Results",
    "There is no main model yet, only descriptions or tests.", "Choose a method on tab 6.")
  if (length(stale)) add("Important", "Old results",
    paste0(length(stale), " result(s) were made before the last change to the data."),
    "Run them again, or remove them from the report.")
  if (length(main) && !"summary" %in% m) add("Advice", "Data section",
    "There are no descriptive statistics among the results.",
    "The Word report adds them automatically. Check that all your variables are included.")
  ts <- m %in% c("ols", "iv", "ardl", "nardl", "var", "johansen", "localproj", "quantile", "qq",
    "granger", "tvgranger")
  if (dated && !pan && any(ts) && !"unitroot" %in% m) add("Important", "Unit roots",
    "No unit root test is reported for a time series model.",
    "Run the unit root tests on tab 7, group 1.")
  if (dated && !pan && any(ts) && n_periods(x) >= 40 && !"breaks" %in% m) add("Advice",
    "Structural breaks", "Structural breaks were not tested.",
    "Run the structural break tests, above all if your sample covers a crisis or a reform.")
  pm <- m %in% c("panel", "gmm", "pardl", "pvar", "mmqr")
  if (pan && any(pm) && !"dependence" %in% m) add("Important", "Links between units",
    "Cross-sectional dependence was not tested.",
    "Run the dependence test. It decides which errors and unit root tests are valid.")
  if (pan && any(pm) && n_periods(x) >= 15 && !"panelur" %in% m) add("Important",
    "Panel unit roots", "No panel unit root test is reported.", "Run the panel unit root tests.")
  if (pan && any(m == "pardl") && !"panelcoint" %in% m) add("Important", "Panel cointegration",
    "A long-run panel model is reported without a cointegration test.",
    "Run the Pedroni, Kao and Westerlund tests.")
  rob <- vapply(res, function(r) identical(r$fn, "cm_robustness"), TRUE)
  for (i in main) {
    r <- res[[i]]
    if (!is.null(r$fn) && !is.null(ROBUST[[r$fn]]) && !any(rob & m == m[i])) add("Important",
      "Robustness", paste0("No robustness check for: ", r$title, "."),
      "Open the result on tab 7 and press Check robustness.")
  }
  for (i in main) {
    r <- res[[i]]
    bad <- unique(unlist(lapply(r$tables, function(t) {
      d <- t$data
      if ("Result" %in% names(d)) as.character(d[[1]][d$Result %in% "Problem"])
    })))
    if (length(bad)) add("Important", "Diagnostics",
      paste0(r$title, ": problem with ", paste(bad, collapse = "; "), "."),
      "Correct it, or explain in the paper why it does not affect the result.")
    N <- if ("Observations" %in% names(r$stats)) r$stats[["Observations"]]
    if (length(N) && is.finite(N) && N < 30) add("Important", "Sample size",
      paste0(r$title, " uses only ", N, " observations."),
      "Discuss this as a limitation and avoid large models.")
    p <- r$coefs$p_value
    k <- !is.na(p) & p > .03 & p < .07 & !grepl("^Constant|^Cut |: ", r$coefs$Term)
    if (any(k)) add("Advice", "Borderline results",
      paste0(r$title, ": ", paste(utils::head(r$coefs$Term[k], 4), collapse = ", "),
        " is close to the 5% limit."),
      "Report the exact p-value and do not rest the main conclusion on it.")
  }
  w <- unlist(lapply(main, function(i) if (length(res[[i]]$warnings)) length(res[[i]]$warnings)))
  if (length(w)) add("Advice", "Warnings",
    paste0(sum(w), " warning(s) are shown with your main results."),
    "Read each one on tab 7 and answer the important ones in the paper.")
  cnt <- table(m[main])
  mx <- cnt[cnt >= 4]
  if (length(mx)) add("Advice", "Many versions",
    paste0("You ran ",
      paste0(mx, " versions of ", vapply(names(mx), function(z) METHODS[[z]]$label, ""),
        collapse = " and "),
      "."),
    "Say how many versions you tried and why you chose the one you report.")
  if (length(used)) {
    e <- vapply(used, function(v) mean(x$flags[[v]] > 0), 1)
    e <- e[e > .05]
    if (length(e)) add("Important", "Estimated data",
      paste0("Some data are estimated, not observed: ",
        paste0(names(e), " ", round(100 * e), "%", collapse = ", "), "."),
      "Say this in the data section, name the method, and show results without the estimated values.")
    ms <- vapply(used, function(v) mean(is.na(x$data[[v]])), 1)
    ms <- ms[ms > .1]
    if (length(ms)) add("Advice", "Missing data",
      paste0("Many values are missing: ",
        paste0(names(ms), " ", round(100 * ms), "%", collapse = ", "), "."),
      "Explain why they are missing and whether this could bias the results.")
  }
  if (any(grepl("outlier", x$notes, ignore.case = TRUE))) add("Advice", "Outliers",
    "Outliers were changed.",
    "Report which ones and why, and show the results with the original values.")
  if (any(m %in% c("connectq"))) add("Advice", "Quantile connectedness",
    "The standard method gives high values in the tails even for unrelated series.",
    "Report the shuffled benchmark and the centred version too.")
  if (any(m == "did")) add("Advice", "Parallel trends",
    "The design rests on parallel trends, which cannot be proved.",
    "Show the event study chart and argue why the groups would have moved together.")
  if (any(m == "iv")) add("Advice", "Instruments", "Tests cannot prove that instruments are valid.",
    "Argue why each instrument affects the outcome only through the endogenous variable.")
  if (any(m %in% c("ols", "panel", "ardl", "quantile", "survey", "pardl", "mmqr"))) add("Advice",
    "Cause and effect",
    "These models show associations unless the design removes reverse causality and missing variables.",
    "Choose your words with care, or add an instrument or a policy design.")
  if (!length(A)) add("Good", "Overall", "No open point was found.",
    "Ask a colleague to read the report as well.")
  D <- do.call(rbind, A)
  D <- D[order(match(D$Level, c("Important", "Advice", "Good"))),]
  rownames(D) <- NULL
  D
}

# ---- guide ------------------------------------------------------------------------
# default settings for a method, or NULL when a choice is needed that only the user can make
default_args <- function(m, x, y, xs) {
  a <- list()
  for (i in METHODS[[m]]$inputs) {
    if (i$k == "vars") {
      v <- switch(i$arg, y = y, xvars = xs, vars = c(y, xs), xvar = utils::head(xs, 1), effect = y,
        cause = utils::head(xs, 1), shock = utils::head(xs, 1), asym = xs, NULL)
      if (!i$multi) v <- utils::head(v, 1)
      if (!length(v) || !all(nzchar(v))) {
        if (i$req) return(NULL)
        next
      }
      a[[i$arg]] <- v
    } else if (i$k %in% c("period", "unit") && !isTRUE(i$opt)) return(NULL) else if (
      i$k == "checks") a[[i$arg]] <- i$def else if (i$k == "select") {
      v <- i$ch[[1]]
      a[[i$arg]] <- if (isTRUE(i$logical)) v == "TRUE" else if (isTRUE(i$num)) as.numeric(v) else v
    } else if (i$k == "num" && !identical(i$def, "auto")) a[[i$arg]] <- i$def else if (
      i$k == "check") a[[i$arg]] <- i$def else if (i$k == "text" && nzchar(i$def)) a[[i$arg]] <-
      as.numeric(strsplit(i$def, "[,; ]+")[[1]])
  }
  a
}

#' Step-by-step plan for a research question
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param goal Aim of the study: "effect", "dynamic", "cause", "tails", "spill", "vol", "forecast" and
#'   similar.
#' @param results A list of results.
#' @param advice Result of \code{\link{cm_advise}}, if it was run.
#' @return A data frame with the steps and their state.
#' @export
cm_guide <- function(x, y, xvars = character(), goal = "effect", results = list(), advice = NULL) {
  if (is.null(advice)) advice <- cm_advise(x, y, xvars, goal)
  m <- vapply(results, function(r) if (is.null(r$method)) "" else r$method, "")
  rob <- vapply(results, function(r) identical(r$fn, "cm_robustness"), TRUE)
  S <- list()
  add <- function(step, done, what, action = "", id = "", label = "") S[[length(S) + 1]] <<-
    data.frame(Step = step, Done = done, What = what, action = action, id = id, label = label)
  v <- c(y, xvars)
  tx <- names(x$data)[!vapply(x$data, is.numeric, TRUE)]
  tx <- setdiff(tx, c(x$time, x$pid))
  gp <- v[vapply(v,
    function(z) if (is_panel(x)) any(apply(as_wide(x, z), 2, function(q) runs_na(q)$inner > 0)) else
      !is.null(x$time) && runs_na(x$data[[z]])$inner > 0,
    TRUE)]
  add("Prepare the data", !length(gp),
    if (length(gp)) paste0(paste(gp, collapse = ", "),
      " has gaps inside the sample. Fill them, or shorten the sample.") else
      "Your variables have no gaps inside the sample. Check outliers and missing codes on tab 2.",
    "tab", if (length(gp)) "3. Fill gaps" else "2. Clean",
    if (length(gp)) "Fill gaps" else "Open tab 2")
  add("Describe the data", "summary" %in% m, "Averages, spread and correlations of your variables.",
    "run", "summary", "Run now")
  M <- advice$methods
  f <- M[M$Fit == "Do first",]
  for (i in seq_len(nrow(f))) add(paste0("Test first: ", f$Method[i]), f$id[i] %in% m, f$Why[i],
    if (is.null(default_args(f$id[i], x, y, xvars))) "open" else "run", f$id[i],
    if (is.null(default_args(f$id[i], x, y, xvars))) "Open" else "Run now")
  b <- M[M$Fit != "Do first",]
  if (nrow(b)) {
    done <- any(b$id %in% m)
    add(paste0("Main model: ", b$Method[1]), done,
      paste0(b$Why[1],
        if (nrow(b) > 1) paste0(" Alternatives: ", paste(b$Method[-1], collapse = "; "), ".")),
      "open", b$id[1], "Open the form")
    fr <- METHODS[[b$id[1]]]$fn
    if (!is.null(ROBUST[[fr]])) add("Check robustness", any(rob),
      "Repeat the main model with other samples, lags and options. Press Check robustness under the result.",
      "tab", "7. Analyse", "Open tab 7")
  }
  add("Draw a chart for the paper", "plot" %in% m,
    "A line graph of your variables, or a chart of the main relationship.", "tab", "5. Plots",
    "Open tab 5")
  add("Reviewer check", FALSE, "See what a referee may ask about before you write.", "tab",
    "8. Report", "Open tab 8")
  add("Write the report", FALSE,
    "Download the Word report, the tables and the R code. Save the project.", "tab", "8. Report",
    "Open tab 8")
  do.call(rbind, S)
}
