# ---------------------------------------------------------------------------
# Every analysis returns the same kind of object, so the screen, the Word
# report, saved projects and side-by-side tables work for all methods.
# ---------------------------------------------------------------------------
new_result <- function(title, text = character(), warnings = character(), tables = list(),
  plots = list(), coefs = NULL, stats = NULL, y = NULL, sample = NULL, verdict = NULL, raw = list()) {
  fx <- function(z) gsub("p = <", "p < ", z, fixed = TRUE)
  text <- unname(fx(text))
  tables <- lapply(Filter(Negate(is.null), tables), function(t) {
    if (!is.null(t$note)) t$note <- fx(t$note)
    t
  })
  structure(
    list(title = title, text = text, warnings = unique(warnings), tables = tables,
      plots = Filter(Negate(is.null), plots), coefs = coefs, stats = stats, y = y, sample = sample,
      verdict = verdict, raw = raw),
    class = "cm_result")
}
tbl <- function(data, note = NULL) list(data = data, note = note)
STAR_NOTE <- "***, ** and * mark significance at 1%, 5% and 10%."

#' @export
print.cm_result <- function(x, ...) {
  cat(x$title, "\n\n")
  if (length(x$text)) cat(strwrap(x$text, 90), sep = "\n")
  for (n in names(x$tables)) {
    cat("\n", n, "\n", sep = "")
    print(x$tables[[n]]$data, row.names = FALSE)
    if (!is.null(x$tables[[n]]$note)) cat("Note: ", x$tables[[n]]$note, "\n", sep = "")
  }
  if (length(x$warnings)) cat("\nCheck:\n", paste0("- ", x$warnings, "\n"), sep = "")
  invisible(x)
}

coef_df <- function(b, V, df = Inf, terms = names(b)) {
  se <- sqrt(diag(V))
  t <- b / se
  data.frame(Term = terms, Coefficient = as.numeric(b), Std_error = as.numeric(se),
    t_value = as.numeric(t), p_value = as.numeric(2 * pt(-abs(t), df)), row.names = NULL)
}
nice_term <- function(t) sub("^\\(Intercept\\)$", "Constant", t)
coef_table <- function(d, note = STAR_NOTE) tbl(coef_pretty(d), note)

# ---- data for single-series methods -----------------------------------------
need_series <- function(x) if (is_panel(x)) stop2("This method is for one time series. Keep a single country or firm on tab 2, or use a panel method.")
need_panel <- function(x) if (!is_panel(x)) stop2(
  "This method needs panel data. Choose the country or firm column on tab 1.")
roles <- function(...) {
  v <- c(...)
  d <- v[duplicated(v)]
  if (length(d)) stop2(d[1], " is used twice. Each variable can have only one role.")
}

ts_frame <- function(x, vars, skip_extrapolated = TRUE, min_n = 20) {
  need_series(x)
  need_num(x, vars)
  d <- x$data[, vars, drop = FALSE]
  fl <- x$flags[, vars, drop = FALSE]
  if (skip_extrapolated) d[rowSums(fl == 2) > 0,] <- NA
  ok <- which(complete.cases(d))
  if (!length(ok)) stop2("There is no period in which all chosen variables are available.")
  # cross-section data have no time order, so incomplete rows are simply left out
  s <- if (is.null(x$time)) ok else ok[1]:ok[length(ok)]
  l <- labels_of(x)
  if (length(s) != length(ok)) stop2("Some variables have gaps inside the sample (",
    paste(utils::head(l[setdiff(s, ok)], 6), collapse = ", "),
    "). Fill them on tab 3, or shorten the sample on tab 2.")
  d <- d[s, , drop = FALSE]
  rownames(d) <- NULL
  if (nrow(d) < min_n) stop2("Only ", nrow(d), " usable periods. This method needs at least ",
    min_n, ".")
  for (v in vars) if (var(d[[v]]) == 0) stop2(v,
    " never changes in this sample, so it cannot be used.")
  list(d = d, lab = l[s], t = time_num(x)[s], freq = x$freq, dated = x$dated, n = nrow(d),
    sample = l[s][c(1, length(s))], warn = estimated_warning(fl[s, , drop = FALSE]))
}
estimated_warning <- function(fl) {
  e <- vapply(fl, function(z) mean(z > 0), 1)
  e <- e[e > 0]
  if (length(e)) paste0("Part of the data is estimated, not observed: ",
    paste0(names(e), " ", pmax(1, round(100 * e)), "%", collapse = ", "),
    ". Report this and check the results without those values.")
}
order_warning <- function(x, vars, bad = "I(1)", advice) {
  if (is.null(x$time)) return(NULL)
  o <- vapply(vars,
    function(v) tryCatch(
      {
        z <- x$data[[v]]
        suppressWarnings(cm_unit_roots(x, v,
          trend = isTRUE(abs(cor(z, seq_along(z), use = "complete.obs")) > .8))$verdict$Conclusion)
      },
      error = function(e) NA_character_),
    "")
  h <- names(o)[!is.na(o) & o %in% bad]
  if (length(h)) paste0(paste(h, collapse = ", "), if (length(h) > 1) " appear" else " appears",
    " to have a unit root. ", advice)
}
# time axis for plots of one sample, with real labels when the data are undated
# time axis; full dates are shown as years, or as months in a sample of less than four years
axis_of <- function(f, n = 7) {
  if (f$dated) return(list(ggplot2::labs(x = NULL),
    ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, n))))))
  if (all(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", f$lab))) {
    long <- length(unique(substr(f$lab, 1, 4))) > 4
    u <- substr(f$lab, 1, if (long) 4 else 7)
    b <- which(!duplicated(u))[-1]
    b <- b[seq(1, length(b), by = max(1, ceiling(length(b) / n)))]
    return(list(ggplot2::labs(x = NULL),
      ggplot2::scale_x_continuous(breaks = f$t[b], labels = u[b])))
  }
  list(ggplot2::labs(x = NULL), ggplot2::scale_x_continuous(
    breaks = function(l) {
      b <- round(pretty(l, min(n, 6)))
      b[b >= min(f$t) & b <= max(f$t)]
    }, labels = function(b) f$lab[match(b, f$t)]))
}

nw_lag <- function(n) floor(4 * (n / 100)^(2 / 9))
SE_TS <- c("Ordinary" = "classic", "Robust to heteroskedasticity (White, HC1)" = "HC1",
  "Robust to heteroskedasticity and autocorrelation (Newey-West HAC)" = "HAC")
vcov_ts <- function(m, se) switch(se, classic = stats::vcov(m),
  HC1 = sandwich::vcovHC(m, type = "HC1"),
  HAC = sandwich::NeweyWest(m, lag = nw_lag(nobs(m)), prewhite = FALSE, adjust = TRUE),
  stop2("Unknown standard error type."))
se_note <- function(se, n) switch(se, classic = "Ordinary standard errors.",
  HC1 = "White (HC1) robust standard errors.",
  HAC = paste0("Newey-West standard errors with ", nw_lag(n), " lags."))

lm_diagnostics <- function(pm, freq) {
  e <- residuals(pm)
  N <- length(e)
  df <- pm$df.residual
  bgl <- max(1, min(c("1" = 2, "4" = 4, "12" = 12)[[as.character(freq)]], df - 2))
  sk <- mean(e^3) / mean(e^2)^1.5
  ku <- mean(e^4) / mean(e^2)^2
  jb <- N / 6 * (sk^2 + (ku - 3)^2 / 4)
  e2 <- e^2
  ar <- summary(stats::lm(e2[-1] ~ e2[-N]))$r.squared * (N - 1)
  bg <- lmtest::bgtest(pm, order = bgl)
  bp <- lmtest::bptest(pm)
  rs <- tryCatch(lmtest::resettest(pm, power = 2, type = "fitted"),
    error = function(e) list(statistic = NA, p.value = NA))
  dg <- data.frame(
    Test = c(paste0("Serial correlation (Breusch-Godfrey LM, ", bgl, " lags)"),
      "Heteroskedasticity (Breusch-Pagan)", "ARCH effects (1 lag)", "Normality (Jarque-Bera)",
      "Functional form (Ramsey RESET)"),
    Statistic = as.numeric(c(bg$statistic, bp$statistic, ar, jb, rs$statistic)),
    p_value = as.numeric(c(bg$p.value, bp$p.value, pchisq(ar, 1, lower.tail = FALSE),
      pchisq(jb, 2, lower.tail = FALSE), rs$p.value)))
  dg$Result <- ifelse(is.na(dg$p_value), "Not available",
    ifelse(dg$p_value > .05, "Pass", "Problem"))
  dg
}
diag_table <- function(d) tbl(
  data.frame(Test = d$Test, Statistic = num(d$Statistic), `p-value` = pnum(d$p_value),
    Result = d$Result, check.names = FALSE),
  "Pass means the p-value is above 0.05.")
diag_warnings <- function(d, se) c(
  if (d$Result[1] == "Problem" && se != "HAC") "Serial correlation is present. Use Newey-West standard errors, or a model with lags such as ARDL.",
  if (d$Result[2] == "Problem" && se == "classic") "Heteroskedasticity is present. Use robust standard errors.",
  if (d$Result[5] == "Problem") "The RESET test suggests the wrong functional form. Consider logs or an omitted variable.")

effect_text <- function(cf, y, x, lead = "") {
  s <- cf[cf$Term %in% x & !is.na(cf$p_value) & cf$p_value < .05,]
  ns <- setdiff(intersect(x, cf$Term), s$Term)
  lg <- function(v) grepl("^ln_", v)
  bare <- function(v) sub("^ln_", "", v)
  say <- function(v, b) if (lg(v) && lg(y)) paste0("a 1% increase in ", bare(v),
    " is associated with a ", num(b), "% change in ", bare(y)) else if (lg(v)) paste0(
      "a 1% increase in ", bare(v), " is associated with a change of about ", signif(b / 100, 3),
      " in ", y) else if (lg(y)) paste0("a one-unit increase in ", v,
        " is associated with a change of about ", signif(100 * (exp(b) - 1), 3), "% in ", bare(y)) else
    paste0("a one-unit increase in ", v, " is associated with a change of ", signif(b, 4), " in ",
      y)
  cap <- function(z) paste0(toupper(substr(z, 1, 1)), substring(z, 2))
  c(
    if (nrow(s)) cap(paste0(lead, paste(mapply(say, s$Term, s$Coefficient), collapse = "; "),
      if (length(x) > 1) ", holding the other variables constant", ".")),
    if (length(ns)) paste0("No significant effect at 5% is found for ", paste(ns, collapse = ", "),
      "."))
}

# ---- older result types -----------------------------------------------------
as_result <- function(r) {
  if (inherits(r, "cm_result")) return(r)
  if (inherits(r, c("ggplot", "gg", "ggplot2::ggplot"))) {
    t <- r$labels$title
    if (is.null(t)) t <- "Chart"
    g <- new_result(paste("Chart:", t), plots = setNames(list(r), t))
    g$method <- "plot"
    return(g)
  }
  if (inherits(r, "cm_ur")) {
    i2 <- r$verdict$Variable[r$verdict$Conclusion == "I(2) or higher"]
    return(new_result("Unit root tests",
      if (length(i2)) paste0(paste(i2, collapse = ", "),
        " appears to be I(2). Do not use it in an ARDL model as it is.") else
        "No variable appears to be I(2), so an ARDL model is possible.",
      tables = list(
        "Order of integration" = tbl(r$verdict,
          "Decided by the majority of tests at 5%. Ties go to the higher order."),
        "Unit root tests" = tbl(ur_pretty(r),
          paste0(
            "***, ** and * mark rejection at 1%, 5% and 10%. The null is a unit root for ADF and PP, and stationarity for KPSS, so stars there point the other way. Level equations include a constant",
            if (r$trend) " and trend",
            "; difference equations include a constant. ADF lags chosen by ", r$criterion,
            " (maximum ", r$max_lag, ")."))),
      verdict = if (length(i2)) "warn" else "good"))
  }
  if (inherits(r, "cm_ardl")) {
    lr <- r$long
    lr$Term <- paste("LR:", lr$Term)
    return(new_result(paste0("ARDL(", paste(r$order, collapse = ", "), ") for ", r$y),
      c(
        c(yes = "A long-run relationship is supported.", no = "No long-run relationship is found.",
          unclear = "The evidence for a long-run relationship is not conclusive.")[[r$coint]],
        r$text),
      r$warnings,
      tables = list(
        "Bounds tests for cointegration" = tbl(bounds_pretty(r),
          paste0("Case ", r$case, ", k = ", length(r$x), ". ",
            if (r$small_sample) paste0("Critical values simulated for N = ", r$N,
              " (40,000 replications).") else "Asymptotic critical values.")),
        "Long-run coefficients" = tbl(coef_pretty(r$long),
          paste(STAR_NOTE, "Standard errors from the delta method.")),
        "Error correction model" = tbl(coef_pretty(r$short),
          paste0("Dependent variable: D.", r$y,
            ". D. is the first difference and ECT(-1) the speed of adjustment. R-squared of the levels model = ",
            num(r$r2), "; adjusted = ", num(r$r2a),
            ". The usual p-value does not apply to the error correction term.")),
        "Diagnostic tests" = tbl(diag_pretty(r), "Pass means the p-value is above 0.05.")),
      plots = list("Actual and fitted values" = plot_fit(r), "CUSUM stability test" = plot_cusum(r)),
      coefs = rbind(lr, transform(r$ect, p_value = NA)),
      stats = c(Observations = r$N, `R-squared` = r$r2, `Bounds F` = r$FF$stat), y = r$y,
      sample = r$sample, verdict = c(yes = "good", no = "warn", unclear = "warn")[[r$coint]],
      raw = list(ardl = r)))
  }
  stop2("Unknown result.")
}
