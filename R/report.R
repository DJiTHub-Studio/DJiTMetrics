COL <- c("Observed" = "#1f3a5f", "Interpolated" = "#d9822b", "Extrapolated" = "#b5338a",
  "Outlier adjusted" = "#2a8c82", "Converted from lower frequency" = "#7a8794")

time_axis <- function(x) {
  if (!is.null(day_labels(x))) return(axis_of(list(t = sort(unique(x$idx)), lab = period_labels(x),
    dated = FALSE)))
  list(ggplot2::labs(x = if (x$dated) NULL else "Row"),
    if (x$dated) ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 7)))))
}

plot_series <- function(x, vars, bands = NULL) {
  L <- do.call(rbind,
    lapply(vars,
      function(v) data.frame(t = time_num(x), y = x$data[[v]], v = v,
        s = unname(FLAG_NAMES[as.character(x$flags[[v]])]))))
  L$v <- factor(L$v, vars)
  P <- L[!is.na(L$y),]
  if (!nrow(P)) return(NULL)
  multi <- length(vars) > 1
  if (is_panel(x)) {
    L$u <- rep(x$ent, length(vars))
    P <- L[!is.na(L$y),]
    e <- P[P$s != "Observed",]
    g <- ggplot2::ggplot(P, ggplot2::aes(.data$t, .data$y, group = .data$u)) +
      ggplot2::geom_line(colour = PAL[1], alpha = max(.12, min(.7, 6 / length(units_of(x)))),
        linewidth = .5)
    if (nrow(e)) g <- g + ggplot2::geom_point(data = e, ggplot2::aes(colour = .data$s), size = 1.6) +
      ggplot2::scale_colour_manual(values = COL, breaks = names(COL)[names(COL) %in% e$s])
    return(g + theme_cm() + time_axis(x) + ggplot2::labs(y = if (multi) NULL else vars,
      caption = "One line per unit") + if (multi) ggplot2::facet_wrap(~v, scales = "free_y",
        ncol = if (length(vars) > 2) 2 else 1))
  }
  g <- ggplot2::ggplot(P, ggplot2::aes(.data$t, .data$y))
  if (!is.null(bands)) for (v in intersect(vars, names(bands))) {
    b <- bands[[v]]
    B <- data.frame(t = time_num(x)[b$row], lo = b$Lower_95, hi = b$Upper_95, v = factor(v, vars))
    g <- g + ggplot2::geom_ribbon(data = B,
      ggplot2::aes(x = .data$t, ymin = .data$lo, ymax = .data$hi), inherit.aes = FALSE,
      fill = COL[["Extrapolated"]], alpha = .15)
  }
  g <- g + ggplot2::geom_line(data = L, colour = "grey65", linewidth = .5, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$s),
      size = if (nrow(P) / length(vars) > 120) .8 else 1.9) +
    ggplot2::scale_colour_manual(values = COL, breaks = names(COL)[names(COL) %in% P$s]) +
    theme_cm() + time_axis(x) + ggplot2::labs(y = if (multi) NULL else vars)
  if (multi) g <- g + ggplot2::facet_wrap(~v, scales = "free_y",
    ncol = if (length(vars) > 2) 2 else 1)
  if (all(P$s == "Observed")) g <- g + ggplot2::guides(colour = "none")
  g
}
plot_cusum <- function(r) {
  if (is.null(r$cusum)) return(NULL)
  n <- length(r$cusum$process)
  D <- data.frame(t = 0:(n - 1), y = r$cusum$process, b = r$cusum$bound)
  ggplot2::ggplot(D, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_line(
    ggplot2::aes(y = .data$b), colour = "#b3261e", linetype = 2) + ggplot2::geom_line(
      ggplot2::aes(y = -.data$b), colour = "#b3261e", linetype = 2) + ggplot2::geom_line(
        colour = "#1f3a5f", linewidth = .9) + theme_cm() + ggplot2::labs(x = "Recursive step",
          y = "CUSUM (dashed: 5% bounds)")
}
plot_fit <- function(r) {
  D <- rbind(data.frame(t = r$fit$t, y = r$fit$actual, s = "Actual"),
    data.frame(t = r$fit$t, y = r$fit$fitted, s = "Fitted"))
  ggplot2::ggplot(D, ggplot2::aes(.data$t, .data$y, colour = .data$s, linetype = .data$s)) +
    ggplot2::geom_line(linewidth = .8) + ggplot2::scale_colour_manual(
      values = c(Actual = "#1f3a5f", Fitted = "#d9822b")) + theme_cm() + ggplot2::labs(x = NULL,
        y = r$y) + ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 7))))
}

pretty_names <- function(n) {
  n <- gsub("_", " ", n)
  n <- sub("5pct", "(5% crit.)", n)
  n
}
stars <- function(p) ifelse(is.na(p), "",
  ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", ""))))
ur_pretty <- function(u) {
  t <- u$table
  data.frame(Variable = t$Variable, Test = t$Test, `Level` = paste0(num(t$Level), t$Level_stars),
    `5% critical` = num(t$Level_5pct),
    `First difference` = paste0(num(t$Difference), t$Difference_stars),
    `5% critical ` = num(t$Difference_5pct), Order = t$Order, check.names = FALSE)
}
coef_pretty <- function(d) data.frame(Variable = d$Term,
  Coefficient = paste0(num(d$Coefficient, 4), stars(d$p_value)), `Std. error` = num(d$Std_error, 4),
  `t-statistic` = num(d$t_value),
  `p-value` = ifelse(is.na(d$p_value), "see bounds t-test", pnum(d$p_value)), check.names = FALSE)
bounds_pretty <- function(r) {
  f <- function(b, nm) data.frame(Test = c(nm, "", ""), Statistic = c(num(b$stat), "", ""),
    Level = b$cv$Level, `I(0) bound` = num(b$cv$Lower_I0), `I(1) bound` = num(b$cv$Upper_I1),
    check.names = FALSE)
  rbind(f(r$FF, "F-test"), if (!is.null(r$TT)) f(r$TT, "t-test"))
}
diag_pretty <- function(r) {
  d <- r$diag
  out <- data.frame(Test = d$Test, Statistic = num(d$Statistic), `p-value` = pnum(d$p_value),
    Result = d$Result, check.names = FALSE)
  if (!is.null(r$cusum)) out <- rbind(out,
    data.frame(Test = "Stability (CUSUM, 5%)", Statistic = "", `p-value` = "",
      Result = if (r$cusum$ok) "Pass" else "Problem", check.names = FALSE))
  out
}
sig <- function(v) ifelse(is.na(v), "",
  ifelse(abs(v) >= 1000, formatC(v, format = "f", digits = 1, big.mark = ","), num(v)))
fmt_num_df <- function(d) {
  for (i in seq_along(d)) if (is.numeric(d[[i]])) d[[i]] <- if (
    all(d[[i]] %% 1 == 0, na.rm = TRUE)) as.character(d[[i]]) else sig(d[[i]])
  names(d) <- pretty_names(names(d))
  d
}

ft <- function(d) {
  f <- flextable::flextable(d)
  f <- flextable::border_remove(f)
  b <- officer::fp_border(color = "black", width = 1)
  th <- officer::fp_border(color = "black", width = .5)
  f <- flextable::hline_top(f, border = b, part = "header")
  f <- flextable::hline_bottom(f, border = th, part = "header")
  f <- flextable::hline_bottom(f, border = b, part = "body")
  f <- flextable::font(f, fontname = "Times New Roman", part = "all")
  f <- flextable::fontsize(f, size = if (ncol(d) > 7) 8 else 10, part = "all")
  f <- flextable::bold(f, part = "header")
  f <- flextable::align(f, align = "right", part = "all")
  f <- flextable::align(f, j = 1, align = "left", part = "all")
  txt <- names(d)[
    vapply(d, function(z) any(grepl("[A-Za-z]{3}", z)) && !any(grepl("^-?[0-9.]+[*]*$", z)), TRUE)]
  tx <- which(names(d) %in% c(txt, "Test", "Result", "Order", "Conclusion", "Agreement", "Level") &
      !vapply(d, function(z) any(grepl("^-?[0-9.]+[*]*$", z)), TRUE))
  if (length(tx)) f <- flextable::align(f, j = tx, align = "left", part = "all")
  f <- flextable::padding(f, padding.top = 2, padding.bottom = 2, part = "all")
  # column widths follow the content, so variable names are not broken when there is room
  w <- vapply(seq_along(d),
    function(j) max(nchar(as.character(d[[j]])), nchar(strsplit(names(d)[j], " ")[[1]]) + 1,
      if (ncol(d) <= 6) nchar(names(d)[j]), na.rm = TRUE),
    1)
  w <- pmin(w, 34) + 2
  w[-1] <- pmax(w[-1], if (ncol(d) > 6) 8 else 10.5)
  # when space is short, every column first gets room for its longest word or number
  cap <- if (ncol(d) > 7) 105 else 84
  nd <- vapply(seq_along(d),
    function(j) max(nchar(unlist(strsplit(c(as.character(d[[j]]), names(d)[j]), " "))), 1,
      na.rm = TRUE),
    1) + 3
  if (sum(w) > cap && sum(nd) < cap) {
    ex <- pmax(w - nd, 0)
    w <- nd + (cap - sum(nd)) * ex / max(sum(ex), 1)
  }
  f <- flextable::width(f, j = seq_along(d), width = 6.3 * w / sum(w))
  if (nrow(d) <= 25) f <- flextable::keep_with_next(f, value = TRUE, part = "all")
  flextable::set_table_properties(f, layout = "fixed")
}

#' Write the results to a Word document
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param file Path of the Word file to write.
#' @param results A list of results from cm_run(), cm_robustness() or cm_compare().
#' @param vars Variables to describe.
#' @param title Title of the report.
#' @param code Lines of R code to add at the end.
#' @param palette,heat,diverging Colours of the charts. See \code{\link{cm_plot}}.
#' @param describe Add descriptive statistics?
#' @return The path of the file, invisibly.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' r <- cm_run(dk, "cm_ols", list(y = "LRM", xvars = "LRY"))
#' f <- tempfile(fileext = ".docx")
#' cm_report(dk, f, list(r))
#' @export
cm_report <- function(x, file, results = list(), vars = character(), title = "Econometric results",
  code = NULL, describe = TRUE, palette = "Vivid", heat = "Blue", diverging = "Blue to red") {
  if (inherits(results, c("cm_result", "cm_ur", "cm_ardl"))) results <- list(results)
  results <- lapply(results, as_result)
  F1 <- "Times New Roman"
  tx <- officer::fp_text(font.family = F1, font.size = 11)
  bt <- officer::fp_text(font.family = F1, font.size = 11, bold = TRUE)
  it <- officer::fp_text(font.family = F1, font.size = 9, italic = TRUE)
  hd <- function(z) officer::fp_text(font.family = F1, font.size = z, bold = TRUE)
  pp <- officer::fp_par(padding.bottom = 6, line_spacing = 1.15)
  kp <- officer::fp_par(padding.top = 8, padding.bottom = 3, keep_with_next = TRUE)
  nt <- 0
  nf <- 0
  doc <- officer::read_docx()
  P <- function(s, f = tx, par = pp) doc <<- officer::body_add_fpar(doc,
    officer::fpar(officer::ftext(s, f), fp_p = par))
  H <- function(s) doc <<- officer::body_add_fpar(doc,
    officer::fpar(officer::ftext(s, hd(13)),
      fp_p = officer::fp_par(padding.top = 12, padding.bottom = 4, keep_with_next = TRUE)),
    style = "heading 1")
  Tb <- function(cap, t) {
    nt <<- nt + 1
    P(paste0("Table ", nt, ". ", cap), bt, kp)
    doc <<- flextable::body_add_flextable(doc, ft(t$data))
    P(if (is.null(t$note)) " " else paste("Note:", t$note), it)
  }
  G <- function(cap, g, h = 3.2) if (!is.null(g)) {
    nf <<- nf + 1
    ch <- attr(g, "cm_height")
    if (!is.null(ch)) h <- min(8.2, .9 * ch)
    f <- tempfile(fileext = ".png")
    ok <- tryCatch({
        cm_save_plot(g, f, 6.3, h, 200)
        TRUE
      },
      error = function(e) FALSE)
    if (ok) {
      doc <<- officer::body_add_img(doc, f, width = 6.3, height = h)
      P(paste0("Figure ", nf, ". ", cap), bt)
    }
  }
  ht <- function(n) if (
    grepl("Time-varying causality|Impulse|network|map|slopes|coherence|Net trans|other choices", n)) 4.6 else
    if (grepl("by unit", n)) 4 else 3.2
  P(title, hd(16))
  P(
    paste0("Prepared with DJiTMetrics ", utils::packageVersion("DJiTMetrics"), " on ",
      format(Sys.Date(), "%d %B %Y"), ". Please review before use."),
    it)
  l <- period_labels(x)
  vars <- intersect(vars, num_vars(x))
  if (!length(vars)) vars <- num_vars(x)
  vars <- utils::head(vars, 10)
  H("Data")
  if (is.null(x$time)) P(paste0("The data have ", length(l), " rows and no time column.")) else
    P(paste0(
      if (is_panel(x)) paste0("The data are a panel of ", length(units_of(x)), " units (", x$pid,
        "). They are ") else "The data are ",
      if (x$dated) FREQ_NAMES[[as.character(x$freq)]] else "undated", " and cover ", l[1], " to ",
      l[length(l)], " (", length(l), " periods)."))
  est <- vapply(vars, function(v) sum(x$flags[[v]] > 0), 1L)
  if (any(est > 0)) P(paste0("Some values were estimated rather than observed: ",
    paste0(names(est)[est > 0], " (", est[est > 0], " of ",
      vapply(names(est)[est > 0], function(v) sum(!is.na(x$data[[v]])), 1L), ")", collapse = ", "),
    "."))
  if (describe && !any(vapply(results, function(r) identical(r$method, "summary"), TRUE))) {
    s <- cm_summary(x, vars)
    for (n in names(s$tables)) Tb(n, s$tables[[n]])
    k <- min(length(vars), 8)
    G(
      if (any(est > 0)) "The series used. Colours mark values that were estimated rather than observed." else
        "The series used.",
      recolour(s$plots[[1]], palette, heat, diverging), min(7, 1.2 + 1.6 * ceiling(k / if (k > 2) 2 else 1)))
  }
  for (r in results) {
    H(r$title)
    for (s in r$text) P(s)
    for (n in names(r$tables)) Tb(n, r$tables[[n]])
    for (n in names(r$plots)) G(paste0(n, "."), recolour(r$plots[[n]], palette, heat, diverging), ht(n))
    if (length(r$warnings)) {
      P("Points to check before using these results", bt, kp)
      for (s in r$warnings) P(paste0("\u2022 ", s))
    }
  }
  H("Data preparation record")
  P("Every step applied to the data, in order. Use it to write your data section.")
  for (i in seq_along(x$notes)) P(paste0(i, ". ", x$notes[i]))
  H("Methods and references")
  ids <- unique(unlist(lapply(results, `[[`, "method")))
  refs <- c(
    unlist(lapply(METHODS[setdiff(intersect(ids, names(METHODS)), "connectv")], `[[`, "refs")),
    unlist(lapply(results, `[[`, "refs")))
  fl <- unlist(x$flags)
  if (any(fl == 4)) refs <- c(refs,
    "Dagum, E. B. and Cholette, P. A. (2006). Benchmarking, Temporal Distribution, and Reconciliation Methods for Time Series. Springer.")
  if (any(fl == 2)) refs <- c(refs,
    "Hyndman, R. J. and Khandakar, Y. (2008). Automatic time series forecasting: The forecast package for R. Journal of Statistical Software, 27(3).")
  used <- unique(c(unlist(lapply(results, `[[`, "engine")), "forecast"[any(fl %in% 2:3)]))
  own <- "own" %in% used
  used <- setdiff(used, "own")
  used <- used[is_installed(used)]
  P(paste0("Software: ", R.version.string, "; DJiTMetrics ", utils::packageVersion("DJiTMetrics"),
    if (length(used)) paste0("; packages ",
      paste0(used, " ", vapply(used, function(p) as.character(utils::packageVersion(p)), ""),
        collapse = ", ")),
    "."))
  if (own) {
    w <- unique(vapply(Filter(function(r) "own" %in% r$engine, results), `[[`, "", "title"))
    P(paste0(
      "Calculated wholly or partly with DJiTMetrics' own code, because no suitable package was found: ",
      paste(w, collapse = "; "), "."))
  }
  for (s in sort(unique(unname(refs)))) P(s)
  if (length(used)) {
    P("Please also cite the R packages that did the calculations:", bt)
    for (p in sort(used)) {
      z <- package_citation(p)
      if (!is.null(z)) P(z)
    }
  }
  if (length(code)) {
    H("R code that reproduces this analysis")
    cf <- officer::fp_text(font.family = "Courier New", font.size = 8.5)
    for (s in code) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(s, cf)))
  }
  print(doc, target = file)
  invisible(file)
}
