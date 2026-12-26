INK <- "#191919"
MUTED <- "#666666"
theme_cm <- function(size = 13) ggplot2::theme_minimal(base_size = size) +
  ggplot2::theme(text = ggplot2::element_text(colour = INK),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "#e6e6e6", linewidth = .3),
    axis.text = ggplot2::element_text(colour = MUTED),
    axis.title = ggplot2::element_text(colour = MUTED), legend.position = "top",
    legend.justification = "left", legend.title = ggplot2::element_blank(),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2)),
    plot.subtitle = ggplot2::element_text(colour = MUTED, margin = ggplot2::margin(b = 8)),
    plot.caption = ggplot2::element_text(colour = MUTED, hjust = 0, size = ggplot2::rel(.75)),
    plot.title.position = "plot", plot.caption.position = "plot",
    strip.text = ggplot2::element_text(face = "bold", hjust = 0),
    plot.margin = ggplot2::margin(10, 14, 8, 8))

# --- small building blocks used by the analysis results -----------------------
line_plot <- function(d, ylab, zero = FALSE, band = NULL, pal = PAL) {
  s <- if (is.factor(d$s)) levels(d$s) else unique(d$s)
  d$s <- factor(d$s, s)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, colour = .data$s))
  if (zero) g <- g + ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .4)
  if (!is.null(band)) g <- g + ggplot2::geom_ribbon(data = band,
    ggplot2::aes(x = .data$t, ymin = .data$lo, ymax = .data$hi), inherit.aes = FALSE,
    fill = pal[length(s)], alpha = .18)
  g <- g + ggplot2::geom_line(linewidth = .8) + ggplot2::scale_colour_manual(
    values = setNames(pal[seq_along(s)], s)) + theme_cm() + ggplot2::labs(x = NULL, y = ylab)
  if (length(s) == 1) g + ggplot2::guides(colour = "none") else g
}
coef_plot <- function(cf) {
  cf <- cf[!is.na(cf$Std_error),]
  if (!nrow(cf)) return(NULL)
  cf$Term <- factor(cf$Term, rev(unique(cf$Term)))
  ggplot2::ggplot(cf, ggplot2::aes(.data$Coefficient, .data$Term)) + ggplot2::geom_vline(
    xintercept = 0, colour = "grey60", linewidth = .4) + ggplot2::geom_segment(
      ggplot2::aes(x = .data$Coefficient - 1.96 * .data$Std_error,
        xend = .data$Coefficient + 1.96 * .data$Std_error, yend = .data$Term),
      colour = PAL[1], linewidth = .8) + ggplot2::geom_point(colour = PAL[1], size = 3) + theme_cm() +
    ggplot2::labs(x = "Coefficient with 95% interval", y = NULL)
}
bar_plot <- function(n, v, xlab, highlight = NULL) {
  d <- data.frame(n = factor(n, n[order(v)]), v = v,
    h = if (is.null(highlight)) TRUE else n %in% highlight)
  ggplot2::ggplot(d, ggplot2::aes(.data$v, .data$n, fill = .data$h)) + ggplot2::geom_col(
    width = .7) + ggplot2::scale_fill_manual(values = c(`TRUE` = PAL[1], `FALSE` = "#c3c9d1"),
      guide = "none") + ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = .4) +
    theme_cm() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank()) +
    ggplot2::labs(x = xlab, y = NULL)
}
irf_plot <- function(ir, vars) {
  H <- nrow(ir$irf[[1]]) - 1
  d <- do.call(rbind,
    lapply(vars,
      function(i) do.call(rbind,
        lapply(vars,
          function(r) data.frame(i = paste("Shock to", i), r = r, h = 0:H, y = ir$irf[[i]][, r],
            lo = if (is.null(ir$Lower)) NA else ir$Lower[[i]][, r],
            hi = if (is.null(ir$Upper)) NA else ir$Upper[[i]][, r])))))
  d$i <- factor(d$i, unique(d$i))
  d$r <- factor(d$r, vars)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$h, .data$y)) + ggplot2::geom_hline(yintercept = 0,
    colour = "grey60", linewidth = .4)
  if (!all(is.na(d$lo))) g <- g + ggplot2::geom_ribbon(
    ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = PAL[1], alpha = .15)
  g + ggplot2::geom_line(colour = PAL[1], linewidth = .8) + ggplot2::facet_grid(r ~ i,
    scales = "free_y", labeller = ggplot2::label_wrap_gen(16)) + theme_cm(
      if (length(vars) > 3) 10 else 12) + ggplot2::scale_x_continuous(
        breaks = function(l) unique(round(pretty(l, 4)))) + ggplot2::labs(
          x = "Periods after the shock", y = "Response of the variable named on the right")
}
fevd_plot <- function(fe, vars) {
  d <- do.call(rbind,
    lapply(vars,
      function(v) data.frame(v = v, h = rep(seq_len(nrow(fe[[v]])), length(vars)),
        s = rep(vars, each = nrow(fe[[v]])), y = 100 * as.vector(fe[[v]][, vars]))))
  d$s <- factor(d$s, vars)
  d$v <- factor(d$v, vars)
  ggplot2::ggplot(d, ggplot2::aes(.data$h, .data$y, fill = .data$s)) + ggplot2::geom_col(
    width = .85, colour = "white", linewidth = .2) + ggplot2::facet_wrap(~v) +
    ggplot2::scale_fill_manual(values = PAL) + ggplot2::scale_x_continuous(
      breaks = function(l) unique(round(pretty(l, 4)))) + theme_cm() + ggplot2::labs(x = "Horizon",
        y = "Share of variance (%)")
}
net_plot <- function(from, to, w, vars, net = NULL) {
  k <- length(vars)
  a <- pi / 2 - 2 * pi * (seq_len(k) - 1) / k
  P <- data.frame(v = vars, x = cos(a), y = sin(a))
  P$role <- if (is.null(net)) "Variable" else ifelse(net > 0, "Net transmitter", "Net receiver")
  P$sz <- if (is.null(net)) 1 else abs(net)
  i <- match(from, vars)
  j <- match(to, vars)
  dx <- P$x[j] - P$x[i]
  dy <- P$y[j] - P$y[i]
  L <- sqrt(dx^2 + dy^2)
  sh <- .17
  E <- data.frame(x = P$x[i] + dx / L * sh, y = P$y[i] + dy / L * sh, xe = P$x[j] - dx / L * sh,
    ye = P$y[j] - dy / L * sh, w = w)
  keep <- w >= quantile(w, .25) | length(w) < 8
  E <- E[keep,]
  pr <- if (max(E$w) > min(E$w)) .3 + 1.7 * E$w / max(E$w) else rep(.9, nrow(E))
  E$lw <- pr
  g <- ggplot2::ggplot() + ggplot2::geom_curve(data = E,
    ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xe, yend = .data$ye, linewidth = .data$lw),
    curvature = .12, colour = "#8b93a0",
    arrow = ggplot2::arrow(length = ggplot2::unit(3, "mm"), type = "closed")) +
    ggplot2::scale_linewidth_identity() + ggplot2::geom_point(data = P,
      ggplot2::aes(.data$x, .data$y, colour = .data$role, size = .data$sz)) +
    ggplot2::scale_size_area(max_size = 15, guide = "none") +
    ggplot2::scale_colour_manual(
      values = c(Variable = PAL[1], `Net transmitter` = PAL[1], `Net receiver` = PAL[2])) +
    ggplot2::guides(
      colour = if (is.null(net)) "none" else ggplot2::guide_legend(override.aes = list(size = 4)))
  P$lx <- P$x * 1.42
  P$ly <- P$y * 1.28
  g + ggplot2::geom_text(data = P, ggplot2::aes(.data$lx, .data$ly, label = .data$v), size = 4,
    colour = INK) + ggplot2::coord_equal(xlim = c(-1.75, 1.75), ylim = c(-1.45, 1.45)) +
    ggplot2::theme_void(base_size = 13) + ggplot2::theme(legend.position = "top",
      legend.title = ggplot2::element_blank(), plot.margin = ggplot2::margin(6, 6, 6, 6))
}

# --- the plot gallery ----------------------------------------------------------
PLOTS <- list(line = list("Line chart", "ts", 1:8, "Changes over time, on one scale."),
  panels = list("Multiple line graphs (one graph per variable)", "tsp", 1:16,
    "Each variable gets its own line graph, all in one figure. For panel data, the lines are the units you choose, or the average of all units."),
  index = list("Indexed lines (first period = 100)", "ts", 2:8,
    "Compares series with different units by growth since the start."),
  area = list("Area chart", "ts", 1, "One series, with the area below it filled."),
  stacked = list("Stacked area", "ts", 2:8,
    "How parts add up to a total. Needs parts of one whole."),
  returns = list("Price and returns", "ts", 1,
    "The series above and its returns below. Shows calm and turbulent periods."),
  retfreq = list("Returns at different frequencies", "ts", 1,
    "Daily, weekly, monthly, quarterly and annual returns of one series, as far as the data allow."),
  growth = list("Growth bars", "ts", 1, "Period-to-period growth, with falls in another colour."),
  rolling = list("Rolling mean and volatility", "ts", 1,
    "How the average and the variability change over time."),
  season = list("Seasonal plot", "ts", 1, "Each year as a line over quarters or months."),
  heat = list("Calendar heatmap", "ts", 1, "Year by quarter or month. Reveals seasonal patterns."),
  decompose = list("Trend and seasonal parts (STL)", "ts", 1,
    "Splits a series into trend, season and remainder."),
  acf = list("Autocorrelation (ACF and PACF)", "ts", 1, "Memory in a series. Helps to choose lags."),
  connected = list("Connected scatter", "ts", 2, "The path of two variables together over time."),
  scatter = list("Scatter with fitted line", "both", 2, "The relationship between two variables."),
  hist = list("Distribution (histogram and density)", "both", 1,
    "The shape of one variable against a normal curve."),
  box = list("Box plot by period", "both", 1, "Spread by decade, or by period for panels."),
  corr = list("Correlation heatmap", "both", 2:15, "All pairwise correlations at once."),
  spaghetti = list("All units, with highlights", "panel", 1,
    "Every unit as a line, with the chosen ones in colour."),
  facet = list("Multiple line graphs (one graph per unit)", "panel", 1,
    "One line graph per country or firm, for one variable."),
  meanband = list("Average and spread over time", "panel", 1,
    "The median unit with the middle 50% and 80%."),
  pheat = list("Heatmap (unit by period)", "panel", 1, "The whole panel in one picture."),
  rank = list("Ranked bars", "panel", 1, "Units ranked in one period, or by average."),
  dumbbell = list("Change between two periods (dumbbell)", "panel", 1,
    "Start and end values for each unit."),
  slope = list("Slope chart", "panel", 1, "Rises and falls between two periods."),
  bump = list("Rank over time (bump chart)", "panel", 1, "How rankings change."),
  ridge = list("Distribution over time (ridgeline)", "panel", 1,
    "How the whole distribution moves."),
  bubble = list("Bubble chart", "panel", 2:3, "Two variables across units, with a third as size."),
  within = list("Between and within scatter", "panel", 2,
    "Shows whether the relationship holds inside units, which is what fixed effects use."))
# charts that calculate their own changes
PLOTS_OWN <- c("growth", "returns", "retfreq", "index")
plot_choices <- function(panel) {
  g <- function(k) {
    z <- PLOTS[vapply(PLOTS, function(p) p[[2]] %in% k, TRUE)]
    setNames(names(z), vapply(z, `[[`, "", 1))
  }
  if (panel) {
    p <- g(c("tsp", "panel"))
    list("Panel data" = p[order(match(p, "spaghetti", 2L))], "Any data" = g("both"))
  } else list("Time series" = g(c("ts", "tsp")), "Any data" = g("both"))
}

parse_events <- function(txt, x) {
  txt <- trimws(unlist(strsplit(txt, "\n")))
  txt <- txt[txt != ""]
  if (!length(txt)) return(NULL)
  l <- period_labels(x)
  tn <- time_num(x)[seq_along(l)]
  do.call(rbind,
    lapply(txt, function(s) {
      m <- regmatches(s, regexec("^\\s*(.+?)\\s*:\\s*(.*)$", s))[[1]]
      per <- if (length(m)) m[2] else s
      lab <- if (length(m)) m[3] else ""
      pp <- trimws(strsplit(per, "\\s+(to|-)\\s+|(?<=[0-9]{4})-(?=[0-9]{4})", perl = TRUE)[[1]])
      fnd <- function(p, last) {
        i <- which(l == p)
        if (!length(i) && grepl("^[0-9]{4}$", p)) i <- which(startsWith(l, p))
        if (!length(i)) stop2("Event period not found in the data: ", p,
          ". Write, for example, 2008 to 2009: Crisis")
        if (last) max(i) else min(i)
      }
      a <- fnd(pp[1], FALSE)
      b <- if (length(pp) > 1) fnd(pp[2], TRUE) else a
      data.frame(a = tn[a], b = tn[b], lab = lab)
    }))
}
spread_labels <- function(y, gap) {
  o <- order(y)
  z <- y[o]
  for (it in 1:200) {
    d <- diff(z)
    i <- which(d < gap - 1e-9)
    if (!length(i)) break
    for (j in i) {
      m <- (gap - (z[j + 1] - z[j])) / 2
      if (m > 0) {
        z[j] <- z[j] - m
        z[j + 1] <- z[j + 1] + m
      }
    }
  }
  y[o] <- z
  y
}

# columns, and a height in inches that suits a figure 7 inches wide
multi_layout <- function(k, columns = 0) {
  n <- if (columns > 0) min(columns, k) else if (k <= 3) 1 else if (k <= 8) 2 else 3
  c(cols = n, height = max(3.5, min(9, .8 + 1.75 * ceiling(k / n))))
}

#' Draw a chart from the gallery
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param type Type of plot.
#' @param vars Names of the variables to use.
#' @param units Names of the units, such as countries.
#' @param period Period to show, for plots of one period.
#' @param period2 Second period, for comparisons.
#' @param title Title.
#' @param subtitle Subtitle.
#' @param source Text for the source note.
#' @param ylab Label of the vertical axis.
#' @param events Events to mark, such as "2008: Crisis".
#' @param log_scale Use a logarithmic scale?
#' @param points Show points on the lines?
#' @param end_labels Write the names at the ends of the lines?
#' @param palette Colours of lines and bars: "Vivid", "Journal (navy and green)",
#'   "Colour-blind friendly", "Energy (petrol and green)", "Earth (brown and plum)",
#'   "Jewel (purple and red)" or "Greys, for print", or your own colour codes.
#' @param heat Colours of heatmaps from low to high: "Blue", "Green", "Teal", "Orange", "Red",
#'   "Purple", "Grey", "Viridis (yellow to purple)" or "Cividis (yellow to navy)", or one colour code.
#' @param diverging Colours of heatmaps from negative to positive, such as "Blue to red",
#'   "Blue to orange", "Purple to green" or "Brown to teal", or two colour codes.
#' @param size Text size.
#' @param columns Number of columns of graphs. 0 chooses.
#' @param same_scale Same vertical scale in all graphs?
#' @param colours A different colour for each graph?
#' @param letters Letter the graphs (a), (b), (c)?
#' @param transform Show the data as they are ("none") or transformed, for example "log", "diff",
#'   "growth" (log return) or "simple" (simple return). See \code{\link{cm_transform}}.
#' @param every Convert to a lower frequency first: "week", "month", "quarter" or "year".
#' @param every_how Value of each longer period: the last one (prices), the average or the sum.
#' @return A \code{ggplot} object.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' cm_plot(dk, "panels", c("LRM", "LRY"))
#' @export
cm_plot <- function(x, type, vars, units = character(), period = "", period2 = "", title = "",
  subtitle = "", source = "", ylab = "", events = "", log_scale = FALSE, points = FALSE,
  end_labels = TRUE, palette = "Vivid", heat = "Blue", diverging = "Blue to red", size = 13, columns = 0, same_scale = FALSE,
  colours = FALSE, letters = FALSE, transform = "none", every = "", every_how = c("last", "average", "sum")) {
  every_how <- match.arg(every_how)
  if (!type %in% names(PLOTS)) stop2("Unknown chart type.")
  P <- PLOTS[[type]]
  need_num(x, vars)
  pal <- PAL
  pan <- is_panel(x)
  if (P[[2]] == "panel") need_panel(x)
  if (P[[2]] == "ts") need_series(x)
  if (!length(vars) %in% P[[3]]) stop2(P[[1]], " needs ",
    if (length(P[[3]]) == 1) paste(P[[3]], if (P[[3]] == 1) "variable" else "variables") else
      paste(min(P[[3]]), "to", max(P[[3]]), "variables"),
    ".")
  if (nzchar(every)) {
    x <- cm_to_lower_frequency(x, every, if (every_how == "average") vars else character(),
      if (every_how == "sum") vars else character())
    if (n_periods(x) < 3) stop2("There are too few periods at this frequency. Choose another one.")
  }
  if (transform != "none" && !type %in% PLOTS_OWN) {
    if (!transform %in% names(TRANSFORMS)) stop2("Unknown transformation.")
    k <- if (pan) x$ent else rep(1, nrow(x$data))
    for (v in vars) x$data[[v]] <- as.vector(unlist(lapply(unique(k),
      function(u) transform_values(x$data[[v]][k == u], transform, x, v))))
    # periods lost at the start are left out
    lost <- c(diff2 = 2, yoy = x$freq, diff = 1, dlog = 1, growth = 1, simple = 1, absret = 1, lag = 1)[transform]
    if (!is.na(lost)) x <- subset_rows(x, x$idx %in% sort(unique(x$idx))[-seq_len(lost)])
    if (!nzchar(ylab)) ylab <- if (length(vars) == 1 && !type %in% c("hist", "box")) paste0(vars, ": ",
      tolower(TRANSFORMS[[transform]][[2]])) else TRANSFORMS[[transform]][[2]]
    if (!type %in% c("line", "area", "panels") && !nzchar(subtitle)) subtitle <- paste0("Shown as: ",
      tolower(TRANSFORMS[[transform]][[2]]))
    if (type == "hist") ylab <- ""
  }
  D <- x$data
  tn <- time_num(x)
  l <- labels_of(x)
  th <- theme_cm(size)
  f <- list(t = tn[seq_len(n_periods(x))], lab = period_labels(x), dated = x$dated)
  TT <- length(f$t)
  ax <- axis_of(f)
  v <- vars[1]
  yl <- if (nzchar(ylab)) ylab else if (length(vars) == 1) v else NULL
  ev <- parse_events(events, x)
  step <- if (TT > 1) f$t[2] - f$t[1] else 1
  shade <- function(g, top = TRUE) {
    if (is.null(ev)) return(g)
    ev$a <- ev$a - step / 2
    ev$b <- ev$b + step / 2
    g$layers <- c(
      ggplot2::geom_rect(data = ev,
        ggplot2::aes(xmin = .data$a, xmax = .data$b, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
        fill = "#dfe3e9", alpha = .7),
      g$layers)
    if (top) g + ggplot2::geom_text(data = ev,
      ggplot2::aes(x = (.data$a + .data$b) / 2, y = Inf, label = .data$lab), inherit.aes = FALSE,
      vjust = 1.4, size = size / 4, colour = MUTED) else g
  }
  long <- function(M) {
    d <- do.call(rbind, lapply(names(M), function(n) data.frame(t = f$t, y = M[[n]], s = n)))
    d$s <- factor(d$s, names(M))
    d
  }
  ls <- if (log_scale) {
    if (any(D[vars] <= 0, na.rm = TRUE)) stop2("A log scale needs positive values only.")
    ggplot2::scale_y_log10()
  }
  lines <- function(d, cols, ylab) {
    s <- levels(d$s)
    ok <- d[!is.na(d$y),]
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, colour = .data$s)) +
      ggplot2::geom_line(linewidth = if (TT > 400) .4 else .9, na.rm = TRUE) +
      ggplot2::scale_colour_manual(values = setNames(cols, s)) + th + ax + ggplot2::labs(y = ylab)
    if (points) g <- g + ggplot2::geom_point(size = 1.8, na.rm = TRUE)
    if (end_labels && length(s) > 1) {
      e <- do.call(rbind, lapply(split(ok, ok$s), function(z) z[which.max(z$t),]))
      tr <- if (log_scale) log10 else identity
      bk <- if (log_scale) function(q) 10^q else identity
      rg <- diff(range(tr(ok$y)))
      e$ly <- bk(spread_labels(tr(e$y), rg * .055 * size / 13))
      g <- g + ggplot2::geom_text(data = e, ggplot2::aes(label = .data$s, y = .data$ly),
        colour = INK, hjust = 0, nudge_x = diff(range(f$t)) * .015, size = size / 3.6) +
        ggplot2::geom_point(data = e, size = 2.2) + ggplot2::coord_cartesian(clip = "off",
          xlim = range(f$t)) + ggplot2::theme(
            plot.margin = ggplot2::margin(10, 14 + max(nchar(s)) * size * .55, 8, 8))
    }
    if (length(s) == 1) g <- g + ggplot2::guides(colour = "none")
    g
  }
  rows <- if (pan) complete.cases(D[vars]) else complete.cases(D[vars])
  at_period <- function(p) {
    if (!nzchar(p)) p <- f$lab[TT]
    if (!p %in% f$lab) stop2("Choose a period that is in the data.")
    p
  }
  g <- switch(type, line = shade(lines(long(D[vars]), pal[seq_along(vars)], yl)) + ls,
    index = {
      M <- as.data.frame(lapply(D[vars], function(z) {
        b <- z[!is.na(z)][1]
        if (is.na(b) || b <= 0) stop2("Indexed lines need a positive first value.")
        100 * z / b
      }))
      shade(lines(long(M), pal[seq_along(vars)],
        if (nzchar(ylab)) ylab else "Index, first period = 100")) + ls
    },
    panels = {
      d <- if (!pan) long(D[vars]) else {
        us <- if (length(units)) units else units_of(x)
        if (length(units) > 8) stop2("Choose at most eight units for this chart.")
        do.call(rbind,
          lapply(vars, function(n) {
            M <- as_wide(x, n)[, us, drop = FALSE]
            if (length(units)) data.frame(t = f$t, y = as.vector(M), s = n, u = rep(us, each = TT)) else {
              a <- rowMeans(M, na.rm = TRUE)
              a[!is.finite(a)] <- NA
              data.frame(t = f$t, y = a, s = n)
            }
          }))
      }
      nm <- if (letters) paste0("(", base::letters[seq_along(vars)], ") ", vars) else vars
      d$s <- factor(nm[match(as.character(d$s), vars)], nm)
      multi <- !is.null(d$u)
      if (multi) d$u <- factor(d$u, units)
      g <- if (multi) ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, colour = .data$u)) else
        if (colours) ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, colour = .data$s)) else
        ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y))
      one <- !multi && !colours
      ln <- list(linewidth = if (TT > 400) .4 else .8, na.rm = TRUE)
      pt <- list(size = 1.5, na.rm = TRUE)
      if (one) ln$colour <- pt$colour <- pal[1]
      g <- shade(
        g + do.call(ggplot2::geom_line, ln) + if (points) do.call(ggplot2::geom_point, pt), FALSE)
      if (!one) {
        k <- if (multi) units else nm
        g <- g + ggplot2::scale_colour_manual(values = setNames(rep_len(pal, length(k)), k)) +
          if (!multi) ggplot2::guides(colour = "none")
      }
      g + ggplot2::facet_wrap(~s, scales = if (same_scale) "fixed" else "free_y",
        ncol = multi_layout(length(vars), columns)[["cols"]]) +
        axis_of(f, 4) + th +
        ggplot2::theme(panel.spacing.x = ggplot2::unit(1.4, "lines"),
          panel.spacing.y = ggplot2::unit(1, "lines")) + ggplot2::labs(
            x = if (x$dated || !is.null(day_labels(x))) NULL else "Row", y = if (nzchar(ylab)) ylab,
            caption = if (pan && !multi) paste0("Average across ", length(us), " units")) + ls
    },
    area = shade(ggplot2::ggplot(data.frame(t = f$t, y = D[[v]]), ggplot2::aes(.data$t, .data$y)) +
        ggplot2::geom_area(fill = pal[1], alpha = .2, na.rm = TRUE) + ggplot2::geom_line(
          colour = pal[1], linewidth = .9, na.rm = TRUE)) + th + ax + ggplot2::labs(y = yl),
    stacked = {
      if (any(D[vars] < 0, na.rm = TRUE)) stop2("Stacked areas need values of zero or more.")
      d <- long(D[vars])
      d <- d[rep(rows, length(vars)),]
      shade(ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, fill = .data$s)) +
          ggplot2::geom_area(colour = "white", linewidth = .5) +
          ggplot2::scale_fill_manual(values = pal)) + th + ax + ggplot2::labs(y = yl)
    },
    returns = {
      kd <- if (transform %in% c("simple", "diff")) transform else "growth"
      z <- transform_values(D[[v]], kd, x, v)
      pn <- c(v, TRANSFORMS[[kd]][[2]])
      if (kd == "growth") pn[2] <- "Log return (%)"
      d <- data.frame(t = f$t, y = D[[v]], p = factor(pn[1], pn))
      e <- data.frame(t = f$t, y = z, p = factor(pn[2], pn))
      e <- e[!is.na(e$y),]
      shade(ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y)) +
          ggplot2::geom_line(colour = pal[1], linewidth = if (TT > 400) .5 else .9, na.rm = TRUE) +
          ggplot2::geom_segment(data = e, ggplot2::aes(xend = .data$t, yend = 0), colour = pal[2],
            linewidth = max(.25, min(3, 300 / TT))) +
          ggplot2::facet_wrap(~p, ncol = 1, scales = "free_y"), FALSE) + th + ax +
        ggplot2::labs(y = if (nzchar(ylab)) ylab)
    },
    retfreq = {
      kd <- if (transform %in% c("simple", "diff")) transform else "growth"
      own <- if (!is.null(day_labels(x))) if (length(lower_choices(x)) == 4) "Daily" else "Weekly" else
        c("12" = "Monthly", "4" = "Quarterly", "1" = "Annual")[[as.character(x$freq)]]
      if (!x$dated && is.null(day_labels(x))) stop2("Set a time column with dates on tab 1 first.")
      z0 <- x
      z0$data <- x$data[, c(x$time, v), drop = FALSE]
      z0$flags <- x$flags[, c(x$time, v), drop = FALSE]
      L <- c(setNames(list(z0), own), lapply(lower_choices(x), function(e) tryCatch(
        cm_to_lower_frequency(z0, e), error = function(e) NULL)))
      L <- Filter(function(q) !is.null(q) && n_periods(q) >= 6, L)
      yr <- function(q) {
        dd <- day_labels(q)
        if (is.null(dd)) time_num(q) + if (q$freq > 1) .5 / q$freq else .5 else
          as.POSIXlt(dd)$year + 1900 + as.POSIXlt(dd)$yday / 365.25
      }
      B <- lapply(names(L), function(n) {
        y <- transform_values(L[[n]]$data[[v]], kd, L[[n]], v)
        data.frame(t = yr(L[[n]]), y = y, n = length(y), s = paste0(n, " (SD ",
          num(sd(y, na.rm = TRUE), 2), ")"))
      })
      d <- do.call(rbind, B)
      d <- d[!is.na(d$y),]
      d$s <- factor(d$s, unique(d$s))
      ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_segment(
        ggplot2::aes(xend = .data$t, yend = 0, linewidth = pmax(.25, pmin(4, 250 / .data$n))),
        colour = pal[1]) + ggplot2::scale_linewidth_identity() + ggplot2::geom_hline(yintercept = 0,
          colour = "grey50", linewidth = .3) + ggplot2::facet_wrap(~s, ncol = 1, scales = "free_y") +
        th + ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, 7)))) +
        ggplot2::labs(x = NULL, y = if (nzchar(ylab)) ylab else if (kd == "diff")
          paste0("Change of ", v) else paste0("Return of ", v, " (%)"),
          caption = "SD is the standard deviation of the returns.")
    },
    growth = {
      z <- D[[v]]
      if (any(z <= 0, na.rm = TRUE)) stop2("Growth needs positive values.")
      d <- data.frame(t = f$t, y = c(NA, 100 * (z[-1] / z[-TT] - 1)))
      d <- d[!is.na(d$y),]
      d$s <- factor(ifelse(d$y >= 0, "Rise", "Fall"), c("Rise", "Fall"))
      shade(ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, fill = .data$s)) +
          ggplot2::geom_col(width = step * .8) + ggplot2::scale_fill_manual(
            values = c(Rise = pal[1], Fall = pal[2]))) + ggplot2::geom_hline(yintercept = 0,
              colour = "grey50", linewidth = .4) + th + ax + ggplot2::labs(
                y = if (nzchar(ylab)) ylab else paste0("Growth of ", v, " (%)"))
    },
    rolling = {
      z <- D[[v]]
      w <- if (x$dated) c("1" = 5, "4" = 8, "12" = 12)[[as.character(x$freq)]] else 22
      if (TT < 2 * w) stop2("The series is too short for a rolling window of ", w, " periods.")
      r <- function(fn) c(rep(NA, w - 1), vapply(w:TT, function(i) fn(z[(i - w + 1):i]), 1))
      pn <- c(paste0(v, " and its rolling mean"), "Rolling standard deviation")
      d <- rbind(data.frame(t = f$t, y = z, s = "Series", p = pn[1]),
        data.frame(t = f$t, y = r(mean), s = "Rolling mean", p = pn[1]),
        data.frame(t = f$t, y = r(sd), s = "Rolling standard deviation", p = pn[2]))
      d$s <- factor(d$s, unique(d$s))
      d$p <- factor(d$p, pn)
      shade(
        ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y, colour = .data$s)) +
          ggplot2::geom_line(linewidth = .8, na.rm = TRUE),
        FALSE) + ggplot2::scale_colour_manual(values = c("#aab2bd", pal[1], pal[2])) +
        ggplot2::facet_wrap(~p, ncol = 1, scales = "free_y") + th + ax + ggplot2::labs(y = NULL,
          caption = paste0("Window of ", w, " periods"))
    },
    season = ,
    heat = {
      if (x$freq == 1) stop2("This chart needs quarterly or monthly data.",
        if (length(lower_choices(x))) " Choose Monthly under Frequency.")
      lb <- if (x$freq == 4) paste0("Q", 1:4) else month.abb
      d <- data.frame(yr = x$idx %/% x$freq, p = factor(lb[x$idx %% x$freq + 1], lb), y = D[[v]])
      if (type == "heat") ggplot2::ggplot(d,
        ggplot2::aes(.data$p, factor(.data$yr, rev(sort(unique(.data$yr)))), fill = .data$y)) +
        ggplot2::geom_tile(colour = "white", linewidth = .6) +
        (if (any(d$y < 0, na.rm = TRUE) && any(d$y > 0, na.rm = TRUE)) div_scale(
          max(abs(d$y), na.rm = TRUE), v) else seq_scale(v)) + th +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "right",
          legend.title = ggplot2::element_text()) + ggplot2::labs(x = NULL, y = NULL) else {
        last <- max(d$yr)
        d <- d[!is.na(d$y),]
        ggplot2::ggplot(d, ggplot2::aes(.data$p, .data$y, group = .data$yr)) +
          ggplot2::geom_line(data = d[d$yr != last,], ggplot2::aes(colour = .data$yr),
            linewidth = .5) + ggplot2::scale_colour_gradient(low = "#dbe1e8", high = "#7f8c9b",
              name = "Year", breaks = function(l) unique(round(pretty(l, 3)))) +
          ggplot2::geom_line(data = d[d$yr == last,], colour = pal[1], linewidth = 1.2) +
          ggplot2::geom_point(data = d[d$yr == last,], colour = pal[1], size = 2) + th +
          ggplot2::theme(legend.title = ggplot2::element_text()) + ggplot2::labs(x = NULL, y = yl,
            caption = paste0("Highlighted: ", last))
      }
    },
    decompose = {
      z <- D[[v]]
      ok <- which(!is.na(z))
      if (x$freq == 1) stop2("This chart needs quarterly or monthly data.",
        if (length(lower_choices(x))) " Choose Monthly under Frequency.")
      if (length(ok) < 2 * x$freq + 1 || any(diff(ok) != 1)) stop2(
        "This chart needs more than two full years without gaps.")
      s <- stats::stl(ts(z[ok], frequency = x$freq, start = c(1, x$idx[ok[1]] %% x$freq + 1)),
        "periodic")$time.series
      n <- c("Data", "Trend", "Seasonal", "Remainder")
      d <- data.frame(t = rep(f$t[ok], 4),
        y = c(z[ok], s[, "trend"], s[, "seasonal"], s[, "remainder"]),
        s = factor(rep(n, each = length(ok)), n))
      shade(
        ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_line(colour = pal[1],
          linewidth = .7),
        FALSE) + ggplot2::facet_wrap(~s, ncol = 1, scales = "free_y") +
        ggplot2::scale_y_continuous(n.breaks = 4) + th + ax + ggplot2::labs(y = NULL)
    },
    acf = {
      z <- D[[v]]
      ok <- which(!is.na(z))
      if (any(diff(ok) != 1)) stop2(v, " has gaps. Fill them on tab 3 first.")
      z <- z[ok]
      L <- min(if (x$freq == 1) 15 else 3 * x$freq, length(z) %/% 3)
      if (!x$dated) L <- min(30, length(z) %/% 3)
      d <- rbind(data.frame(l = 1:L, y = stats::acf(z, L, plot = FALSE)$acf[-1], s = "ACF"),
        data.frame(l = 1:L, y = as.vector(stats::pacf(z, L, plot = FALSE)$acf), s = "PACF"))
      b <- 1.96 / sqrt(length(z))
      ggplot2::ggplot(d, ggplot2::aes(.data$l, .data$y)) + ggplot2::annotate("rect", xmin = -Inf,
        xmax = Inf, ymin = -b, ymax = b, fill = "#dfe3e9", alpha = .7) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = .4) +
        ggplot2::geom_segment(ggplot2::aes(xend = .data$l, yend = 0), colour = pal[1],
          linewidth = .9) + ggplot2::geom_point(colour = pal[1], size = 2) +
        ggplot2::facet_wrap(~s, ncol = 1) + th + ggplot2::labs(x = "Lag", y = NULL,
          caption = "Shaded: 95% band for no autocorrelation")
    },
    connected = {
      d <- data.frame(a = D[[vars[1]]], b = D[[vars[2]]], l = f$lab)[rows,]
      n <- nrow(d)
      k <- unique(round(seq(1, n, length.out = min(n, 7))))
      ggplot2::ggplot(d, ggplot2::aes(.data$a, .data$b)) + ggplot2::geom_path(colour = pal[1],
        linewidth = .7) + ggplot2::geom_point(colour = pal[1], size = 1.6) +
        ggplot2::geom_point(data = d[k,], colour = pal[2], size = 2.8) +
        ggplot2::geom_text(data = d[k,], ggplot2::aes(label = .data$l), vjust = -1,
          size = size / 3.8, colour = INK, check_overlap = TRUE) + th + ggplot2::labs(x = vars[1],
            y = if (nzchar(ylab)) ylab else vars[2])
    },
    scatter = {
      d <- data.frame(a = D[[vars[1]]], b = D[[vars[2]]], u = if (pan) x$ent else "")[rows,]
      r <- cor(d$a, d$b)
      hi <- pan && length(units) > 0
      if (length(units) > 3) stop2("Highlight at most three units in this chart.")
      g <- ggplot2::ggplot(d, ggplot2::aes(.data$a, .data$b)) + ggplot2::geom_point(
        colour = if (hi) "#c3c9d1" else pal[1], alpha = if (nrow(d) > 300) .4 else .75,
        size = if (nrow(d) > 1000) 1 else 2)
      if (hi) g <- g + ggplot2::geom_point(
        data = transform(d[d$u %in% units,], u = factor(d$u[d$u %in% units], units)),
        ggplot2::aes(colour = .data$u), size = 2.4) + ggplot2::scale_colour_manual(values = pal)
      g + ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = INK, fill = "#9aa3ae",
        linewidth = .7, alpha = .25) + th + ggplot2::labs(x = vars[1],
          y = if (nzchar(ylab)) ylab else vars[2],
          caption = paste0("Correlation ", num(r, 2), ", N = ", nrow(d))) + if (log_scale) list(
            ggplot2::scale_x_log10(), ggplot2::scale_y_log10())
    },
    hist = {
      z <- D[[v]][!is.na(D[[v]])]
      b <- max(8, min(60, grDevices::nclass.FD(z)))
      d <- data.frame(y = z)
      ds <- stats::density(z)
      xs <- seq(min(z), max(z), length.out = 200)
      K <- rbind(data.frame(x = ds$x, y = ds$y, s = "Density"),
        data.frame(x = xs, y = stats::dnorm(xs, mean(z), sd(z)), s = "Normal curve"))
      ggplot2::ggplot(d, ggplot2::aes(.data$y)) + ggplot2::geom_histogram(
        ggplot2::aes(y = ggplot2::after_stat(density)), bins = b, fill = "#c9d3de",
        colour = "white", linewidth = .4) + ggplot2::geom_line(data = K,
          ggplot2::aes(.data$x, .data$y, colour = .data$s), linewidth = .9) +
        ggplot2::scale_colour_manual(values = c(Density = pal[1], `Normal curve` = pal[2])) + th +
        ggplot2::labs(x = v, y = "Density", caption = paste0("N = ", length(z)))
    },
    box = {
      if (pan && TT <= 25) { d <- data.frame(p = factor(l, f$lab), y = D[[v]]) } else {
        if (!x$dated) stop2("This chart needs annual, quarterly or monthly data.")
        y <- floor(tn + 1e-6)
        d <- data.frame(p = factor(paste0(y %/% 10 * 10, "s")), y = D[[v]])
      }
      d <- d[!is.na(d$y),]
      lv <- levels(d$p)
      ggplot2::ggplot(d, ggplot2::aes(.data$p, .data$y)) + ggplot2::geom_boxplot(fill = "#dceafb",
        colour = "#1757ac", width = .6, linewidth = .4, outlier.size = 1.2, outlier.alpha = .5) +
        ggplot2::scale_x_discrete(breaks = lv[seq(1, length(lv), by = ceiling(length(lv) / 12))]) +
        th + ls + ggplot2::labs(x = NULL, y = yl)
    },
    corr = {
      C <- cor(D[vars], use = "pairwise.complete.obs")
      d <- expand.grid(a = vars, b = vars)
      d$r <- as.vector(C)
      d <- d[as.integer(d$a) <= as.integer(d$b),]
      d$a <- factor(d$a, vars)
      d$b <- factor(d$b, rev(vars))
      ggplot2::ggplot(d, ggplot2::aes(.data$a, .data$b, fill = .data$r)) +
        ggplot2::geom_tile(colour = "white", linewidth = 1) + ggplot2::geom_text(
          ggplot2::aes(label = num(.data$r, 2)), colour = ifelse(abs(d$r) > .55, "white", INK),
          size = min(size / 3.4, 38 / length(vars))) + div_scale(1, "Correlation") +
        ggplot2::coord_equal() + th + ggplot2::theme(panel.grid = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), legend.position = "right",
          legend.title = ggplot2::element_text()) + ggplot2::labs(x = NULL, y = NULL)
    },
    spaghetti = {
      us <- units_of(x)
      if (!length(units)) {
        m <- tapply(D[[v]], x$ent, mean, na.rm = TRUE)
        units <- names(sort(m, decreasing = TRUE))[1:min(3, length(us))]
      }
      if (length(units) > 8) stop2("Highlight at most eight units.")
      d <- data.frame(t = tn, y = D[[v]], s = x$ent)
      bg <- d[!d$s %in% units,]
      h <- d[d$s %in% units,]
      h$s <- factor(h$s, units)
      g <- lines(h, pal[seq_along(units)], yl)
      if (nrow(bg)) g$layers <- c(
        ggplot2::geom_line(data = bg, ggplot2::aes(.data$t, .data$y, group = .data$s),
          inherit.aes = FALSE, colour = "#cfd4db", linewidth = .4, na.rm = TRUE),
        g$layers)
      shade(g) + ls
    },
    facet = {
      us <- if (length(units)) units else units_of(x)
      if (length(us) > 40) stop2("Choose at most 40 units for this chart.")
      d <- data.frame(t = tn, y = D[[v]], s = factor(x$ent, us))
      d <- d[!is.na(d$s),]
      shade(
        ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_line(colour = pal[1],
          linewidth = .7, na.rm = TRUE),
        FALSE) + ggplot2::facet_wrap(~s, scales = if (points) "free_y" else "fixed") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(size = ggplot2::rel(.8))) + th +
        ggplot2::labs(x = NULL, y = yl, caption = if (points) "Each panel has its own scale") +
        ggplot2::scale_x_continuous(
          breaks = function(z) {
            b <- unique(round(pretty(z, 3)))
            if (x$dated) b else b[b %in% f$t]
          },
          labels = function(b) if (x$dated) b else f$lab[match(b, f$t)]) + ls
    },
    meanband = {
      M <- as_wide(x, v)
      q <- t(apply(M, 1, quantile, c(.1, .25, .5, .75, .9), na.rm = TRUE))
      d <- data.frame(t = f$t, a = q[, 1], b = q[, 2], m = q[, 3], c = q[, 4], e = q[, 5],
        mean = rowMeans(M, na.rm = TRUE))
      B <- rbind(data.frame(t = d$t, lo = d$a, hi = d$e, s = "Middle 80% of units"),
        data.frame(t = d$t, lo = d$b, hi = d$c, s = "Middle 50% of units"))
      B$s <- factor(B$s, unique(B$s))
      K <- rbind(data.frame(t = d$t, y = d$m, s = "Median"),
        data.frame(t = d$t, y = d$mean, s = "Mean"))
      shade(ggplot2::ggplot(K, ggplot2::aes(.data$t, .data$y)) + ggplot2::geom_ribbon(data = B,
        ggplot2::aes(x = .data$t, ymin = .data$lo, ymax = .data$hi, fill = .data$s),
        inherit.aes = FALSE) + ggplot2::geom_line(ggplot2::aes(colour = .data$s), linewidth = .9)) +
        ggplot2::scale_fill_manual(values = c("#e3eefc", "#b6d5f8")) +
        ggplot2::scale_colour_manual(values = c(Median = pal[1], Mean = pal[2])) + th + ax +
        ggplot2::labs(y = yl) + ls
    },
    pheat = {
      d <- data.frame(t = tn, y = D[[v]], u = x$ent)
      if (length(units)) d <- d[d$u %in% units,]
      m <- sort(tapply(d$y, d$u, mean, na.rm = TRUE))
      d$u <- factor(d$u, names(m))
      neg <- any(d$y < 0, na.rm = TRUE) && any(d$y > 0, na.rm = TRUE)
      ggplot2::ggplot(d,
        ggplot2::aes(.data$t, .data$u, fill = if (log_scale) log10(.data$y) else .data$y)) +
        ggplot2::geom_tile(colour = if (length(m) < 40 && TT < 60) "white" else NA, linewidth = .4) + (if (
          neg) div_scale(max(abs(d$y), na.rm = TRUE), v) else seq_scale(
            if (log_scale) paste0(v, " (log10)") else v)) + th + ax +
        ggplot2::scale_y_discrete(breaks = function(b) if (length(b) > 50) b[
          seq(1, length(b), ceiling(length(b) / 40))] else b) + ggplot2::theme(
            panel.grid = ggplot2::element_blank(), legend.position = "right",
            legend.title = ggplot2::element_text()) + ggplot2::labs(y = NULL,
              caption = "Units sorted by their average")
    },
    rank = {
      if (nzchar(period)) {
        p <- at_period(period)
        z <- D[[v]][l == p]
        cp <- p
      } else {
        z <- tapply(D[[v]], factor(x$ent, units_of(x)), mean, na.rm = TRUE)
        cp <- paste("average,", f$lab[1], "to", f$lab[TT])
      }
      n <- units_of(x)
      ok <- !is.na(z)
      z <- as.numeric(z[ok])
      n <- n[ok]
      o <- order(-z)
      cap <- NULL
      if (length(z) > 40) {
        cap <- paste0("Top 40 of ", length(z), " units")
        o <- o[1:40]
      }
      bar_plot(n[o], z[o], if (nzchar(ylab)) ylab else paste0(v, " (", cp, ")"),
        if (length(units)) units) + th + ggplot2::theme(
          panel.grid.major.y = ggplot2::element_blank()) + ggplot2::labs(caption = cap)
    },
    dumbbell = ,
    slope = {
      a <- if (nzchar(period)) at_period(period) else f$lab[1]
      b <- if (nzchar(period2)) at_period(period2) else f$lab[TT]
      if (a == b) stop2("Choose two different periods.")
      d <- data.frame(u = units_of(x), a = D[[v]][l == a], b = D[[v]][l == b])
      d <- d[complete.cases(d),]
      if (length(units) && type == "dumbbell") d <- d[d$u %in% units,]
      if (!nrow(d)) stop2("No unit has values in both periods.")
      if (nrow(d) > 40) {
        o <- order(-abs(d$b - d$a))[1:40]
        d <- d[o,]
        cap <- "The 40 units with the largest change"
      } else cap <- NULL
      if (type == "dumbbell") {
        d$u <- factor(d$u, d$u[order(d$b)])
        K <- rbind(data.frame(u = d$u, y = d$a, s = a), data.frame(u = d$u, y = d$b, s = b))
        K$s <- factor(K$s, c(a, b))
        ggplot2::ggplot(K, ggplot2::aes(.data$y, .data$u)) + ggplot2::geom_segment(data = d,
          ggplot2::aes(x = .data$a, xend = .data$b, y = .data$u, yend = .data$u),
          colour = "#c3c9d1", linewidth = 1.3) + ggplot2::geom_point(
            ggplot2::aes(colour = .data$s), size = 3.2) + ggplot2::scale_colour_manual(
              values = c(pal[2], pal[1])) + th + (if (log_scale) ggplot2::scale_x_log10()) +
          ggplot2::labs(x = yl, y = NULL, caption = cap)
      } else {
        K <- rbind(data.frame(u = d$u, x = 1, y = d$a), data.frame(u = d$u, x = 2, y = d$b))
        K$s <- factor(ifelse(rep(d$b >= d$a, 2), "Rise", "Fall"), c("Rise", "Fall"))
        show <- if (length(units)) units else if (nrow(d) <= 15) d$u else d$u[
          order(-abs(d$b - d$a))[1:12]]
        E <- d[d$u %in% show,]
        rg <- diff(range(K$y))
        E$la <- spread_labels(E$a, rg * .05)
        E$lb <- spread_labels(E$b, rg * .05)
        ggplot2::ggplot(K, ggplot2::aes(.data$x, .data$y, group = .data$u, colour = .data$s)) +
          ggplot2::geom_line(linewidth = .8) + ggplot2::geom_point(size = 2.2) +
          ggplot2::scale_colour_manual(values = c(Rise = pal[1], Fall = pal[2]), drop = FALSE) +
          ggplot2::geom_text(data = E, ggplot2::aes(x = 1.96, y = .data$la, label = .data$u),
            x = .96, inherit.aes = FALSE, hjust = 1, size = size / 4, colour = INK) +
          ggplot2::geom_text(data = E, ggplot2::aes(y = .data$lb, label = .data$u), x = 2.04,
            inherit.aes = FALSE, hjust = 0, size = size / 4, colour = INK) +
          ggplot2::scale_x_continuous(breaks = 1:2, labels = c(a, b), limits = c(.5, 2.5)) + th +
          ggplot2::theme(panel.grid.major.x = ggplot2::element_blank()) + ggplot2::labs(x = NULL,
            y = yl, caption = cap)
      }
    },
    bump = {
      M <- as_wide(x, v)
      if (length(units) > 8) stop2("Highlight at most eight units.")
      R <- t(apply(-M, 1, rank, na.last = "keep", ties.method = "first"))
      us <- colnames(M)
      if (!length(units)) units <- us[order(R[TT,])][1:min(5, length(us))]
      mx <- min(max(R, na.rm = TRUE), 20)
      d <- data.frame(t = f$t, y = as.vector(R), s = rep(us, each = TT))
      d$y[d$y > mx] <- NA
      h <- d[d$s %in% units,]
      h$s <- factor(h$s, units)
      e <- h[h$t == max(h$t) & !is.na(h$y),]
      ggplot2::ggplot(d[!d$s %in% units,], ggplot2::aes(.data$t, .data$y, group = .data$s)) +
        ggplot2::geom_line(colour = "#d8dce2", linewidth = .6, na.rm = TRUE) +
        ggplot2::geom_line(data = h, ggplot2::aes(colour = .data$s), linewidth = 1.2, na.rm = TRUE) +
        ggplot2::geom_point(data = h, ggplot2::aes(colour = .data$s),
          size = if (TT > 30) 1.2 else 2.2, na.rm = TRUE) + ggplot2::scale_colour_manual(
            values = setNames(pal[seq_along(units)], units)) + ggplot2::geom_text(data = e,
              ggplot2::aes(label = .data$s), hjust = 0, nudge_x = diff(range(f$t)) * .02,
              size = size / 3.8, colour = INK) + ggplot2::scale_y_reverse(
                breaks = unique(c(1, seq(5, mx, 5)))) + ggplot2::coord_cartesian(clip = "off") +
        th + ax + ggplot2::theme(
          plot.margin = ggplot2::margin(10, 14 + max(nchar(units)) * size * .55, 8, 8)) +
        ggplot2::labs(y = "Rank (1 = highest)",
          caption = if (max(R, na.rm = TRUE) > mx) paste("Top", mx, "ranks shown"))
    },
    ridge = {
      k <- unique(round(seq(1, TT, length.out = min(TT, 10))))
      z <- if (log_scale) {
        if (any(D[[v]] <= 0, na.rm = TRUE)) stop2("A log scale needs positive values only.")
        log10(D[[v]])
      } else D[[v]]
      d <- do.call(rbind,
        lapply(seq_along(k), function(i) {
          q <- z[l == f$lab[k[i]]]
          q <- q[!is.na(q)]
          if (length(q) < 5) return(NULL)
          e <- stats::density(q)
          data.frame(x = e$x, h = e$y, i = i)
        }))
      if (is.null(d)) stop2("At least five units are needed.")
      d$h <- d$h / max(d$h) * 1.7
      g <- ggplot2::ggplot()
      for (i in rev(seq_along(k))) {
        q <- d[d$i == i,]
        q$b <- length(k) - i + 1
        g <- g + ggplot2::geom_ribbon(data = q,
          ggplot2::aes(x = .data$x, ymin = .data$b, ymax = .data$b + .data$h), fill = pal[1],
          alpha = .55, colour = "white", linewidth = .5)
      }
      g$layers <- rev(g$layers)
      g$layers <- rev(g$layers)
      g + ggplot2::scale_y_continuous(breaks = seq_along(k), labels = rev(f$lab[k])) + th +
        ggplot2::labs(x = if (log_scale) paste0(v, " (log10)") else v, y = NULL)
    },
    bubble = {
      p <- at_period(period)
      s <- l == p
      if (length(units) > 3) stop2("Highlight at most three units in this chart.")
      d <- data.frame(u = x$ent[s], a = D[[vars[1]]][s], b = D[[vars[2]]][s],
        z = if (length(vars) > 2) D[[vars[3]]][s] else 1)
      d <- d[complete.cases(d),]
      if (!nrow(d)) stop2("No unit has all variables in ", p, ".")
      if (length(vars) > 2 && any(d$z < 0)) stop2("The size variable must not be negative.")
      d$h <- if (length(units)) d$u %in% units else TRUE
      lb <- if (length(units)) d[d$h,] else d[order(-d$z),][1:min(nrow(d), 12),]
      g <- ggplot2::ggplot(d, ggplot2::aes(.data$a, .data$b)) + ggplot2::geom_point(
        ggplot2::aes(size = .data$z), fill = ifelse(d$h, pal[1], "#c3c9d1"), colour = "white",
        shape = 21, alpha = .75, stroke = .8) + ggplot2::geom_text(data = lb,
          ggplot2::aes(label = .data$u), size = size / 4, vjust = -1.3, colour = INK,
          check_overlap = TRUE) + th + ggplot2::theme(legend.title = ggplot2::element_text()) +
        ggplot2::labs(x = vars[1], y = if (nzchar(ylab)) ylab else vars[2], caption = p)
      g <- g + if (length(vars) > 2) list(
        ggplot2::scale_size_area(max_size = 16, name = vars[3], n.breaks = 4,
          guide = ggplot2::guide_legend(override.aes = list(fill = pal[1]))),
        if (!log_scale) list(ggplot2::scale_x_continuous(expand = ggplot2::expansion(.1)),
          ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(.12, .2))))) else
        ggplot2::scale_size_identity()
      if (length(vars) == 2) g$layers[[1]]$aes_params$size <- 4
      if (log_scale) g + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() else g
    }, within = {
      d <- data.frame(a = D[[vars[1]]], b = D[[vars[2]]], u = x$ent)[rows,]
      m <- stats::aggregate(d[1:2], list(u = d$u), mean)
      w <- data.frame(a = d$a - stats::ave(d$a, d$u), b = d$b - stats::ave(d$b, d$u))
      n <- c("Between units (averages)", "Within units (over time)")
      K <- rbind(data.frame(m[2:3], s = n[1]), data.frame(w, s = n[2]))
      K$s <- factor(K$s, n)
      ggplot2::ggplot(K, ggplot2::aes(.data$a, .data$b)) + ggplot2::geom_point(colour = pal[1],
        alpha = .55, size = 1.8) + ggplot2::geom_smooth(method = "lm", formula = y ~ x,
          colour = pal[2], fill = "#9aa3ae", linewidth = .8, alpha = .25) +
        ggplot2::facet_wrap(~s, scales = "free") + th + ggplot2::labs(x = vars[1],
          y = if (nzchar(ylab)) ylab else vars[2])
    })
  if (type %in% c("dumbbell", "rank") && nrow(g$data) > 25) g <- g + ggplot2::theme(
    axis.text.y = ggplot2::element_text(size = ggplot2::rel(.75)))
  lb <- list()
  if (nzchar(title)) lb$title <- title
  if (nzchar(subtitle)) lb$subtitle <- subtitle
  if (nzchar(source)) lb$caption <- paste(c(g$labels$caption, paste("Source:", source)),
    collapse = ". ")
  if (length(lb)) g <- g + do.call(ggplot2::labs, lb)
  g <- recolour(g, palette, heat, diverging)
  if (type == "panels") attr(g, "cm_height") <- multi_layout(length(vars), columns)[["height"]]
  g
}

#' Save a chart as PNG, PDF, SVG or TIFF
#' @param plot A plot from \code{\link{cm_plot}}.
#' @param file Path of the picture, ending in .png, .pdf or similar.
#' @param width Width in inches.
#' @param height Height in inches.
#' @param dpi Resolution.
#' @return The path of the file, invisibly.
#' @export
cm_save_plot <- function(plot, file, width = 7, height = 4.5, dpi = 300) {
  ext <- tolower(tools::file_ext(file))
  if (!ext %in% c("png", "pdf", "svg", "tiff")) stop2(
    "Use a file name ending in .png, .pdf, .svg or .tiff.")
  dev <- switch(ext, png = function(...) grDevices::png(..., units = "in", res = dpi),
    tiff = function(...) grDevices::tiff(..., units = "in", res = dpi, compression = "lzw"),
    pdf = grDevices::pdf, svg = grDevices::svg)
  dev(file, width = width, height = height, bg = "white")
  on.exit(grDevices::dev.off())
  suppressWarnings(print(plot))
  invisible(file)
}
