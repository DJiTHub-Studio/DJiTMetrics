set.seed(5); dd <- as.Date("2018-01-01") + 0:1200; dd <- dd[!format(dd, "%u") %in% 6:7]; pp <- 100 * exp(cumsum(rnorm(length(dd), 0, .01)))
daily <- function(fmt = "%Y-%m-%d", back = FALSE) { f <- tempfile(fileext = ".csv"); o <- if (back) rev(seq_along(dd)) else seq_along(dd); write.csv(data.frame(Date = format(dd, fmt)[o], P = pp[o], Vol = seq_along(dd)[o]), f, row.names = FALSE); cm_set_time(cm_import(f), "Date") }
test_that("daily files are read oldest first in many date styles", {
  for (f in c("%Y-%m-%d", "%d/%m/%Y", "%m/%d/%Y", "%d.%m.%Y", "%Y%m%d")) { x <- daily(f, TRUE); expect_equal(x$data$P, pp, label = f); expect_equal(x$data$Date, format(dd), label = f) }
})
test_that("transformations are correct", {
  x <- cm_transform(daily(), "P", c("log", "diff", "dlog", "growth", "simple", "diff2", "absret", "lag")); n <- length(pp)
  expect_equal(x$data$g_P[-1], 100 * diff(log(pp))); expect_equal(x$data$r_P[-1], 100 * (pp[-1] / pp[-n] - 1)); expect_equal(x$data$dln_P[-1], diff(log(pp)))
  expect_equal(x$data$d2_P[-(1:2)], diff(pp, differences = 2)); expect_equal(x$data$vol_P[-1], abs(100 * diff(log(pp)))); expect_equal(x$data$P_lag1[-1], pp[-n])
  expect_error(cm_transform(daily(), "P", "yoy"), "monthly"); expect_error(cm_transform(daily(), "P", "nothing"), "Unknown")
})
test_that("conversion to a lower frequency keeps the last value, sums and averages", {
  x <- daily(); m <- cm_to_lower_frequency(x, "month", sums = "Vol"); k <- format(dd, "%Y-%m")
  expect_equal(m$data$P, as.vector(tapply(pp, k, function(z) z[length(z)]))); expect_equal(m$data$Vol, as.vector(tapply(seq_along(dd), k, sum))); expect_equal(m$freq, 12L)
  a <- cm_to_lower_frequency(m, "quarter", averages = "P"); expect_equal(a$data$P[1], mean(m$data$P[1:3]))
  expect_equal(cm_transform(m, "P", "yoy")$data$yoy_P[13], 100 * (m$data$P[13] / m$data$P[1] - 1)); w <- cm_to_lower_frequency(x, "week"); expect_equal(w$data$P[1:3], pp[c(5, 10, 15)])
  expect_error(cm_to_lower_frequency(m, "week"), "not possible")
})
test_that("plots show returns at every frequency", {
  x <- daily(); g <- cm_plot(x, "line", "P", transform = "growth"); expect_equal(ggplot2::layer_data(g)$y, 100 * diff(log(pp)))
  g <- cm_plot(x, "line", "P", transform = "simple", every = "month"); m <- cm_to_lower_frequency(x, "month")$data$P; expect_equal(ggplot2::layer_data(g)$y, 100 * (m[-1] / m[-length(m)] - 1))
  for (t in c("returns", "retfreq", "hist", "panels", "heat", "season")) expect_s3_class(cm_plot(x, t, "P", transform = "growth", every = if (t %in% c("heat", "season")) "month" else ""), "ggplot")
  po <- cm_set_time(cm_example("policy"), "Year", "State"); g <- cm_plot(po, "spaghetti", "Income", transform = "diff"); expect_false(any(ggplot2::layer_data(g)$x == 2001))
})
test_that("colours can be changed in new and finished charts", {
  x <- daily(); C <- asNamespace("DJiTMetrics"); red <- "#c0392b"
  low <- function(g) tolower(ggplot2::layer_data(g)$colour[1])
  expect_equal(low(cm_plot(x, "line", "P")), C$PAL[1]); expect_equal(low(cm_plot(x, "line", "P", palette = "Colour-blind friendly")), "#0072b2"); expect_equal(low(cm_plot(x, "line", "P", palette = red)), red)
  g <- cm_plot(x, "heat", "P", every = "month"); a <- ggplot2::layer_data(g)$fill; b <- ggplot2::layer_data(cm_plot(x, "heat", "P", every = "month", heat = "Green"))$fill
  near <- function(h, z) min(colSums(abs(grDevices::col2rgb(z) - as.vector(grDevices::col2rgb(h))))) < 8; expect_true(near(C$HEAT$Blue[6], a)); expect_true(near(C$HEAT$Green[6], b)); expect_false(near(C$HEAT$Green[6], a)); expect_identical(tolower(ggplot2::layer_data(C$recolour(g, heat = "Green"))$fill), tolower(b))
  expect_identical(ggplot2::layer_data(g)$fill, a)
  for (p in names(C$PALETTES)) for (t in c("line", "returns", "retfreq", "hist", "acf", "rolling")) expect_s3_class(ggplot2::ggplot_build(cm_plot(x, t, "P", palette = p, transform = if (t %in% c("returns", "retfreq")) "simple" else "none")), "ggplot_built")
  for (h in names(C$HEAT)) expect_length(C$pick_ramp(h), 6); for (h in names(C$DIVERGE)) expect_length(C$pick_diverging(h), 7)
  expect_error(cm_plot(x, "line", "P", palette = "Nice"), "Unknown colours")
})
