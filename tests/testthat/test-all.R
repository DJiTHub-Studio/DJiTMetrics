dk <- suppressMessages(cm_set_time(cm_example("denmark"), "Quarter")); v <- c("LRY", "IBO", "IDE")
mk <- function(...) { f <- tempfile(fileext = ".csv"); utils::write.csv(data.frame(...), f, row.names = FALSE); cm_import(f) }

test_that("ARDL matches statsmodels 'UECM' (Python)", {
  r <- cm_ardl(dk, "LRM", v, case = 3, order = c(3, 1, 3, 2))
  expect_equal(r$FF$stat, 6.20587, tolerance = 1e-5); expect_equal(r$TT$stat, -4.547939, tolerance = 1e-6)
  expect_equal(r$long$Coefficient, c(.9964676357, -4.5381159588, 2.8915201388), tolerance = 1e-8)
  expect_equal(r$long$Std_error, c(.1239310022, .5202960556, .9950853411), tolerance = 1e-8)
  r <- cm_ardl(dk, "LRM", v, case = 5, order = c(3, 1, 3, 2))
  expect_equal(r$FF$stat, 6.78532, tolerance = 1e-5); expect_equal(r$long$Coefficient, c(.7662753687, -4.2888089122, 1.9562804921), tolerance = 1e-8)
})
test_that("ADF and KPSS match statsmodels (Python)", {
  u <- cm_unit_roots(dk, c("LRM", "LRY", "IBO", "IDE"), trend = TRUE, criterion = "AIC", max_lag = 4)$table
  expect_equal(u$Level[u$Test == "ADF"], c(-2.09126, -2.11129, -1.78796, -2.47024), tolerance = 1e-5)
  expect_equal(u$Level_lags[u$Test == "ADF"], c(4, 0, 1, 1))
  expect_equal(u$Level[u$Test == "KPSS"], c(.27512, .15101, .29643, .22127), tolerance = 1e-4)
})
test_that("simulated bounds match the published asymptotic ones", {
  z <- DJiTMetrics:::sim_bounds(3, 3, 1000, c(.1, .05, .01), R = 10000)$FF
  expect_equal(c(z), c(2.72, 3.23, 4.29, 3.77, 4.35, 5.61), tolerance = .02)
})
test_that("cleaning reads messy numbers", {
  p <- DJiTMetrics:::parse_number(c("1,234.5", "(12)", "..", "7%", "N/A", "12,5", "abc", "\u20a61,000"))
  expect_equal(p$value, c(1234.5, -12, NA, 7, NA, NA, NA, 1000)); expect_equal(p$failed, c(F, F, F, F, F, T, T, F))
  expect_equal(DJiTMetrics:::parse_number("1.234,5", ",")$value, 1234.5)
})
test_that("dates are understood and hidden gaps shown", {
  g <- DJiTMetrics:::parse_time
  expect_equal(g(c("1990Q1", "1990Q2"))$idx, 7960:7961); expect_equal(g(c("Jan 1990", "Feb 1990"))$freq, 12L)
  expect_equal(g(c("31/01/1990", "28/02/1990", "31/03/1990"))$idx, g(c("1990-01", "1990-02", "1990-03"))$idx)
  expect_equal(g(c("01/01/1990", "01/02/1990", "01/03/1990"))$freq, 12L)
  x <- cm_set_time(mk(Year = c(2003, 2000, 2001), a = c(4, 1, 2)), "Year"); expect_equal(x$data$a, c(1, 2, NA, 4))
  expect_error(cm_set_time(mk(Year = c(2000, 2000), a = 1:2), "Year"), "panel data")
})
test_that("interpolation fills only inside gaps and flags them", {
  x <- cm_set_time(mk(Year = 2000:2007, a = c(NA, 1, NA, 4, 8, NA, NA, 64)), "Year")
  y <- cm_interpolate(x, "a", "linear", max_gap = 1, overwrite = TRUE); expect_equal(y$data$a, c(NA, 1, 2.5, 4, 8, NA, NA, 64)); expect_equal(sum(y$flags$a), 1)
  expect_equal(cm_interpolate(x, "a", "loglinear")$data$a_filled, c(NA, 1, 2, 4, 8, 16, 32, 64))
})
test_that("frequency conversion preserves totals, averages and end values", {
  x <- cm_set_time(mk(Year = 2000:2005, a = c(4, 8, 7, 9, 12, 20), b = 1:6, c = c(3, 1, 4, 1, 5, 9)), "Year"); q <- cm_to_higher_frequency(x, 4, "a", "c")$data
  y <- rep(1:6, each = 4); expect_equal(c(tapply(q$a, y, sum)), x$data$a, ignore_attr = TRUE); expect_equal(c(tapply(q$b, y, mean)), 1:6, ignore_attr = TRUE); expect_equal(q$c[seq(4, 24, 4)], x$data$c)
})
test_that("extrapolation works both ways", {
  x <- cm_set_time(mk(Year = 2000:2011, a = 2^(1:12)), "Year"); f <- cm_extrapolate(x, "a", "growth", "forward", 2)
  expect_equal(tail(f$data$a_ext, 2), 2^(13:14)); expect_equal(tail(f$data$Year, 1), 2013)
  expect_equal(cm_extrapolate(x, "a", "growth", "backward", 1)$data$a_ext[1], 1)
})
test_that("extrapolated rows stay out of the model by default", {
  y <- cm_extrapolate(dk, c("LRM", "LRY"), "drift", periods = 4, overwrite = TRUE)
  expect_equal(cm_ardl(y, "LRM", "LRY", order = c(1, 1))$N, 54); expect_equal(cm_ardl(y, "LRM", "LRY", order = c(1, 1), skip_extrapolated = FALSE)$N, 58)
})
