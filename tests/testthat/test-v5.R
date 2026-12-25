dy <- function() suppressMessages(cm_set_time(cm_example("dy2012"), "Date"))
V4 <- c("SP500", "R_10Y", "DJUBSCOM", "USDX")
test_that("connectedness versions repeat the published values", {
  skip_if_not_installed("ConnectednessApproach")
  r <- cm_connect_versions(dy(), V4, "dy2012", lags = 4, window = 0)
  expect_equal(round(r$stats[["TCI"]], 2), 12.59)
  expect_equal(round(r$raw$net, 2), c(5.13, -.54, -1.69, -2.90), ignore_attr = TRUE)
})
test_that("every connectedness version runs", {
  skip_if_not_installed("ConnectednessApproach"); skip_if_not_installed("rmgarch"); skip_if_not_installed("glmnet")
  x <- cm_sample(dy(), "2008-01-02", "2010-01-29")
  for (v in names(DJiTMetrics:::CONN_VERSIONS)) {
    r <- cm_connect_versions(x, V4, v, lags = 1, window = 0)
    expect_true(is.finite(r$stats[["TCI"]]) && r$stats[["TCI"]] > 0 && r$stats[["TCI"]] < 100, label = v)
    expect_equal(sum(r$raw$net), 0, tolerance = 1e-6, label = v)
  }
})
test_that("groups split the total", {
  skip_if_not_installed("ConnectednessApproach")
  r <- cm_connect_versions(dy(), V4, "dy2012", lags = 1, window = 0, groups = "A = SP500, R_10Y; B = DJUBSCOM, USDX")
  expect_equal(sum(as.numeric(r$tables[["Connectedness inside and between groups"]]$data$TCI)), r$stats[["TCI"]], tolerance = .002)
  f <- cm_connect_versions(cm_sample(dy(), "2008-01-02", "2010-01-29"), V4, "dy2012", lags = 1, window = 200, more_plots = FALSE, groups = "A = SP500, R_10Y; B = DJUBSCOM, USDX")
  expect_equal(sum(as.numeric(f$tables[["Connectedness inside and between groups"]]$data$TCI)), f$stats[["TCI"]], tolerance = .002)
  expect_error(cm_connect_versions(dy(), V4, "dy2012", groups = "A = SP500; B = Oil"), "not among")
})
test_that("a short horizon gets a clear message", {
  skip_if_not_installed("ConnectednessApproach")
  expect_error(cm_connect_versions(dy(), V4, "bk2018", lags = 1, window = 0, bands = c(5, 20)), "horizon is too short")
})
