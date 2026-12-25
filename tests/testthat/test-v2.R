dk <- cm_set_time(cm_example("denmark"), "Quarter"); st <- cm_set_time(cm_example("stocks"), "Day"); gr <- cm_set_time(cm_example("investment"), "Year", "Firm")
ap <- cm_transform(cm_set_time(cm_example("employment"), "Year", "Firm"), c("Employment", "Wage", "Capital"), "log"); V <- c("LRM", "LRY", "IBO", "IDE")

test_that("OLS with Newey-West errors matches statsmodels", { r <- cm_ols(dk, "LRM", V[-1])$coefs
  expect_equal(r$Coefficient, c(4.39447003, 1.2957958, -2.61631285, .61856385), tolerance = 1e-7); expect_equal(r$Std_error, c(.55320043, .09099113, .4327575, .807984), tolerance = 1e-7) })
test_that("2SLS matches linearmodels", { r <- cm_iv(dk, "LRM", "IBO", c("IDE", "LPY"), "LRY")
  expect_equal(r$coefs$Coefficient, c(4.26920601, 1.3169967, -2.26453792), tolerance = 1e-7); expect_equal(r$coefs$Std_error, c(.47582176, .07558634, .25058089), tolerance = 1e-7); expect_equal(r$raw$wh, .5554504948, tolerance = 1e-7); expect_equal(r$raw$sargan, .2722938956, tolerance = 1e-7) })
test_that("Johansen, Zivot-Andrews and Toda-Yamamoto match Python", {
  expect_equal(cm_johansen(dk, V)$raw$trace$stat, c(48.80373096, 17.29017198, 7.14488838, .55601576), tolerance = 1e-7)
  expect_equal(as.numeric(cm_breaks(dk, "LRY")$raw$za@teststat), -4.402392253745872, tolerance = 1e-8)
  expect_equal(cm_granger(dk, V)$raw$tests$Chi_sq[1:3], c(1.8933874376, 10.2887138677, .1671437961), tolerance = 1e-7) })
test_that("GARCH models match the arch package", {
  skip_if_not_installed("rugarch")
  a <- cm_garch(st, "DAX", "garch"); expect_equal(a$raw$ll, -2495.2684, tolerance = 1e-5); expect_equal(a$coefs$Coefficient, c(.07642, .02163, .07902, .90359, 6.03839), tolerance = .001)
  b <- cm_garch(st, "DAX", "gjr"); expect_equal(b$raw$ll, -2492.5417, tolerance = 1e-5); d <- cm_garch(st, "DAX", "egarch"); expect_equal(d$raw$ll, -2487.638, tolerance = 1e-5) })
test_that("quantile regression matches statsmodels", { q <- cm_quantile(st, "DAX", c("SMI", "CAC"), c(.1, .9), runs = 50)$raw$long; expect_equal(q$Coefficient, c(-.72722567, .42548239, .46427934, .74972216, .45561053, .45368741), tolerance = 1e-5) })
test_that("panel estimators match linearmodels and plm", {
  r <- cm_panel(gr, "Investment", c("Value", "Capital"), "re"); expect_equal(r$coefs$Coefficient, c(-57.83441491, .10978115, .30811298), tolerance = 1e-7)
  expect_equal(cm_panel(gr, "Investment", c("Value", "Capital"), "twfe")$coefs$Coefficient, c(.11771586, .35791627), tolerance = 1e-7)
  M <- matrix(gr$data$Investment, 20); G <- plm::pdata.frame(gr$data, c("Firm", "Year")); expect_equal(DJiTMetrics:::cips_block(M, FALSE, 1), as.numeric(suppressWarnings(plm::cipstest(G$Investment, lags = 1, type = "drift", truncated = TRUE))$statistic), tolerance = 1e-8)
  expect_equal(cm_gmm(ap, "ln_Employment", c("ln_Wage", "ln_Capital"))$coefs$Coefficient, c(.8576128, -.5975192, .2074775), tolerance = 1e-6) })
test_that("PMG reaches the maximum likelihood", { r <- cm_panel_ardl(gr, "Investment", c("Value", "Capital"))$raw; expect_equal(r$ll, -737.7982, tolerance = 1e-6); expect_equal(r$long$Coefficient, c(.40598, .64363), tolerance = 1e-4) })
test_that("connectedness rows and totals are consistent", { skip_if_not_installed("ConnectednessApproach"); r <- cm_connectedness(st, c("DAX", "SMI", "CAC", "FTSE"), "static")$raw; expect_equal(unname(rowSums(r$table)), rep(100, 4)); expect_equal(sum(r$net), 0, tolerance = 1e-10) })
test_that("panel steps work unit by unit", { x <- gr; x$data$Value[c(3, 25)] <- NA; y <- cm_interpolate(x, "Value", "linear", overwrite = TRUE); expect_equal(y$data$Value[3], mean(x$data$Value[c(2, 4)])); expect_equal(sum(y$flags$Value), 2)
  z <- cm_transform(gr, "Value", "lag"); expect_equal(sum(is.na(z$data$Value_lag1)), 10); e <- cm_extrapolate(gr, "Value", "naive", periods = 1, overwrite = TRUE); expect_equal(nrow(e$data), 210); expect_equal(e$data$Value[21], gr$data$Value[20])
  q <- cm_to_higher_frequency(gr, 4, "Investment"); expect_equal(sum(q$data$Investment), sum(gr$data$Investment)) })
test_that("every chart type draws", { P <- DJiTMetrics:::PLOTS; for (k in names(P)) { pan <- P[[k]][[2]] == "panel"; n <- min(max(P[[k]][[3]]), 3); v <- if (pan) c("Investment", "Value", "Capital")[1:n] else c("IBO", "IDE", "LRY")[1:n]; f <- tempfile(fileext = ".png"); cm_save_plot(cm_plot(if (pan) gr else dk, k, v), f, dpi = 40); expect_gt(file.size(f), 500) } })
test_that("projects, tables and reports are written", { r <- cm_run(dk, "cm_ols", list(y = "LRM", xvars = "LRY")); f <- tempfile(); cm_save_project(f, dk, list(r1 = r)); expect_equal(cm_open_project(f)$results$r1$coefs, r$coefs); expect_error(cm_open_project(tempfile()), "not a DJiTMetrics")
  g <- tempfile(fileext = ".docx"); cm_report(dk, g, list(r, cm_robustness(dk, r))); expect_gt(file.size(g), 10000); h <- tempfile(); cm_latex(r, h); expect_true(any(grepl("toprule", readLines(h)))) })
