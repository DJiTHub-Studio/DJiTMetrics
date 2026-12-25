st <- cm_set_time(cm_example("stocks"), "Day"); po <- cm_set_time(cm_example("policy"), "Year", "State"); sc <- cm_example("scholarship"); S4 <- c("DAX", "SMI", "CAC", "FTSE"); C <- asNamespace("DJiTMetrics")
test_that("Callaway-Sant'Anna finds the known effect and the Goodman-Bacon weights add up", { skip_if_not_installed("did"); r <- cm_did(po, "Enrolment", "Policy"); expect_equal(r$raw$event$est[r$raw$event$e == -1], 0); i <- r$raw$event; expect_true(all(i$lo[i$e == 4] < 3.5 & i$hi[i$e == 4] > 3.5)); b <- r$raw$bacon; expect_equal(sum(b$w), 1); expect_equal(sum(b$w * b$b), r$raw$twfe$Coefficient[1], tolerance = 1e-10)
  expect_error(cm_did(po, "Enrolment", "Income"), "only 0 and 1") })
test_that("simple difference-in-differences equals the difference of averages", { x <- cm_dummy_units(cm_dummy(cm_keep_units(po, sprintf("State %02d", c(11:18, 25:40))), "2010", "2016", "After"), sprintf("State %02d", 11:18), "Group"); r <- cm_did_simple(x, "Enrolment", "Group", "After"); M <- r$raw$means; expect_equal(r$coefs$Coefficient[1], M["1", "1"] - M["1", "0"] - M["0", "1"] + M["0", "0"]) })
test_that("synthetic control weights are valid", { skip_if_not_installed("Synth"); r <- cm_synth(po, "Enrolment", "State 18", "2010", exclude = setdiff(sprintf("State %02d", 1:24), "State 18"))$raw; expect_equal(sum(r$w), 1); expect_true(all(r$w >= 0)) })
test_that("RDD agrees with rdrobust and works without a time column", { skip_if_not_installed("rdrobust"); r <- cm_rdd(sc, "First_year_grade", "Entrance_score", 60)$raw$main; d <- sc$data; z <- suppressWarnings(rdrobust::rdrobust(d$First_year_grade, d$Entrance_score, c = 60)); expect_equal(r$b, z$coef[1, 1]); expect_equal(r$pr, z$pv[3, 1]) })
test_that("connectedness variants are internally consistent", {
  skip_if_not_installed("ConnectednessApproach")
  a <- cm_connectedness(st, S4, "static", max_lag = 1, horizon = 100)$raw$table
  f <- cm_connect_frequency(st, S4, method = "static", max_lag = 1)$raw
  expect_equal(rowSums(cm_connectedness(st, S4, "static", "joint", max_lag = 1)$raw$table), rep(100, 4), ignore_attr = TRUE)
  D <- as.matrix(st$data[1:500, S4]); v <- C$var_fit(D, 2)
  expect_equal(apply(C$conn_bands(list(v), S4, 100, c(5, 20)), 1:2, sum), C$conn_shares(list(v), S4, 100)[, , 1], ignore_attr = TRUE, tolerance = .003)
  expect_equal(rowSums(C$conn_shares(list(v), S4, 10, TRUE)[, , 1]), rep(1, 4))
  # the generalised decomposition, written out for a first-order model
  w <- C$var_fit(D, 1); P <- diag(4); N <- 0; M <- 0
  for (h in 1:5) { N <- N + (P %*% w$S)^2; M <- M + diag(P %*% w$S %*% t(P)); P <- P %*% w$B }
  G <- sweep(N, 2, diag(w$S), "/") / M
  expect_equal(C$conn_shares(list(w), S4, 5)[, , 1], G / rowSums(G), ignore_attr = TRUE)
})
test_that("quantile connectedness exposes the benchmark problem", { skip_if_not_installed("ConnectednessApproach"); q <- cm_connect_quantile(st, S4, method = "static", curve = FALSE); expect_gt(q$raw$bench[1], 50); expect_lt(q$raw$bench[2], 5); expect_match(paste(q$warnings, collapse = " "), "unrelated series") })
test_that("windowed Wald statistics equal ordinary regressions", { D <- as.matrix(st$data[1:150, S4[1:2]]); W <- C$tv_stats(D, "SMI", "DAX", 2, 1, 40, FALSE); Z <- C$lag_mat(D, 3); Y <- D[-(1:3), "SMI"]; f <- function(a, b) { m <- lm(Y[a:b] ~ Z[a:b, ]); i <- grep("DAX.l[12]$", names(coef(m))); drop(coef(m)[i] %*% solve(vcov(m)[i, i]) %*% coef(m)[i]) }; expect_equal(W[1, 1], f(1, 40), ignore_attr = TRUE); expect_equal(W[60, 2], f(60, 99), ignore_attr = TRUE); expect_equal(W[4, 3], max(sapply(1:4, f, b = 43)), ignore_attr = TRUE) })
test_that("the user's random numbers are untouched", { skip_if_not_installed("did"); set.seed(1); a <- runif(2); set.seed(1); b <- runif(1); cm_did(po, "Enrolment", "Policy"); expect_identical(a, c(b, runif(1))) })
test_that("multiple line graphs give one graph per variable", { B <- function(g) ggplot2::ggplot_build(g)$layout$layout; g <- cm_plot(st, "panels", S4, letters = TRUE); expect_equal(as.character(B(g)$s), paste0("(", letters[1:4], ") ", S4)); expect_equal(max(B(g)$COL), 2)
  expect_equal(max(B(cm_plot(st, "panels", S4, columns = 4, same_scale = TRUE, colours = TRUE, points = TRUE))$COL), 4); a <- cm_plot(po, "panels", c("Enrolment", "Income")); expect_equal(ggplot2::layer_data(a)$y[1], mean(po$data$Enrolment[C$time_num(po) == min(C$time_num(po))])); u <- cm_plot(po, "panels", c("Enrolment", "Income"), units = c("State 02", "State 01")); expect_equal(unname(ggplot2::layer_data(u)$y[1:2] %in% po$data$Enrolment), c(TRUE, TRUE)); expect_gt(attr(cm_plot(st, "panels", S4, columns = 1), "cm_height"), attr(g, "cm_height")) })
