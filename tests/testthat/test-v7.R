test_that("the user controls the seed and the random state is left alone", {
  x <- cm_set_time(cm_example("denmark"), "Quarter")
  f <- function(...) cm_quantile(x, "LRM", "LRY", taus = .5, runs = 50, ...)$tables
  set.seed(1)
  before <- .Random.seed
  a <- f()
  expect_identical(.Random.seed, before)
  expect_equal(a, f(seed = 123))
  expect_false(isTRUE(all.equal(a, f(seed = 9))))
  b <- f(seed = NULL)
  expect_false(identical(.Random.seed, before))
  set.seed(1)
  expect_equal(b, f(seed = NULL))
  expect_equal(a, f())
  expect_error(f(seed = "a"), "seed")
})
test_that("asking for no packages installs nothing", {
  expect_message(cm_install_packages(character()), "Nothing to install")
})
