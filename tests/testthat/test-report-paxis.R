test_that("the report p axis reaches the smallest value plotted", {
  ## nothing below 0.002: the limits and ticks the figures always had
  a <- dmsa:::.rp_paxis(c(0.004, 0.2, 1), NA, 0.5)
  expect_identical(a$lo, 0.002)
  expect_identical(a$at, c(.005, .01, .02, .05, .1, .2, .5, 1))
  expect_false(a$extended)
  ## the permutation floor of B = 1999 is inside the panel
  b <- dmsa:::.rp_paxis(c(1 / 2000, 0.3), 0.9)
  expect_true(b$extended)
  expect_lt(b$lo, 1 / 2000)
  expect_true(any(abs(b$at - 0.0005) < 1e-12))
  expect_identical(tail(b$at, 8), c(.005, .01, .02, .05, .1, .2, .5, 1))
  ## larger B: still inside, and never more than three added ticks
  d <- dmsa:::.rp_paxis(1 / 100000)
  expect_lt(d$lo, 1e-5)
  expect_lte(length(d$at), 11L)
  ## no usable value: the default panel
  expect_false(dmsa:::.rp_paxis(c(NA, 0, -1))$extended)
  expect_false(grepl("e", paste(dmsa:::.rp_paxis_lab(b$at, TRUE), collapse = ""), fixed = TRUE))
})
