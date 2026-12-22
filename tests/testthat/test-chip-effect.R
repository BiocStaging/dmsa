# chip_effect in dmsa_modmed() and dmsa_mediate() (0.99.39; Decision 82 of 22
# December 2026): "fixed" is the regression with one intercept per chip,
# "random" is what the functions did up to 0.99.38; the check for chip
# variance shared by the tones; the other treatment reported beside.

ce_cols <- function(n = 160, C = 24, seed = 5) {
  set.seed(seed); ch <- factor(sample(rep_len(seq_len(C), n))); u <- rnorm(C)[ch]
  d <- data.frame(x = rnorm(n) + u, w = rnorm(n) + .5 * u, age = rnorm(n), chip = ch, fam = factor(rep(seq_len(n / 2), each = 2)))
  d$m <- .3 * d$x + .2 * d$x * d$w + u + rnorm(n); d$y <- .4 * d$m + .2 * d$x + u + rnorm(n); d }
ce_fit <- function(d, ...) suppressMessages(dmsa_modmed(d, x = "x", m = "m", y = "y", covariates = "age", global_mean = FALSE, chip = "chip", block = "fam", B = 19, seed = 1, ...))
ce_sys <- function(n = 120, seed = 11, shared = 0) {
  set.seed(seed); mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  mp <- mp[is.finite(mp$best_direction) & mp$system_id %in% c(1, 2, 15), ]; pr <- unique(mp$probe)
  dat <- data.frame(EPDS = rnorm(n), age = rnorm(n), support = rnorm(n), chip = factor(rep(seq_len(n / 8), each = 8)), fam = factor(rep(seq_len(n / 2), each = 2)))
  M <- matrix(rnorm(n * length(pr), sd = 1.2), n) + shared * outer(rnorm(n / 8)[dat$chip], mp$best_direction[match(pr, mp$probe)]); colnames(M) <- pr
  list(B = plogis(M), dat = dat) }

test_that("with observed roles, \"fixed\" is the regression with chip dummies: estimates and standard errors", {
  d <- ce_cols(); f <- ce_fit(d, pivot = "homoscedastic", chip_check = FALSE)
  la <- summary(lm(m ~ chip + x + age, d))$coefficients; lb <- summary(lm(y ~ chip + m + x + age, d))$coefficients
  expect_equal(f$paths[["a[x]"]]$b, la["x", 1]); expect_equal(f$paths[["a[x]"]]$se, la["x", 2])
  expect_equal(f$paths[["b[m]"]]$b, lb["m", 1]); expect_equal(f$paths[["b[m]"]]$se, lb["m", 2])
  expect_equal(f$paths[["b[m]"]]$t, lb["m", 3])
})

test_that("with observed roles a moderation is the regression with chip dummies and x * w", {
  d <- ce_cols(); f <- ce_fit(d, w = "w", w_on = "both", chip_check = FALSE, pivot = "homoscedastic")
  la <- summary(lm(m ~ chip + x * w + age, d))$coefficients; lb <- summary(lm(y ~ chip + m * w + x + age, d))$coefficients
  expect_equal(f$paths[["a[x:w]"]]$b, la["x:w", 1]); expect_equal(f$paths[["a[x:w]"]]$se, la["x:w", 2])
  expect_equal(f$paths[["b[m:w]"]]$b, lb["m:w", 1]); expect_equal(f$paths[["b[m:w]"]]$se, lb["m:w", 2])
  ## squares, too
  q <- ce_fit(d, w = "w", w_on = "a", quadratic = TRUE, chip_check = FALSE)
  expect_equal(q$paths[["a[x^2]"]]$b, coef(lm(m ~ chip + x * w + I(x^2) + I(w^2) + age, d))[["I(x^2)"]])
})

test_that("the error variance of a product with an observed member, against simulation", {
  set.seed(2); ch <- factor(rep(1:8, c(3, 4, 5, 6, 7, 8, 4, 5))); n <- length(ch); w <- dmsa:::.chip_within(ch); cen <- function(v) v - ave(v, ch)
  r <- rnorm(8)[ch] + rnorm(n); r <- (r - dmsa:::.chip_origin(r, ch)) * w$h
  s <- replicate(20000, { e <- cen(rnorm(n)) * w$h; p <- cen(e * r) / w$h; c(sum(p^2), sum(p * e)) / (n - 1) })
  expect_equal(mean(s[1, ]), dmsa:::.chip_product_error(r, w), tolerance = .02); expect_lt(abs(mean(s[2, ])), .02)
  expect_equal(dmsa:::.chip_product_error(r, dmsa:::.chip_within(ch, id = seq_len(n))), dmsa:::.chip_product_error(r, w))
})

test_that(".chip_within(): the constants, with and without persons drawn twice", {
  ch <- factor(c(1, 1, 1, 2, 2, 3, 3, 3, 3)); w <- dmsa:::.chip_within(ch)
  expect_equal(w$df, 6); expect_equal(w$h, sqrt(8 / 6)); expect_equal(w$kappa, (2 / 3 + 0 + 6 / 4) / 6)
  v <- dmsa:::.chip_within(ch, id = seq_along(ch)); expect_equal(v[c("df", "h", "kappa")], w[c("df", "h", "kappa")])
  ## kappa and df against simulation, with repeats
  set.seed(3); ch2 <- factor(rep(1:3, c(5, 4, 6))); id <- c(1, 1, 2, 3, 4, 5, 5, 6, 7, 8, 9, 9, 10, 11, 12); z <- dmsa:::.chip_within(ch2, id = id); cen <- function(q) q - ave(q, ch2)
  s <- replicate(20000, { a <- cen(rnorm(12)[id]); e <- cen(rnorm(12)[id]); c(sum(a^2), sum(cen(a * e)^2)) })
  expect_equal(mean(s[1, ]), z$df, tolerance = .02); expect_equal(mean(s[2, ]) / z$df, z$kappa, tolerance = .04)
  expect_error(dmsa:::.chip_within(factor(1:4)), "no chip holds two persons")
})

test_that("persons alone on a chip are left out and counted; flat covariates are dropped; a flat role stops the call", {
  d <- ce_cols(); d <- rbind(d, transform(d[1:2, ], chip = c("a1", "a2"))); d$chip <- factor(d$chip); d$plate <- as.integer(d$chip) %% 3
  expect_message(f <- dmsa_modmed(d, x = "x", m = "m", y = "y", covariates = c("age", "plate"), global_mean = FALSE, chip = "chip", B = 9, seed = 1, chip_check = FALSE), "constant within chips.*plate")
  expect_equal(f$n, 160); expect_equal(f$chip$dropped, 2L); expect_equal(f$chip$effect, "fixed"); expect_false("plate" %in% f$terms$M_model)
  expect_error(dmsa_modmed(d, x = "plate", m = "m", y = "y", global_mean = FALSE, chip = "chip", B = 9), "does not vary within chips")
})

test_that("\"random\" keeps every person and the treatment beside is the other one", {
  d <- ce_cols(); d <- rbind(d, transform(d[1, ], chip = "a1")); d$chip <- factor(d$chip)
  r <- ce_fit(d, chip_effect = "random", chip_check = FALSE); f <- ce_fit(d, B_sens = 19)
  expect_equal(r$n, 161); expect_equal(f$n, 160)
  expect_equal(f$chip$beside$estimate_random[match(names(r$paths), f$chip$beside$term)], unname(vapply(r$paths, `[[`, 0, "b")))
  expect_equal(f$chip$beside$p_random[match(names(r$paths), f$chip$beside$term)], unname(vapply(r$paths, `[[`, 0, "p")))
  g <- ce_fit(d, chip_check = FALSE); expect_identical(g$paths, f$paths); expect_null(g$chip$beside)
  expect_output(print(f), "one|centered within chip"); expect_output(print(f), "chip_effect = \"random\"")
  expect_null(suppressMessages(dmsa_modmed(d, x = "x", m = "m", y = "y", global_mean = FALSE, B = 9))$chip)
})

test_that("dmsa_mediate() and dmsa_modmed() agree under \"fixed\", with levels, bootstrap and moderation", {
  skip_if_not(nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))); d <- ce_sys()
  a <- suppressWarnings(dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", w = "oxytocin", outcome = "EPDS", covariates = "age", chip = "chip", block = "fam", B = 19, boot = 8, seed = 2, levels = c("system", "gene")))
  b <- suppressWarnings(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", w = "oxytocin", y = "EPDS", w_on = "a", covariates = "age", chip = "chip", block = "fam", B = 19, seed = 2, measurement = "tau", module_score = "aligned", levels = "system", chip_check = FALSE))
  k <- intersect(names(a$paths), names(b$paths)); expect_gte(length(k), 5L)
  expect_equal(vapply(a$paths[k], `[[`, 0, "b"), vapply(b$paths[k], `[[`, 0, "b")); expect_equal(vapply(a$paths[k], `[[`, 0, "t"), vapply(b$paths[k], `[[`, 0, "t"))
  expect_true(all(is.finite(a$ci$lower))); L <- a$levels[[1]]$table
  expect_equal(L$b[L$level == "system"][1], a$paths[["b[kynurenine]"]]$b)
  expect_equal(nrow(a$chip$check), 3L); expect_true(all(a$chip$check$p_shared > 0 & a$chip$check$p_shared <= 1, na.rm = TRUE)); expect_true("p_random" %in% names(a$chip$beside))
})

test_that("the check finds chip variance the tones share, and \"random\" then warns", {
  skip_if_not(nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))); d <- ce_sys(shared = .6)
  go <- function(...) dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", y = "EPDS", covariates = "age", chip = "chip", block = "fam", B = 9, B_sens = 9, seed = 1, levels = "system", global_mean = FALSE, ...)
  expect_warning(r <- go(chip_effect = "random"), "share chip variance"); expect_lt(r$chip$check$p_shared, .05); expect_gt(r$chip$check$shared_between, 0)
  f <- suppressWarnings(go()); expect_lt(f$chip$check$p_shared, .05)
  o <- tempfile(); suppressWarnings(dmsa_report(f, outdir = o, table_type = "html")); expect_true(all(c("chip_check.csv", "chip_both_treatments.csv") %in% list.files(file.path(o, "tables"))))
})
