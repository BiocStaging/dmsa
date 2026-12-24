# The logistic step of a binary outcome for units named in `confirm` (0.99.41;
# Decisions 71 and 85 of 19 and 23 December 2026).

lc_data <- function(n = 160, seed = 8) {
  set.seed(seed)
  mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  mp <- mp[is.finite(mp$best_direction) & mp$system_id %in% c(1, 2, 15), ]; pr <- unique(mp$probe)
  d <- data.frame(NLE = rpois(n, 1.2), ACE = rnorm(n), support = rnorm(n), female = rep(0:1, n / 2), age = rnorm(n),
                  fam = factor(rep(seq_len(n / 2), each = 2)), chip = factor(sample(rep(seq_len(n / 8), length.out = n))))
  eta <- as.numeric(scale(.4 * scale(d$NLE) + rnorm(n))); k <- match(pr, mp$probe); on <- mp$gene[k] == "FKBP5"
  E <- matrix(rnorm(n * length(pr)), n); E[, on] <- E[, on] + outer(eta, sign(mp$best_direction[k][on]))
  B <- stats::plogis(E); colnames(B) <- pr; d$case <- stats::rbinom(n, 1, stats::plogis(-.8 + .9 * eta)); d$cont <- eta + rnorm(n)
  list(B = B, d = d)
}
lc_map <- function() nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
lc_run <- function(z, ..., x = "NLE", m = "hpa", y = "case", outcome_type = "binary", confirm = "FKBP5", B = 19)
  dmsa_modmed(z$d, methylation = z$B, map = "alpha", x = x, m = m, y = y, covariates = "age", block = "fam", B = B, seed = 3,
              global_mean = FALSE, outcome_type = outcome_type, levels = c("system", "gene"), confirm = confirm, ...)
lc_file <- function() system.file("validation", "gate_logistic", "logit_estimator.R", package = "dmsa")

test_that("the estimator returns what the gated script returns", {
  skip_if_not(nzchar(lc_file()))
  e <- new.env(parent = globalenv()); sys.source(lc_file(), envir = e)
  set.seed(4); n <- 170; ch <- factor(sample(rep(1:26, length.out = n))); x <- rnorm(n) + rnorm(26, 0, .4)[ch]; w <- rnorm(n); C <- cbind(age = rnorm(n), g = rnorm(n))
  m <- as.numeric(scale(.3 * x + .2 * x * w + rnorm(n))); y <- rbinom(n, 1, plogis(-.8 + .7 * m + .3 * m * w + .2 * x)); f <- m + sqrt(.3) * rnorm(n)
  for (chip in c(FALSE, TRUE)) for (mod in c(FALSE, TRUE)) {
    k <- if (chip) ch; g <- if (chip) as.numeric(.chip_columns(cbind(f), ch)) else f; ww <- if (mod) w
    a <- e$confirm_rd(g, .3, x, ww, C, y, k); b <- .logit_rd(g, .3, cbind(x = x), ww, C, y, k, stage_a = mod, stage_b = mod)
    expect_equal(b$effect[1, "mean"], a[["nie"]], tolerance = 1e-10); expect_true(b$ok)
    if (mod) expect_equal(b$effect[1, "difference"], a[["dif"]], tolerance = 1e-10)
  }
  ## a second predictor stands in the model as a covariate would
  a <- .logit_rd(f, .3, cbind(x = x, z = C[, 1]), NULL, C[, 2, drop = FALSE], y, ch); b <- .logit_rd(f, .3, cbind(x = x), NULL, C, y, ch)
  expect_equal(a$effect["x", "mean"], b$effect["x", "mean"], tolerance = 1e-10)
  ## without covariates, and a score without error
  expect_true(is.finite(.logit_rd(m, 0, cbind(x = x), NULL, NULL, y)$effect[1, "mean"]))
})

test_that("the risk difference is the one of the model: a large sample against the known value", {
  set.seed(1); n <- 60000; x <- rnorm(n); w <- rnorm(n); r <- rnorm(n)
  m <- .4 * x + .2 * x * w + r; y <- rbinom(n, 1, plogis(-.5 + .6 * m + .3 * m * w + .2 * x))
  tr <- function(ww) { q <- function(xm) mean(plogis(-.5 + (.6 + .3 * ww) * ((.4 + .2 * ww) * xm + r) + .1)); q(.5) - q(-.5) }
  s <- sqrt(.04 * 2 + 1 + .16); f <- (m + rnorm(n, 0, .6)) # error variance .36, in the units of m
  e <- .logit_rd(f, .36, cbind(x = x), w, NULL, y, stage_a = TRUE, stage_b = TRUE)$effect
  expect_equal(unname(e[1, "mean"]), tr(0), tolerance = .05); expect_equal(unname(e[1, "difference"]), tr(1) - tr(-1), tolerance = .05)
})

test_that("a named unit gets the step, and no other number moves", {
  skip_if_not(lc_map())
  z <- lc_data(); a <- suppressWarnings(lc_run(z, x = c("NLE", "ACE"), chip = "chip", boot = 12)); cf <- a$levels$hpa$confirm
  lg <- cf$logistic
  expect_identical(lg$predictor, c("NLE", "ACE")); expect_identical(unique(lg$quantity), "effect"); expect_true(all(lg$n_ok == 12L))
  expect_true(all(lg$lower <= lg$upper)); expect_gt(lg$estimate[1], 0)
  expect_equal(lg$to - lg$from, c(stats::sd(z$d$NLE), stats::sd(z$d$ACE)), tolerance = .1)
  ## the linear counterpart is the unit's own indirect effect times the distance
  tb <- a$levels$hpa$table; ie <- tb$estimate[tb$unit == "FKBP5" & tb$effect == "IE[NLE->hpa]"]
  expect_equal(lg$linear[1], ie * (lg$to[1] - lg$from[1]), tolerance = 1e-8)
  expect_null(cf$skipped_logistic)
  ## the same call for the same column declared continuous: every shared number is identical
  g <- suppressMessages(suppressWarnings(lc_run(z, x = c("NLE", "ACE"), chip = "chip", boot = 12, outcome_type = "gaussian")))
  expect_null(g$levels$hpa$confirm$logistic); expect_null(g$levels$hpa$confirm$skipped_logistic)
  expect_identical(cf$intervals, g$levels$hpa$confirm$intervals); expect_identical(a$levels$hpa$table, g$levels$hpa$table)
  expect_output(print(a), "logistic step")
})

test_that("a moderator gives three values and their difference; two-valued columns are compared at their values", {
  skip_if_not(lc_map())
  z <- lc_data(); a <- suppressWarnings(lc_run(z, x = "female", w = "support", w_on = "both")); lg <- a$levels$hpa$confirm$logistic
  expect_identical(nrow(lg), 4L); expect_equal(lg$from[1], 0); expect_equal(lg$to[1], 1)
  expect_equal(lg$estimate[4], lg$estimate[3] - lg$estimate[1]); expect_true(all(is.na(lg$lower)))          # boot = 0: no interval
  for (st in c("a", "b")) expect_true(all(is.finite(suppressWarnings(lc_run(z, w = "support", w_on = st, direct_moderation = st == "a"))$levels$hpa$confirm$logistic$estimate)))
})

test_that("where the step does not apply, the result says why", {
  skip_if_not(lc_map())
  z <- lc_data(); why <- function(...) suppressWarnings(lc_run(z, ...))$levels[[1]]$confirm
  a <- why(x = "kynurenine"); expect_match(a$skipped_logistic, "observed predictors"); expect_null(a$logistic)
  out <- withr::local_tempdir(); suppressWarnings(suppressMessages(dmsa_report(lc_run(z, x = "kynurenine"), outdir = out, overwrite = TRUE)))
  expect_false(any(grepl("logistic", list.files(file.path(out, "tables"))))); expect_true(any(grepl("logistic step was not run", readLines(file.path(out, "summary.md")))))
  expect_match(why(quadratic = TRUE)$skipped_logistic, "squared")
  expect_match(why(chip = "chip", chip_effect = "random")$skipped_logistic, "fixed")
  expect_match(why(w = "kynurenine", w_on = "a")$skipped_logistic, "moderator")
  expect_match(why(m = c("hpa", "kynurenine"))$skipped_logistic, "one mediator")
  expect_output(print(suppressWarnings(lc_run(z, x = "kynurenine"))), "logistic step not run")
  expect_null(suppressWarnings(lc_run(z, y = "cont", outcome_type = "gaussian"))$levels$hpa$confirm$logistic)
})

test_that("a unit with a low reliability draws the warning, and the report carries table and note", {
  skip_if_not(lc_map())
  z <- lc_data(); msg <- character()
  a <- withCallingHandlers(lc_run(z, single_rel = .5, measurement = "single", boot = 5),
                           warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") })
  cf <- a$levels$hpa$confirm
  expect_true(any(grepl("low reliability \\(FKBP5 0.50\\)", msg))); expect_true(all(cf$logistic$low_reliability)); expect_match(cf$note_logistic, "too small")
  ok <- suppressWarnings(lc_run(z, single_rel = .7, measurement = "single")); expect_null(ok$levels$hpa$confirm$note_logistic)   # .70 itself is not flagged
  out <- withr::local_tempdir(); suppressWarnings(suppressMessages(dmsa_report(a, outdir = out, overwrite = TRUE)))
  expect_true(file.exists(file.path(out, "tables", "confirm_hpa_logistic.csv")))
  tx <- readLines(file.path(out, "summary.md")); expect_true(any(grepl("Logistic step", tx))); expect_true(any(grepl("low reliability", tx)))
})
