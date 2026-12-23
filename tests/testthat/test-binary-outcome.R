# Binary outcomes in dmsa_mediate() and dmsa_modmed() (0.99.38; Decisions 70
# to 72 of 19 and 20 December 2026): the declaration, the coding, the guards,
# the labels and counts, the diagnostics, the bootstrap, the power functions
# and the report. The estimator is not changed: a 0/1 column declared binary
# gives the paths it gives when analyzed as a continuous outcome.

bin_data <- function(n = 120, seed = 11) {
  set.seed(seed)
  mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  mp <- mp[is.finite(mp$best_direction) & mp$system_id %in% c(1, 2, 15), ]
  pr <- unique(mp$probe)
  B <- matrix(plogis(rnorm(n * length(pr), sd = 1.2)), n, length(pr), dimnames = list(NULL, pr))
  dat <- data.frame(EPDS = rnorm(n), age = rnorm(n), support = rnorm(n),
                    case = rep(c(0, 1, 1, 0, 0, 0), n / 6),
                    chip = factor(rep(seq_len(n / 8), each = 8)), fam = factor(rep(seq_len(n / 2), each = 2)))
  dat$case_l <- dat$case == 1
  dat$case_f <- factor(ifelse(dat$case == 1, "dep", "well"), levels = c("well", "dep"))
  dat$case_r <- factor(ifelse(dat$case == 1, "dep", "well"), levels = c("dep", "well"))
  dat$case_c <- as.character(dat$case_f)
  dat$case_3 <- factor(rep(c("a", "b", "c"), n / 3))
  dat$rare <- as.numeric(seq_len(n) %in% c(1, 2))
  list(B = B, dat = dat)
}
have_map <- function() nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
num <- function(p) lapply(p, `[`, c("b", "se", "t", "p"))
mm <- function(d, y = "case", ..., seed = 5, B = 19)
  dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", y = y, covariates = "age",
              block = "fam", B = B, seed = seed, ...)
## the toy matrix is a small panel, which warns since 0.99.40 (test-small-panel.R); tests about other messages switch that off
no_panel_note <- function(env = parent.frame()) testthat::local_mocked_bindings(.paths_panel_max = 2, .package = "dmsa", .env = env)

test_that("a continuous outcome returns what it returned: no new element, and the default is \"gaussian\"", {
  skip_if_not(have_map())
  no_panel_note()
  d <- bin_data()
  f0 <- mm(d, y = "EPDS", levels = c("system", "module"), boot = 10)
  f1 <- mm(d, y = "EPDS", levels = c("system", "module"), boot = 10, outcome_type = "gaussian")
  expect_null(f0$outcome_type); expect_null(f0$binary); expect_null(f0$ci$redrawn)
  expect_false(any(c("outcome_type", "binary") %in% names(f0)))
  f1$call <- f0$call
  expect_identical(f1, f0)
  expect_identical(names(f0)[length(f0)], "moments")
  g0 <- dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", outcome = "EPDS",
                     covariates = "age", block = "fam", B = 19, boot = 10, seed = 2, levels = "system")
  expect_false(any(c("outcome_type", "binary") %in% names(g0)))
  expect_identical(names(g0)[length(g0)], "levels")
  expect_false(any(grepl("risk", utils::capture.output(print(f0)))))
})

test_that("a two-valued outcome that is not declared is analyzed as before, with one message naming the argument", {
  skip_if_not(have_map())
  no_panel_note()
  d <- bin_data()
  expect_message(g <- mm(d, levels = c("system", "module"), sensitivities = "quadratic", B_sens = 9), "outcome_type = \"binary\"")
  expect_null(g$binary)
  msg <- character()
  withCallingHandlers(mm(d, levels = c("system", "module"), sensitivities = c("quadratic", "homoscedastic"), B_sens = 9),
                      message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_length(grep("takes two values", msg), 1L)
  msg <- character()
  withCallingHandlers(dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", outcome = "case",
                                   covariates = "age", block = "fam", B = 19, seed = 2, levels = c("system", "module")),
                      message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_length(grep("takes two values", msg), 1L)
  expect_silent(mm(d, y = "EPDS", levels = "system"))
})

test_that("declared binary: the estimator is the one of the continuous call on the 0/1 column", {
  skip_if_not(have_map())
  d <- bin_data()
  g <- suppressMessages(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "oxytocin", y = "case", w_on = "both",
                                    covariates = "age", chip = "chip", block = "fam", B = 19, boot = 10, seed = 5,
                                    sensitivities = c("homoscedastic", "quadratic"), B_sens = 9, confirm = "FKBP5"))
  b <- dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "oxytocin", y = "case", w_on = "both",
                   covariates = "age", chip = "chip", block = "fam", B = 19, boot = 10, seed = 5,
                   sensitivities = c("homoscedastic", "quadratic"), B_sens = 9, confirm = "FKBP5", outcome_type = "binary")
  expect_identical(b$outcome_type, "binary")
  expect_identical(num(b$paths), num(g$paths))
  expect_identical(b$indices, g$indices); expect_identical(b$conditional, g$conditional); expect_identical(b$estimates, g$estimates)
  expect_identical(b$sensitivities, g$sensitivities)
  expect_identical(b$levels$hpa$table, g$levels$hpa$table)
  expect_identical(b$levels$hpa$confirm$intervals, g$levels$hpa$confirm$intervals)
  expect_identical(b$ci[names(g$ci)], g$ci)
  expect_identical(b$ci$redrawn, 0L); expect_identical(b$levels$hpa$confirm$redrawn, 0L)
  expect_identical(setdiff(names(b), names(g)), c("outcome_type", "binary"))
})

test_that("coding: a logical, a two-level factor and 0/1 agree; the event is recorded; anything else is refused", {
  skip_if_not(have_map())
  d <- bin_data()
  b0 <- mm(d, y = "case", outcome_type = "binary", levels = "system")
  bl <- mm(d, y = "case_l", outcome_type = "binary", levels = "system")
  bf <- mm(d, y = "case_f", outcome_type = "binary", levels = "system")
  br <- mm(d, y = "case_r", outcome_type = "binary", levels = "system")
  expect_identical(unname(num(bl$paths)), unname(num(b0$paths)))
  expect_identical(unname(num(bf$paths)), unname(num(b0$paths)))
  expect_identical(c(b0$binary$event, bl$binary$event, bf$binary$event, br$binary$event), c("1", "TRUE", "dep", "well"))
  expect_identical(bf$binary$reference, "well")
  ## the reversed factor counts the other class as the event: the paths into the outcome change sign
  yb <- grep("^(b|c')\\[", names(b0$paths))
  expect_equal(unname(vapply(br$paths[yb], function(p) p$b, numeric(1))), -unname(vapply(b0$paths[yb], function(p) p$b, numeric(1))), tolerance = 1e-10)
  expect_identical(c(br$binary$events, br$binary$nonevents), c(b0$binary$nonevents, b0$binary$events))
  expect_error(mm(d, y = "case_c", outcome_type = "binary"), "is of class character")
  expect_error(mm(d, y = "case_3", outcome_type = "binary"), "factor with 3 levels")
  expect_error(mm(d, y = "EPDS", outcome_type = "binary"), "other than 0 and 1")
  d2 <- d; d2$dat$none <- 0
  expect_error(mm(d2, y = "none", outcome_type = "binary"), "both are needed")
  expect_error(mm(d, outcome_type = "logistic"), "linear probability model")
  expect_error(mm(d, outcome_type = "ordinal"), "should be one of")
})

test_that("guards: the outcome is an observed column, and the pivot is the heteroscedasticity-consistent one", {
  skip_if_not(have_map())
  d <- bin_data()
  expect_error(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", y = "kynurenine", B = 19,
                           outcome_type = "binary"), "observed column")
  expect_error(mm(d, roles = c(y = "composite"), outcome_type = "binary"), "observed column")
  expect_error(mm(d, pivot = "homoscedastic", outcome_type = "binary"), "pivot = \"hc\"")
  expect_error(dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", outcome = "case", B = 19,
                            pivot = "homoscedastic", outcome_type = "binary"), "pivot = \"hc\"")
  ## the homoscedastic pivot stays in the battery, and composite_rel leaves the outcome observed
  s <- mm(d, outcome_type = "binary", levels = "system", sensitivities = c("homoscedastic", "composite_rel"), B_sens = 9)
  expect_setequal(unique(s$sensitivities$model), c("homoscedastic", "composite_rel"))
  expect_false(anyNA(s$sensitivities$estimate))
})

test_that("output: counts, prevalence, risk-difference labels, and the note on moderation in the outcome equation", {
  skip_if_not(have_map())
  d <- bin_data()
  b <- dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "oxytocin", y = "case_f", w_on = "b",
                   covariates = "age", block = "fam", B = 19, seed = 5, levels = "system", outcome_type = "binary")
  expect_identical(b$binary[c("outcome", "event", "n", "events", "nonevents")],
                   list(outcome = "case_f", event = "dep", n = 120L, events = 40L, nonevents = 80L))
  expect_equal(b$binary$prevalence, 1 / 3)
  expect_identical(b$binary$scale, "risk difference")
  expect_match(b$binary$notes, "risk differences", all = TRUE)
  out <- utils::capture.output(print(b))
  expect_true(any(grepl("binary \\(event = dep\\): 40 events, 80 non-events, prevalence 0.333", out)))
  expect_identical(grepl("risk difference$", out[grepl("^    (a|b|c')\\[", out)]), grepl("^    (b|c')\\[", out[grepl("^    (a|b|c')\\[", out)]))
  expect_true(any(grepl("conditional indirect effect \\(risk difference\\)", out)))
  ## first-stage moderation only: no such note
  a <- dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "oxytocin", y = "case", w_on = "a",
                   covariates = "age", block = "fam", B = 19, seed = 5, levels = "system", outcome_type = "binary")
  expect_length(a$binary$notes, 0L)
})

test_that("diagnostics: the share of fitted risks outside 0 to 1, and the warning under 25 events or non-events", {
  skip_if_not(have_map())
  no_panel_note()
  d <- bin_data()
  b <- mm(d, outcome_type = "binary", levels = "system", global_mean = FALSE)
  ## the least-squares linear probability fit on the measured columns, rebuilt by hand
  st <- dmsa:::.paths_setup(d$dat, d$B, map = "alpha", systems = "hpa", columns = c("support", "case"), covariates = "age",
                            block = "fam", global_mean = FALSE)
  ms <- dmsa:::.med_measure(st$tones$hpa, "congeneric", label = "hpa", single_rel = .7, mod_w = attr(st$tones$hpa, "mod_w"))
  fv <- stats::fitted(stats::lm(d$dat$case ~ ms$f + d$dat$support + d$dat$age))
  expect_equal(b$binary$outside01, mean(fv < 0 | fv > 1))
  ## a predictor that pushes fitted risks out of range
  d3 <- d; d3$dat$steep <- 3 * (d$dat$case - mean(d$dat$case)) + rnorm(120, sd = .3)
  s <- dmsa_modmed(d3$dat, methylation = d3$B, map = "alpha", x = "steep", m = "hpa", y = "case", block = "fam", B = 19, seed = 1,
                   levels = "system", outcome_type = "binary")
  expect_gt(s$binary$outside01, 0)
  ## under a chip transform the share is still a share of rows
  cb <- mm(d, outcome_type = "binary", levels = "system", chip = "chip")
  expect_true(is.finite(cb$binary$outside01) && cb$binary$outside01 >= 0 && cb$binary$outside01 <= 1)
  ## 20 events draw the warning and the note; 40 do not
  d4 <- d; d4$dat$few <- as.numeric(seq_len(120) <= 20)
  expect_warning(w <- mm(d4, y = "few", outcome_type = "binary", levels = "system"), "fewer than 25")
  expect_match(w$binary$notes[1], "20 event\\(s\\) and 100 non-event\\(s\\)")
  expect_warning(mm(d, outcome_type = "binary", levels = "system"), NA)
  ## the battery repeats the call without repeating the warning
  nw <- 0L
  withCallingHandlers(mm(d4, y = "few", outcome_type = "binary", levels = "system", sensitivities = c("quadratic", "unrestricted"), B_sens = 9),
                      warning = function(w) { if (grepl("fewer than 25", conditionMessage(w))) nw <<- nw + 1L; invokeRestart("muffleWarning") })
  expect_identical(nw, 1L)
})

test_that("bootstrap: a resample without both classes is drawn again and counted", {
  skip_if_not(have_map())
  d <- bin_data()
  ## two events in one family: a family resample misses them about one time in three
  b <- suppressWarnings(mm(d, y = "rare", outcome_type = "binary", levels = "system", boot = 40, seed = 9))
  expect_gt(b$ci$redrawn, 0L)
  expect_identical(b$ci$n_ok, 40L)
  expect_true(any(grepl("without both outcome classes drawn again", utils::capture.output(print(b)))))
  m <- suppressWarnings(dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", outcome = "rare", covariates = "age",
                                     block = "fam", B = 19, boot = 40, seed = 9, levels = "system", outcome_type = "binary"))
  expect_gt(m$ci$redrawn, 0L); expect_identical(m$ci$n_ok, 40L)
  expect_identical(dmsa:::.bin_redraw(1:4, c(0, 0, 0, 0, 1, 1), NULL, 6L, max_tries = 0L)$n, 0L)
  set.seed(1); r <- dmsa:::.bin_redraw(c(1L, 1L), c(0, 1), list(a = 1L, b = 2L), 2L)
  expect_length(unique(c(0, 1)[r$ix]), 2L)
})

test_that("dmsa_mediate(): the same declaration, record and labels; the levels follow", {
  skip_if_not(have_map())
  d <- bin_data()
  g <- suppressMessages(dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", w = "oxytocin", outcome = "case",
                                     model = "8", covariates = "age", chip = "chip", block = "fam", B = 19, boot = 10, seed = 8,
                                     levels = c("system", "module")))
  b <- dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "kynurenine", w = "oxytocin", outcome = "case_l",
                    model = "8", covariates = "age", chip = "chip", block = "fam", B = 19, boot = 10, seed = 8,
                    levels = c("system", "module"), outcome_type = "binary")
  expect_identical(unname(num(b$paths)), unname(num(g$paths)))
  expect_identical(b$ci[names(g$ci)], g$ci)
  expect_identical(b$levels$kynurenine$table, g$levels$kynurenine$table)
  expect_identical(c(b$binary$event, b$binary$events, b$binary$nonevents), c("TRUE", "40", "80"))
  expect_match(b$binary$notes, "risk differences")
  expect_true(is.finite(b$binary$outside01))
  out <- utils::capture.output(print(b))
  expect_true(any(grepl("c\\[hpa:oxytocin\\].*risk difference$", out)))
  expect_false(any(grepl("a\\[hpa\\].*risk difference$", out)))
  ## several mediators are handed to dmsa_modmed() with the declaration
  h <- dmsa_mediate(d$dat, methylation = d$B, map = "alpha", x = "oxytocin", m = c("hpa", "kynurenine"), outcome = "case_f",
                    covariates = "age", block = "fam", B = 19, seed = 8, levels = "system", outcome_type = "binary")
  expect_s3_class(h, "dmsa_modmed"); expect_identical(h$binary$event, "dep")
})

test_that("power: a binary outcome at a prevalence, in the logistic world of the gate", {
  p0 <- dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 12, moderator = FALSE, seed = 4)
  p1 <- dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 12, moderator = FALSE, seed = 4, outcome_type = "gaussian")
  expect_identical(p1, p0)
  expect_false(any(c("outcome_type", "prevalence") %in% names(p0$design)))
  pb <- dmsa_power_modmed(n = 240, a1 = .3, b1 = .6, reps = 30, moderator = FALSE, families = TRUE, seed = 4,
                          outcome_type = "binary", prevalence = .3)
  expect_s3_class(pb, "dmsa_power")
  expect_identical(pb$design$outcome_type, "binary"); expect_identical(pb$design$prevalence, .3)
  expect_true(all(pb$power[c("a1", "b1", "IE")] >= 0 & pb$power[c("a1", "b1", "IE")] <= 1))
  expect_true(is.na(pb$estimates["truth", "b1"])); expect_identical(unname(pb$estimates["truth", "a1"]), .3)
  ## a risk difference per SD: positive, and far below the log-odds that went in
  expect_gt(pb$estimates["mean_estimate", "b1"], 0); expect_lt(pb$estimates["mean_estimate", "b1"], .3)
  expect_true(any(grepl("binary, prevalence 0.30", utils::capture.output(print(pb)))))
  expect_error(dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 5, outcome_type = "binary"), "prevalence")
  expect_error(dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 5, outcome_type = "binary", prevalence = 1.2), "prevalence")
  expect_error(dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 5, prevalence = .2), "outcome_type = \"binary\"")
  expect_error(dmsa_power_modmed(n = 150, a1 = .3, b1 = .3, reps = 5, outcome_type = "binary", prevalence = .2, rel = c(Y = .8)), "rel\\[\"Y\"\\]")
  nn <- dmsa_n_modmed(target = "IE", power = .5, n_range = c(100, 400), reps = 10, a1 = .4, b1 = .9, moderator = FALSE,
                      outcome_type = "binary", prevalence = .4)
  expect_named(nn, c("n", "power"))
})

test_that("dmsa_report(): the outcome table, the scale of every path, and the summary", {
  skip_if_not(have_map())
  d <- bin_data()
  b <- dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "oxytocin", y = "case_f", w_on = "b",
                   covariates = "age", block = "fam", B = 19, boot = 10, seed = 5, levels = "system", outcome_type = "binary")
  out <- tempfile()
  suppressMessages(dmsa_report(b, outdir = out, table_type = "html"))
  pt <- utils::read.csv(file.path(out, "tables", "paths.csv"))
  expect_identical(pt$scale, ifelse(grepl("^(b|c')\\[", pt$path), "risk difference", "linear"))
  expect_true(all(is.na(pt$b_std[pt$scale == "risk difference"])) && !anyNA(pt$b_std[pt$scale == "linear"]))
  ot <- utils::read.csv(file.path(out, "tables", "outcome.csv"))
  expect_identical(c(ot$events, ot$nonevents, ot$bootstrap_redrawn), c(40L, 80L, 0L)); expect_identical(ot$event, "dep")
  sm <- readLines(file.path(out, "summary.md"))
  expect_true(any(grepl("binary \\(event = dep\\): 40 events, 80 non-events", sm)))
  expect_true(any(grepl("is a risk difference", sm)))
  ## a continuous outcome writes neither
  g <- mm(d, y = "EPDS", levels = "system")
  out2 <- tempfile(); suppressMessages(dmsa_report(g, outdir = out2, table_type = "html"))
  expect_false(file.exists(file.path(out2, "tables", "outcome.csv")))
  expect_false("scale" %in% names(utils::read.csv(file.path(out2, "tables", "paths.csv"))))
})
