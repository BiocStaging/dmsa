# The reliability of the score that the path models use, beside omega (0.99.42;
# Decision 87 of 24 December 2026).

sr_draw <- function(l, n, eta = rnorm(n)) list(eta = eta, Z = outer(eta, l) + matrix(rnorm(n * length(l)), n) %*% diag(sqrt(1 - l^2)))

test_that("the reliability is the squared correlation of the score with what it measures; omega is that of the average", {
  set.seed(1)
  for (l in list(rep(.5, 8), c(.8, .6, rep(.15, 8)))) {
    d <- sr_draw(l, 20000); m <- .med_measure(d$Z, "congeneric", single_rel = .70, label = "s")
    expect_equal(.score_rel(m), cor(m$f, d$eta)^2, tolerance = .02)
    expect_equal(m$omega, cor(rowMeans(d$Z), d$eta)^2, tolerance = .02)
    expect_equal(.score_rel(m), m$determinacy^2, tolerance = .01)
  }
  expect_gt(.score_rel(m), m$omega + .2)                                         # uneven loadings: the score is the better one
  s <- .med_measure(d$Z[, 1:2], "congeneric", single_rel = .70, label = "s"); expect_equal(.score_rel(s), .70)
  expect_identical(.score_rel(list(f = 1, V = 0, omega = NA_real_, model = "probe")), NA_real_)
  expect_identical(.rel_text(c(.7, .55), c(.7, .78)), c("omega 0.70", "omega 0.55, score reliability 0.78"))
})

sr_data <- function(n = 400, seed = 5) {
  set.seed(seed)
  mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  mp <- mp[is.finite(mp$best_direction) & mp$system_id %in% c(1, 2, 15), ]; pr <- unique(mp$probe); k <- match(pr, mp$probe); on <- which(mp$gene[k] == "FKBP5")
  d <- data.frame(NLE = rnorm(n), age = rnorm(n), fam = factor(rep(seq_len(n / 2), each = 2))); eta <- as.numeric(scale(.4 * d$NLE + rnorm(n)))
  l <- rep(.20, length(on)); l[1:2] <- c(.85, .70); E <- matrix(rnorm(n * length(pr)), n)
  E[, on] <- (outer(eta, l) + E[, on] %*% diag(sqrt(1 - l^2))) %*% diag(sign(mp$best_direction[k][on]))
  B <- stats::plogis(E); colnames(B) <- pr; d$case <- stats::rbinom(n, 1, stats::plogis(.9 * eta)); list(B = B, d = d, eta = eta, on = length(on))
}

test_that("both are returned and printed, and the warning of the logistic step reads the score's", {
  skip_if_not(nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa")))
  z <- sr_data(); skip_if(z$on < 4L)
  msg <- character()
  a <- withCallingHandlers(suppressMessages(dmsa_modmed(z$d, methylation = z$B, map = "alpha", x = "NLE", m = "hpa", y = "case", outcome_type = "binary", covariates = "age", block = "fam", B = 19, seed = 3,
                                                        global_mean = FALSE, levels = c("system", "gene", "probe"), confirm = "FKBP5")),
                           warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") })
  tb <- a$levels$hpa$table; g <- tb[tb$unit == "FKBP5", ][1, ]
  expect_true(g$rung %in% c("congeneric", "tau")); expect_lt(g$omega, .70); expect_gt(g$reliability, .70)
  lg <- a$levels$hpa$confirm$logistic; expect_equal(lg$reliability[1], g$reliability); expect_false(any(lg$low_reliability)); expect_false(any(grepl("low reliability", msg)))
  expect_true(all(is.na(tb$reliability[tb$level == "probe"]))); one <- tb$rung == "single"; expect_equal(tb$reliability[one], tb$omega[one])
  ms <- a$measurement$hpa; expect_equal(ms$reliability, 1 / (1 + ms$V)); expect_identical(a$measurement$NLE$reliability, NA_real_)
  expect_true("reliability" %in% names(.mr_meas_df(a)))
})
