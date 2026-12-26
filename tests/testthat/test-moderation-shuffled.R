## p_shuffled: an addition beside the moderated test (0.99.45). Uses the data
## generator of the moderated-lens tests, repeated here so the file stands alone.

.shx <- function(n = 160, beta = 1.2, seed = 11) {
  set.seed(seed)
  map <- data.frame(gene = rep(c("NR3C1", "FKBP5", "BAG1"), each = 2),
    system_id = 1L, system = "HPA axis", probe = sprintf("cg%02d", 1:6),
    column = sprintf("cg%02d", 1:6), best_direction = c(1, 1, 1, 1, -1, -1),
    p_plus = c(.9, .9, .9, .9, .1, .1), stringsAsFactors = FALSE)
  d <- data.frame(cov1 = rnorm(n), cID = rep(seq_len(n / 2), 2),
                  dose = rnorm(n), m2 = rnorm(n),
                  chipid = rep(sprintf("c%02d", 1:(n / 8)), 8))
  f <- rnorm(n)
  for (j in 1:6) d[[map$column[j]]] <-
    stats::plogis((if (j <= 2) f else rnorm(n)) + .2 * rnorm(n))
  d$y <- beta * as.numeric(scale(exp(f))) * d$dose + rnorm(n)
  list(d = d, map = map)
}
.shx_frame <- function(x, ...) {
  a <- list(x$d, map = x$map, covariates = "cov1", blocks = "cID",
    outcomes = "y", moderation = TRUE, mod = "dose", type = "exponential",
    B = 99, plots = FALSE, progress = FALSE, beep = FALSE, random_sets = 0,
    outdir = tempfile("shx"))
  a[names(list(...))] <- list(...)
  suppressWarnings(suppressMessages(do.call(dmsa_frame, a)))
}
.shx_run <- function(...) suppressWarnings(suppressMessages(
  dmsa_report(.shx_frame(...))))

test_that("the data row of the comparison is the moderated test itself", {
  x <- .shx()
  for (f in c("linear", "quadratic", "exponential", "breakpoint"))
    for (m2 in c("", "m2")) for (ce in c("none", "random")) {
      fr <- .shx_frame(x, type = f, mod2 = m2, chip = "chipid", chip_effect = ce)
      cx <- .mod_context(fr, "y"); Y <- .mod_probes(fr$M)
      cut <- function(v) if (f == "breakpoint") unname(quantile(v, .4)) else NULL
      a <- apply(Y, 2, function(v) { r <- .mod_reg(v, f, cut(v), cx)
        c(r$t[1], r$i[1]) })
      k <- ncol(cx$W)
      D <- if (f == "linear") NULL else apply(Y, 2, function(v) .mod_dep(v, f, cut(v)))
      z <- .ms_reg(Y, D, cx$W, cx$Z[, -seq_len(k), drop = FALSE],
                   as.numeric(cx$tr(cbind(cx$y_raw))), cx$tr)
      expect_equal(unname(z$t), unname(a[1, ]), tolerance = 1e-8)
      expect_equal(unname(z$i), unname(a[2, ]), tolerance = 1e-8)
    }
})

test_that("it adds two columns and moves no other number or name", {
  x <- .shx(); set.seed(5)
  on <- .shx_run(x, mod_shuffles = 199); off <- .shx_run(x, mod_shuffles = 0)
  a <- on$moderation; b <- off$moderation; nw <- c("p_shuffled", "n_shuffles")
  expect_identical(a[setdiff(names(a), nw)], b[setdiff(names(b), nw)])
  expect_identical(on$results, off$results)
  expect_true(all(is.na(b$p_shuffled))); expect_true(all(b$n_shuffles == 0))
  expect_true(all(a$p_shuffled > 0 & a$p_shuffled <= 1))
  g <- a[a$unit == "NR3C1", ]
  expect_true(g$selected); expect_lte(g$p_shuffled, .01)
})

test_that("a planted effect of extreme people is not credited to the moderator", {
  ## a shuffled copy of the moderator stands in for one that does nothing
  x <- .shx(beta = 0); p <- vapply(1:40, function(s) {
    d <- x$d; set.seed(100 + s); d$dose <- d$dose[sample(nrow(d))]
    fr <- .shx_frame(list(d = d, map = x$map), mod_shuffles = 99, seed = s)
    r <- .report_moderated(fr, "y", "gene")$table
    r$p_shuffled[r$unit == "NR3C1"] }, 0)
  expect_gt(mean(p), .3); expect_lt(mean(p < .05), .2)
})

test_that("the summary explains it and says that it names nothing", {
  r <- .shx_run(.shx(), mod_shuffles = 99)
  s <- paste(readLines(file.path(r$outdir, "summary.md")), collapse = "\n")
  expect_match(s, "p against shuffled moderators", fixed = TRUE)
  expect_match(s, "names nothing", fixed = TRUE)
  expect_match(s, "`p_shuffled`", fixed = TRUE)
  expect_true("p_shuffled" %in% names(utils::read.csv(
    file.path(r$outdir, "tables", "moderation.csv"))))
  off <- .shx_run(.shx(), mod_shuffles = 0)
  s <- paste(readLines(file.path(off$outdir, "summary.md")), collapse = "\n")
  expect_false(grepl("p_shuffled", s, fixed = TRUE))
})

test_that("the argument is checked, and an outcome-role frame leaves it empty", {
  expect_error(.ms_arg(10), "at least 99"); expect_error(.ms_arg(-1), "whole number")
  expect_identical(.ms_arg(FALSE), 0L); expect_identical(.ms_arg(TRUE), 999L)
  x <- .shx(); r <- suppressWarnings(suppressMessages(dmsa_report(dmsa_frame(
    x$d, map = x$map, predictors = "y", covariates = "cov1", blocks = "cID",
    moderation = TRUE, mod = "dose", type = "linear", B = 99, plots = FALSE,
    progress = FALSE, beep = FALSE, random_sets = 0, outdir = tempfile("shx")))))
  expect_true(all(is.na(r$moderation$p_shuffled)))
})
