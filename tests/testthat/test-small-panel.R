## 0.99.40: the warning for a small panel behind the global mean (Decision 84)
.panel_sim <- function(extra = 0L, n = 60L, systems = "noradrenaline") {
  mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  sy <- dmsa_sets("alpha")$systems
  mp <- mp[mp$system_id %in% sy$system_id[sy$system_short %in% systems] & is.finite(mp$best_direction) & mp$best_direction != 0, ]
  pr <- unique(mp$probe)
  withr::with_seed(11, {
    x <- stats::rnorm(n); eta <- .4 * x + stats::rnorm(n); y <- .4 * eta + stats::rnorm(n)
    M <- outer(eta, .5 * mp$best_direction[match(pr, mp$probe)]) + matrix(stats::rnorm(n * length(pr)), n); colnames(M) <- pr
    O <- if (extra) { z <- matrix(stats::rnorm(n * extra), n); colnames(z) <- sprintf("cg9%07d", seq_len(extra)); z } else NULL
  })
  list(d = data.frame(x = x, y = y, y2 = as.numeric(y > 0), chip = rep(1:10, length.out = n)), M = cbind(M, O), map = mp, k = length(pr))
}
.panel_run <- function(s, f = dmsa_modmed, ...) {
  med <- identical(f, dmsa_mediate)                          # dmsa_mediate() takes a system as x
  a <- list(data = s$d, methylation = s$M, map = if (med) "alpha" else s$map, x = if (med) "hpa" else "x", m = "noradrenaline", beta_input = FALSE, B = 19, levels = "system", seed = 1, ...)
  a[[if (med) "outcome" else "y"]] <- "y"
  w <- character(); r <- withCallingHandlers(suppressMessages(do.call(f, a)), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(r = r, w = grep("global mean is taken over", w, value = TRUE))
}

test_that("a panel of the analyzed probes alone warns, once per call", {
  for (f in list(dmsa_modmed, dmsa_mediate)) {
    s <- .panel_sim(systems = c(if (identical(f, dmsa_mediate)) "hpa", "noradrenaline"))
    o <- .panel_run(s, f, chip = "chip")
    expect_length(o$w, 1L)
    expect_match(o$w, sprintf("%d of them \\(100%%\\)", s$k))
    expect_identical(o$r$global_mean_note, o$w)
    expect_output(print(o$r), "note: the global mean is taken over")
  }
})

test_that("the threshold is a share of 5%, and a whole matrix is silent", {
  at <- .panel_sim(extra = .panel_sim()$k * 19L); expect_length(.panel_run(at)$w, 1L)       # exactly 5%
  under <- .panel_sim(extra = .panel_sim()$k * 19L + 20L); o <- .panel_run(under)
  expect_length(o$w, 0L); expect_false("global_mean_note" %in% names(o$r))
})

test_that("no global-mean term, no warning; the note changes no number", {
  s <- .panel_sim(); expect_length(.panel_run(s, global_mean = FALSE)$w, 0L)
  a <- .panel_run(s)$r
  testthat::local_mocked_bindings(.paths_panel_max = 2, .package = "dmsa")
  b <- .panel_run(s)$r
  expect_null(b$global_mean_note); expect_identical(a$paths, b$paths); expect_identical(a$indices, b$indices)
})

test_that("the battery and the other chip treatment do not repeat the warning", {
  s <- .panel_sim(); o <- .panel_run(s, chip = "chip", sensitivities = c("unrestricted", "quadratic"), B_sens = 19)
  expect_length(o$w, 1L)
})

test_that("a cascade is read from .csv.xz as from .csv", {
  f <- system.file("extdata", "alpha_cascade_2026c.csv.xz", package = "dmsa"); expect_true(nzchar(f))
  g <- withr::local_tempfile(fileext = ".csv"); con <- gzfile(f); writeLines(readLines(con), g); close(con)
  expect_identical(.cas_read(f), .cas_read(g))
})
