## Moderation under the three lenses, one form at a time.

.mlx_data <- function(n = 160, form = "exponential", seed = 11, beta = 1.2,
                      calls = c(1, 1, 1, 1, -1, -1), flip = FALSE) {
  set.seed(seed)
  map <- data.frame(
    gene = rep(c("NR3C1", "FKBP5", "BAG1"), each = 2), system_id = 1L,
    system = "HPA axis", probe = sprintf("cg%02d", 1:6),
    column = sprintf("cg%02d", 1:6), best_direction = calls,
    p_plus = ifelse(calls > 0, .9, .1), stringsAsFactors = FALSE)
  d <- data.frame(cov1 = rnorm(n), cID = rep(seq_len(n / 2), 2),
                  dose = rnorm(n), chipid = rep(sprintf("c%02d", 1:(n / 8)), 8))
  f <- rnorm(n)
  for (j in 1:6) d[[map$column[j]]] <- stats::plogis(
    (if (j <= 2) f * calls[j] * (if (flip && j == 2) -1 else 1) else rnorm(n)) +
      .2 * rnorm(n))
  g <- switch(form, linear = f, quadratic = as.numeric(scale(f^2)),
              exponential = as.numeric(scale(exp(f))),
              breakpoint = as.numeric(scale(pmax(f - .5, 0))), none = 0 * f)
  d$y <- beta * g * d$dose + rnorm(n)
  list(d = d, map = map)
}
.mlx_frame <- function(x, type = "exponential", B = 99, ...) {
  a <- list(x$d, map = x$map, covariates = "cov1", blocks = "cID",
    moderation = TRUE, mod = "dose", type = type, B = B, plots = FALSE,
    progress = FALSE, beep = FALSE, random_sets = 0, outdir = tempfile("mlx"))
  a[names(list(...))] <- list(...)
  if (is.null(a$predictors)) a$outcomes <- "y"
  suppressWarnings(suppressMessages(do.call(dmsa_frame, a)))
}
.mlx_run <- function(...) suppressMessages(dmsa_report(.mlx_frame(...)))
.mlx_gene <- function(r, g = "NR3C1") {
  m <- r$moderation; m[m$level == "gene" & m$unit == g, ] }

test_that("each predicted form finds its own planted moderation, and only it is tested", {
  for (f in c("linear", "quadratic", "exponential", "breakpoint")) {
    r <- .mlx_run(.mlx_data(form = f), type = f)
    expect_identical(unique(r$moderation$form), f)
    g <- .mlx_gene(r)
    expect_true(g$selected); expect_lt(g$p_coherence, .05)
    expect_lt(g$p_composite, .05); expect_lt(g$p_diffuse, .05)
  }
  expect_true(is.finite(g$break_z) && g$break_lo <= g$break_z + 1e-8 &&
                g$break_hi >= g$break_z - 1e-8)
})

test_that("one predicted form is silent; several forms warn and are not corrected", {
  x <- .mlx_data()
  expect_no_warning(a <- .mlx_run(x, type = "exponential"))
  expect_warning(b <- .mlx_run(x, type = "non-linear"), "no correction across forms")
  k <- c("unit", "level", "p_unit", "q_unit_dep")
  b <- b$moderation[b$moderation$form == "exponential", k]
  expect_equal(b, a$moderation[, k], ignore_attr = TRUE)
})

test_that("a probe's statistic and its p are those of the model as stated", {
  x <- .mlx_data(form = "none"); fr <- .mlx_frame(x, type = "quadratic", weighting = "flat")
  m <- suppressMessages(dmsa_report(fr))$moderation
  m <- m[m$level == "probe" & m$unit == "cg05", ]          # a negative call
  d <- fr$data; d$S <- -as.numeric(.mod_probes(fr$M[, "cg05", drop = FALSE]))
  d$m <- as.numeric(scale(d$dose)); d$q <- d$S^2 - mean(d$S^2)
  k <- dmsa_model(y ~ S * m + q * m + cov1, d, "m:q", block = "cID", B = 99, seed = 1)
  expect_equal(m$t, k$t, tolerance = 1e-8)
  expect_equal(m$p_composite, k$p_perm); expect_equal(m$p_coherence, k$p_perm)
})

test_that("the form is taken after the alignment", {
  ## the same planted exponential, with the second probe measured the other
  ## way round and called the other way round: nothing may change
  a <- .mlx_gene(.mlx_run(.mlx_data(calls = c(1, 1, 1, 1, -1, -1))))
  b <- .mlx_gene(.mlx_run(.mlx_data(calls = c(1, -1, 1, 1, -1, -1))))
  expect_true(a$selected && b$selected)
  expect_equal(a$concordance, 1); expect_equal(b$concordance, 1)
})

test_that("the diffuse lens carries probes that disagree with their calls", {
  g <- .mlx_gene(.mlx_run(.mlx_data(form = "linear", flip = TRUE), type = "linear"))
  expect_true(g$selected); expect_identical(g$best_lens, "diffuse")
  expect_gt(g$p_composite, .05)
})

test_that("a CpG that affects two genes counts once for each, with that gene's call", {
  ## cg02 is also BAG1's, with the opposite direction and its own certainty
  x <- .mlx_data(form = "linear", n = 120)
  x$map <- rbind(x$map, transform(x$map[2, ], gene = "BAG1",
                                  best_direction = -1, p_plus = .3))
  fr <- .mlx_frame(x, type = "linear", weighting = "flat")
  m <- suppressMessages(dmsa_report(fr))$moderation
  expect_equal(m$n_probes[m$level == "gene" & m$unit == "BAG1"], 3L)
  expect_setequal(m$family[m$unit == "cg02" & m$level == "probe"],
                  c("HPA axis > NR3C1", "HPA axis > BAG1"))
  ## the system's coherence, by hand: seven entries, cg02 twice
  u <- .rp_units(fr, "system")[[1]][[1]]; expect_length(u$columns, 7L)
  w <- .mod_mult(u$alignment); expect_equal(sum(u$columns == "cg02"), 2L)
  cx <- .mod_context(fr, "y"); Y <- .mod_probes(fr$M[, unique(u$columns)])
  k <- lapply(seq_along(w), function(j)
    .mod_reg(sign(w[j]) * Y[, u$columns[j]], "linear", NULL, cx))
  num <- Reduce(`+`, Map(function(r, a) abs(a) * r$t * r$i, k, w))
  den <- Reduce(`+`, Map(function(r, a) a^2 * r$i^2, k, w))
  z <- abs(num) / sqrt(den)
  expect_equal(m$p_coherence[m$level == "system"], mean(z >= z[1] - 1e-12))
})

test_that("methylation as the outcome goes through dmsa_triangulate()", {
  x <- .mlx_data(form = "linear")
  fr <- .mlx_frame(x, type = "linear", predictors = "y")
  m <- suppressMessages(dmsa_report(fr))$moderation; m <- m[m$level == "gene", ]
  s <- fr$sets[[1]]; d <- fr$data
  d$x <- as.numeric(scale(d$y)); d$m <- as.numeric(scale(d$dose)); d$xm <- d$x * d$m
  al <- dmsa_align(.align_input(s$map), genes = s$map$gene, level = "gene")
  r <- dmsa_triangulate(fr$M[, s$columns], d, c("y", "cov1", "m", "xm"), "xm",
    s$map$gene, al, block = fr$block, B = fr$B, seed = fr$seed,
    weighting = fr$weighting, w_floor = fr$w_floor)
  r <- r[match(m$unit, r$unit), ]
  expect_equal(m$p_unit, r$p_unit); expect_equal(m$q_unit_dep, r$q_unit_dep)
})

test_that("a random chip is in the moderated model", {
  x <- .mlx_data(form = "none"); set.seed(5)
  x$d$y <- x$d$y + 2 * rnorm(20)[as.integer(factor(x$d$chipid))]
  a <- .mlx_run(x, type = "linear")$moderation
  b <- .mlx_run(x, type = "linear", chip = "chipid", chip_effect = "random")$moderation
  expect_false(isTRUE(all.equal(a$t, b$t)))
})

test_that("the U-shape tests are the shape scan's, at the moderator's levels", {
  x <- .mlx_data(form = "quadratic", beta = 2)
  r <- .mlx_run(x, type = "quadratic"); u <- r$moderation_ushape
  u <- u[u$level == "gene" & u$unit == "NR3C1", ]
  expect_equal(nrow(u), 3L)
  expect_identical(u$shape[order(u$at_mod)][c(1, 3)], c("inverted-U", "U"))
  ## moving the moderator's zero to a level makes that level's curve the main
  ## curve, which an ordinary fit gives
  fr <- .mlx_frame(x, type = "quadratic"); d <- fr$data
  v <- .rp_units(fr, "gene")[[1]][["NR3C1"]]; d$S <- .mod_scoreS(fr, v)
  d$q <- d$S^2 - mean(d$S^2); d$m <- as.numeric(scale(d$dose)) - u$at_mod[3]
  f <- stats::lm(y ~ S * m + q * m + cov1, d); b <- stats::coef(f); V <- stats::vcov(f)
  tt <- function(s) (b["S"] + 2 * s * b["q"]) /
    sqrt(V["S", "S"] + 4 * s * V["S", "q"] + 4 * s^2 * V["q", "q"])
  p <- max(stats::pt(tt(min(d$S)), f$df.residual), stats::pt(-tt(max(d$S)), f$df.residual))
  expect_equal(u$p_ushape[3], unname(p), tolerance = 1e-8)
  expect_equal(u$turn[3], unname(-b["S"] / (2 * b["q"])), tolerance = 1e-6)
  expect_true(file.exists(file.path(r$outdir, "tables", "moderation_ushape.csv")))
})

test_that("three-way forms run, and every figure is drawn", {
  x <- .mlx_data(form = "quadratic"); x$d$m2 <- rnorm(nrow(x$d))
  x$d$y <- x$d$y * 0 + 1.4 * as.numeric(scale(stats::qlogis(x$d$cg01)^2)) *
    x$d$dose * x$d$m2 + rnorm(nrow(x$d))
  for (f in c("quadratic", "breakpoint")) {
    r <- .mlx_run(x, type = f, mod2 = "m2", plots = TRUE)
    if (f == "quadratic") expect_true(.mlx_gene(r)$selected)
    if (any(r$moderation$selected))
      expect_true(any(grepl("moderation_", basename(r$figures))))
  }
})
