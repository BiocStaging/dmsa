#!/usr/bin/env Rscript
## Chip addendum, bias line rerun (v2). The first addendum gave the estimator a reliability of .70 for a
## score whose reliability, after the chip shift and dmsa's chip transform, was about .65. Here the
## estimator is given the reliability the transformed score has (its squared correlation with the
## transformed true mediator), so the bias line tests the estimator and not that mismatch.
## Estimates only (no permutation): bias does not depend on the test. n = 248, chips of 8.
## Cells V05 to V08 repeat V01 to V04 with no chip shift on the score (control; not judged by the line).
##   Rscript gate_binary_chip_bias_v2.R
## Environment: DMSA_SRC (empty = installed dmsa), GATE_REPS (4000), GATE_OUT (gate_binary_chip_bias_out),
##   GATE_PART ("k/K"), GATE_SEED (20261221).
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(tools::psnice(value = 19L), silent = TRUE)
reps <- as.integer(Sys.getenv("GATE_REPS", "4000")); out <- Sys.getenv("GATE_OUT", "gate_binary_chip_bias_out")
seed0 <- as.integer(Sys.getenv("GATE_SEED", "20261221")); part <- Sys.getenv("GATE_PART", "1/1"); src <- Sys.getenv("DMSA_SRC")
if (nzchar(src)) {
  ns <- new.env(); for (f in list.files(file.path(src, "R"), full.names = TRUE)) sys.source(f, envir = ns)
  core <- get(".mm_core_v", envir = ns); qd <- get(".paths_qd", envir = ns); dmsa_version <- unname(read.dcf(file.path(src, "DESCRIPTION"))[1, "Version"])
} else {
  core <- utils::getFromNamespace(".mm_core_v", "dmsa"); qd <- utils::getFromNamespace(".paths_qd", "dmsa"); dmsa_version <- as.character(utils::packageVersion("dmsa"))
}
dir.create(file.path(out, "cells"), recursive = TRUE, showWarnings = FALSE)
cells <- data.frame(id = sprintf("V%02d", 1:8), outcome = rep(c("binary", "binary", "binary", "continuous"), 2), prev = rep(c(.10, .30, .50, NA), 2), shift = rep(c(.5, 0), each = 4), stringsAsFactors = FALSE)
n_all <- nrow(cells); pk <- as.integer(strsplit(part, "/", fixed = TRUE)[[1]])
cells <- cells[(seq_len(nrow(cells)) - 1L) %% pk[2] == pk[1] - 1L, , drop = FALSE]
unit <- function(v) { f <- v - mean(v); list(f = f / stats::sd(f), V = 0) }; obs <- function(v) list(f = v - mean(v), V = 0)
fit <- function(meas, C, fam) core(meas, "X", "M", NULL, "Y", "a", FALSE, FALSE, C, colnames(C), 0L, fam, "exchange", c(-1, 0, 1), 0, pivot = "hc")$estimates
one <- function(cl) {
  n <- 248; nf <- n / 2; fam <- factor(rep(seq_len(nf), each = 2)); member <- rep(1:2, nf)
  chip <- integer(n); chip[member == 1] <- ceiling(sample.int(nf) / 8); chip[member == 2] <- max(chip) + ceiling(sample.int(nf) / 8); chip <- factor(chip)
  uc_m <- stats::rnorm(nlevels(chip))[chip]; uc_y <- stats::rnorm(nlevels(chip))[chip]
  fu <- function() rep(stats::rnorm(nf), each = 2); ux <- fu(); um <- fu(); uy <- fu()
  X <- .6 * ux + .8 * stats::rnorm(n); X <- X / stats::sd(X)
  C <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("c", 1:4)))
  M <- .3 * X + .2 * C[, 1]; M <- M + stats::rnorm(n) * sqrt(max(1 - stats::var(M), .2)) + .4 * um
  lp <- .5 * M + .4 * X + .3 * C[, 1] + .5 * uy + .4 * uc_y
  Y <- if (cl$outcome == "binary") stats::rbinom(n, 1, stats::plogis(stats::uniroot(function(a) mean(stats::plogis(a + lp)) - cl$prev, c(-20, 20))$root + lp)) else lp + stats::rnorm(n)
  if (stats::var(Y) == 0) stop("no variation in the outcome")
  z <- M + stats::rnorm(n, 0, sqrt(stats::var(M) * .3 / .7)) + cl$shift * uc_m
  zt <- qd(z, chip); zt <- zt - mean(zt); Mt <- qd(M, chip)
  Ct <- apply(C, 2, qd, chipv = chip); colnames(Ct) <- colnames(C)
  rel <- stats::cor(zt, Mt)^2
  base <- list(X = obs(qd(X, chip)), Y = obs(qd(Y, chip)))
  est <- function(r) fit(c(base, list(M = list(f = zt / sqrt(r * stats::var(zt)), V = (1 - r) / r))), Ct, fam)
  o <- fit(c(base, list(M = unit(Mt))), Ct, fam); er <- est(rel); e70 <- est(.70)
  c(rel = rel, o_a = o[["a1"]], o_b = o[["b1"]], r_a = er[["a1"]], r_b = er[["b1"]], f_a = e70[["a1"]], f_b = e70[["b1"]], events = if (cl$outcome == "binary") sum(Y) else NA_real_)
}
t0 <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]; f <- file.path(out, "cells", paste0(cl$id, ".rds")); if (file.exists(f)) next
  set.seed(seed0 + i * 7919L + pk[1] * 104729L)
  R <- t(vapply(seq_len(reps), function(r) tryCatch(one(cl), error = function(e) rep(NA_real_, 8)), numeric(8)))
  colnames(R) <- c("rel", "o_a", "o_b", "r_a", "r_b", "f_a", "f_b", "events")
  saveRDS(list(cell = cl, R = R, reps = reps, dmsa = dmsa_version), f)
  cat(sprintf("%s  %s  %d of %d  %.1f min\n", format(Sys.time(), "%H:%M:%S"), cl$id, i, nrow(cells), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
fs <- list.files(file.path(out, "cells"), pattern = "\\.rds$", full.names = TRUE)
S <- do.call(rbind, lapply(fs, function(f) { z <- readRDS(f); R <- z$R[!is.na(z$R[, "o_b"]), , drop = FALSE]
  rb <- function(a, b) mean(R[, a]) / mean(R[, b]) - 1; rp <- function(a1, b1) mean(R[, a1] * R[, b1]) / mean(R[, "o_a"] * R[, "o_b"]) - 1
  data.frame(z$cell, reps_ok = nrow(R), failed = mean(is.na(z$R[, "o_b"])), events = mean(R[, "events"]), reliability_after_transform = mean(R[, "rel"]),
             bias_b_true_reliability = rb("r_b", "o_b"), bias_ab_true_reliability = rp("r_a", "r_b"),
             bias_b_given_.70 = rb("f_b", "o_b"), bias_ab_given_.70 = rp("f_a", "f_b"), stringsAsFactors = FALSE) }))
utils::write.csv(S, file.path(out, "gate_binary_chip_bias_summary.csv"), row.names = FALSE)
if (nrow(S) == n_all) {
  b <- S[S$outcome == "binary" & S$shift > 0, ]; worst <- max(abs(c(b$bias_b_true_reliability, b$bias_ab_true_reliability)))
  cat("\n===== verdict =====\n"); print(S, digits = 3, row.names = FALSE)
  cat(sprintf("\nline 4 (v2): with the reliability of the transformed score, largest bias of b or a*b over the three binary cells with the chip shift %.3f (line: .05 or less) -> %s\n", worst, if (worst <= .05) "pass" else "FAIL"))
  cat(sprintf("failed fits, max share %.4f (line: under .01) -> %s\n", max(S$failed), if (max(S$failed) < .01) "pass" else "FAIL"))
}
cat(sprintf("dmsa %s, %d cells summarised, %.1f min\n", dmsa_version, nrow(S), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (requireNamespace("beepr", quietly = TRUE)) try(beepr::beep(sound = 8), silent = TRUE)
