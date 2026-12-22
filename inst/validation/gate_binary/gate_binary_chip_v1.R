#!/usr/bin/env Rscript
## Chip addendum to the gate for a binary outcome in dmsa mediation (Decision 72).
## As gate_binary_v1.R, with BeadChips of 8: the two members of a family sit on
## different chips, a chip shifts the mediator's score and the outcome, and the
## package's own transform (.paths_qd: a random chip intercept removed by REML
## quasi-demeaning) is applied to the outcome, the predictor, the moderator, the
## covariates and the mediator's score, as dmsa does when `chip` is given.
## Permutation reading only: Freedman-Lane, families exchanged as blocks.
##
##   Rscript gate_binary_chip_v1.R
## Environment: DMSA_SRC (a dmsa source tree; empty = installed dmsa), GATE_REPS (1000),
##   GATE_B (499), GATE_OUT (gate_binary_chip_out), GATE_PART ("k/K"), GATE_SEED (20261220).
## Each finished cell is saved at once; a rerun skips the cells already saved.

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(tools::psnice(value = 19L), silent = TRUE)
reps  <- as.integer(Sys.getenv("GATE_REPS", "1000"))
B     <- as.integer(Sys.getenv("GATE_B", "499"))
out   <- Sys.getenv("GATE_OUT", "gate_binary_chip_out")
seed0 <- as.integer(Sys.getenv("GATE_SEED", "20261220"))
part  <- Sys.getenv("GATE_PART", "1/1")
src   <- Sys.getenv("DMSA_SRC")
alpha <- 0.05
if (nzchar(src)) {
  ns <- new.env()
  for (f in list.files(file.path(src, "R"), full.names = TRUE)) sys.source(f, envir = ns)
  core <- get(".mm_core_v", envir = ns); qd <- get(".paths_qd", envir = ns)
  dmsa_version <- unname(read.dcf(file.path(src, "DESCRIPTION"))[1, "Version"])
} else {
  core <- utils::getFromNamespace(".mm_core_v", "dmsa"); qd <- utils::getFromNamespace(".paths_qd", "dmsa")
  dmsa_version <- as.character(utils::packageVersion("dmsa"))
}
dir.create(file.path(out, "cells"), recursive = TRUE, showWarnings = FALSE)

mk_cell <- function(group, n, prev, corner, a1 = 0, a3 = 0, a2 = 0, g_m = 0, g_x = 0.4, g_w = 0, g_xw = 0,
                    moderator = FALSE, direct_mod = FALSE, judge = "level")
  data.frame(group, n, prev, relM = .70, corner, a1, a3, a2, g_m, g_x, g_w, g_xw, moderator, direct_mod, judge, stringsAsFactors = FALSE)
cells <- list(); add <- function(...) cells[[length(cells) + 1L]] <<- mk_cell(...)
for (prev in c(.10, .30, .50)) {
  for (n in c(152, 400)) {
    add("A", n, prev, "both paths null")
    add("A", n, prev, "b null", a1 = .3)
    add("A", n, prev, "a null", g_m = .5)
  }
  add("A", 248, prev, "both paths true", a1 = .3, g_m = .5, judge = "bias")
}
for (prev in c(.10, .30)) for (g_xw in c(0, .3)) for (dm in c(FALSE, TRUE)) if (!(g_xw > 0 && !dm))
  add("B", 248, prev, if (g_xw == 0) "b null, a3 true" else "b null, a3 true, XW acts on Y",
      a1 = .3, a2 = .2, a3 = .3, g_w = .3, g_xw = g_xw, moderator = TRUE, direct_mod = dm)
cells <- do.call(rbind, cells); cells$id <- sprintf("%s%03d", cells$group, seq_len(nrow(cells))); n_all <- nrow(cells)
pk <- as.integer(strsplit(part, "/", fixed = TRUE)[[1]])
cells <- cells[(seq_len(nrow(cells)) - 1L) %% pk[2] == pk[1] - 1L, , drop = FALSE]

unit <- function(v) { f <- v - mean(v); list(f = f / stats::sd(f), V = 0) }
obs  <- function(v) list(f = v - mean(v), V = 0)
fit <- function(meas, cl, C, fam, Bp)
  core(meas, "X", "M", if (cl$moderator) "W" else NULL, "Y", "a", cl$direct_mod, FALSE,
       C, colnames(C), Bp, fam, "exchange", c(-1, 0, 1), 0, pivot = "hc")

one_rep <- function(cl) {
  n <- cl$n; nf <- n / 2
  fam <- factor(rep(seq_len(nf), each = 2))
  member <- rep(1:2, nf)
  chip <- integer(n)                                     # chips of 8; partners never share a chip
  chip[member == 1] <- ceiling(sample.int(nf) / 8)
  chip[member == 2] <- max(chip) + ceiling(sample.int(nf) / 8)
  chip <- factor(chip); uc_m <- stats::rnorm(nlevels(chip))[chip]; uc_y <- stats::rnorm(nlevels(chip))[chip]
  fu <- function() rep(stats::rnorm(nf), each = 2)
  ux <- fu(); um <- fu(); uy <- fu()
  X <- .6 * ux + .8 * stats::rnorm(n); X <- X / stats::sd(X)
  W <- .3 * X + sqrt(1 - .3^2) * stats::rnorm(n)
  C <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("c", 1:4)))
  M <- cl$a1 * X + cl$a2 * W + cl$a3 * X * W + .2 * C[, 1]
  M <- M + stats::rnorm(n) * sqrt(max(1 - stats::var(M), .2)) + .4 * um
  lp <- cl$g_m * M + cl$g_x * X + cl$g_w * W + cl$g_xw * X * W + .3 * C[, 1] + .5 * uy + .4 * uc_y
  a0 <- stats::uniroot(function(a) mean(stats::plogis(a + lp)) - cl$prev, c(-20, 20))$root
  Y <- stats::rbinom(n, 1, stats::plogis(a0 + lp))
  if (stats::var(Y) == 0) stop("no variation in the outcome")
  z <- M + stats::rnorm(n, 0, sqrt(stats::var(M) * (1 - cl$relM) / cl$relM)) + .5 * uc_m   # score: error and a chip shift
  zt <- qd(z, chip); zt <- zt - mean(zt)
  Ct <- apply(C, 2, qd, chipv = chip); colnames(Ct) <- colnames(C)
  meas <- list(X = obs(qd(X, chip)), W = obs(qd(W, chip)), Y = obs(qd(Y, chip)),
               M = list(f = zt / sqrt(cl$relM * stats::var(zt)), V = (1 - cl$relM) / cl$relM))
  co <- fit(meas, cl, Ct, fam, B)
  pv <- function(k) { q <- co$paths[[k]]; if (is.null(q)) NA_real_ else q$p }
  p <- c(a1 = pv("a[X]"), a3 = pv("a[X:W]"), b1 = pv("b[M]"))
  imm <- if (cl$moderator) max(p["a3"], p["b1"]) else NA_real_
  est <- co$estimates; o <- c(NA_real_, NA_real_)
  if (cl$judge == "bias") { mo <- meas; mo$M <- unit(qd(M, chip)); eo <- fit(mo, cl, Ct, fam, 0L)$estimates; o <- c(eo[["a1"]], eo[["b1"]]) }
  c(p_a1 = p[["a1"]], p_a3 = p[["a3"]], p_b1 = p[["b1"]], p_imm = imm, e_a1 = est[["a1"]], e_b1 = est[["b1"]],
    o_a1 = o[1], o_b1 = o[2], events = sum(Y), chips = nlevels(chip))
}

t0 <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]; f <- file.path(out, "cells", paste0(cl$id, ".rds"))
  if (file.exists(f)) next
  set.seed(seed0 + as.integer(substr(cl$id, 2, 4)) * 7919L)
  R <- t(vapply(seq_len(reps), function(r) tryCatch(one_rep(cl), error = function(e) rep(NA_real_, 10)), numeric(10)))
  colnames(R) <- c("p_a1", "p_a3", "p_b1", "p_imm", "e_a1", "e_b1", "o_a1", "o_b1", "events", "chips")
  saveRDS(list(cell = cl, R = R, reps = reps, B = B, dmsa = dmsa_version), f)
  cat(sprintf("%s  %s  %d of %d  %.1f min\n", format(Sys.time(), "%H:%M:%S"), cl$id, i, nrow(cells), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## summary and verdict, by the lines written in the outline doc before the run
fs <- list.files(file.path(out, "cells"), pattern = "\\.rds$", full.names = TRUE)
S <- do.call(rbind, lapply(fs, function(f) {
  z <- readRDS(f); R <- z$R; cl <- z$cell; ok <- !is.na(R[, "p_b1"]); R <- R[ok, , drop = FALSE]
  rj <- function(k) if (all(is.na(R[, k]))) NA_real_ else mean(R[, k] <= alpha, na.rm = TRUE)
  data.frame(cl[, c("id", "group", "n", "prev", "corner", "direct_mod", "judge")], reps_ok = sum(ok), failed = mean(!ok),
             events = mean(R[, "events"]), chips = mean(R[, "chips"]),
             rej_a1 = rj("p_a1"), rej_a3 = rj("p_a3"), rej_b1 = rj("p_b1"),
             rej_IE = mean(pmax(R[, "p_a1"], R[, "p_b1"]) <= alpha), rej_IMM = rj("p_imm"),
             bias_b1 = mean(R[, "e_b1"]) / mean(R[, "o_b1"]) - 1,
             bias_ab = mean(R[, "e_a1"] * R[, "e_b1"]) / mean(R[, "o_a1"] * R[, "o_b1"]) - 1, stringsAsFactors = FALSE)
}))
utils::write.csv(S, file.path(out, "gate_binary_chip_summary.csv"), row.names = FALSE)
if (nrow(S) == n_all) {
  lv <- S$judge == "level"
  tests <- c(S$rej_b1[lv & S$corner != "a null"], S$rej_a1[lv & S$corner %in% c("a null", "both paths null")])
  joint <- c(S$rej_IE[lv & !is.na(S$rej_IE)], S$rej_IMM[lv & !is.na(S$rej_IMM)])
  k <- length(tests); above <- sum(tests > .064); allow <- stats::qbinom(.95, k, stats::pbinom(64, 1000, .05, lower.tail = FALSE))
  bs <- S$judge == "bias"
  cat("\n===== verdict =====\n")
  cat(sprintf("cells %d | replicates %s | failed fits, max share %.4f (line: under .01)\n", nrow(S), paste(unique(S$reps_ok), collapse = "/"), max(S$failed)))
  cat(sprintf("path tests at a true null: %d | range %.3f to %.3f | mean %.4f\n", k, min(tests), max(tests), mean(tests)))
  cat(sprintf("line 1: tests above .064: %d (allowed: %d) -> %s\n", above, allow, if (above <= allow) "pass" else "FAIL"))
  cat(sprintf("line 2: largest path test %.3f (line: .080 or less) -> %s\n", max(tests), if (max(tests) <= .080) "pass" else "FAIL"))
  cat(sprintf("line 3: largest joint test %.3f (line: .064 or less) -> %s\n", max(joint), if (max(joint) <= .064) "pass" else "FAIL"))
  cat(sprintf("line 4: bias of b %.3f to %.3f, of a*b %.3f to %.3f (line: within .05) -> %s\n", min(S$bias_b1[bs]), max(S$bias_b1[bs]), min(S$bias_ab[bs]), max(S$bias_ab[bs]),
              if (all(abs(c(S$bias_b1[bs], S$bias_ab[bs])) <= .05)) "pass" else "FAIL"))
  print(S[, c("id", "corner", "n", "prev", "direct_mod", "events", "rej_a1", "rej_a3", "rej_b1", "rej_IE", "rej_IMM", "bias_b1", "bias_ab")], digits = 3, row.names = FALSE)
}
cat(sprintf("dmsa %s, %d cells summarised, %.1f min\n", dmsa_version, nrow(S), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (requireNamespace("beepr", quietly = TRUE)) try(beepr::beep(sound = 8), silent = TRUE)
