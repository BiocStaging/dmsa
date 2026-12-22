#!/usr/bin/env Rscript
## Gate for a binary outcome in dmsa mediation and moderated mediation.
## Decision 71, option 1: the linear probability model on the corrected-moments
## core of dmsa (.mm_core_v), unchanged. Pure simulation; no cohort data.
##
## Usage
##   Rscript gate_binary_v1.R                   fast reading (errors-in-variables t), all cells
##   GATE_MODE=perm Rscript gate_binary_v1.R    Freedman-Lane permutation, the confirmation cells
## Environment
##   DMSA_SRC    a dmsa source tree (its R/ files are sourced); empty = the installed dmsa
##   GATE_REPS   replicates per cell (default 1000 fast, 300 permutation)
##   GATE_B      permutations per replicate (default 499)
##   GATE_OUT    output folder (default gate_binary_out)
##   GATE_PART   "k/K": run the k-th of K interleaved shares of the cells
##   GATE_SEED   base seed (default 20261219)
##   GATE_PERM_ALL  "1": the permutation reading runs every cell judged for level, not the 14 confirmation cells
## Each finished cell is saved at once; a rerun skips the cells already saved.

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(tools::psnice(value = 19L), silent = TRUE)

mode  <- if (identical(Sys.getenv("GATE_MODE"), "perm")) "perm" else "t"
reps  <- as.integer(Sys.getenv("GATE_REPS", if (mode == "perm") "300" else "1000"))
B     <- as.integer(Sys.getenv("GATE_B", "499"))
out   <- Sys.getenv("GATE_OUT", "gate_binary_out")
seed0 <- as.integer(Sys.getenv("GATE_SEED", "20261219"))
part  <- Sys.getenv("GATE_PART", "1/1")
src   <- Sys.getenv("DMSA_SRC")
alpha <- 0.05

if (nzchar(src)) {
  ns <- new.env()
  for (f in list.files(file.path(src, "R"), full.names = TRUE)) sys.source(f, envir = ns)
  core <- get(".mm_core_v", envir = ns)
  dmsa_version <- unname(read.dcf(file.path(src, "DESCRIPTION"))[1, "Version"])
} else {
  core <- utils::getFromNamespace(".mm_core_v", "dmsa")
  dmsa_version <- as.character(utils::packageVersion("dmsa"))
}
dir.create(file.path(out, mode), recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------- the cells
mk_cell <- function(group, world, n, prev, relM, corner, a1 = 0, a3 = 0, a2 = 0, g_m = 0, g_x = 0.4, g_w = 0,
                    g_mw = 0, g_xw = 0, moderator = FALSE, w_on = "a", direct_mod = FALSE, relM_assumed = relM,
                    relX = 1, judge = "level", perm = FALSE)
  data.frame(group, world, n, prev, relM, relM_assumed, relX, corner, a1, a3, a2, g_m, g_x, g_w, g_mw, g_xw,
             moderator, w_on, direct_mod, judge, perm, stringsAsFactors = FALSE)
cells <- list()
add <- function(...) cells[[length(cells) + 1L]] <<- mk_cell(...)

## A. Mediation in a logistic world: X -> M -> Y, no moderator.
for (prev in c(.10, .30, .50)) for (n in c(150, 250, 400)) for (relM in c(.45, .70, .85)) {
  pm <- relM == .70 && n %in% c(150, 400) && prev %in% c(.10, .30)
  add("A", "logit", n, prev, relM, "both paths null", a1 = 0, g_m = 0, perm = pm)
  add("A", "logit", n, prev, relM, "b null", a1 = .3, g_m = 0, perm = pm)
  add("A", "logit", n, prev, relM, "a null", a1 = 0, g_m = .5, perm = pm)
  add("A", "logit", n, prev, relM, "both paths true", a1 = .3, g_m = .5, judge = "bias")
}
## B. First-stage moderation in a logistic world: can the curvature of the
##    logistic surface, or an omitted XW -> Y term, pass for an effect of M?
for (prev in c(.10, .30)) for (g_xw in c(0, .3)) for (dm in c(FALSE, TRUE))
  add("B", "logit", 250, prev, .70, if (g_xw == 0) "b null, a3 true" else "b null, a3 true, XW acts on Y",
      a1 = .3, a2 = .2, a3 = .3, g_m = 0, g_w = .3, g_xw = g_xw, moderator = TRUE, w_on = "a", direct_mod = dm,
      judge = if (g_xw > 0 && !dm) "report" else "level", perm = (prev == .30 && g_xw == 0))
## C. Dual-stage corners in an identity-link world (the nulls are exact on the risk scale).
for (prev in c(.30, .50)) for (n in c(150, 250, 400)) {
  add("C", "identity", n, prev, .70, "a3 = b3 = 0", a1 = .3, a2 = .2, g_m = .2, g_x = .1, g_w = .1, moderator = TRUE, w_on = "both")
  add("C", "identity", n, prev, .70, "a3 only", a1 = .3, a2 = .2, a3 = .3, g_m = 0, g_x = .1, g_w = .1, moderator = TRUE, w_on = "both")
  add("C", "identity", n, prev, .70, "b3 only", a1 = 0, a2 = .2, g_m = .2, g_x = .1, g_w = .1, g_mw = .2, moderator = TRUE, w_on = "both")
  add("C", "identity", n, prev, .70, "all true", a1 = .3, a2 = .2, a3 = .3, g_m = .2, g_x = .1, g_w = .1, g_mw = .2, moderator = TRUE, w_on = "both", judge = "report")
}
## D. Scale dependence: a logistic world with no M x W term on the logit scale.
for (prev in c(.10, .30, .50))
  add("D", "logit", 250, prev, .70, "no M x W on the logit scale", a1 = .3, a2 = .2, g_m = .5, g_w = .3, moderator = TRUE, w_on = "b", judge = "report")
## E. Reliability assumed .70 when the truth is .55 or .85.
for (rt in c(.55, .85)) {
  add("E", "logit", 250, .30, rt, "b null", a1 = .3, g_m = 0, relM_assumed = .70)
  add("E", "logit", 250, .30, rt, "both paths true", a1 = .3, g_m = .5, relM_assumed = .70, judge = "report")
}
## F. A latent predictor (reliability .70) as well as a latent mediator.
add("F", "logit", 250, .30, .70, "b null", a1 = .3, g_m = 0, relX = .70)
add("F", "logit", 250, .30, .70, "both paths true", a1 = .3, g_m = .5, relX = .70, judge = "bias")

cells <- do.call(rbind, cells)
cells$id <- sprintf("%s%03d", cells$group, seq_len(nrow(cells)))
if (mode == "perm") cells <- cells[if (identical(Sys.getenv("GATE_PERM_ALL"), "1")) cells$judge == "level" else cells$perm, , drop = FALSE]
pk <- as.integer(strsplit(part, "/", fixed = TRUE)[[1]])
cells <- cells[(seq_len(nrow(cells)) - 1L) %% pk[2] == pk[1] - 1L, , drop = FALSE]

## ------------------------------------------------------------ one replicate
role <- function(v, rel_true, rel_assumed = rel_true) {      # the engine's composite role
  n <- length(v)
  if (rel_true >= 1) { f <- v - mean(v); return(list(f = f, V = 0)) }
  z <- v + stats::rnorm(n, 0, sqrt(stats::var(v) * (1 - rel_true) / rel_true)); f <- z - mean(z)
  list(f = f / sqrt(rel_assumed * stats::var(f)), V = (1 - rel_assumed) / rel_assumed)
}
unit <- function(v) { f <- v - mean(v); list(f = f / stats::sd(f), V = 0) }
fit <- function(meas, cl, C, fam, Bp)
  core(meas, "X", "M", if (cl$moderator) "W" else NULL, "Y", if (cl$moderator) cl$w_on else "a", cl$direct_mod, FALSE,
       C, colnames(C), Bp, fam, "exchange", c(-1, 0, 1), 0, pivot = "hc")

one_rep <- function(cl) {
  n <- cl$n; nf <- ceiling(n / 2)
  fam <- factor(rep(seq_len(nf), each = 2)[seq_len(n)])
  fu <- function() rep(stats::rnorm(nf), each = 2)[seq_len(n)]
  ux <- fu(); um <- fu(); uy <- fu()
  X <- .6 * ux + .8 * stats::rnorm(n); X <- X / stats::sd(X)
  W <- .3 * X + sqrt(1 - .3^2) * stats::rnorm(n)
  C <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("c", 1:4)))
  M <- cl$a1 * X + cl$a2 * W + cl$a3 * X * W + .2 * C[, 1]
  M <- M + stats::rnorm(n) * sqrt(max(1 - stats::var(M), .2)) + .4 * um
  lin <- cl$g_m * M + cl$g_x * X + cl$g_w * W + cl$g_mw * M * W + cl$g_xw * X * W
  clipped <- 0
  if (cl$world == "logit") {
    lp <- lin + .3 * C[, 1] + .5 * uy
    a0 <- stats::uniroot(function(a) mean(stats::plogis(a + lp)) - cl$prev, c(-20, 20))$root
    p <- stats::plogis(a0 + lp)
  } else {
    lp <- sqrt(cl$prev * (1 - cl$prev)) * (lin + .1 * C[, 1] + .1 * uy)
    p <- cl$prev + lp - mean(lp); clipped <- mean(p < .01 | p > .99); p <- pmin(pmax(p, .01), .99)
  }
  Y <- stats::rbinom(n, 1, p)
  if (stats::var(Y) == 0) stop("no variation in the outcome")
  mM <- role(M, cl$relM, cl$relM_assumed)
  meas <- list(X = role(X, cl$relX), M = mM, W = list(f = W - mean(W), V = 0), Y = list(f = Y - mean(Y), V = 0))
  co <- fit(meas, cl, C, fam, if (mode == "perm") B else 0L)
  pv <- function(k) { q <- co$paths[[k]]; if (is.null(q)) NA_real_ else if (mode == "perm") q$p else 2 * stats::pnorm(-abs(q$t)) }
  p4 <- c(a1 = pv("a[X]"), a3 = pv("a[X:W]"), b1 = pv("b[M]"), b3 = pv("b[M:W]"))
  imm <- if (!cl$moderator) NA_real_ else if (cl$w_on == "both")
    min(stats::p.adjust(c(max(p4["a3"], p4["b1"]), max(p4["b3"], p4["a1"]), max(p4["a3"], p4["b3"])), "holm")) else
    if (cl$w_on == "a") max(p4["a3"], p4["b1"]) else max(p4["b3"], p4["a1"])
  est <- co$estimates
  o <- c(a1 = NA_real_, b1 = NA_real_); nv <- o
  if (cl$judge != "level") {                                   # oracle and naive, where a size is read
    mo <- meas; mo$M <- unit(M); mo$X <- list(f = X - mean(X), V = 0)
    eo <- fit(mo, cl, C, fam, 0L)$estimates; o <- c(a1 = eo[["a1"]], b1 = eo[["b1"]])
    mn <- meas; mn$M <- unit(mM$f); mn$X <- unit(meas$X$f); if (cl$relX >= 1) mn$X <- meas$X
    en <- fit(mn, cl, C, fam, 0L)$estimates; nv <- c(a1 = en[["a1"]], b1 = en[["b1"]])
  }
  d <- data.frame(Y = Y, M = mM$f, X = meas$X$f, W = meas$W$f, C)
  fv <- stats::fitted(stats::lm(if (cl$moderator) Y ~ M * W + X * W + c1 + c2 + c3 + c4 else Y ~ M + X + c1 + c2 + c3 + c4, d))
  c(p_a1 = p4[["a1"]], p_a3 = p4[["a3"]], p_b1 = p4[["b1"]], p_b3 = p4[["b3"]], p_imm = imm,
    e_a1 = est[["a1"]], e_b1 = est[["b1"]], o_a1 = o[["a1"]], o_b1 = o[["b1"]], n_a1 = nv[["a1"]], n_b1 = nv[["b1"]],
    outside = mean(fv < 0 | fv > 1), clipped = clipped, events = sum(Y))
}

## -------------------------------------------------------------------- run
t0 <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]; f <- file.path(out, mode, paste0(cl$id, ".rds"))
  if (file.exists(f)) next
  set.seed(seed0 + as.integer(substr(cl$id, 2, 4)) * 7919L + (mode == "perm") * 1000003L)
  R <- t(vapply(seq_len(reps), function(r) tryCatch(one_rep(cl), error = function(e) rep(NA_real_, 14)), numeric(14)))
  colnames(R) <- c("p_a1", "p_a3", "p_b1", "p_b3", "p_imm", "e_a1", "e_b1", "o_a1", "o_b1", "n_a1", "n_b1", "outside", "clipped", "events")
  saveRDS(list(cell = cl, R = R, reps = reps, mode = mode, B = if (mode == "perm") B else NA, dmsa = dmsa_version), f)
  cat(sprintf("%s  %s  %d of %d  %.1f min\n", format(Sys.time(), "%H:%M:%S"), cl$id, i, nrow(cells),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---------------------------------------------------------------- summary
fs <- list.files(file.path(out, mode), pattern = "\\.rds$", full.names = TRUE)
S <- do.call(rbind, lapply(fs, function(f) {
  z <- readRDS(f); R <- z$R; cl <- z$cell; ok <- !is.na(R[, "p_b1"]); R <- R[ok, , drop = FALSE]
  rj <- function(k) if (all(is.na(R[, k]))) NA_real_ else mean(R[, k] <= alpha, na.rm = TRUE)
  ie <- mean(pmax(R[, "p_a1"], R[, "p_b1"]) <= alpha)
  pr <- function(a, b) mean(R[, a] * R[, b])
  data.frame(cl[, c("id", "group", "world", "n", "prev", "relM", "relM_assumed", "relX", "corner", "moderator", "w_on", "direct_mod", "judge")],
             reps_ok = sum(ok), failed = mean(!ok), events = mean(R[, "events"]),
             rej_a1 = rj("p_a1"), rej_a3 = rj("p_a3"), rej_b1 = rj("p_b1"), rej_b3 = rj("p_b3"), rej_IE = ie, rej_IMM = rj("p_imm"),
             b1_corrected = mean(R[, "e_b1"]), b1_oracle = mean(R[, "o_b1"]), b1_naive = mean(R[, "n_b1"]),
             ab_corrected = pr("e_a1", "e_b1"), ab_oracle = pr("o_a1", "o_b1"), ab_naive = pr("n_a1", "n_b1"),
             outside_0_1 = mean(R[, "outside"]), clipped = mean(R[, "clipped"]), stringsAsFactors = FALSE)
}))
S$bias_b1 <- S$b1_corrected / S$b1_oracle - 1
S$bias_ab <- S$ab_corrected / S$ab_oracle - 1
S$naive_ab <- S$ab_naive / S$ab_oracle - 1
utils::write.csv(S, file.path(out, paste0("gate_binary_summary_", mode, ".csv")), row.names = FALSE)
cat(sprintf("mode %s, dmsa %s, %d cells summarised, %.1f min\n", mode, dmsa_version, nrow(S),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (requireNamespace("beepr", quietly = TRUE)) try(beepr::beep(sound = 8), silent = TRUE)
