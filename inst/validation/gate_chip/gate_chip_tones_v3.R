#!/usr/bin/env Rscript
## Second gate of the chip diagnostic, at the level of the tones, sized by the read of Alpha under the map the analyses
## use (alpha09, 21 Dec 2026). Decision 78 (A: second gate), Decision 79 (A: the engine is not changed).
## Plan and lines: outline doc, "Chip diagnostic, second gate", written before the Mac run.
##
## What is gated, for dmsa 0.99.39:
##   1. the test for chip variance that the tones of a system share (Wishart reference, tones signed for a one-way shift)
##   2. the chip-centered analysis: the size of the indirect effect against the oracle, and the level of its permutation
##      test after t is rescaled for the chip means taken out
##   3. reported: the present analysis at the same sizes (bias, level, the reliability it claims)
##
## Tones are drawn directly; no methylation matrix and no map. The rule is applied as .paths_tones() applies it (chip
## step on each tone, then the rule's terms as they are), and every estimate comes from dmsa's internal functions.
##
## Two kinds of system:
##   factor    the tones load on one true score (Alpha's systems on an estimated factor model)
##   separate  each module has a true score of its own; the system's true score is their mean; the reliability of the
##             composite is .70 apart from its chip part, the value the fixed rung takes (Alpha's systems on that rung)
## Layout as in Alpha: 394 persons, families of two on different chips, 61 chips of at most 8; the global mean varies
## between persons and accounts for about .4 of a tone; one technical covariate has a chip share of .2.
##
##   Rscript gate_chip_tones_v3.R
## Environment: GATE_REPS (2000), GATE_OUT, GATE_PART ("k/K"), GATE_SEED, GATE_DRAWS (999), GATE_B (199), GATE_CELLS
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(tools::psnice(value = 19L), silent = TRUE)
reps <- as.integer(Sys.getenv("GATE_REPS", "2000")); out <- Sys.getenv("GATE_OUT", "gate_chip_tones_out")
seed0 <- as.integer(Sys.getenv("GATE_SEED", "20261226")); part <- Sys.getenv("GATE_PART", "1/1"); only <- Sys.getenv("GATE_CELLS", "")
n_draw <- as.integer(Sys.getenv("GATE_DRAWS", "999")); B <- as.integer(Sys.getenv("GATE_B", "199"))
suppressPackageStartupMessages(library(dmsa))
g <- function(nm) utils::getFromNamespace(nm, "dmsa")
qd <- g(".paths_qd"); hres <- g(".hier_resid"); med <- g(".med_measure"); core <- g(".mm_core_v"); perms_of <- g(".lv_perms"); stream <- g(".lv_stream_fl")
dir.create(file.path(out, "cells"), recursive = TRUE, showWarnings = FALSE)

## J tones; common = covariance between two tones within chips; own = chip variance of one tone; shared = covariance
## between two tones that lies between chips; all in units of a tone's variance after the rule's terms.
## a cell "no chip part" (with the coherence the tones have once their chip part is gone) is the twin against which the centered analysis of the same system is read. effect 0: neither path exists; ychip, xchip: chip shares of outcome and predictor
cell <- function(id, like, kind, J, common, own, shared, effect = 1, ychip = 0, xchip = 0, role = "line")
  data.frame(id = id, like = like, kind = kind, J = J, common = common, own = own, shared = shared, effect = effect, ychip = ychip, xchip = xchip, role = role, stringsAsFactors = FALSE)
cells <- rbind(
  cell("F01", "oxytocin, no chip part",    "factor",   9, .100 / .865, 0, 0),
  cell("F02", "oxytocin, own part only",   "factor",   9, .100, .135, 0),
  cell("F03", "oxytocin, half the shared", "factor",   9, .100, .135, .045),
  cell("F04", "oxytocin",                  "factor",   9, .100, .135, .090),
  cell("F05", "GABA, no chip part",        "factor",   6, .080 / .895, 0, 0),
  cell("F06", "GABA",                      "factor",   6, .080, .105, .100),
  cell("F07", "noradrenaline, no chip part", "factor", 7, .090 / .920, 0, 0),
  cell("F08", "noradrenaline",             "factor",   7, .090, .080, .050),
  cell("F09", "immune, no chip part",      "factor",  12, .075 / .935, 0, 0),
  cell("F10", "immune",                    "factor",  12, .075, .065, .030),
  cell("S01", "HPG, no chip part",         "separate", 6, .040 / .920, 0, 0),
  cell("S02", "HPG, own part only",        "separate", 6, .040, .080, 0),
  cell("S03", "HPG",                       "separate", 6, .040, .080, .055),
  cell("S04", "steroidogenesis",           "separate", 6, .010, .060, .035, role = "test"),
  cell("S05", "pregnancy",                 "separate", 5, .000, .145, -.028, role = "test"),
  cell("N01", "oxytocin, null",            "factor",   9, .100, .135, .090, effect = 0),
  cell("N02", "oxytocin, null, chip in the outcome", "factor", 9, .100, .135, .090, effect = 0, ychip = .10),
  cell("N03", "oxytocin, null, chip in predictor and outcome", "factor", 9, .100, .135, .090, effect = 0, ychip = .10, xchip = .10),
  cell("N04", "HPG, null",                 "separate", 6, .040, .080, .055, effect = 0),
  cell("N05", "HPG, null, chip in predictor and outcome", "separate", 6, .040, .080, .055, effect = 0, ychip = .10, xchip = .10))
if (nzchar(only)) cells <- cells[cells$id %in% strsplit(only, ",", fixed = TRUE)[[1]], , drop = FALSE]
pk <- as.integer(strsplit(part, "/", fixed = TRUE)[[1]])
cells <- cells[(seq_len(nrow(cells)) - 1L) %% pk[2] == pk[1] - 1L, , drop = FALSE]

unit <- function(v) (v - mean(v)) / stats::sd(v)
chip_ms <- function(Z, ch) { ch <- droplevels(factor(ch)); Z <- sweep(Z, 2, colMeans(Z)); nc <- as.numeric(table(ch)); C <- length(nc); N <- nrow(Z)
  SSB <- crossprod(rowsum(Z, ch) / sqrt(nc)); list(B = SSB / (C - 1), W = (crossprod(Z) - SSB) / (N - C), dfB = C - 1, dfW = N - C, n0 = (N - sum(nc^2) / N) / (C - 1)) }
offsum <- function(A) sum(A) - sum(diag(A))
wish_p <- function(Z, ch) { m <- chip_ms(Z, ch); D <- m$B - m$W; S0 <- m$W + diag(pmax(diag(D), 0), ncol(Z))
  A <- stats::rWishart(n_draw, m$dfB, S0) / m$dfB - stats::rWishart(n_draw, m$dfW, m$W) / m$dfW; (1 + sum(apply(A, 3, offsum) >= offsum(D))) / (n_draw + 1) }
rchol <- function(S) { e <- eigen(S, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(S)) %*% t(e$vectors) }

one <- function(cl) {
  n <- 394; nf <- n / 2; fam <- factor(rep(seq_len(nf), each = 2)); mem <- rep(1:2, nf); J <- cl$J
  ch <- integer(n); ch[mem == 1] <- sample(rep(1:31, length.out = nf)); ch[mem == 2] <- 31L + sample(rep(1:30, length.out = nf)); ch <- factor(ch); C <- nlevels(ch)
  fu <- function(s) s * rep(stats::rnorm(nf), each = 2); cu <- function(v) sqrt(v) * stats::rnorm(C)[ch]
  tech <- cu(.2) + sqrt(.8) * stats::rnorm(n); age <- stats::rnorm(n); gm <- unit(cu(.03) + sqrt(.97) * stats::rnorm(n) + .8 * tech)
  X <- cu(cl$xchip) + sqrt(1 - cl$xchip) * (fu(.5) + sqrt(.75) * stats::rnorm(n))
  ia <- if (cl$effect) .30 else 0; ib <- if (cl$effect) .35 else 0
  score <- function() ia * X + .15 * age + fu(.3) + sqrt(1 - .09) * stats::rnorm(n)
  if (cl$kind == "factor") {                                   # one true score; a tone carries it with variance `common`
    eta <- unit(score()); Tn <- outer(eta, rep(sqrt(cl$common), J)) + sqrt(1 - cl$common - cl$own) * matrix(stats::rnorm(n * J), n)
  } else {                                                      # J true scores; the composite has reliability .70
    cw <- cl$common / (1 - cl$own); r <- .7 * (1 + (J - 1) * cw) - (J - 1) * cw; rho <- cw / r; s0 <- score()
    vs <- 1 + ia^2 + .0225; k <- sqrt(rho); E <- vapply(seq_len(J), function(j) unit(k * s0 / sqrt(vs) + sqrt(1 - rho) * stats::rnorm(n)), numeric(n))
    eta <- unit(rowMeans(E)); Tn <- sqrt(1 - cl$own) * (sqrt(r) * E + sqrt(1 - r) * matrix(stats::rnorm(n * J), n)) }
  if (cl$own > 0) { K <- matrix(cl$shared, J, J); diag(K) <- cl$own; Tn <- Tn + (matrix(stats::rnorm(C * J), C) %*% rchol(K))[as.integer(ch), , drop = FALSE] }
  Traw <- Tn + .8 * gm + .2 * tech                              # the global mean and the technical covariate, in every tone
  Y <- ib * eta + .25 * X + .15 * age + cu(cl$ychip) + fu(.3) + sqrt(1 - .09 - cl$ychip) * stats::rnorm(n)
  Cv <- cbind(gm = gm, tech = tech, age = age); cn <- colnames(Cv); CV <- cbind(1, Cv); pms <- if (B > 0L) perms_of(n, B, fam, "exchange") else NULL
  np <- n - 1L - 1L - ncol(Cv); fs <- sqrt(np / (np - (C - 1L)))
  hook <- function(sc) function(D, S, Sobs, xn, yn, tm, nn) { r <- stream(D, S, Sobs, xn, yn, tm, nn, pms, pivot = "hc")
    list(t = r$t, p = r$p, p2 = if (is.null(r$tn)) NA_real_ else (1 + sum(abs(r$tn) >= abs(r$t / sc))) / (length(r$tn) + 1), b = r$b, se = r$se, degenerate = r$degenerate) }
  ob <- function(v) list(f = v - mean(v), V = 0)
  fit <- function(ms, x, y, cM, sc = 1) { r <- core(list(X = ob(x), M = ms, Y = ob(y)), "X", "M", NULL, "Y", "a", FALSE, FALSE, cM, cn, 0L, fam, "exchange", c(-1, 0, 1), 0, pivot = "hc", fl_hook = hook(sc))
    c(r$estimates[["a1"]], r$estimates[["b1"]], r$paths[["a[X]"]]$p, r$paths[["b[M]"]]$p, r$paths[["a[X]"]]$p2, r$paths[["b[M]"]]$p2) }
  ladder <- function(TT) if (cl$kind == "factor") med(TT, "congeneric", label = "s", single_rel = .70) else med(TT, "single", label = "s", single_rel = .70)
  om <- function(m) if (m$V > 0) 1 / (1 + m$V) else 1
  ## the test, on the tones after the rule's terms and without the chip step
  T0 <- apply(Traw, 2, function(v) qr.resid(qr(CV), v)); p_test <- wish_p(scale(T0), ch)
  ## present
  Tp <- apply(Traw, 2, hres, chipv = ch, CVres = CV); mp <- ladder(Tp); cp <- apply(Cv, 2, qd, chipv = ch); xp <- qd(X, ch); yp <- qd(Y, ch); ep <- qd(eta, ch)
  e <- fit(mp, xp, yp, cp); o <- fit(ob(unit(ep)), xp, yp, cp)
  ## centered within chip
  cen <- function(v) v - stats::ave(v, ch); cc <- apply(Cv, 2, cen); Tc <- apply(apply(Traw, 2, cen), 2, function(v) qr.resid(qr(cbind(1, cc)), v)); mc <- ladder(Tc)
  k <- fit(mc, cen(X), cen(Y), cc, fs); ko <- fit(ob(unit(cen(eta))), cen(X), cen(Y), cc, fs)
  tr <- function(m, h, D) stats::cor(m$f, qr.resid(qr(D), h))^2
  c(p_test = p_test, a = e[1], b = e[2], pa = e[3], pb = e[4], oa = o[1], ob = o[2], ca = k[1], cb = k[2], cpa = k[3], cpb = k[4], cpa2 = k[5], cpb2 = k[6], coa = ko[1], cob = ko[2],
    claimed = om(mp), true = tr(mp, ep, CV), claimed_c = om(mc), true_c = tr(mc, cen(eta), cbind(1, cc)), single = mp$model == "single", single_c = mc$model == "single")
}

t0 <- Sys.time()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]; f <- file.path(out, "cells", paste0(cl$id, ".rds")); if (file.exists(f)) next
  set.seed(seed0 + (match(substr(cl$id, 1, 1), c("F", "S", "N")) * 100L + as.integer(substr(cl$id, 2, 3))) * 7919L)
  R <- lapply(seq_len(reps), function(r) tryCatch(one(cl), error = function(e) { message(conditionMessage(e)); NULL }))
  ok <- !vapply(R, is.null, logical(1)); R <- do.call(rbind, R[ok])
  saveRDS(list(cell = cl, R = R, reps = reps, failed = sum(!ok), dmsa = as.character(utils::packageVersion("dmsa"))), f)
  cat(sprintf("%s  %s %s  %d of %d  %.1f min\n", format(Sys.time(), "%H:%M:%S"), cl$id, cl$like, i, nrow(cells), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
