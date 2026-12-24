#!/usr/bin/env Rscript
## Gate for the logistic confirmation step. Simulated data only, no Alpha data.
## Rscript gate_logit_v1.R PART   (PART 1 or 2; each writes one line per finished cell, and skips cells already on file)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1"); try(tools::psnice(value = 19L), silent = TRUE)
LIB <- path.expand(strsplit(Sys.getenv("DMSA_LIB", "~/dmsa_check_0.99.40/lib40:~/dmsa_check_0.99.39/lib39"), ":", fixed = TRUE)[[1]]); LIB <- LIB[dir.exists(file.path(LIB, "dmsa"))]; if (length(LIB)) .libPaths(c(LIB[1], .libPaths()))
suppressPackageStartupMessages(library(dmsa)); if (utils::packageVersion("dmsa") < "0.99.39") stop("dmsa 0.99.39 or later is needed", call. = FALSE)
source("logit_estimator.R"); a <- commandArgs(TRUE); part <- as.integer(a[1]); num <- function(k, d) { v <- Sys.getenv(k); if (nzchar(v)) as.integer(v) else d }
R <- num("REPS", 1000L); RC <- num("REPS_COVER", 500L); nb <- num("BOOT", 199L); OUT <- Sys.getenv("GATE_OUT", "gate_logit_out"); dir.create(OUT, showWarnings = FALSE)
## b: log odds per SD of the true mediator; own, sh: chip variance of a tone and its shared part; xc, yc: chip share of the exposure and chip variance of the outcome's log odds
cell <- function(b = .7, w = FALSE, own = .135, sh = .09, xc = .1, yc = .2, n = 394L, prev = .30, a3 = .2, b3 = .4) list(b = b, w = w, own = own, sh = sh, xc = xc, yc = yc, n = n, prev = prev, a3 = a3 * w, b3 = b3 * w)
cells <- list(L0 = cell(own = 0, sh = 0, xc = 0, yc = 0), L1 = cell(), L2 = cell(prev = .10), L3 = cell(b = 0), L4 = cell(b = 1.2), L5 = cell(w = TRUE), L6 = cell(w = TRUE, a3 = 0, b3 = 0), L7 = cell(n = 170L))
cells <- cells[(seq_along(cells) %% 2) + 1 == part]; a1 <- .3; rch <- function(K) { e <- eigen(K, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(K)) %*% t(e$vectors) }
## families of two on different chips; the mediator has variance 1; a family part in the mediator and in the log odds
gen <- function(cl, n, b0) { nf <- n / 2; fam <- rep(seq_len(nf), each = 2); C <- max(2, round(n / 6.5)); ch <- integer(n); ch[seq(1, n, 2)] <- sample(rep(seq_len(C %/% 2), length.out = nf)); ch[seq(2, n, 2)] <- C %/% 2 + sample(rep(seq_len(C - C %/% 2), length.out = nf))
  cu <- function(v) sqrt(v) * rnorm(C)[ch]; fu <- function(s) s * rnorm(nf)[fam]; x <- cu(cl$xc) + sqrt(1 - cl$xc) * rnorm(n); w <- rnorm(n); age <- rnorm(n); hw <- cl$w; mv <- a1^2 + .0225 + hw * (cl$a3^2 + .0225)
  m <- a1 * x + .15 * age + hw * (cl$a3 * x * w + .15 * w) + fu(.3) + sqrt(1 - mv - .09) * rnorm(n); eta <- b0 + (cl$b + cl$b3 * w) * m + .2 * x + .15 * age + hw * .1 * w + fu(.3) + cu(cl$yc)
  list(x = x, w = w, C = cbind(age = age), m = m, y = rbinom(n, 1, plogis(eta)), eta = eta, fam = fam, ch = factor(ch), nC = C) }
int0 <- function(cl) { set.seed(1); g <- gen(cl, 4e5, 0); uniroot(function(z) mean(plogis(z + g$eta)) - cl$prev, c(-10, 8))$root }
## the true risk difference per SD of the exposure (NIE), and its change from -1 to +1 SD of the moderator
truth <- function(cl, b0) { set.seed(2); N <- 2e6; hw <- cl$w; mv <- a1^2 + .0225 + hw * (cl$a3^2 + .0225); ag <- rnorm(N); r <- sqrt(1 - mv) * rnorm(N); u <- sqrt(.09 + cl$yc) * rnorm(N)
  q <- function(xm, ww) mean(plogis(b0 + (cl$b + cl$b3 * ww) * (a1 * xm + .15 * ag + hw * (cl$a3 * xm * ww + .15 * ww) + r) + .1 + .15 * ag + hw * .1 * ww + u)); v <- vapply(if (hw) c(-1, 0, 1) else 0, function(ww) q(.5, ww) - q(-.5, ww), 0); if (hw) c(v[2], v[3] - v[1]) else c(v, 0) }
## nine module tones, 30% of each tone's variance is the mediator (reliability of the set about .79)
tone <- function(cl, g, J = 9, com = .30) { n <- length(g$m); K <- matrix(cl$sh, J, J); diag(K) <- cl$own; outer(g$m, rep(sqrt(com), J)) + sqrt(1 - com - cl$own) * matrix(rnorm(n * J), n) + if (cl$own > 0) (matrix(rnorm(g$nC * J), g$nC) %*% rch(K))[as.integer(g$ch), ] else 0 }
run <- function(cl, g, T0, ix = seq_along(g$y), rung = "congeneric") { hc <- cl$own > 0; ch <- if (hc) droplevels(factor(g$ch[ix])) else NULL; Tm <- T0[ix, , drop = FALSE]; keep <- if (hc) tabulate(ch)[as.integer(ch)] >= 2L else rep(TRUE, length(ix)); ix <- ix[keep]; Tm <- Tm[keep, ]
  if (hc) { ch <- droplevels(ch[keep]); Tm <- .chip_columns(Tm, .chip_label(ch, "fixed")) }; ms <- .med_measure(Tm, rung, single_rel = .70)
  r <- confirm_rd(ms$f, ms$V, g$x[ix], if (cl$w) g$w[ix], g$C[ix, , drop = FALSE], g$y[ix], ch); attr(r, "rung") <- ms$model; r }
for (id in names(cells)) { f <- file.path(OUT, paste0(id, ".csv")); if (file.exists(f)) { cat(id, "is on file\n"); next }; cl <- cells[[id]]; t0 <- Sys.time(); b0 <- int0(cl); tr <- truth(cl, b0); set.seed(20261225 + sum(utf8ToInt(id) * c(1, 100)))
  Z <- t(replicate(R, { g <- gen(cl, cl$n, b0); r <- tryCatch(run(cl, g, tone(cl, g)), error = function(e) rep(0, 5)); o <- confirm_rd(g$m, 0, g$x, if (cl$w) g$w, g$C, g$y, NULL); c(o[1:3], r[1:3], r[5]) })); ok <- Z[, 7] == 1
  V <- t(replicate(RC, { g <- gen(cl, cl$n, b0); T0 <- tone(cl, g); r <- tryCatch(run(cl, g, T0), error = function(e) NULL); if (is.null(r) || r[[5]] != 1) return(rep(NA_real_, 7)); rows <- split(seq_len(cl$n), g$fam); rg <- attr(r, "rung")
    B <- replicate(nb, tryCatch(run(cl, g, T0, unlist(rows[sample.int(cl$n / 2, replace = TRUE)], use.names = FALSE), rg)[c(1, 2, 5)], error = function(e) c(NA, NA, 0))); B[1:2, !(B[3, ] %in% 1)] <- NA
    q <- apply(B[1:2, ], 1, quantile, c(.025, .975), na.rm = TRUE); c(q[1, 1] <= tr[1] && tr[1] <= q[2, 1], q[1, 1] > 0 || q[2, 1] < 0, q[1, 2] <= tr[2] && tr[2] <= q[2, 2], q[1, 2] > 0 || q[2, 2] < 0, sd(B[1, ], na.rm = TRUE), sd(B[2, ], na.rm = TRUE), mean(is.na(B[1, ]))) }))
  m <- function(j) mean(Z[ok, j]); d <- data.frame(cell = id, n = cl$n, prevalence = cl$prev, b = cl$b, moderated = cl$w, nie_true = tr[1], nie_oracle = mean(Z[, 1]), nie_est = m(4), nie_se = sd(Z[ok, 4]) / sqrt(sum(ok)), dif_true = tr[2], dif_oracle = mean(Z[, 2]), dif_est = m(5), dif_se = sd(Z[ok, 5]) / sqrt(sum(ok)),
    b_oracle = median(Z[, 3]), b_est = median(Z[ok, 6]), failed = mean(!ok), cover_nie = mean(V[, 1], na.rm = TRUE), excl0_nie = mean(V[, 2], na.rm = TRUE), cover_dif = if (cl$w) mean(V[, 3], na.rm = TRUE) else NA, excl0_dif = if (cl$w) mean(V[, 4], na.rm = TRUE) else NA, sd_ratio = mean(V[, 5], na.rm = TRUE) / sd(Z[ok, 4]), boot_lost = mean(V[, 7], na.rm = TRUE), reps = R, reps_cover = RC, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  utils::write.csv(d, f, row.names = FALSE); cat(sprintf("%s done, %.1f min\n", id, d$minutes)) }
cat("PART", part, "DONE\n")
