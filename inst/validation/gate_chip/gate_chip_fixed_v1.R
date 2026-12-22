#!/usr/bin/env Rscript
## Third gate of the chip work: chip_effect = "fixed" of dmsa 0.99.39 (Decision 82, 22 Dec 2026), in the parts the second
## gate did not cover. It runs the package's own functions. Plan and lines: outline doc, "Third gate".
##   D  dual-stage moderation          B  binary outcome (risk differences)      Q  the quadratic safeguard
##   L  layouts: partners on one chip, small and lone chips                     X  a predictor that hardly varies within chips
##   C  coverage of the bootstrap interval                                      E  the four levels, through dmsa_modmed()
## Environment: GATE_REPS (2000), GATE_REPS_C (600), GATE_REPS_E (1000), GATE_OUT, GATE_PART, GATE_SEED, GATE_B (199), GATE_CELLS
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(tools::psnice(value = 19L), silent = TRUE)
ev <- function(k, d) Sys.getenv(k, d); out <- ev("GATE_OUT", "gate_chip_fixed_out"); seed0 <- as.integer(ev("GATE_SEED", "20261228")); B <- as.integer(ev("GATE_B", "199"))
RP <- c(std = as.integer(ev("GATE_REPS", "2000")), C = as.integer(ev("GATE_REPS_C", "600")), E = as.integer(ev("GATE_REPS_E", "1000")))
suppressPackageStartupMessages(library(dmsa)); if (utils::packageVersion("dmsa") != "0.99.39") stop("this gate reads dmsa 0.99.39")
for (f in c(".paths_qd", ".hier_resid", ".med_measure", ".mm_core_v", ".lv_perms", ".lv_stream_fl", ".chip_label", ".chip_within", ".chip_columns", ".chip_redo")) assign(f, utils::getFromNamespace(f, "dmsa"))
dir.create(file.path(out, "cells"), recursive = TRUE, showWarnings = FALSE)
base <- list(like = "", own = .135, sh = .09, a = .30, b = .35, a3 = 0, b3 = 0, w = "none", xc = 0, wc = 0, yc = 0, bin = FALSE, quad = FALSE, lay = "alpha", com = .30, J = 9)
cl_ <- function(...) utils::modifyList(base, list(...))
cells <- list(
  D1 = cl_(like = "moderation, both paths", a3 = .2, b3 = .2, w = "obs"),
  D2 = cl_(like = "moderation, chip in x, w and y", a3 = .2, b3 = .2, w = "obs", xc = .1, wc = .1, yc = .1),
  D3 = cl_(like = "moderation by a second system", a3 = .2, b3 = .2, w = "lat"),
  D4 = cl_(like = "moderation, null", w = "obs"),
  D5 = cl_(like = "moderation, null, chip in x, w and y", w = "obs", xc = .1, wc = .1, yc = .1),
  D6 = cl_(like = "moderation by a second system, null", w = "lat"),
  Q1 = cl_(like = "moderation, quadratic terms in", a3 = .2, b3 = .2, w = "obs", quad = TRUE),
  B1 = cl_(like = "binary outcome", bin = TRUE),
  B2 = cl_(like = "binary outcome, null, chip in x and y", bin = TRUE, a = 0, b = 0, xc = .1, yc = .1),
  L1 = cl_(like = "partners on one chip", lay = "same"),
  L2 = cl_(like = "partners on one chip, null, chip in x and y", lay = "same", a = 0, b = 0, xc = .1, yc = .1),
  L3 = cl_(like = "chips of 1 to 4", lay = "small"),
  L4 = cl_(like = "chips of 1 to 4, null, chip in x and y", lay = "small", a = 0, b = 0, xc = .1, yc = .1),
  X1 = cl_(like = "predictor 90% between chips", xc = .9),
  X2 = cl_(like = "predictor 90% between chips, null, chip in y", xc = .9, yc = .1, a = 0, b = 0),
  C1 = cl_(like = "coverage"),
  C2 = cl_(like = "coverage, moderation", a3 = .2, b3 = .2, w = "obs"),
  E1 = cl_(like = "levels, no effect, chip in x and y", a = 0, b = 0, xc = .1, yc = .1),
  E2 = cl_(like = "levels, one gene carries the effect"))
if (nzchar(ev("GATE_CELLS", ""))) cells <- cells[strsplit(ev("GATE_CELLS", ""), ",", fixed = TRUE)[[1]]]
pk <- as.integer(strsplit(ev("GATE_PART", "1/1"), "/", fixed = TRUE)[[1]]); cells <- cells[(seq_along(cells) - 1L) %% pk[2] == pk[1] - 1L]

rch <- function(K) { e <- eigen(K, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(K)) %*% t(e$vectors) }
layout <- function(cl) { n <- 394L; nf <- n %/% 2L; mem <- rep(1:2, nf); fam <- rep(seq_len(nf), each = 2L)
  ch <- if (cl$lay == "alpha") { z <- integer(n); z[mem == 1] <- sample(rep(1:31, length.out = nf)); z[mem == 2] <- 31L + sample(rep(1:30, length.out = nf)); z
  } else if (cl$lay == "same") rep(sample(rep(1:50, length.out = nf)), each = 2L) else { s <- integer(); while (sum(s) < n) s <- c(s, sample(1:4, 1)); sample(rep(seq_along(s), s)[seq_len(n)]) }
  list(n = n, nf = nf, fam = factor(fam), ch = factor(ch)) }
draw <- function(cl, ly) { n <- ly$n; C <- nlevels(ly$ch); cu <- function(v) sqrt(v) * stats::rnorm(C)[ly$ch]; fu <- function(s) s * stats::rnorm(ly$nf)[as.integer(ly$fam)]
  X <- cu(cl$xc) + sqrt(1 - cl$xc) * stats::rnorm(n); W <- cu(cl$wc) + sqrt(1 - cl$wc) * stats::rnorm(n); age <- stats::rnorm(n); hw <- cl$w != "none"
  eta <- cl$a * X + hw * (.15 * W + cl$a3 * X * W) + .15 * age + fu(.3) + sqrt(.8) * stats::rnorm(n)
  eta <- eta / sqrt(cl$a^2 + hw * (.0225 + cl$a3^2) + .0225 + .89)
  lin <- cl$b * eta + .2 * X + hw * (.1 * W + cl$b3 * eta * W) + .15 * age
  Y <- if (cl$bin) as.numeric(stats::runif(n) < pmin(pmax(.25 + .30 * lin + sqrt(.02) * cu(cl$yc > 0), 0), 1)) else lin + cu(cl$yc) + fu(.3) + sqrt(.8) * stats::rnorm(n)
  list(X = X, W = W, Y = Y, eta = eta, age = age) }
tone_noise <- function(cl, ly, eta) { n <- length(eta); T0 <- outer(eta, rep(sqrt(cl$com), cl$J)) + sqrt(1 - cl$com - cl$own) * matrix(stats::rnorm(n * cl$J), n)
  K <- matrix(cl$sh, cl$J, cl$J); diag(K) <- cl$own; T0 + (matrix(stats::rnorm(nlevels(ly$ch) * cl$J), nlevels(ly$ch)) %*% rch(K))[as.integer(ly$ch), ] }
ob <- function(v) list(f = v - mean(v), V = 0)
## the chip step and the core, as dmsa_modmed() applies them; eff = "none" (the true score, no chip in it), "random", "fixed"
prep <- function(cl, d, Tm, Tw, ch, eff) { if (eff == "none") ch <- NULL else ch <- .chip_label(droplevels(ch), eff)
  CV <- cbind(1, d$age); if (eff == "fixed") CV <- cbind(1, .chip_columns(CV[, -1L, drop = FALSE], ch)); co <- function(v) .paths_qd(v, ch); ms <- function(T0, s) .med_measure(T0, "congeneric", label = s, single_rel = .70)
  tn <- function(T0) if (eff == "fixed") apply(.chip_columns(T0, ch), 2, function(v) qr.resid(qr(CV), v)) else apply(T0, 2, .hier_resid, chipv = ch, CVres = CV)
  M <- if (eff == "none") ob(d$eta) else ms(tn(Tm), "m"); W <- if (cl$w == "none") NULL else if (cl$w == "lat" && eff != "none") ms(tn(Tw), "w") else ob(co(d$W))
  list(meas = c(list(X = ob(co(d$X)), M = M), if (!is.null(W)) list(W = W), list(Y = ob(co(d$Y)))), covM = cbind(age = co(d$age)), within = if (eff == "fixed") c(.chip_within(ch), list(raw = if (nzchar(ev("GATE_NORAW", ""))) NULL else c(list(X = d$X), if (cl$w == "obs") list(W = d$W)))) else NULL, Tm = if (eff == "none") NULL else tn(Tm)) }
run <- function(cl, p, pms) { hw <- cl$w != "none"; keep <- c("a[X]", "b[M]", if (hw) c("a[X:W]", "b[M:W]")); lost <- if (is.null(p$within)) 0L else p$within$lost
  hook <- function(D, S, Sobs, xn, yn, tm, nn) .lv_stream_fl(D, S, Sobs, xn, yn, tm, nn, if (paste0(if (yn == "Y") "b[" else "a[", tm, "]") %in% keep) pms else NULL, pivot = "hc", lost = lost)
  r <- .mm_core_v(p$meas, "X", "M", if (hw) "W" else NULL, "Y", if (hw) "both" else "a", FALSE, cl$quad, p$covM, "age", 0L, NULL, "within", c(-1, 0, 1), 0, pivot = "hc", fl_hook = hook, within = p$within)
  c(vapply(r$paths[keep], `[[`, 0, "b"), ie = r$estimates[["IE"]], th = r$estimates[["dtheta"]], p = vapply(r$paths[keep], `[[`, 0, "p")) }
one_std <- function(cl) { ly <- layout(cl); d <- as.data.frame(draw(cl, ly)); Tm <- tone_noise(cl, ly, d$eta) + .3 * d$age; Tw <- if (cl$w == "lat") tone_noise(cl, ly, d$W) else NULL
  pm <- function(f) matrix(unlist(.lv_perms(length(f), B, droplevels(f), "exchange")), nrow = length(f)); all <- pm(ly$fam); nc <- table(ly$ch); k <- as.integer(nc[as.character(ly$ch)]) >= 2L
  z <- function(r) if (all(r)) all else pm(ly$fam[r])
  c(o = run(cl, prep(cl, d, Tm, Tw, ly$ch, "none"), NULL), r = run(cl, prep(cl, d, Tm, Tw, ly$ch, "random"), all),
    f = run(cl, prep(cl, d[k, ], Tm[k, ], if (is.null(Tw)) NULL else Tw[k, ], ly$ch[k], "fixed"), z(k))) }
## coverage: percentile interval of the indirect effect (C1) and of the moderation contrast (C2), families resampled, rung held; truth by the design
truth <- function(cl) { set.seed(1); s <- replicate(400, { ly <- layout(cl); d <- as.data.frame(draw(cl, ly)); r <- run(cl, prep(cl, d, NULL, NULL, ly$ch, "none"), NULL); r[c("ie", "th")] }); rowMeans(s) }
one_cov <- function(cl, tr, nb = 199L) { ly <- layout(cl); d <- as.data.frame(draw(cl, ly)); Tm <- tone_noise(cl, ly, d$eta) + .3 * d$age; k <- as.integer(table(ly$ch)[as.character(ly$ch)]) >= 2L
  d <- d[k, ]; ch <- .chip_label(droplevels(ly$ch[k]), "fixed"); p <- prep(cl, d, Tm[k, ], NULL, ly$ch[k], "fixed"); e <- run(cl, p, NULL); rows <- split(seq_len(nrow(d)), droplevels(ly$fam[k])); rung <- p$meas$M$model
  BB <- replicate(nb, tryCatch({ ix <- unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE); wb <- .chip_within(ch[ix], id = ix); wb$raw <- lapply(p$within$raw, `[`, ix); re <- function(M) .chip_redo(M, p$within, wb)
    q <- p; q$within <- wb; q$covM <- re(p$covM[ix, , drop = FALSE]); for (r in setdiff(names(p$meas), "M")) q$meas[[r]] <- ob(re(p$meas[[r]]$f[ix])); q$meas$M <- .med_measure(re(p$Tm[ix, , drop = FALSE]), rung, label = "m", single_rel = .70)
    run(cl, q, NULL)[c("ie", "th")] }, error = function(e) c(ie = NA, th = NA)))
  v <- if (cl$w == "none") "ie" else "th"; ci <- stats::quantile(BB[v, ], c(.025, .975), na.rm = TRUE); c(est = e[[v]], lo = ci[[1]], hi = ci[[2]], in_ = tr[[v]] >= ci[[1]] && tr[[v]] <= ci[[2]], sdb = stats::sd(BB[v, ], na.rm = TRUE), lost = mean(is.na(BB[v, ]))) }
## levels, end to end: noradrenaline probes of the bundled map; in E2 the probes of the first gene of a module of several genes carry the true score
mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa")); sy <- dmsa_sets("alpha")$systems; mp <- mp[mp$system_id == sy$system_id[sy$system_short == "noradrenaline"] & is.finite(mp$best_direction) & mp$best_direction != 0, ]
PR <- unique(mp$probe); GENE <- { g <- table(mp$gene[!duplicated(paste(mp$probe, mp$gene))]); names(g)[which.max(g)] }; HIT <- PR %in% mp$probe[mp$gene == GENE]; SG <- mp$best_direction[match(PR, mp$probe)]
one_lev <- function(cl) { ly <- layout(cl); d <- as.data.frame(draw(cl, ly)); n <- ly$n; C <- nlevels(ly$ch); P <- length(PR); s <- as.integer(ly$ch)
  M <- (sqrt(.09) * stats::rnorm(C))[s] %o% SG + sqrt(.045) * matrix(stats::rnorm(C * P), C)[s, ] + sqrt(.8) * matrix(stats::rnorm(n * P), n)
  if (cl$a != 0) M[, HIT] <- M[, HIT] + outer(d$eta, .8 * SG[HIT]); colnames(M) <- PR; dd <- data.frame(X = d$X, Y = d$Y, age = d$age, chip = ly$ch, fam = ly$fam)
  f <- function(eff) { z <- suppressMessages(suppressWarnings(dmsa_modmed(dd, methylation = M, map = mp, x = "X", m = "noradrenaline", y = "Y", covariates = "age", chip = "chip", block = "fam", beta_input = FALSE, B = B, chip_effect = eff, chip_check = FALSE)))
    L <- z$levels[[1]]$table; if (is.null(L)) stop("no levels"); g <- L$level == "gene" & L$unit == GENE
    c(fw_mod = min(L$p_level[L$level == "module"]), fw_gene = min(L$p_level[L$level == "gene"]), fw_probe = min(L$p_level[L$level == "probe"]), tree = min(L$p_tree), hit_level = L$p_level[g], hit_tree = L$p_tree[g], hit_est = L$estimate[g], units = nrow(L)) }
  o <- prep(cl, d, NULL, NULL, ly$ch, "none"); c(r = f("random"), f = f("fixed"), truth = run(cl, o, NULL)[["ie"]]) }

t0 <- Sys.time()
for (i in seq_along(cells)) { id <- names(cells)[i]; cl <- cells[[i]]; f <- file.path(out, "cells", paste0(id, ".rds")); if (file.exists(f)) next
  kind <- if (substr(id, 1, 1) %in% c("C", "E")) substr(id, 1, 1) else "std"; reps <- RP[[kind]]; tr <- if (kind == "C") truth(cl) else NULL
  set.seed(seed0 + sum(utf8ToInt(id) * c(1009L, 7919L)[seq_len(nchar(id))])); fn <- switch(kind, std = one_std, C = function(z) one_cov(z, tr), E = one_lev)
  R <- lapply(seq_len(reps), function(r) tryCatch(fn(cl), error = function(e) { message(id, ": ", conditionMessage(e)); NULL })); ok <- !vapply(R, is.null, NA); R <- do.call(rbind, R[ok])
  saveRDS(list(id = id, cell = cl, R = R, reps = reps, failed = sum(!ok), truth = tr, dmsa = as.character(utils::packageVersion("dmsa"))), f)
  cat(sprintf("%s  %s %s  %d of %d  %.1f min\n", format(Sys.time(), "%H:%M:%S"), id, cl$like, i, length(cells), as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
