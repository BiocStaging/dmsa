## ---------------------------------------------------------------------------
## The logistic confirmation step of a binary outcome (0.99.41; Decisions 71
## and 85 of 19 and 23 December 2026).
##
## The screen of the levels is a linear probability model; its permutation
## test names the units and stays the test. For a unit named in `confirm`,
## this step gives the mediated effect as a risk difference from a logistic
## model, with the percentile interval of the bootstrap that runs there anyway
## (the same resamples: no number of an earlier version moves).
##
##   1. calibration: the unit's score f = M + e, var(e) = V, is replaced by its
##      expectation given f, the predictors and the covariates;
##   2. the part of M that the score cannot tell, N(0, tau^2), is integrated out
##      of the logistic likelihood (20 Gauss-Hermite nodes, Fisher scoring);
##   3. the effect is standardized over the sample: the change in risk when the
##      mediator moves as it does between two values of the predictor, the
##      predictor itself held at the upper value.
##
## With a chip, every column is centered within chip, products after they are
## formed. Gate of December 2026 (inst/validation/gate_logistic): eight cells,
## effects at most 2.4% low, a moderated difference 3.8% low, coverage .942 to
## .976.
## ---------------------------------------------------------------------------

## below this reliability of the unit's score the step warns: the gate ran at about .79, and a pilot
## at .45 gave effects 6% to 12% low with 400 people, 18% to 26% with 150
.logit_low_rel <- 0.70

.logit_gh <- local({
  k <- 20L; i <- seq_len(k - 1L); J <- matrix(0, k, k)
  J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1L, ]^2)
})

## logistic regression whose linear predictor is known up to N(0, s_i^2),
## s_i = tau * (b[mc] combined by the rows of Wm). `mc`: the columns of D that
## carry the mediator; `Wm`: 1 and, with a second-stage moderator, W
.logit_fit <- function(D, y, tau, mc, Wm, iter = 60L, ridge = 1e-6) {
  b <- tryCatch(suppressWarnings(stats::glm.fit(D, y, family = stats::binomial())$coefficients),
                error = function(e) rep(0, ncol(D)))
  b[!is.finite(b)] <- 0
  if (tau == 0) return(list(b = b, ok = max(abs(b)) < 15))
  b <- pmax(pmin(b, 5), -5); gx <- .logit_gh$x; gw <- .logit_gh$w
  at <- function(b) {
    P <- stats::plogis(outer(as.numeric(D %*% b), rep(1, length(gx))) + outer(tau * as.numeric(Wm %*% b[mc]), gx))
    list(P = P, p = pmin(pmax(as.numeric(P %*% gw), 1e-10), 1 - 1e-10))
  }
  ll <- function(p) sum(ifelse(y == 1, log(p), log(1 - p)))
  cur <- at(b); f <- ll(cur$p); ok <- FALSE
  for (it in seq_len(iter)) {
    Q <- cur$P * (1 - cur$P); d0 <- as.numeric(Q %*% gw); d1 <- as.numeric(Q %*% (gw * gx))
    v <- cur$p * (1 - cur$p); G <- D * d0; G[, mc] <- G[, mc] + tau * Wm * d1
    g <- colSums(G * (y - cur$p) / v); I <- crossprod(G / sqrt(v))
    st <- tryCatch(solve(I + ridge * diag(diag(I) + 1e-8), g), error = function(e) NULL)
    if (is.null(st)) break
    h <- 1
    repeat { nb <- b + h * st; nx <- at(nb); nf <- ll(nx$p); if (is.finite(nf) && nf >= f - 1e-10) break; h <- h / 2; if (h < 1e-4) break }
    if (h < 1e-4) { ok <- max(abs(st)) < 1e-2; break }
    dl <- nf - f; b <- nb; cur <- nx; f <- nf
    if (dl < 1e-8 && max(abs(h * st)) < 1e-5) { ok <- TRUE; break }
  }
  list(b = b, ok = ok && max(abs(b)) < 15)
}

## the two values a predictor is compared at, and the three a moderator is held
## at, as deviations from the mean: the two values of a two-valued column,
## otherwise half an SD to each side (predictor) or one SD (moderator)
.logit_span <- function(v, half) {
  u <- sort(unique(v)); if (length(u) == 2L) u - mean(v) else c(-1, 1) * half * stats::sd(v)
}

## The estimate for one measured unit. f, V: its score and error variance (unit
## latent variance); X: the predictors as they are, one column each; w: the
## moderator or NULL; C: the covariates or NULL; y: 0/1; ch: the chip or NULL;
## stage_a, stage_b, direct: the products in the model (X:W -> M, M:W -> Y,
## X:W -> Y). One row per predictor: the effect at W = low, mean, high, and the
## difference high - low
.logit_rd <- function(f, V, X, w, C, y, ch = NULL, stage_a = FALSE, stage_b = FALSE, direct = FALSE) {
  n <- length(y); hw <- !is.null(w); X <- as.matrix(X); p <- ncol(X); nc <- if (is.null(ch)) 1L else nlevels(ch)
  cw <- function(v) if (is.null(ch)) v - mean(v) else .chip_center(v, ch)
  cm <- function(Z) if (is.null(Z) || !ncol(Z)) NULL else apply(Z, 2L, cw)
  ## the score arrives multiplied by h = sqrt((n - 1) / (n - C)); taken back, so
  ## that it is on the scale of X and y. V and s2 stay per person
  h2 <- if (is.null(ch)) 1 else (n - 1) / (n - nc)
  f <- cw(f) / sqrt(h2); X0 <- sweep(X, 2L, colMeans(X)); w0 <- if (hw) w - mean(w); Xc <- cm(X0); Cc <- cm(C); pc <- if (is.null(Cc)) 0L else ncol(Cc)
  XW <- if (hw && (stage_a || direct)) X0 * w0; XWc <- cm(XW); xwbar <- if (!is.null(XW)) colMeans(XW)
  ## the mediator equation and the calibration
  Z <- cbind(Xc, Cc, if (hw) cw(w0), if (stage_a) XWc); q <- qr(Z)
  if (q$rank < ncol(Z)) stop("collinear columns in the mediator equation", call. = FALSE)
  al <- qr.coef(q, f); r2 <- sum(qr.resid(q, f)^2) / (n - ncol(Z) - nc); s2 <- max(r2 - V, .05 * r2); k <- s2 / (s2 + V)
  mh <- as.numeric(Z %*% al); M <- mh + k * (f - mh)
  ## the outcome equation
  D <- cbind(1, M, Xc, Cc, if (hw) cw(w0), if (stage_b) cw(M * w0), if (direct) XWc)
  jw <- 2L + p + pc + 1L; jm <- if (stage_b) jw + 1L; jd <- if (direct) jw + stage_b + seq_len(p)
  ft <- .logit_fit(D, y, sqrt(k * V / h2), c(2L, jm), if (stage_b) cbind(1, w0) else matrix(1, n, 1L)); b <- ft$b
  jx <- seq_len(p); jc <- p + seq_len(pc); aw <- if (hw) al[p + pc + 1L] else 0; axw <- if (stage_a) al[p + pc + 1L + jx] else rep(0, p)
  cov_a <- if (pc) as.numeric(Cc %*% al[jc]) else 0; cov_b <- if (pc) as.numeric(Cc %*% b[2L + jc]) else 0
  mwbar <- if (stage_b) mean(M * w0) else 0; gx <- .logit_gh$x; gw <- .logit_gh$w
  one <- function(j) {
    oth <- setdiff(jx, j); lin <- function(cf) if (length(oth)) as.numeric(Xc[, oth, drop = FALSE] %*% cf[oth]) else 0
    inter <- function(cf, xv, ww) cf[j] * (xv * ww - xwbar[j]) + if (length(oth)) as.numeric(sweep(X0[, oth, drop = FALSE] * ww, 2L, xwbar[oth]) %*% cf[oth]) else 0
    risk <- function(xo, xm, ww) {
      mu <- al[j] * xm + lin(al[jx]) + cov_a + aw * ww + if (stage_a) inter(axw, xm, ww) else 0
      sl <- b[2L] + if (stage_b) b[jm] * ww else 0
      e <- b[1L] + b[2L + j] * xo + lin(b[2L + jx]) + sl * mu + cov_b + (if (hw) b[jw] * ww else 0) - (if (stage_b) b[jm] * mwbar else 0) +
        if (direct) inter(b[jd], xo, ww) else 0
      mean(stats::plogis(outer(rep_len(e, n), rep(1, length(gx))) + abs(sl) * sqrt(s2) * outer(rep(1, n), gx)) %*% gw)
    }
    xv <- .logit_span(X[, j], .5); wv <- if (hw) { z <- .logit_span(w, 1); c(z[1L], 0, z[2L]) } else 0
    e <- vapply(wv, function(ww) risk(xv[2L], xv[2L], ww) - risk(xv[2L], xv[1L], ww), numeric(1))
    if (hw) c(e, e[3L] - e[1L]) else c(NA_real_, e, NA_real_, NA_real_)
  }
  E <- t(vapply(jx, one, numeric(4))); dimnames(E) <- list(colnames(X), c("low", "mean", "high", "difference"))
  if (!ft$ok) E[] <- NA_real_
  list(effect = E, ok = ft$ok, b = b[[2L]])
}

## the same quantities from the unit's own linear paths: (a1 + a3 W)(b1 + b3 W)
## times the distance between the two values of the predictor
.logit_linear <- function(paths, X, w, m, wname) {
  g <- function(nm) if (is.null(paths[[nm]])) 0 else paths[[nm]]$b
  wv <- if (is.null(w)) c(NA, 0, NA) else { z <- .logit_span(w, 1); c(z[1L], 0, z[2L]) }
  t(vapply(colnames(X), function(xn) {
    d <- diff(.logit_span(X[, xn], .5))
    e <- (g(paste0("a[", xn, "]")) + g(paste0("a[", xn, ":", wname, "]")) * wv) * (g(paste0("b[", m, "]")) + g(paste0("b[", m, ":", wname, "]")) * wv) * d
    if (is.null(w)) c(NA, g(paste0("a[", xn, "]")) * g(paste0("b[", m, "]")) * d, NA, NA) else c(e, e[3L] - e[1L]) }, numeric(4)))
}

## what the step needs from a call, or the reason it is not run
.logit_plan <- function(spec, x, m, w, level_role, quadratic, chip_effect, chip) {
  obs <- function(v) spec[[v]]$kind == "column" && spec[[v]]$role == "observed"
  if (level_role != "m") return("it is for units of the mediator (level_role = \"m\")")
  if (length(m) > 1L) return("it takes one mediator at a time")
  if (!all(vapply(x, obs, logical(1)))) return("it needs observed predictors (columns of data, not systems or composites; dmsa_modmed() takes them)")
  if (!is.null(w) && !obs(w)) return("it needs an observed moderator (a column of data, not a system or a composite)")
  if (quadratic) return("it has no squared terms (quadratic = TRUE)")
  if (!is.null(chip) && chip_effect != "fixed") return("with a chip it runs under chip_effect = \"fixed\" only")
  NULL
}

.logit_quantities <- function(w) if (is.null(w)) "effect" else c("effect at low W", "effect at mean W", "effect at high W", "difference, high - low W")
.logit_pick <- function(E, w) as.numeric(t(if (is.null(w)) E[, 2L, drop = FALSE] else E))

## the rows of one confirmed unit: estimate, percentile interval, linear counterpart
.logit_rows <- function(u, est, lin, draws, X, w, boot) {
  o <- .logit_pick(est$effect, w); q <- .logit_quantities(w); p <- ncol(X)
  okb <- if (boot > 0L) stats::complete.cases(draws) else logical()
  lim <- function(pr) if (sum(okb) < 2L || !est$ok) rep(NA_real_, length(o)) else unname(apply(draws[okb, , drop = FALSE], 2L, stats::quantile, pr))
  sp <- vapply(seq_len(p), function(j) mean(X[, j]) + .logit_span(X[, j], .5), numeric(2)); rel <- .score_rel(u$meas)   # of the score in the model, not omega (0.99.42)
  data.frame(level = u$level, unit = u$unit, name = u$name, predictor = rep(colnames(X), each = length(q)),
             from = rep(sp[1L, ], each = length(q)), to = rep(sp[2L, ], each = length(q)), quantity = rep(q, p),
             estimate = o, lower = lim(.025), upper = lim(.975), linear = .logit_pick(lin, w),
             reliability = rel, low_reliability = is.finite(rel) && rel < .logit_low_rel - 1e-8, n_ok = sum(okb), stringsAsFactors = FALSE)
}

## the text about units measured below the range of the gate
.logit_note <- function(tab) {
  z <- unique(tab[tab$low_reliability, c("unit", "reliability")])
  if (!nrow(z)) return(NULL)
  sprintf("low reliability (%s): the logistic step was validated at about .79; at .45 its effects ran 6%% to 12%% low with 400 people and 18%% to 26%% low with 150. Read these effects as likely too small",
          paste(sprintf("%s %.2f", z$unit, z$reliability), collapse = ", "))
}

## console lines, called from .lv_print()
.logit_print <- function(cf) {
  if (!is.null(cf$skipped_logistic)) { cat("      logistic step not run: ", cf$skipped_logistic, "\n", sep = ""); return(invisible(NULL)) }
  lg <- cf$logistic
  if (is.null(lg)) return(invisible(NULL))
  cat("      logistic step (risk difference between the two values of the predictor; beside it the linear estimate):\n")
  for (i in seq_len(nrow(lg))) cat(sprintf("      %-6s %-14s %s %.4g to %.4g, %-24s %+.4f%s   linear %+.4f\n", lg$level[i], lg$unit[i], lg$predictor[i], lg$from[i], lg$to[i], lg$quantity[i],
    lg$estimate[i], if (is.finite(lg$lower[i])) sprintf("  95%% interval [%+.4f, %+.4f]", lg$lower[i], lg$upper[i]) else "", lg$linear[i]))
  if (!is.null(cf$note_logistic)) cat("      NOTE: ", cf$note_logistic, "\n", sep = "")
  invisible(NULL)
}
