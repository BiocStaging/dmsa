## The logistic confirmation step of a binary outcome (Phase 2): the estimator under test. Not part of dmsa yet.
## fit_int(): logistic likelihood integrated over the measurement error left in the calibrated mediator. confirm_rd(): the mediated effect as a risk difference.
for (g in c(".med_measure", ".chip_label", ".chip_columns", ".chip_within")) assign(g, utils::getFromNamespace(g, "dmsa"))
GH <- local({ k <- 20L; i <- seq_len(k - 1L); J <- matrix(0, k, k); J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i); e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2) })
## logistic likelihood with the linear predictor known up to N(0, s_i^2); s_i = tau * |b_M + b_MW W_i|. `mc`: columns of D that carry M, `Wm`: their multipliers
fit_int <- function(D, y, tau, mc, Wm, iter = 60L, ridge = 1e-6) {
  b <- tryCatch(suppressWarnings(stats::glm.fit(D, y, family = stats::binomial())$coefficients), error = function(e) rep(0, ncol(D))); b[!is.finite(b)] <- 0; b <- pmax(pmin(b, 5), -5)
  if (tau == 0) return(list(b = b, ok = TRUE))
  ll <- function(b) { e <- as.numeric(D %*% b); s <- tau * as.numeric(Wm %*% b[mc]); P <- stats::plogis(outer(e, rep(1, length(GH$x))) + outer(s, GH$x)); p <- as.numeric(P %*% GH$w); list(p = pmin(pmax(p, 1e-10), 1 - 1e-10), P = P) }
  L <- function(p) sum(ifelse(y == 1, log(p), log(1 - p))); cur <- ll(b); f <- L(cur$p); ok <- FALSE
  for (it in seq_len(iter)) { Q <- cur$P * (1 - cur$P); d0 <- as.numeric(Q %*% GH$w); d1 <- as.numeric(Q %*% (GH$w * GH$x)); r <- (y - cur$p) / (cur$p * (1 - cur$p))
    G <- D * d0; G[, mc] <- G[, mc] + tau * Wm * d1; g <- colSums(G * r); I <- crossprod(G / sqrt(cur$p * (1 - cur$p))); st <- tryCatch(solve(I + ridge * diag(diag(I) + 1e-8), g), error = function(e) NULL); if (is.null(st)) break
    h <- 1; repeat { nb <- b + h * st; nx <- ll(nb); nf <- L(nx$p); if (is.finite(nf) && nf >= f - 1e-10) break; h <- h / 2; if (h < 1e-4) break }
    if (h < 1e-4) { ok <- max(abs(st)) < 1e-2; break }; dl <- nf - f; b <- nb; cur <- nx; f <- nf; if (dl < 1e-8 && max(abs(h * st)) < 1e-5) { ok <- TRUE; break } }
  list(b = b, ok = ok && max(abs(b)) < 15) }
## f, V: the score within chips with its error variance, unit latent variance; x, w, C raw; ch factor or NULL
confirm_rd <- function(f, V, x, w, C, y, ch = NULL, sdx = stats::sd(x), sdw = if (is.null(w)) 1 else stats::sd(w)) { n <- length(y); hw <- !is.null(w); C <- as.matrix(C); nc <- if (is.null(ch)) 1L else nlevels(ch)
  cw <- function(v) if (is.null(ch)) v - mean(v) else v - (rowsum(v, ch)[, 1] / tabulate(ch))[as.integer(ch)]
  h2 <- if (is.null(ch)) 1 else .chip_within(ch)$h^2       # the score arrives multiplied by h: taken back, so that it is on the scale of x and y; V and s2 stay per person
  x0 <- x - mean(x); w0 <- if (hw) w - mean(w); Cc <- apply(C, 2, cw); xw <- if (hw) x0 * w0; f <- cw(f) / sqrt(h2)
  Z <- cbind(cw(x0), Cc, if (hw) cbind(cw(w0), cw(xw))); q <- qr(Z); al <- qr.coef(q, f); r2 <- sum(qr.resid(q, f)^2) / (n - ncol(Z) - nc); s2 <- max(r2 - V, .05 * r2); k <- s2 / (s2 + V)
  mh <- as.numeric(Z %*% al); M <- mh + k * (f - mh); tau <- sqrt(k * V / h2); D <- cbind(1, M, cw(x0), Cc, if (hw) cbind(cw(w0), cw(M * w0))); pc <- ncol(C); K <- ncol(D)
  ft <- fit_int(D, y, tau, c(2L, if (hw) K), if (hw) cbind(1, w0) else matrix(1, n, 1L)); b <- ft$b; base <- as.numeric(Cc %*% al[1 + seq_len(pc)]); by <- as.numeric(Cc %*% b[3 + seq_len(pc)])
  risk <- function(xo, xm, ww) { mu <- al[1] * xm + base + if (hw) al[pc + 2] * ww + al[pc + 3] * (xm * ww - mean(xw)) else 0; sl <- b[2] + if (hw) b[K] * ww else 0
    e <- b[1] + b[3] * xo + sl * mu + by + if (hw) b[K - 1L] * ww - b[K] * mean(M * w0) else 0; mean(stats::plogis(outer(e, rep(1, length(GH$x))) + abs(sl) * sqrt(s2) * outer(rep(1, n), GH$x)) %*% GH$w) }
  h <- sdx / 2; nie <- function(ww) risk(h, h, ww) - risk(h, -h, ww); v <- if (hw) vapply(c(-1, 0, 1) * sdw, nie, 0) else rep(nie(0), 3)
  c(nie = v[2], dif = v[3] - v[1], b = b[[2]], b3 = if (hw) b[[K]] else 0, ok = as.numeric(ft$ok)) }
