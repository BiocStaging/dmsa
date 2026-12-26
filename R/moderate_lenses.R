# ============================================================================
# moderate_lenses.R - the moderated part of dmsa_report(), under all three
# lenses.
#
# frame_role = "predictor" (outcome ~ methylation x moderator): each probe is
# first turned to the expression scale (its value times its direction), then
# the form is taken (the square, the exponential or the part above a
# breakpoint), and the product with the moderator is tested in that probe's own
# model with every lower-order term present. The order matters: a square has no
# sign, and exp(-z) is not -exp(z), so a form taken before the alignment could
# not be aligned afterwards. The probes' statistics are then pooled into the
# coherence and the diffuse lens, and the unit's aligned score gives the
# composite lens, as in dmsa_triangulate().
#
# frame_role = "outcome" (methylation ~ exposure x moderator): the product is a
# design column, so dmsa_triangulate() itself tests it.
#
# Naming is that of the main report: the best of the three lenses per unit,
# Benjamini-Hochberg within the level-local family, calibrated on the family's
# own permutation stream (q_unit_dep <= fdr). Forms are never corrected against
# each other: a user predicts one. A run that asks for several warns.
# ============================================================================

.MOD_CUTS <- seq(.15, .85, by = .05)

## the forms a `type` asks of the moderated test
.mod_forms <- function(type) switch(type,
  "non-linear" = c("linear", "quadratic", "exponential", "breakpoint"), type)

## the tested term, in words
.mod_term <- function(form) unname(c(linear = "S", quadratic = "S^2",
  exponential = "exp(S)", breakpoint = "(S - c)+")[form])

.mod_forms_warning <- function(forms) paste0(
  length(forms), " forms of moderation were tested for every unit (",
  paste(forms, collapse = ", "), "). Each is judged on its own, with no ",
  "correction across forms. Report the form you predicted; to test only that ",
  "one, name it in `type`.")

## the curved column of a form; `x` is on a standardized scale
.mod_dep <- function(x, form, cut = NULL) switch(form,
  linear = NULL,
  quadratic = x^2 - mean(x^2),
  exponential = as.numeric(scale(exp(pmin(x, 5)))),
  breakpoint = pmax(x - cut, 0))

## Lower-order columns and the tested column. W holds 1 and the moderator
## columns (m; or m1, m2, m1 x m2); its last column is the highest-order one.
.mod_design <- function(x, W, form, cut = NULL) {
  k <- ncol(W); D <- .mod_dep(x, form, cut)
  if (is.null(D)) list(N = x * W[, -k, drop = FALSE], w = x * W[, k])
  else list(N = cbind(x * W, D * W[, -k, drop = FALSE]), w = D * W[, k])
}

## t of the tested column, observed (row 1) and under every permutation of the
## reduced model's residuals (Freedman-Lane), and 1/se up to the draw
.mod_reg <- function(x, form, cut, cx) {
  bad <- list(t = rep(NA_real_, ncol(cx$IX)), i = rep(NA_real_, ncol(cx$IX)))
  ds <- .mod_design(x, cx$W, form, cut)
  A <- cx$tr(cbind(ds$N, ds$w)); A <- A - cx$Qz %*% crossprod(cx$Qz, A)
  k <- ncol(A); N <- A[, -k, drop = FALSE]; w <- A[, k]
  q <- qr(N, tol = 1e-8); Qn <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  s0 <- sum(w^2); w <- as.numeric(w - Qn %*% crossprod(Qn, w)); ss <- sum(w^2)
  if (!is.finite(ss) || ss <= 1e-10 * max(s0, 1e-300)) return(bad)
  w <- w / sqrt(ss)
  e <- as.numeric(cx$y - Qn %*% crossprod(Qn, cx$y))
  E <- matrix(e[cx$IX], nrow(cx$IX))
  P <- crossprod(cbind(w, cx$Qz, Qn), E)
  rss <- pmax(sum(e^2) - colSums(P^2), 1e-300)
  s <- sqrt(rss / (length(e) - nrow(P)))
  list(t = P[1L, ] / s, i = sqrt(ss) / s)
}

## what every unit of one outcome shares: the response, the moderator columns,
## the covariates, the random chip and the permutation stream
.mod_context <- function(frame, oc, draws = TRUE) {
  d <- frame$data
  y <- as.numeric(d[[oc]])
  m1 <- as.numeric(scale(as.numeric(d[[frame$mod]])))
  W <- cbind(1, m1)
  if (nzchar(frame$mod2)) {
    m2 <- as.numeric(scale(as.numeric(d[[frame$mod2]])))
    W <- cbind(1, m1, m2, m1 * m2)
  }
  covs <- Filter(nzchar, c(setdiff(frame$outcome, oc), frame$covariates,
                           frame$chip))
  C <- if (length(covs)) stats::model.matrix(stats::reformulate(covs),
    stats::model.frame(stats::reformulate(covs), d,
                       na.action = stats::na.pass))[, -1L, drop = FALSE] else NULL
  Z <- cbind(W, C)
  keep <- which(is.finite(y) & apply(is.finite(Z), 1, all))
  y <- y[keep]; Z <- Z[keep, , drop = FALSE]; W <- W[keep, , drop = FALSE]
  n <- length(y); blk <- .dmsa_rows(frame$block, d, "block")
  .dmsa_check_block(blk)
  blk <- if (is.null(blk)) seq_len(n) else blk[keep]
  ## the chip as a random intercept: one variance ratio per outcome, by REML in
  ## the model without methylation, and the same transform on every column
  tr <- identity; gamma <- 0
  if (.nz(frame$chip_random)) {
    grp <- droplevels(as.factor(d[[frame$chip_random]][keep]))
    if (nlevels(grp) > 1L && nlevels(grp) < n) {
      nc <- as.numeric(table(grp)); names(nc) <- levels(grp)
      gi <- as.character(grp); gamma <- .ri_reml(y, Z, grp)
      if (is.finite(gamma) && gamma > 0) {
        g <- as.integer(grp); th <- 1 - 1 / sqrt(1 + nc[g] * gamma)
        tr <- function(V) { V <- as.matrix(V)
          V - th * (rowsum(V, g, reorder = TRUE) / nc)[g, , drop = FALSE] }
      }
    }
  }
  q <- qr(tr(Z)); Qz <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  yt <- as.numeric(tr(cbind(y)))
  IX <- NULL
  if (draws) {
    if (!is.null(frame$seed)) withr::local_seed(frame$seed)
    rws <- split(seq_len(n), blk); strata <- split(seq_along(rws), lengths(rws))
    IX <- matrix(seq_len(n), n, frame$B + 1L)      # column 1 is the data
    for (b in seq_len(frame$B)) { ix <- integer(n)
      for (st in strata) ix[unlist(rws[st], use.names = FALSE)] <-
        unlist(rws[st[sample.int(length(st))]], use.names = FALSE)
      IX[, b + 1L] <- ix }
  }
  list(y = yt - as.numeric(Qz %*% crossprod(Qz, yt)), y_raw = y, Z = Z, W = W,
       Qz = Qz, tr = tr, gamma = gamma, IX = IX, keep = keep, block = blk)
}

## the standardized, winsorized probes, exactly as dmsa_triangulate() makes them
.mod_probes <- function(M, winsor = 3) {
  M <- apply(M, 2, function(y) {
    md <- stats::median(y, na.rm = TRUE); s <- stats::mad(y, na.rm = TRUE)
    if (!is.finite(s) || s <= 0) return(y)
    pmin(pmax(y, md - winsor * s), md + winsor * s) })
  scale(M)
}

.mod_mult <- function(al) {
  m <- 2 * as.numeric(al$p_s_plus) - 1
  m[!is.finite(m) | !al$usable] <- 0
  m
}

## From the lens statistics of one family to its table: the same steps, in the
## same order, as the second half of dmsa_triangulate(). `S` is a list over
## engines of lists A, B, C, each (1 + draws) x units, the data in row 1.
.mod_family_table <- function(S, correction = "maxT") {
  nu <- function(m) m[-1L, , drop = FALSE]
  zstd <- function(o, z) {
    ctr <- apply(z, 2, stats::median, na.rm = TRUE)
    scl <- apply(z, 2, stats::mad, na.rm = TRUE)
    bad <- !is.finite(scl) | scl <= 0
    if (any(bad)) { v <- apply(z[, bad, drop = FALSE], 2, stats::sd, na.rm = TRUE)
      v[!is.finite(v) | v <= 0] <- 1; scl[bad] <- v }
    list(obs = (o - ctr) / scl, nul = sweep(sweep(z, 2, ctr), 2, scl, "/"))
  }
  one <- length(S) == 1L
  fuse <- function(l) {
    if (one) return(list(obs = S[[1L]][[l]][1L, ], nul = nu(S[[1L]][[l]])))
    z <- lapply(S, function(s) zstd(s[[l]][1L, ], nu(s[[l]])))
    list(obs = Reduce(`+`, lapply(z, `[[`, "obs")) / length(z),
         nul = Reduce(`+`, lapply(z, `[[`, "nul")) / length(z))
  }
  padj <- function(f) {
    fin <- colSums(is.finite(f$nul))
    p <- (1 + colSums(sweep(f$nul, 2, f$obs, ">="), na.rm = TRUE)) / (fin + 1)
    if (correction == "maxT") {
      mx <- apply(f$nul, 1, max, na.rm = TRUE); mx <- mx[is.finite(mx)]
      pa <- vapply(f$obs, function(o) (1 + sum(mx >= o)) / (length(mx) + 1), 0)
    } else {
      Pn <- apply(f$nul, 2, function(v) { nf <- sum(is.finite(v))
        (1 + nf - rank(v, ties.method = "min", na.last = "keep") + 1) / (nf + 1) })
      mn <- apply(Pn, 1, min, na.rm = TRUE); mn <- mn[is.finite(mn)]
      pa <- vapply(p, function(q) (1 + sum(mn <= q)) / (length(mn) + 1), 0)
    }
    o <- order(p); pa[o] <- cummax(pa[o])
    list(p = p, adj = pa)
  }
  A <- fuse("A"); B <- fuse("B"); C <- fuse("C")
  PA <- padj(A); PB <- padj(B); PC <- padj(C)
  if (one) { A <- zstd(A$obs, A$nul); B <- zstd(B$obs, B$nul)
             C <- zstd(C$obs, C$nul) }
  U <- list(obs = pmax(A$obs, B$obs, C$obs, na.rm = TRUE),
            nul = pmax(A$nul, B$nul, C$nul, na.rm = TRUE))
  PU <- padj(U); Q <- .q_unit_dep(PU$p, U$nul)
  out <- data.frame(p_coherence = PA$p, p_coherence_adj = PA$adj,
    p_composite = PB$p, p_composite_adj = PB$adj,
    p_diffuse = PC$p, p_diffuse_adj = PC$adj,
    p_unit = PU$p, p_unit_adj = PU$adj, q_unit = Q$q, q_unit_dep = Q$q_dep)
  out[!is.finite(U$obs), ] <- NA_real_
  out
}

## The unit's aligned score in one moderated model: the tested coefficient, and
## for a breakpoint the place of the break (refined between the candidates, as
## in tewas). This is the model that the figure draws; the p-values above do
## not come from it.
.mod_score_fit <- function(S, form, cx) {
  X <- function(cut) { ds <- .mod_design(S, cx$W, form, cut)
                       cbind(cx$Z, ds$N, ds$w) }
  yt <- as.numeric(cx$tr(cbind(cx$y_raw)))
  rs <- function(cut) sum(stats::lm.fit(cx$tr(X(cut)), yt)$residuals^2)
  cut <- if (form == "breakpoint") .mod_refine(S, rs) else NULL
  Xt <- cx$tr(X(cut)); f <- stats::lm.fit(Xt, yt)
  p <- ncol(Xt); df <- length(yt) - f$rank
  if (f$rank < p) return(list(b = NA_real_, t = NA_real_, cut = NA_real_))
  s2 <- sum(f$residuals^2) / df
  V <- s2 * chol2inv(qr.R(f$qr)); b <- f$coefficients
  list(b = unname(b[p]), t = unname(b[p] / sqrt(V[p, p])),
       cut = if (is.null(cut)) NA_real_ else cut,
       coef = unname(b), V = V, df = df, nz = ncol(cx$Z), k = ncol(cx$W))
}

.mod_refine <- function(S, crit) {
  g <- unname(stats::quantile(S, .MOD_CUTS)); cr <- vapply(g, crit, 0)
  k <- which.min(cr); lo <- g[max(1L, k - 1L)]; hi <- g[min(length(g), k + 1L)]
  if (hi > lo) { o <- stats::optimize(crit, c(lo, hi))
                 if (o$objective <= cr[k]) return(o$minimum) }
  g[k]
}

## a 95% percentile interval of the break, from resamples of whole blocks that
## repeat the search. A description: no p-value depends on it.
.mod_break_ci <- function(S, cx, B = 500L, seed = 1L) {
  withr::local_seed(seed)
  rws <- split(seq_along(S), cx$block); yt <- cx$y_raw
  bs <- vapply(seq_len(B), function(b) {
    i <- unlist(rws[sample.int(length(rws), replace = TRUE)], use.names = FALSE)
    crit <- function(cut) { ds <- .mod_design(S[i], cx$W[i, , drop = FALSE],
                                              "breakpoint", cut)
      sum(stats::lm.fit(cbind(cx$Z[i, , drop = FALSE], ds$N, ds$w),
                        yt[i])$residuals^2) }
    .mod_refine(S[i], crit) }, 0)
  unname(stats::quantile(bs, c(.025, .975)))
}

## the moderator values at which a moderated curve is read: its own two levels,
## or the 10th, 50th and 90th percentiles
.mod_at <- function(m) {
  u <- sort(unique(m)); if (length(u) == 2L) return(u)
  for (q in list(c(.10, .50, .90), c(.05, .50, .95), c(.25, .50, .95),
                 c(0, .5, 1))) {
    v <- unname(stats::quantile(m, q))
    if (length(unique(round(v, 8))) == 3L) return(v)
  }
  c(min(m), mean(range(m)), max(m))
}

## The U-shape test of the shape scan (Sasabuchi 1980; Lind and Mehlum 2010),
## at each level of the moderator: opposite slopes at the two ends of the
## score, the same on its central 90%, and Fieller's interval of the turning
## point. `f` is the quadratic .mod_score_fit().
.mod_u_test <- function(S, f, cx) {
  if (is.null(f$V)) return(NULL)
  k <- f$k; i1 <- f$nz + seq_len(k); i2 <- f$nz + k + seq_len(k)
  has2 <- k == 4L
  at <- if (has2) expand.grid(m = .mod_at(cx$W[, 2L]), m2 = c(-1, 1)) else
    data.frame(m = .mod_at(cx$W[, 2L]), m2 = NA_real_)
  tc <- stats::qt(.975, f$df); xL <- min(S); xH <- max(S)
  qq <- stats::quantile(S, c(.05, .95))
  do.call(rbind, lapply(seq_len(nrow(at)), function(r) {
    m <- at$m[r]; v <- if (has2) c(1, m, at$m2[r], m * at$m2[r]) else c(1, m)
    L <- matrix(0, 2L, length(f$coef)); L[1L, i1] <- v; L[2L, i2] <- v
    b <- as.numeric(L %*% f$coef); V <- L %*% f$V %*% t(L)
    tt <- function(x) (b[1] + 2 * x * b[2]) /
      sqrt(V[1, 1] + 4 * x * V[1, 2] + 4 * x^2 * V[2, 2])
    sasa <- function(lo, hi) { a <- tt(lo); z <- tt(hi)
      pu <- max(stats::pt(a, f$df), stats::pt(-z, f$df))
      pi <- max(stats::pt(-a, f$df), stats::pt(z, f$df))
      list(shape = if (pu <= pi) "U" else "inverted-U", p = min(pu, pi)) }
    full <- sasa(xL, xH); trim <- sasa(qq[1], qq[2])
    turn <- if (b[2] != 0) -b[1] / (2 * b[2]) else NA_real_
    A <- 4 * b[2]^2 - tc^2 * 4 * V[2, 2]
    Bq <- -2 * (-b[1] * 2 * b[2] + tc^2 * 2 * V[1, 2])
    Cq <- b[1]^2 - tc^2 * V[1, 1]; disc <- Bq^2 - 4 * A * Cq
    fl <- if (is.finite(disc) && disc >= 0 && A > 0)
      sort((-Bq + c(-1, 1) * sqrt(disc)) / (2 * A)) else c(-Inf, Inf)
    data.frame(at_mod = m, at_mod2 = at$m2[r], shape = full$shape,
               p_ushape = full$p, p_ushape_trim = unname(trim$p), turn = turn,
               turn_lo = fl[1], turn_hi = fl[2],
               turn_ci_inside = all(is.finite(fl)) && fl[1] > xL && fl[2] < xH)
  }))
}

## Every declared unit of one outcome, all levels, all requested forms.
.report_moderated <- function(frame, oc, levels_on) {
  lv_all <- intersect(c("system", "module", "gene", "probe"), levels_on)
  ul <- lapply(stats::setNames(lv_all, lv_all), function(lv)
    .rp_units(frame, lv, weighted_only = TRUE))
  left <- do.call(rbind, lapply(ul, function(z) attr(z, "left_out")))
  if (!any(lengths(ul))) return(list(table = NULL, left_out = left))
  out <- if (identical(frame$frame_role, "outcome"))
    .mod_outcome_role(frame, oc, ul) else .mod_predictor_role(frame, oc, ul)
  out$table <- .mod_add_shuffled(out$table, frame, oc, ul)
  list(table = out$table, ushape = out$ushape, left_out = left)
}

.mod_rows <- function(tab, oc, lv, fam, form, units, extra) {
  cbind(data.frame(outcome = oc, level = lv, family = fam, unit = units,
                   form = form, stringsAsFactors = FALSE),
        extra, tab, n_family = length(units), corrected = length(units) > 1L,
        row.names = NULL)
}

.mod_scoreS <- function(frame, u) as.numeric(scale(dmsa_scores(
  frame$M[, u$columns, drop = FALSE], u$alignment,
  weighting = frame$weighting %||% "combined",
  w_floor = frame$w_floor %||% 1.5)$aligned))

.mod_predictor_role <- function(frame, oc, ul) {
  cx <- .mod_context(frame, oc); forms <- .mod_forms(frame$type)
  wt <- frame$weighting %||% "combined"; wf <- frame$w_floor %||% 1.5
  cor <- frame$correction %||% "maxT"; nr <- ncol(cx$IX)
  ## units are worked system by system, so that only one system's permutation
  ## statistics are in memory; the family of systems is closed at the end
  J <- list()
  pfam <- unlist(lapply(unname(frame$sets), function(s) {
    g <- unique(s$map$gene)
    stats::setNames(rep(s$system, length(g)), paste0(s$system, " > ", g)) }))
  for (lv in names(ul)) for (fam in names(ul[[lv]])) for (u in names(ul[[lv]][[fam]]))
    J[[length(J) + 1L]] <- list(lv = lv, fam = fam, unit = u,
      group = switch(lv, system = u, probe = pfam[[fam]], fam),
      columns = ul[[lv]][[fam]][[u]]$columns,
      alignment = ul[[lv]][[fam]][[u]]$alignment)
  grp <- vapply(J, `[[`, "", "group"); rows <- list(); shp <- list(); top <- list()
  close_family <- function(js, st, form, lv, fam) {
    en <- names(st[[1L]]$S)
    S <- lapply(stats::setNames(en, en), function(e)
      lapply(c(A = "A", B = "B", C = "C"), function(l)
        do.call(cbind, lapply(st, function(z) z$S[[e]][[l]]))))
    ex <- do.call(rbind, lapply(st, `[[`, "info"))
    .mod_rows(.mod_family_table(S, cor), oc, lv, fam, form,
              vapply(js, `[[`, "", "unit"), ex)
  }
  for (g in unique(grp)) {
    jj <- J[grp == g]
    cols <- unique(unlist(lapply(jj, `[[`, "columns")))
    Y <- .mod_probes(frame$M[, cols, drop = FALSE])[cx$keep, , drop = FALSE]
    okc <- apply(Y, 2, function(z) all(is.finite(z))); Y[, !okc] <- 0
    jj <- lapply(jj, function(j) {
      j$m <- .mod_mult(j$alignment); j$m[!okc[j$columns]] <- 0
      j$use <- which(j$m != 0)
      r <- if (wt == "flat") rep(1, length(j$m)) else
        dmsa_relweights(Y[, j$columns, drop = FALSE],
                        rep(1L, length(j$m)), j$m, w_floor = wf)
      j$eng <- switch(wt, flat = list(flat = rep(1, length(j$m))),
        reliability = list(reliability = r),
        combined = list(flat = rep(1, length(j$m)), reliability = r))
      j$key <- paste(j$columns, sign(j$m))
      j$S <- .mod_scoreS(frame, j)[cx$keep]
      j$Sc <- if (length(j$use) > 1L) lapply(j$eng, function(e) {
        w <- j$m * e
        as.numeric(scale(Y[, j$columns, drop = FALSE] %*% w / sum(abs(w)))) })
      j })
    keys <- unique(unlist(lapply(jj, function(j) j$key[j$use])))
    kc <- sub(" -?1$", "", keys); ks <- as.numeric(sub("^.* ", "", keys))
    for (form in forms) {
      st <- lapply(jj, function(j) list(S = lapply(j$eng, function(e)
        list(A = rep(-Inf, nr), B = rep(-Inf, nr), C = rep(-Inf, nr))),
        conc = NA_real_, dir = NA_real_))
      for (q in if (form == "breakpoint") .MOD_CUTS else NA_real_) {
        reg <- function(x) .mod_reg(x, form,
          if (is.na(q)) NULL else unname(stats::quantile(x, q)), cx)
        TT <- matrix(NA_real_, nr, length(keys), dimnames = list(NULL, keys))
        IS <- TT
        for (i in seq_along(keys)) {
          r <- reg(ks[i] * Y[, kc[i]]); TT[, i] <- r$t; IS[, i] <- r$i }
        for (i in seq_along(jj)) {
          j <- jj[[i]]; k <- match(j$key[j$use], keys)
          fin <- is.finite(TT[1L, k])
          if (!any(fin)) next
          k <- k[fin]; ua <- j$use[fin]
          Tk <- TT[, k, drop = FALSE]; Ik <- IS[, k, drop = FALSE]
          done <- NULL
          for (e in names(j$eng)) {
            w <- abs(j$m[ua]) * j$eng[[e]][ua]
            if (!sum(w)) next
            A <- abs((Tk * Ik) %*% w) / sqrt(Ik^2 %*% w^2)
            C <- (Tk^2 %*% w) / sum(w)
            B <- if (is.null(j$Sc)) abs(Tk[, 1L]) else
              if (!is.null(done) && isTRUE(all.equal(j$Sc[[e]], done$s))) done$B else
                abs(reg(j$Sc[[e]])$t)
            done <- list(s = j$Sc[[e]], B = B)
            z <- st[[i]]$S[[e]]
            if (e == names(j$eng)[1L] && isTRUE(A[1L] > z$A[1L])) {
              sg <- sign(Tk[1L, ])
              st[[i]]$conc <- max(mean(sg > 0), mean(sg < 0))
              st[[i]]$dir <- sign(sum((Tk * Ik)[1L, ] * w))
            }
            st[[i]]$S[[e]] <- list(A = pmax(z$A, A, na.rm = TRUE),
              B = pmax(z$B, B, na.rm = TRUE), C = pmax(z$C, C, na.rm = TRUE))
          }
        }
      }
      for (i in seq_along(jj)) {
        j <- jj[[i]]; f <- .mod_score_fit(j$S, form, cx)
        st[[i]]$S <- lapply(st[[i]]$S, lapply, function(v) {
          v[!is.finite(v)] <- NA_real_; as.numeric(v) })
        st[[i]]$info <- data.frame(n_probes = length(j$use), b = f$b, t = f$t,
          concordance = st[[i]]$conc, direction = st[[i]]$dir,
          break_z = f$cut)
        if (form == "quadratic") {
          us <- .mod_u_test(j$S, f, cx)
          if (!is.null(us)) shp[[length(shp) + 1L]] <-
            cbind(data.frame(outcome = oc, level = j$lv, family = j$fam,
                             unit = j$unit, stringsAsFactors = FALSE), us)
        }
      }
      lf <- vapply(jj, function(j) paste(j$lv, j$fam, sep = "\r"), "")
      for (x in unique(lf)) {
        i <- which(lf == x); lv <- jj[[i[1L]]]$lv
        if (lv == "system")
          top[[form]] <- c(top[[form]], list(list(j = jj[[i]], st = st[[i]])))
        else rows[[length(rows) + 1L]] <-
          close_family(jj[i], st[i], form, lv, jj[[i[1L]]]$fam)
      }
      rm(st)
    }
  }
  for (form in names(top)) rows[[length(rows) + 1L]] <-
    close_family(lapply(top[[form]], `[[`, "j"), lapply(top[[form]], `[[`, "st"),
                 form, "system", "systems")
  list(table = do.call(rbind, rows),
       ushape = if (length(shp)) do.call(rbind, shp) else NULL)
}

## methylation ~ exposure x moderator: the product is a design column, so the
## main set test does all of it
.mod_outcome_role <- function(frame, oc, ul) {
  d <- frame$data; x <- as.numeric(scale(as.numeric(d[[oc]])))
  m1 <- as.numeric(scale(as.numeric(d[[frame$mod]])))
  add <- if (nzchar(frame$mod2)) {
    m2 <- as.numeric(scale(as.numeric(d[[frame$mod2]])))
    list(.m1 = m1, .m2 = m2, .m12 = m1 * m2, .x1 = x * m1, .x2 = x * m2,
         .tested = x * m1 * m2)
  } else list(.m1 = m1, .tested = x * m1)
  d[names(add)] <- add; rows <- list()
  rhs <- c(.rp_rhs(frame, oc), names(add))
  for (lv in names(ul)) for (fam in names(ul[[lv]])) {
    us <- ul[[lv]][[fam]]; k <- lapply(us, `[[`, "columns")
    al <- do.call(rbind, lapply(us, function(u) as.data.frame(u$alignment)))
    cn <- unlist(k, use.names = FALSE); Ms <- frame$M[, cn, drop = FALSE]
    r <- dmsa_triangulate(Ms, d, rhs, ".tested", rep(names(us), lengths(k)), al,
      block = frame$block, B = frame$B, correction = frame$correction,
      weighting = frame$weighting %||% "combined",
      w_floor = frame$w_floor %||% 1.5, seed = frame$seed,
      ri_group = if (.nz(frame$chip_random)) d[[frame$chip_random]] else NULL)
    r <- r[match(names(us), r$unit), , drop = FALSE]
    bt <- t(vapply(us, function(u) {
      d$.S <- .mod_scoreS(frame, u)
      cf <- summary(stats::lm(stats::reformulate(rhs, ".S"), d))$coefficients
      if (".tested" %in% rownames(cf)) cf[".tested", c(1L, 3L)] else c(NA, NA)
    }, numeric(2)))
    rows[[length(rows) + 1L]] <- .mod_rows(
      r[, c("p_coherence", "p_coherence_adj", "p_composite", "p_composite_adj",
            "p_diffuse", "p_diffuse_adj", "p_unit", "p_unit_adj", "q_unit",
            "q_unit_dep")], oc, lv, fam, "linear", names(us),
      data.frame(n_probes = r$n_probes, b = bt[, 1L], t = bt[, 2L],
                 concordance = r$concordance, direction = r$direction,
                 break_z = NA_real_))
  }
  list(table = do.call(rbind, rows), ushape = NULL)
}

## Verdicts, duplicates and the lens that carries each unit
.mod_finish <- function(MOD, frame) {
  rownames(MOD) <- NULL
  ## A module whose only direction-called gene is X, and that gene whose only
  ## probe is p, are the same data under three names. The finer one is marked,
  ## and takes the coarser one's corrected values: a family of one has nothing
  ## to correct against, so it would otherwise pass where its twin fails.
  key <- paste(MOD$outcome, MOD$form, round(MOD$t, 8), round(MOD$b, 8))
  rank <- match(MOD$level, c("system", "module", "gene", "probe"))
  MOD$same_as <- NA_character_; MOD$q_unit_dep_own <- MOD$q_unit_dep
  ad <- c(grep("^p_.*_adj$", names(MOD), value = TRUE), "q_unit", "q_unit_dep")
  for (i in split(seq_len(nrow(MOD)), key)) {
    if (length(i) < 2L || !is.finite(MOD$t[i[1L]])) next
    i <- i[order(rank[i])]; MOD$same_as[i[-1L]] <- MOD$unit[i[1L]]
    for (cc in ad) MOD[[cc]][i[-1L]] <- MOD[[cc]][i[1L]]
  }
  MOD$distinct <- is.na(MOD$same_as)
  lens <- c("coherence", "composite", "diffuse")
  MOD$best_lens <- lens[apply(cbind(MOD$p_coherence, MOD$p_composite,
    MOD$p_diffuse), 1, function(z)
      if (all(!is.finite(z))) NA else which.min(z))]
  MOD$selected <- is.finite(MOD$q_unit_dep) &
    MOD$q_unit_dep <= (frame$fdr %||% .10) & MOD$n_probes > 0
  MOD$exact_confirmed <- MOD$selected & is.finite(MOD$p_unit_adj) &
    MOD$p_unit_adj < frame$alpha
  MOD
}

## what a named unit is described with: the interval of its break, or how many
## moderator levels show a U that passes all of the U-shape criteria
.mod_describe <- function(MOD, MOD_U, frame) {
  MOD$break_lo <- MOD$break_hi <- NA_real_
  hit <- which(MOD$selected & MOD$distinct & MOD$form == "breakpoint" &
                 is.finite(MOD$break_z))
  for (oc in unique(MOD$outcome[hit])) {
    cx <- .mod_context(frame, oc, draws = FALSE)
    for (i in hit[MOD$outcome[hit] == oc]) {
      u <- .rp_units(frame, MOD$level[i])[[MOD$family[i]]][[MOD$unit[i]]]
      ci <- .rp_try("moderation: interval of the break",
        .mod_break_ci(.mod_scoreS(frame, u)[cx$keep], cx, seed = frame$seed %||% 1L),
        outcome = oc, unit = MOD$unit[i], fallback = "no interval")
      if (!is.null(ci)) { MOD$break_lo[i] <- ci[1L]; MOD$break_hi[i] <- ci[2L] }
    }
  }
  MOD$u_levels <- NA_character_
  if (!is.null(MOD_U)) {
    a <- frame$alpha %||% .05; U <- MOD_U
    mu <- mean(as.numeric(frame$data[[frame$mod]]), na.rm = TRUE)
    sg <- stats::sd(as.numeric(frame$data[[frame$mod]]), na.rm = TRUE)
    U$ok <- U$p_ushape < a & U$p_ushape_trim < a & U$turn_ci_inside
    ky <- function(d) paste(d$outcome, d$level, d$family, d$unit, sep = "\r")
    g <- split(U, ky(U)); q <- which(MOD$form == "quadratic")
    MOD$u_levels[q] <- vapply(ky(MOD[q, ]), function(k) {
      z <- g[[k]]; z <- z[which(z$ok), , drop = FALSE]
      if (is.null(z) || !nrow(z)) return("none")
      paste(sprintf("%s at %s = %.4g%s", z$shape, frame$mod, mu + sg * z$at_mod,
        ifelse(is.na(z$at_mod2), "", sprintf(", %s at %+d SD", frame$mod2,
                                             as.integer(z$at_mod2)))),
        collapse = "; ") }, "")
  }
  MOD
}

.rp_cap1 <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))

## one unit in words
.mod_unit_words <- function(frame, h) sprintf(
  "%s (%s level, %s; q = %.4f, best lens %s, b = %+.3f, t = %+.2f%s%s%s)",
  .rp_unit_label(frame, h$unit, h$level), h$level, .lab(frame, h$outcome),
  h$q_unit_dep, h$best_lens, h$b, h$t,
  ifelse(is.finite(h$break_z), sprintf(", break at z = %.2f%s", h$break_z,
    ifelse(is.finite(h$break_lo), sprintf(" [%.2f, %.2f]", h$break_lo,
                                          h$break_hi), "")), ""),
  ifelse(is.na(h$u_levels) | h$u_levels == "none", "",
         paste0(", ", h$u_levels)), .ms_words(h))

.mod_tested <- function(frame, form) paste0(.mod_term(form), " x ",
  .lab(frame, frame$mod),
  if (nzchar(frame$mod2)) paste0(" x ", .lab(frame, frame$mod2)))

## the moderated part of summary.md
.mod_md <- function(frame, MOD, MOD_U) {
  fdr <- frame$fdr %||% .10; forms <- unique(MOD$form)
  out <- sprintf(paste0("Moderation, under the three lenses and the naming rule ",
    "of the main report (q <= %s within each level-local family, B = %s)."),
    format(fdr), format(frame$B, big.mark = ","))
  if (length(forms) > 1L) out <- c(out, "", paste0("**Warning.** ",
                                                   .mod_forms_warning(forms)))
  for (f in forms) {
    M <- MOD[MOD$form == f, , drop = FALSE]
    h <- M[M$selected & M$distinct, , drop = FALSE]
    tp <- M[which.min(M$p_unit), , drop = FALSE]; nf <- length(unique(paste(M$level, M$family)))
    out <- c(out, "", sprintf(paste0("- **%s** (tested term: %s): %d unit(s) in %d ",
      "level-local famil%s. %s"), .rp_cap1(f), .mod_tested(frame, f), nrow(M), nf,
      if (nf == 1L) "y" else "ies",
      if (nrow(h)) paste0(nrow(h), " named: ",
        paste(.mod_unit_words(frame, h[order(h$q_unit_dep), ]), collapse = "; "), ".")
      else paste0("None is named. Strongest: ", .mod_unit_words(frame, tp), ".")))
  }
  if (!is.null(MOD_U)) out <- c(out, "", paste(
    "The U-shape tests of the quadratic form at each level of the moderator",
    "(Sasabuchi, its central 90%, and Fieller's interval of the turning point)",
    "are in tables/moderation_ushape.csv."))
  out <- c(out, .ms_md(frame, MOD))
  c(out, "", paste("The full table is tables/moderation.csv, one row per unit and",
    "form. `b` and `t` are those of the one aligned score that the figure draws;",
    "the p-values come from the three lenses under both weightings, so they need",
    "not follow `t`."))
}

.mod_print <- function(M, args) {
  fdr <- args$fdr %||% .10
  for (f in unique(M$form)) {
    m <- M[M$form == f, , drop = FALSE]; h <- m[m$selected & m$distinct, , drop = FALSE]
    cat(sprintf("  moderation, %s form (three lenses, q <= %s): %d unit(s) in %d famil%s -> %d named\n",
                f, format(fdr), nrow(m), length(unique(paste(m$level, m$family))),
                if (length(unique(paste(m$level, m$family))) == 1L) "y" else "ies",
                nrow(h)))
    if (!nrow(h)) h <- m[which.min(m$p_unit), , drop = FALSE]
    h <- h[order(h$q_unit_dep), , drop = FALSE]
    cat(sprintf("   %s %s (%s, %s) q %.4f  lens %s  b %+.3f  t %+.2f%s%s\n",
                if (any(m$selected)) "-" else "strongest:", h$unit, h$level,
                h$outcome, h$q_unit_dep, h$best_lens, h$b, h$t,
                ifelse(is.finite(h$break_z), sprintf("  break z %.2f", h$break_z), ""),
                ifelse(is.finite(h$p_shuffled %||% NA_real_),
                       sprintf("  p shuffled %.3f", h$p_shuffled %||% NA_real_), "")),
        sep = "")
  }
  if (length(unique(M$form)) > 1L)
    cat("  ", .mod_forms_warning(unique(M$form)), "\n", sep = "")
}

## a linear product in plain words: a slope on a slope, or, with two
## moderators, how much the second changes the first one's moderation
.mod_slope_words <- function(frame, h) {
  o <- .lab(frame, h$outcome); m <- .lab(frame, frame$mod)
  pair <- if (identical(frame$frame_role, "outcome"))
    sprintf("the association between %s and the %s tone score", o, h$unit) else
    sprintf("the association between the %s tone score and %s", h$unit, o)
  if (nzchar(frame$mod2)) sprintf(paste0(" In words: how much %s moderates %s ",
      "depends on %s."), m, pair, .lab(frame, frame$mod2)) else
    sprintf(" In words: each standard deviation of %s changed the slope of %s by %+.3f.",
            m, pair, h$b)
}

## the paragraphs to copy
.mod_block <- function(frame, MOD, MOD_U, n_used) {
  mw <- .rp_mod_model_words(frame, MOD$outcome[1]); forms <- unique(MOD$form)
  if (.nz(frame$chip_random)) mw$covs <- sub(
    " - no mixed model was fitted, so there is no variance component to report",
    "", mw$covs, fixed = TRUE)
  fdr <- format(frame$fdr %||% .10); out <- c("", "## How to report this", "")
  if (length(forms) > 1L) out <- c(out, paste0("> **Before you copy.** ",
                                               .mod_forms_warning(forms)), "")
  for (f in forms) {
    M <- MOD[MOD$form == f, , drop = FALSE]
    h <- M[M$selected & M$distinct, , drop = FALSE]
    out <- c(out, sprintf("### Results - %s moderation", f), "")
    if (!nrow(h)) { tp <- M[which.min(M$p_unit), , drop = FALSE]
      out <- c(out, sprintf(paste0("> The %s interaction was tested in %d unit(s). ",
        "None was named at q <= %s; the strongest was %s."), .mod_tested(frame, f),
        nrow(M), fdr, .mod_unit_words(frame, tp)), "") }
    for (i in seq_len(nrow(h))) out <- c(out, sprintf(paste0(
      "> At the %s level, the %s interaction was named within its %d-unit family: ",
      "%s, on %d direction-called CpG%s.%s"), h$level[i], .mod_tested(frame, f),
      h$n_family[i], .mod_unit_words(frame, h[i, ]), h$n_probes[i],
      if (h$n_probes[i] == 1L) "" else "s",
      if (f == "linear") .mod_slope_words(frame, h[i, ]) else ""), "")
  }
  curved <- setdiff(forms, "linear")
  pred <- !identical(frame$frame_role, "outcome")
  out <- c(out, "### Methods", "", sprintf(paste0(
    "> Moderated Directional Methylation Set Analysis (dmsa v%s) was used. %s was ",
    "standardized. %s The tested term was the highest-order product%s. %s Three ",
    "lenses were read as in the main analysis: coherence (the probes' pooled ",
    "interaction), composite (the interaction of the unit's aligned score) and ",
    "diffuse (the mean squared interaction). Significance came from %s ",
    "permutations of the reduced model's residuals within blocks (%s), on one ",
    "stream shared by all units. A unit was named when the false discovery rate ",
    "of its best lens, calibrated on that stream, was at most %s within its ",
    "level-local family. n = %d; direction map: %s."),
    utils::packageVersion("dmsa"),
    paste(c(frame$mod, if (nzchar(frame$mod2)) frame$mod2), collapse = " and "),
    paste(mw$model, mw$covs),
    if (length(curved)) sprintf(" (%s), with every lower-order term in the model",
      paste(vapply(curved, function(f) .mod_tested(frame, f), ""), collapse = "; ")) else "",
    if (pred) paste("Each probe was first turned to its predicted consequence for",
      "expression, the form was taken on that scale, and the interaction was",
      "tested in the probe's own model.") else "",
    format(frame$B, big.mark = ","),
    if (length(frame$block_cols)) paste(frame$block_cols, collapse = ", ") else "none",
    fdr, n_used, frame$cpg_map), "",
    if ("breakpoint" %in% forms) c(paste(
      "> The place of the break was estimated: 15 candidates (the 15th to 85th",
      "percentiles, in steps of 5) were searched in the data and in every",
      "permutation alike, so the p-value covers the search."), ""),
    if ("quadratic" %in% forms) c(paste(
      "> A U or an inverted U was claimed at a moderator level only when the",
      "slopes had opposite signs at the two ends of the score (Sasabuchi, 1980;",
      "Lind & Mehlum, 2010), also on its central 90%, and Fieller's interval of",
      "the turning point lay inside the data."), ""),
    if (.nz(frame$chip_random)) c(sprintf(paste0(
      "> %s entered every moderated model as a random intercept (REML)."),
      .lab(frame, frame$chip_random)), ""),
    if (any(is.finite(MOD$p_shuffled))) c(sprintf(paste0(
      "> As an addition that names nothing, each unit was compared with the ",
      "same test under %s shuffled copies of the moderator%s (blocks moved ",
      "whole; `p_shuffled`)."), format(max(MOD$n_shuffles), big.mark = ","),
      if (nzchar(frame$mod2)) "s, each person's pair kept together" else ""), ""))
  c(out, .rp_column_glossary(frame))
}
