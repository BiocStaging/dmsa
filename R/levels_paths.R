## ---------------------------------------------------------------------------
## Four levels in mediation and moderated mediation (0.99.32)
##
## dmsa_modmed() (and dmsa_mediate() through it) can open ONE role that is a
## biological system into system > module > gene > probe: the same model is
## fitted once per unit, with the unit standing where the system stood.
##
## Measurement, each unit from its lower level:
##   probe  = the CpG M-value under the measurement rule (observed);
##   gene   = a latent measured from its direction-signed probes by the
##            ladder of .med_measure() (congeneric -> tau -> single);
##   module = a latent measured from its gene tones by the same ladder;
##   system = exactly as before (its module tones), untouched.
## A unit with fewer than three indicators is a single indicator at
## `single_rel`, as .med_measure() already rules - a gene with ONE directed
## probe included: it is a gene unit at `single_rel` (ruling of 6 Dec 2026).
## The system keeps its registered measurement: module tones built from
## probes (modules with min_module_probes or more), so its indicators are
## not the module units, which are measured from gene tones.
##
## Tests. Every unit goes through .mm_core_v(), so the corrected moments and
## the errors-in-variables Freedman-Lane statistic are the engine's. The
## units of a run share two permutation streams (one for the mediator
## equations, one for the outcome equation); .lv_stream_fl() recomputes the
## statistic of .med_fl() on a given stream (tested identical).
##
## Correction across units: the permutation maximum of Boca, Sinha, Cross,
## Moore and Sampson (2014, Bioinformatics 30:214; Algorithm 4). Per unit the
## statistic is the product of the two path correlations; under permutation
## the WEAKER path of the unit is permuted and the stronger one is held at
## its observed value; the reference distribution is the maximum over the
## units of the family. dmsa's paths are errors-in-variables t statistics;
## each is expressed as a partial correlation r = t / sqrt(t^2 + df) and the
## rule is applied as published. Family = the units of the system at one
## level (as dmsa_levels()); the tree-wide p takes the maximum over all
## units of all levels. The rule has no proof of error control; Sampson et
## al. (2018, Bioinformatics 34:2418) measured it at .06-.08 for a nominal
## .05 when many units carry one true path. Each unit also keeps its own
## uncorrected joint-significance p.
## ---------------------------------------------------------------------------

## the permutation index stream of .med_fl(): free, within blocks, exchange
## of equal-size blocks, strata - the same draws in the same order
.lv_perms <- function(n, B, blocks = NULL, block_mode = "within", strata = NULL) {
  rows <- if (is.null(blocks)) list(seq_len(n)) else split(seq_len(n), blocks)
  if (is.null(blocks) && !is.null(strata)) rows <- split(seq_len(n), as.character(strata))
  grp <- if (block_mode == "exchange") {
    key <- lengths(rows)
    if (!is.null(strata)) {
      sv <- as.character(strata)
      bs <- vapply(rows, function(i) {
        u <- unique(sv[i])
        if (length(u) != 1L) stop("a permutation block spans more than one stratum", call. = FALSE)
        u }, character(1))
      key <- paste(key, bs)
    }
    split(seq_along(rows), key)
  } else NULL
  lapply(seq_len(B), function(bb) {
    ix <- integer(n)
    if (block_mode == "exchange" && !is.null(blocks)) {
      for (st in grp) ix[unlist(rows[st], use.names = FALSE)] <-
        unlist(rows[st[sample.int(length(st))]], use.names = FALSE)
    } else {
      for (rw in rows) ix[rw] <- rw[sample.int(length(rw))]
    }
    ix })
}

## the statistic of .med_fl() for one term, observed and under every
## permutation of an EXTERNAL stream; also returns the permuted statistics.
## `perms` is the list of .lv_perms() or the same indices as an n x B matrix;
## perms = NULL gives the observed statistic alone (p = NA), for the paths
## no product of a level needs.
## The observed statistic is computed with the expressions of .med_fl(); the
## permuted ones are the same quantities in matrix form, all permutations of
## a slice at once. With g = row j of Sxx^-1, h = Xc g and c = g' (So - Sxx) b,
## the HC variance of term j is V[j, j] = sum_i (h_i e_i + c)^2 / (n - 1)^2.
## A permutation leaves the mean of the residuals unchanged, so the permuted
## outcome is centred once. Agreement with a one-at-a-time loop is to
## rounding error (tested).
.lv_stream_fl <- function(D, S, Sobs, xn, yn, term, n, perms, pivot = "hc", lost = 0L) {
  Sraw <- if (is.null(Sobs)) S else Sobs
  Sxx <- S[xn, xn, drop = FALSE]
  Sxxi <- tryCatch(solve(Sxx), error = function(e)
    solve(Sxx + diag(1e-6 * mean(diag(Sxx)), nrow(Sxx))))
  So <- Sraw[xn, xn, drop = FALSE]
  A <- Sxxi %*% So %*% Sxxi
  Ofs <- So - Sxx
  kk <- length(xn) + 1L
  j <- match(term, xn)
  Xc <- D[, xn, drop = FALSE]
  y <- D[, yn]
  hom <- pivot == "homoscedastic"
  ## observed
  Sxy <- as.numeric(crossprod(Xc, y)) / (n - 1)
  bo <- as.numeric(Sxxi %*% Sxy)
  if (hom) {
    s2 <- as.numeric(sum(y^2) / (n - 1)) - 2 * sum(bo * Sxy) + as.numeric(crossprod(bo, So %*% bo))
    if (!is.finite(s2) || s2 <= 0) s2 <- 1e-12
    seo <- sqrt(s2 * A[j, j] / (n - kk))
  } else {
    e <- as.numeric(y - Xc %*% bo)
    Sc <- Xc * e + matrix(as.numeric(Ofs %*% bo), n, length(xn), byrow = TRUE)
    V <- Sxxi %*% crossprod(Sc) %*% Sxxi / (n - 1)^2
    seo <- sqrt(if (!is.finite(V[j, j]) || V[j, j] <= 0) 1e-12 else V[j, j])
  }
  if (lost > 0L) seo <- seo * .med_lost(n, kk, lost)         # as .med_fl()
  tobs <- bo[j] / seo
  if (is.null(perms))
    return(list(t = tobs, p = NA_real_, b = bo[j], se = seo, degenerate = 0L, tn = NULL, df = n - kk - lost))
  red <- setdiff(xn, term)
  fit <- if (length(red)) {
    rf <- .med_reg(Sraw, red, yn, n)
    as.numeric(D[, red, drop = FALSE] %*% rf$b)
  } else rep(0, n)
  r <- y - fit
  PM <- if (is.matrix(perms)) perms else matrix(unlist(perms, use.names = FALSE), nrow = n)
  B <- ncol(PM); tn <- numeric(B); bad <- 0L
  fc <- fit - mean(fit); rc <- r - mean(r)
  Xf <- cbind(Xc, fc)
  xf <- as.numeric(crossprod(Xc, fc)); ssq <- sum(fc^2) + sum(rc^2)
  if (!hom) {
    gl <- Sxxi[j, ]; gr <- Sxxi[, j]
    hl <- as.numeric(Xc %*% gl); hr <- as.numeric(Xc %*% gr); hh <- hl * hr
    cl <- as.numeric(gl %*% Ofs); cr <- as.numeric(Ofs %*% gr)
  }
  step <- max(1L, as.integer(2e5 %/% n))                    # a slice of about 1.6 MB: few large allocations
  for (s0 in seq.int(1L, B, by = step)) {
    s1 <- min(B, s0 + step - 1L)
    RP <- rc[if (s0 == 1L && s1 == B) PM else PM[, s0:s1, drop = FALSE]]   # the permuted residuals, n x slice
    dim(RP) <- c(n, s1 - s0 + 1L)
    G <- crossprod(Xf, RP)                                  # rows 1..k: Xc' r(pi); last row: fit' r(pi)
    SXY <- (G[-nrow(G), , drop = FALSE] + xf) / (n - 1)
    BM <- Sxxi %*% SXY
    if (hom) {
      vy <- (ssq + 2 * G[nrow(G), ]) / (n - 1)              # sum of squares of fit + r(pi), centred
      s2 <- vy - 2 * colSums(BM * SXY) + colSums(BM * (So %*% BM))
      bd <- !is.finite(s2) | s2 <= 0
      s2[bd] <- 1e-12
      se <- sqrt(s2 * A[j, j] / (n - kk))
    } else {
      RP <- RP - Xf %*% rbind(BM, -1)                       # the residuals e of every permutation
      a1 <- as.numeric(cl %*% BM); a2 <- as.numeric(crossprod(cr, BM))
      v <- (as.numeric(crossprod(hh, RP^2)) + a2 * as.numeric(crossprod(hl, RP)) +
              a1 * as.numeric(crossprod(hr, RP)) + n * a1 * a2) / (n - 1)^2
      bd <- !is.finite(v) | v <= 0
      v[bd] <- 1e-12
      se <- sqrt(v)
    }
    bad <- bad + sum(bd)
    tn[s0:s1] <- BM[j, ] / se
  }
  list(t = tobs, p = (1 + sum(abs(tn) >= abs(tobs))) / (B + 1),
       b = bo[j], se = seo, degenerate = bad, tn = tn, df = n - kk - lost)
}

## the units of one system below the system level, each with its measurement
.lv_units <- function(st, s, levels, measurement, single_rel, composite = FALSE) {
  mp <- st$mp; cas <- st$cas; ME <- st$ME; n <- nrow(ME)
  sm <- mp[mp$system_id == st$sysid[[s]], , drop = FALSE]
  gm <- unique(cas[cas$system_short == s, c("module_id", "module", "gene"), drop = FALSE])
  sm$module_id <- gm$module_id[match(sm$gene, gm$gene)]
  sm$col <- ifelse(sm$probe %in% colnames(ME), sm$probe,
                   ifelse(sm$column %in% colnames(ME), sm$column, NA_character_))
  sm <- sm[!is.na(sm$col) & !is.na(sm$module_id), , drop = FALSE]
  cols <- unique(sm$col)
  cols <- cols[colSums(is.na(ME[, cols, drop = FALSE])) == 0]
  sm <- sm[sm$col %in% cols, , drop = FALSE]
  if (!length(cols)) return(list())
  ## probes under the measurement rule, then to unit variance
  P <- vapply(cols, function(cc) {
    v <- .hier_resid(ME[, cc], st$chipv, st$CVres); sdv <- stats::sd(v)
    if (is.finite(sdv) && sdv > 0) v / sdv else rep(NA_real_, n) }, numeric(n))
  colnames(P) <- cols
  okc <- colSums(is.na(P)) == 0
  P <- P[, okc, drop = FALSE]; sm <- sm[sm$col %in% colnames(P), , drop = FALSE]
  ladder <- function(Z, label) {
    ms <- if (composite) .med_measure(Z, "single", label = label, single_rel = single_rel) else
      .med_measure(Z, measurement, label = label, single_rel = single_rel)
    ms$role <- if (composite) sprintf("O(rel %.2f)", ms$omega) else sprintf("L(%s, %s)", ms$model, .rel_text(ms$omega, .score_rel(ms)))
    ms }
  out <- list()
  ## `ind`: the unit's indicators, kept so that a named unit can be measured
  ## again inside a bootstrap resample (.lv_remeasure)
  add <- function(level, unit, name, module, n_ind, ms, ind) {
    ms$kind <- level
    out[[length(out) + 1L]] <<- list(level = level, unit = unit, name = name, module = module, n_ind = n_ind, meas = ms, ind = ind)
  }
  ## gene tones: a gene's probes that carry a direction, each signed by it
  dd <- suppressWarnings(as.numeric(sm$best_direction))
  smd <- sm[is.finite(dd) & dd != 0, , drop = FALSE]; smd$d <- sign(dd[is.finite(dd) & dd != 0])
  smd <- smd[!duplicated(paste(smd$col, smd$gene)), , drop = FALSE]
  genes <- unique(smd$gene); gtone <- list(); gmeas <- list(); gind <- list()
  for (g in genes) {
    k <- smd$gene == g
    Z <- sweep(P[, smd$col[k], drop = FALSE], 2, smd$d[k], `*`)
    ms <- tryCatch(ladder(Z, g), error = function(e) NULL)
    if (is.null(ms)) next
    ## the tone a one-probe gene hands to its module stays the signed probe
    ## itself, as in 0.99.32, so that the module rows do not move by rounding
    gmeas[[g]] <- ms; gtone[[g]] <- if (ncol(Z) >= 2L) as.numeric(ms$f) else as.numeric(Z[, 1L]); gind[[g]] <- Z
  }
  gmod <- stats::setNames(gm$module_id[match(names(gtone), gm$gene)], names(gtone))
  mname <- function(md) { v <- gm$module[match(md, gm$module_id)]; if (is.na(v)) as.character(md) else as.character(v) }
  if ("module" %in% levels) for (md in unique(stats::na.omit(gmod))) {
    gs <- names(gmod)[!is.na(gmod) & gmod == md]
    G <- do.call(cbind, lapply(gtone[gs], function(v) v / stats::sd(v))); colnames(G) <- gs
    ms <- tryCatch(ladder(G, as.character(md)), error = function(e) NULL)
    if (!is.null(ms)) add("module", as.character(md), mname(md), as.character(md), ncol(G), ms, G)
  }
  if ("gene" %in% levels) for (g in names(gmeas))
    add("gene", g, g, as.character(gmod[[g]]), gmeas[[g]]$p, gmeas[[g]], gind[[g]])
  if ("probe" %in% levels) {
    pid <- sm$probe[match(colnames(P), sm$col)]
    pg <- tapply(sm$gene, sm$col, function(z) paste(unique(z), collapse = "/"))
    pm <- sm$module_id[match(colnames(P), sm$col)]
    for (jj in seq_len(ncol(P))) {
      f <- P[, jj] - mean(P[, jj])
      add("probe", pid[jj], sprintf("%s (%s)", pid[jj], pg[[colnames(P)[jj]]]), as.character(pm[jj]), 1L,
          list(f = f, V = 0, role = "O", model = "probe", omega = NA_real_, p = 1L, determinacy = NA_real_, notes = character()),
          P[, jj, drop = FALSE])
    }
  }
  out
}

## a unit measured again on the rows `ix` (a bootstrap resample), as it was
## measured on the full sample: the probe observed, a gene or module by its
## rung (`rung` fixed) or by the whole ladder (`rung = NULL`)
.lv_remeasure <- function(u, ix, measurement, single_rel, composite = FALSE, rung = NULL, from = NULL, to = NULL) {
  Z <- u$ind[ix, , drop = FALSE]
  if (!is.null(to)) Z <- .chip_redo(Z, from, to)
  if (u$level == "probe") {
    f <- as.numeric(Z)
    return(list(f = f - mean(f), V = 0, role = "O", model = "probe", omega = NA_real_, p = 1L,
                determinacy = NA_real_, notes = character(), kind = "probe"))
  }
  ms <- .med_measure(Z, if (composite) "single" else if (is.null(rung)) measurement else rung,
                     label = u$unit, single_rel = single_rel)
  ms$kind <- u$level
  ms
}

## Boca et al. (2014) Algorithm 4 for one product of two paths.
## ra, rb: observed path correlations per unit; RA, RB: B x U permuted ones;
## fam: list of unit-index vectors (the families). Returns one adjusted p per
## family for every unit in it (NA elsewhere).
## rule = "weaker" is Algorithm 4 of the paper (the weaker path permuted);
## rule = "both" is Algorithm S2 of its supplement, the authors' more
## conservative alternative for path statistics whose null distributions
## differ: per unit the LARGER of the two permuted products.
.lv_boca <- function(ra, rb, RA, RB, fam, rule = c("weaker", "both")) {
  rule <- match.arg(rule)
  S <- abs(ra * rb); inA <- abs(ra) < abs(rb); B <- nrow(RA)
  SP <- vapply(seq_along(S), function(u) if (is.na(S[u])) rep(NA_real_, B) else
    if (rule == "both") pmax(abs(RA[, u] * rb[u]), abs(ra[u] * RB[, u])) else
    if (inA[u]) abs(RA[, u] * rb[u]) else abs(ra[u] * RB[, u]), numeric(B))
  SP <- matrix(SP, nrow = B)
  lapply(fam, function(f) {
    p <- rep(NA_real_, length(S)); f <- f[!is.na(S[f])]
    if (!length(f)) return(p)
    mx <- apply(SP[, f, drop = FALSE], 1L, max)
    p[f] <- vapply(S[f], function(sv) (1 + sum(mx >= sv)) / (B + 1), numeric(1))
    p })
}

## the two path names of every product the core reports for one (x, m) pair
.lv_products <- function(core, x, m, w, w_on) {
  ak <- function(tm, mj) paste0("a[", tm, if (length(m) > 1L) paste0("->", mj) else "", "]")
  out <- list()
  for (nm in names(core$indices)) {
    ix <- core$indices[[nm]]
    if (!is.null(ix$parts)) { out[[nm]] <- list(effect = nm, parts = list(ix$parts)); next }
    xi <- ix$pair[1]; mj <- ix$pair[2]                     # dual stage: three products
    out[[nm]] <- list(effect = nm, parts = list(
      I_a = c(ak(paste0(xi, ":", w), mj), paste0("b[", mj, "]")),
      I_b = c(ak(xi, mj), paste0("b[", mj, ":", w, "]")),
      I_ab = c(ak(paste0(xi, ":", w), mj), paste0("b[", mj, ":", w, "]"))))
  }
  out
}

## the hierarchy of one system standing in one role
.lv_run <- function(st, s, meas, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn, B, blocks, bmode,
                    stratav, conditional_at, alpha_ssc, pivot, thm, levels, measurement, single_rel,
                    composite = FALSE, units = NULL, rule = "weaker", confirm = NULL) {
  ord <- c("system", "module", "gene", "probe")
  U <- .lv_units(st, s, setdiff(levels, "system"), measurement, single_rel, composite = composite)
  if ("system" %in% levels)
    U <- c(list(list(level = "system", unit = s, name = s, module = NA_character_, n_ind = meas[[s]]$p, meas = meas[[s]])), U)
  named <- function(u, nm) u$level != "system" && (u$unit %in% nm || u$name %in% nm)
  if (!is.null(units)) U <- U[vapply(U, function(u) u$level == "system" || named(u, c(units, confirm)), logical(1))]
  if (!length(U)) return(NULL)
  n_sys_ind <- meas[[s]]$p
  n <- st$n
  as_mat <- function(p) matrix(unlist(p, use.names = FALSE), nrow = n)
  perms_a <- as_mat(.lv_perms(n, B, blocks, bmode, stratav))   # the mediator equations
  perms_b <- as_mat(.lv_perms(n, B, blocks, bmode, stratav))   # the outcome equation
  ## only the paths that enter a product are permuted: x and x:w in a
  ## mediator equation, m and m:w in the outcome equation
  need_a <- c(x, if (!is.null(w)) paste0(x, ":", w)); need_b <- c(m, if (!is.null(w)) paste0(m, ":", w))
  hook <- function(D, S, Sobs, xn, yn, tm, nn) {
    isy <- identical(yn, y)
    .lv_stream_fl(D, S, Sobs, xn, yn, tm, nn,
                  if (!(tm %in% (if (isy) need_b else need_a))) NULL else if (isy) perms_b else perms_a, pivot, lost = if (is.null(st$within)) 0L else st$within$lost)
  }
  res <- lapply(U, function(u) {
    mu <- meas; mu[[s]] <- u$meas
    tryCatch(.mm_core_v(mu, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn, B, blocks, bmode,
                        conditional_at, alpha_ssc, pivot = pivot, strata = stratav,
                        theta_mm = if (u$level == "system") thm else NULL, fl_hook = hook, within = st$within),
             error = function(e) NULL) })
  ok <- !vapply(res, is.null, logical(1))
  if (!any(ok)) return(NULL)
  lev <- vapply(U, function(u) u$level, character(1))
  fam <- lapply(split(seq_along(U), factor(lev, levels = intersect(ord, unique(lev)))), function(f) f[ok[f]])
  tree <- list(which(ok))
  prods <- .lv_products(res[[which(ok)[1L]]], x, m, w, w_on)
  r_of <- function(p) p$t / sqrt(p$t^2 + p$df)
  rows <- list()
  for (pr in prods) {
    PL <- list(); PT <- list()                              # per product: level p, tree p
    for (k in seq_along(pr$parts)) {
      pa <- pr$parts[[k]][1]; pb <- pr$parts[[k]][2]
      ra <- vapply(seq_along(U), function(i) if (ok[i]) r_of(res[[i]]$paths[[pa]]) else NA_real_, numeric(1))
      rb <- vapply(seq_along(U), function(i) if (ok[i]) r_of(res[[i]]$paths[[pb]]) else NA_real_, numeric(1))
      rperm <- function(pn) vapply(seq_along(U), function(i) if (ok[i]) { p <- res[[i]]$paths[[pn]]; p$tn / sqrt(p$tn^2 + p$df) } else rep(NA_real_, B), numeric(B))
      RA <- matrix(rperm(pa), nrow = B); RB <- matrix(rperm(pb), nrow = B)
      pl <- .lv_boca(ra, rb, RA, RB, fam, rule); PL[[k]] <- Reduce(function(a, b) ifelse(is.na(a), b, a), pl)
      PT[[k]] <- .lv_boca(ra, rb, RA, RB, tree, rule)[[1L]]
    }
    comb <- function(PX) if (length(PX) == 1L) PX[[1L]] else
      vapply(seq_along(U), function(i) { v <- vapply(PX, function(p) p[i], numeric(1)); if (anyNA(v)) NA_real_ else min(stats::p.adjust(v, "holm")) }, numeric(1))
    p_level <- comb(PL); p_tree <- comb(PT)
    single <- length(pr$parts) == 1L
    rows[[pr$effect]] <- do.call(rbind, lapply(seq_along(U), function(i) {
      u <- U[[i]]; cc <- res[[i]]
      g <- function(pn, f) if (ok[i] && single) cc$paths[[pn]][[f]] else NA_real_
      data.frame(level = u$level, unit = u$unit, name = u$name, module = u$module, indicators = u$n_ind,
                 rung = u$meas$model, omega = if (is.null(u$meas$omega)) NA_real_ else u$meas$omega,
                 reliability = .score_rel(u$meas),
                 effect = pr$effect,
                 a = g(pr$parts[[1L]][1], "b"), p_a = g(pr$parts[[1L]][1], "p"),
                 b = g(pr$parts[[1L]][2], "b"), p_b = g(pr$parts[[1L]][2], "p"),
                 estimate = if (ok[i]) cc$indices[[pr$effect]]$est else NA_real_,
                 p_unit = if (ok[i]) cc$indices[[pr$effect]]$p_js else NA_real_,
                 p_level = p_level[i], p_tree = p_tree[i], stringsAsFactors = FALSE)
    }))
  }
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  tab <- tab[order(match(tab$effect, names(prods)), match(tab$level, ord), tab$p_unit), , drop = FALSE]; rownames(tab) <- NULL
  fams <- vapply(fam, length, integer(1))
  list(table = tab, system = s, B = B,
       families = fams, units_failed = sum(!ok),
       ## the units named for confirmation, with their indicators (dmsa_modmed() uses and then drops them)
       confirm_units = if (length(confirm)) U[ok & vapply(U, named, logical(1), nm = confirm)] else NULL,
       confirm_found = if (length(confirm)) confirm[vapply(confirm, function(nm) any(ok & vapply(U, named, logical(1), nm = nm)), logical(1))] else NULL,
       system_measured_from = sprintf("the system is measured from %d module tone(s) built from probes (the registered rule)%s",
                                      n_sys_ind, if ("module" %in% names(fams)) sprintf("; the module level tests %d module(s), each measured from its gene tones", fams[["module"]]) else ""),
       correction = sprintf("Boca et al. (2014) permutation maximum on the product of the two path correlations (%s); family = the units of the system at one level; p_tree = all units of all levels",
                            if (rule == "both") "Algorithm S2 of the supplement: the larger of the two permuted products" else "Algorithm 4: the weaker path permuted"),
       notes = unique(unlist(lapply(U[lev %in% c("module", "gene")], function(u) u$meas$notes))))
}

## the console lines of the levels, shared by print.dmsa_modmed() and print.dmsa_mediate()
.lv_print <- function(x) {
  if (is.null(x$levels)) return(invisible(NULL))
  for (s in names(x$levels)) { lv <- x$levels[[s]]; tb <- lv$table
    cat(sprintf("  levels of %s (role %s; %s; B = %d):\n", s, attr(x$levels, "role"),
                paste(sprintf("%d %s%s", lv$families, names(lv$families), ifelse(lv$families == 1L, "", "s")), collapse = ", "), lv$B))
    for (ef in unique(tb$effect)) for (lvl in names(lv$families)) { r <- tb[tb$effect == ef & tb$level == lvl, , drop = FALSE]; r <- r[order(r$p_level, r$p_unit), , drop = FALSE]
      if (!nrow(r) || lvl == "system") next
      cat(sprintf("    %-4s %-6s named at .05 within the level: %d of %d; best %s (est %+.4f, p %.4f, level p %.4f, tree p %.4f)\n", ef, lvl,
                  sum(r$p_level <= .05, na.rm = TRUE), nrow(r), r$name[1], r$estimate[1], r$p_unit[1], r$p_level[1], r$p_tree[1])) }
    cat("    correction: permutation maximum of Boca et al. (2014); the full table is in $levels\n")
    if (!is.null(lv$system_measured_from)) cat("    ", lv$system_measured_from, "\n", sep = "")
    cf <- lv$confirm
    if (!is.null(cf)) {
      cat(sprintf("    confirmed unit(s): %s%s%s\n", paste(cf$units, collapse = ", "),
                  if (!is.null(cf$intervals)) sprintf("; bootstrap intervals from %d resamples", cf$draws) else "; no bootstrap (boot = 0)",
                  if (!is.null(cf$sensitivities)) sprintf("; battery: %s", paste(unique(cf$sensitivities$model), collapse = ", ")) else "; no battery (sensitivities not asked)"))
      if (!is.null(cf$intervals)) { ci <- cf$intervals[grepl(if (is.null(x$w)) "^IE" else "^(IE|dtheta)", cf$intervals$quantity), , drop = FALSE]
        for (i in seq_len(nrow(ci))) cat(sprintf("      %-6s %-14s %-10s %+.4f  95%% interval [%+.4f, %+.4f]\n", ci$level[i], ci$unit[i], ci$quantity[i], ci$estimate[i], ci$lower[i], ci$upper[i])) }
      .logit_print(cf)
    }
  }
  invisible(NULL)
}
