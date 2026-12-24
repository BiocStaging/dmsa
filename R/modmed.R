## ---------------------------------------------------------------------------
## dmsa_modmed(): general moderated mediation over any mix of OBSERVED and
## LATENT roles (X, M, W, Y each a methylation system or a data column),
## with the moderator on the a-path, the b-path or both (dual stage), an
## optional latent outcome, an optional curvilinear safeguard, and a
## full-pipeline family-cluster bootstrap with the measurement rung held
## fixed. Built ONLY on the shipped engine's primitives (.med_measure,
## .med_moments, .med_reg, .med_fl, .med_collin, .ri_reml/.ri_transform):
## nothing in mediate.R changes, and with every role a system, w_on = "a"
## and quadratic = FALSE the numbers are those of dmsa_mediate() model 7
## (tested).
## ---------------------------------------------------------------------------

## corrected moments with SQUARES allowed (MATH 1.6). Identical to
## .med_moments() when no product is a square; used only when quadratic = TRUE.
.mm_moments_sq <- function(D, voffset, products, n, alpha = 0, kappa = 1) {
  k <- ncol(D); nm <- colnames(D)
  Sobs <- crossprod(D) / (n - 1)
  O <- matrix(0, k, k, dimnames = list(nm, nm))
  V <- stats::setNames(numeric(k), nm); V[names(voffset)] <- voffset
  sig <- function(a, b) Sobs[a, b] - if (a == b) V[[a]] else 0
  for (a in names(voffset)) O[a, a] <- voffset[[a]]
  for (pn in names(products)) {
    ab <- products[[pn]]; a <- ab[1]; b <- ab[2]
    O[pn, pn] <- if (a == b) 4 * sig(a, a) * V[[a]] + 2 * V[[a]]^2 else
      sig(a, a) * V[[b]] + V[[a]] * sig(b, b) + V[[a]] * V[[b]]
    for (qn in setdiff(names(products), pn)) {
      cd <- products[[qn]]
      if (a == b && cd[1] == cd[2]) next               # two squares: unbiased
      if (a == b) {                                     # square vs product
        if (a %in% cd) { oth <- setdiff(cd, a)
          O[pn, qn] <- O[qn, pn] <- 2 * sig(a, oth) * V[[a]] }
      } else if (cd[1] == cd[2]) {
        next                                            # handled from the square's side
      } else {
        shared <- intersect(ab, cd)
        if (length(shared) == 1L) { oth <- c(setdiff(ab, shared), setdiff(cd, shared))
          O[pn, qn] <- O[qn, pn] <- sig(oth[1], oth[2]) * V[[shared]] }
      }
    }
  }
  if (length(products) && (kappa != 1 || !is.null(attr(kappa, "own")))) O <- .med_kappa(O, names(products), kappa)   # 0.99.39, as .med_moments()
  tf <- 1 - alpha / (n - 1); shrink <- 1
  repeat {
    Sstar <- Sobs - (tf * shrink) * O
    ev <- eigen(Sstar, symmetric = TRUE, only.values = TRUE)$values
    ok_pd <- min(ev) > 1e-6 * max(ev)
    ok_cond <- ok_pd && { evR <- eigen(stats::cov2cor(Sstar), symmetric = TRUE, only.values = TRUE)$values
      min(evR) > 0 && max(evR) / min(evR) <= 1e3 }
    if (ok_cond || shrink < 1e-3) break
    shrink <- shrink * 0.9
  }
  list(S = Sstar, Sobs = Sobs, O = O, shrink = shrink * tf, lambda_triggered = shrink < 1)
}

## module tones for one system: the same steps as dmsa_mediate() (probe
## universe and directions from the analysed map, module membership from
## the cascade, aligned scores, chip quasi-demeaning, composition
## residualisation) - kept as a helper here so that mediate.R is untouched.
.mm_tones <- function(s, ME, mp, cas, sysid, pol_tab, min_module_probes,
                      module_weights, chipv, CVres) {
  sm <- mp[mp$system_id == sysid[[s]], , drop = FALSE]
  ps <- if (is.null(pol_tab)) NULL else {
    pp <- if ("system_id" %in% names(pol_tab))
      pol_tab[as.character(pol_tab$system_id) == sysid[[s]], , drop = FALSE] else pol_tab
    if (nrow(pp)) pp else NULL
  }
  gm <- unique(cas[cas$system_short == s, c("module_id", "module", "gene"), drop = FALSE])
  sm$module_id <- gm$module_id[match(sm$gene, gm$gene)]
  sm$module <- gm$module[match(sm$gene, gm$gene)]
  sm$col <- ifelse(sm$probe %in% colnames(ME), sm$probe,
                   ifelse(sm$column %in% colnames(ME), sm$column, NA_character_))
  sm <- sm[!is.na(sm$col) & !is.na(sm$module_id) & !duplicated(sm$col), , drop = FALSE]
  tl <- list(); np <- integer(); cov_rows <- list()
  for (md in unique(gm$module_id)) {
    cm <- sm[sm$module_id == md, , drop = FALSE]
    lab <- gm$module[match(md, gm$module_id)]
    if (nrow(cm) < min_module_probes) {
      cov_rows[[md]] <- data.frame(system = s, module = lab, probes = nrow(cm), used = FALSE); next }
    al <- if (is.null(ps)) NULL else tryCatch(suppressMessages(suppressWarnings(
      dmsa_align(data.frame(cpg = cm$probe, d = cm$best_direction, p_plus = cm$p_plus),
                 genes = cm$gene, level = "system", polarity = ps, missing_polarity = "drop"))),
      error = function(e) NULL)
    sc <- if (is.null(al) || sum(al$usable) < min_module_probes) NULL else
      tryCatch(suppressWarnings(dmsa_scores(ME[, cm$col[match(al$probe, cm$probe)], drop = FALSE],
                                            al, flavours = "aligned")$aligned), error = function(e) NULL)
    if (!is.null(sc)) { tl[[lab]] <- sc; np <- c(np, nrow(cm)) }
    cov_rows[[md]] <- data.frame(system = s, module = lab, probes = nrow(cm), used = !is.null(sc))
  }
  if (length(tl) < 1L)
    stop("system '", s, "' has no usable module tone at ", min_module_probes, "+ probes", call. = FALSE)
  TT <- do.call(cbind, tl)
  mw <- switch(module_weights, equal = NULL, probes = np, sqrt_probes = sqrt(np))
  pre <- if (is.null(chipv)) NULL else TT                    # before the chip step, for .chip_check()
  if (.chip_is_fixed(chipv)) TT <- .chip_columns(TT, chipv)
  else if (!is.null(chipv)) {
    nc <- as.numeric(table(chipv)); names(nc) <- levels(chipv)
    gi <- as.character(chipv); X0 <- matrix(1, nrow(TT), 1)
    for (j in seq_len(ncol(TT))) {
      gam <- tryCatch(.ri_reml(TT[, j], X0, chipv), error = function(e) 0)
      if (gam > 0) TT[, j] <- as.numeric(.ri_transform(TT[, j, drop = FALSE], chipv, nc, gi, gam))
    }
  }
  if (!is.null(CVres)) { qrc <- qr(CVres); TT <- apply(TT, 2, function(v) qr.resid(qrc, v)) }
  attr(TT, "mod_w") <- mw
  list(tones = TT, coverage = do.call(rbind, cov_rows), pre = pre)
}

## one measured role: list(f, V, role, model, omega, ...) in the engine's
## unit-latent-variance metric
.mm_measure_role <- function(nm, spec, tones, dat2, measurement, single_rel, composite_rel, n, rung = NULL) {
  if (spec$kind == "system") {
    TT <- tones[[nm]]
    if (spec$role == "composite") {
      ms <- .med_measure(TT, "single", label = nm, single_rel = composite_rel[[nm]], mod_w = attr(TT, "mod_w"))
      ms$role <- sprintf("O(rel %.2f)", composite_rel[[nm]])
    } else {
      ms <- .med_measure(TT, if (is.null(rung)) measurement else rung, label = nm, single_rel = single_rel, mod_w = attr(TT, "mod_w"))
      ms$role <- sprintf("L(%s, %s)", ms$model, .rel_text(ms$omega, .score_rel(ms)))
    }
    ms$kind <- "system"; ms
  } else {
    v <- as.numeric(dat2[[nm]]); f <- v - mean(v)
    if (spec$role == "composite") {
      rel <- composite_rel[[nm]]; s2 <- rel * stats::var(f)
      list(f = f / sqrt(s2), V = (1 - rel) / rel, role = sprintf("O(rel %.2f)", rel), model = "column", omega = rel, p = 1L, determinacy = NA_real_, notes = character(), kind = "column")
    } else list(f = f, V = 0, role = "O", model = "column", omega = NA_real_, p = 1L, determinacy = NA_real_, notes = character(), kind = "column")
  }
}

## structural stage: the general O/L core (MATH sections 1-4)
.mm_core <- function(meas, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn,
                     B, blocks, block_mode, conditional_at, alpha_ssc, pivot = "hc", strata = NULL) {
  n <- length(meas[[y]]$f)
  nm <- c(x, m, if (!is.null(w)) w, y)
  Fs <- vapply(nm, function(v) meas[[v]]$f - mean(meas[[v]]$f), numeric(n)); colnames(Fs) <- nm
  voff <- vapply(nm, function(v) meas[[v]]$V, numeric(1)); names(voff) <- nm
  voff <- voff[voff > 0]
  prods <- list(); D <- Fs
  addcol <- function(D, v, pn) { D <- cbind(D, v); colnames(D)[ncol(D)] <- pn; D }
  if (!is.null(w)) {
    if (w_on %in% c("a", "both") || direct_moderation) {
      pn <- paste0(x, ":", w); D <- addcol(D, Fs[, x] * Fs[, w], pn); prods[[pn]] <- c(x, w) }
    if (w_on %in% c("b", "both")) {
      pn <- paste0(m, ":", w); D <- addcol(D, Fs[, m] * Fs[, w], pn); prods[[pn]] <- c(m, w) }
  }
  if (quadratic) for (v in unique(c(x, w, m))) {
    pn <- paste0(v, "^2"); D <- addcol(D, Fs[, v]^2, pn); prods[[pn]] <- c(v, v) }
  if (!is.null(covM)) { C <- scale(as.matrix(covM), scale = FALSE); D <- cbind(D, C)
    colnames(D)[seq(ncol(D) - ncol(C) + 1, ncol(D))] <- covn }
  D <- scale(D, scale = FALSE)
  mm <- if (quadratic) .mm_moments_sq(D, voffset = voff, products = prods, n = n, alpha = alpha_ssc) else
    .med_moments(D, voffset = voff, products = prods, n = n, alpha = alpha_ssc)
  Vof <- function(v) if (v %in% names(voff)) voff[[v]] else 0
  xw <- if (!is.null(w)) paste0(x, ":", w) else character(); mw_ <- if (!is.null(w)) paste0(m, ":", w) else character()
  a_terms <- c(x, if (!is.null(w)) w, if (w_on %in% c("a", "both")) xw)
  y_terms <- c(m, x, if (!is.null(w)) w, if (w_on %in% c("b", "both")) mw_, if (direct_moderation) xw)
  sq_m <- if (quadratic) paste0(unique(c(x, w)), "^2") else character()
  sq_y <- if (quadratic) paste0(unique(c(m, x, w)), "^2") else character()
  mx <- c(a_terms, sq_m, covn); yx <- c(y_terms, sq_y, covn)
  ## the same call order as dmsa_mediate(): a-terms, b[m], the direct terms
  paths <- list()
  for (tm in a_terms) paths[[paste0("a[", tm, "]")]] <-
    .med_fl(D, mm$S, mx, m, tm, n, B, blocks, Vy = Vof(m), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  paths[[paste0("b[", m, "]")]] <-
    .med_fl(D, mm$S, yx, y, m, n, B, blocks, Vy = Vof(y), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  for (tm in c(x, if (!is.null(w)) w)) paths[[paste0("c'[", tm, "]")]] <-
    .med_fl(D, mm$S, yx, y, tm, n, B, blocks, Vy = Vof(y), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  if (w_on %in% c("b", "both")) paths[[paste0("b[", mw_, "]")]] <-
    .med_fl(D, mm$S, yx, y, mw_, n, B, blocks, Vy = Vof(y), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  if (direct_moderation) paths[[paste0("c'[", xw, "]")]] <-
    .med_fl(D, mm$S, yx, y, xw, n, B, blocks, Vy = Vof(y), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  if (quadratic) for (tm in sq_m) paths[[paste0("a[", tm, "]")]] <-
    .med_fl(D, mm$S, mx, m, tm, n, B, blocks, Vy = Vof(m), block_mode = block_mode, Sobs = mm$Sobs, pivot = pivot, strata = strata)
  g <- function(k) paths[[k]]$b; gp <- function(k) paths[[k]]$p
  a1 <- g(paste0("a[", x, "]")); b1 <- g(paste0("b[", m, "]"))
  a3 <- if (w_on %in% c("a", "both")) g(paste0("a[", xw, "]")) else 0
  b3 <- if (w_on %in% c("b", "both")) g(paste0("b[", mw_, "]")) else 0
  sdw <- if (!is.null(w)) sqrt(max(mm$S[w, w], 0)) else NA_real_
  theta <- function(Wsd) (a1 + a3 * Wsd * sdw) * (b1 + b3 * Wsd * sdw)
  cond <- if (!is.null(w)) data.frame(w_sd = conditional_at, indirect = theta(conditional_at)) else
    data.frame(w_sd = 0, indirect = a1 * b1)
  p_a1 <- gp(paste0("a[", x, "]")); p_b1 <- gp(paste0("b[", m, "]"))
  idx <- list(IE = list(est = a1 * b1, p_js = max(p_a1, p_b1), kind = "a1*b1 (indirect effect at W = 0)", parts = c(paste0("a[", x, "]"), paste0("b[", m, "]"))))
  if (!is.null(w)) {
    pa <- if (w_on %in% c("a", "both")) gp(paste0("a[", xw, "]")) else NA_real_
    pb <- if (w_on %in% c("b", "both")) gp(paste0("b[", mw_, "]")) else NA_real_
    if (w_on == "a") idx$IMM <- list(est = a3 * b1, p_js = max(pa, p_b1), kind = "index of moderated mediation a3*b1 (first stage)", parts = c(paste0("a[", xw, "]"), paste0("b[", m, "]")))
    if (w_on == "b") idx$IMM <- list(est = a1 * b3, p_js = max(pb, p_a1), kind = "index of moderated mediation a1*b3 (second stage)", parts = c(paste0("a[", x, "]"), paste0("b[", mw_, "]")))
    if (w_on == "both") {
      pj <- c(I_a = max(pa, p_b1), I_b = max(pb, p_a1), I_ab = max(pa, pb))
      ph <- stats::p.adjust(pj, "holm")
      idx$IMM <- list(est = theta(1) - theta(-1), p_js = min(ph),
                      products = c(I_a = a3 * b1, I_b = a1 * b3, I_ab = a3 * b3), p_products = pj, p_holm = ph,
                      kind = "dual stage: delta theta = theta(+1 SD) - theta(-1 SD); test = Holm union over the joint-significance p of I_a, I_b, I_ab")
    }
  }
  for (i in seq_along(idx)) if (is.null(idx[[i]]$p_holm)) idx[[i]]$p_holm <- idx[[i]]$p_js
  list(paths = paths, indices = idx, conditional = cond, moments = mm, n = n,
       terms = list(M_model = mx, Y_model = yx),
       collinearity = list(M_model = .med_collin(mm$S, mx), Y_model = .med_collin(mm$S, yx)),
       estimates = c(a1 = a1, a3 = a3, b1 = b1, b3 = b3, IE = a1 * b1, theta_lo = theta(-1), theta_hi = theta(1), dtheta = theta(1) - theta(-1)))
}

#' General moderated mediation over observed and latent roles
#'
#' The general form of \code{\link{dmsa_mediate}}: each of the predictor(s)
#' \code{x}, the mediator(s) \code{m}, the moderator \code{w} and the outcome
#' \code{y} is EITHER a methylation system (measured as a latent tone by the
#' ladder, or as a fixed-reliability composite) OR a column of \code{data}
#' (observed, or a fixed-reliability questionnaire composite). The moderator
#' can act on the a-path (Hayes model 7), the b-path (model 14) or both
#' (model 58, dual stage), with an optional direct-effect moderation (models
#' 8 / 15 / 59). \code{x} and \code{m} may be vectors: several predictors
#' and several PARALLEL mediators (one M-model per mediator, one Y-model),
#' every X_i -> M_j -> Y product tested by joint significance with Holm over
#' the products, and - with two or more latent mediators - the connected
#' measurement of the mediators (MATH 1.7, \code{theta_mm}). Estimation is
#' the corrected-moments (SAM / Croon) engine of \code{dmsa_mediate}: latent
#' products and, with \code{quadratic = TRUE}, squares receive their
#' fourth-moment offsets; inference is Freedman-Lane per path with the
#' errors-in-variables sandwich pivot and family-block exchange; the
#' dual-stage moderation is tested by the Holm union over the
#' joint-significance p of the three products. With every role a system,
#' \code{w_on = "a"} and \code{quadratic = FALSE} the numbers are exactly
#' those of \code{dmsa_mediate(model = "7")}.
#'
#' Measurement rule v1.2 (the package default since 0.99.14): every module
#' tone takes the chip step (\code{chip_effect}) and is residualised on \code{measure_covariates}
#' (the technical terms; \code{NULL} = \code{covariates}) PLUS the
#' \code{sex} column PLUS the array's global mean M-value, and sex and the
#' global mean also enter every equation as covariates. \code{sex = NULL} /
#' \code{global_mean = FALSE} switch the additions off; \code{$rule} says
#' which rule ran.
#'
#' @inheritParams dmsa_mediate
#' @param x,m,w,y Character: a system short name (see \code{dmsa_systems()})
#'   or a column of \code{data}. \code{x} and \code{m} may be vectors;
#'   \code{w = NULL} is plain mediation.
#' @param map \code{"auto"} (default) or \code{"cpgdirection"}: cpgdirection
#'   pair directions (the source is recorded on the output);
#'   \code{"alpha"} forces the bundled Alpha snapshot; a data.frame is a user
#'   map.
#' @param roles Optional named character vector over \code{c("x","m","w","y")}
#'   with values \code{"latent"} (a system measured by the ladder; the
#'   default for systems), \code{"composite"} (a system as a single-indicator
#'   composite, or a column, at the fixed reliability \code{composite_rel}),
#'   or \code{"observed"} (a column treated as error-free; the default for
#'   columns). A role applies to every variable of that letter.
#' @param composite_rel Reliability for \code{"composite"} roles: a single
#'   value or a vector named by role (\code{x}, \code{m}, ...). The
#'   registered choice for a methylation composite is .70.
#' @param w_on Where the moderator acts: \code{"a"} (first stage),
#'   \code{"b"} (second stage) or \code{"both"} (dual stage).
#' @param direct_moderation Add \code{x:w} to the Y-model (models 8/15/59).
#' @param quadratic Add \code{x^2}, \code{w^2} to the M-model and
#'   \code{m^2}, \code{x^2}, \code{w^2} to the Y-model, with their offsets.
#'   Gate v3: an omitted curvilinear main effect of the size of the paths
#'   produces a spurious interaction 55\% of the time; with the squares the
#'   level is nominal. An interaction claim should survive this.
#' @param sex the sex column (rule v1.2).
#' @param global_mean add the global mean M-value (over the
#'   \code{methylation} matrix, or over every cg-site column of \code{data}).
#'   When the probes of the analyzed systems make up 5\% or more of those
#'   columns the call warns, and the result carries the text as
#'   \code{$global_mean_note}: the term then removes part of the signal.
#' @param tissue the tissue the cpgdirection map is resolved for.
#' @param module_score \code{"majority"} (default since 0.99.17: the module's
#'   majority-direction probes, mean of the scaled M-values, signed by that
#'   direction) or
#'   \code{"aligned"} (the direction-weighted expected score, the default of
#'   0.99.12-16).
#' @param anchor an optional named vector of the module placed first per
#'   system.
#' @param pairs \code{"cascade"} (only the selection cascade's CpG x gene
#'   assignments) or \code{"all"}.
#' @param theta_mm \code{"auto"} fits the connected measurement of every
#'   pair of latent mediators (lavaan) and applies theta_MM by the .10 rule;
#'   \code{"none"} skips it.
#' @param sensitivities a character vector among \code{"homoscedastic"}
#'   (pivot), \code{"unrestricted"} (no blocks), \code{"composite_rel"}
#'   (every system as a .70 composite), \code{"quadratic"} (the safeguard),
#'   \code{"global_mean_off"} (rule v1.1): each is re-run at \code{B_sens}
#'   permutations and returned as one table (\code{$sensitivities}).
#' @param B_sens permutations of each sensitivity re-run.
#' @param boot_rung \code{"fixed"} holds every system's measurement rung at
#'   its full-sample value inside the bootstrap and re-estimates loadings
#'   only; \code{"ladder"} reruns the ladder per draw.
#' @param levels The levels at which the opened role is tested, among
#'   \code{"system"}, \code{"module"}, \code{"gene"} and \code{"probe"}
#'   (default: all four). One role that is a biological system
#'   (\code{level_role}) is opened: the same model is fitted once per unit,
#'   the unit standing where the system stood and every other role as it is.
#'   Each unit is measured from its lower level: a gene is a latent measured
#'   from its direction-signed probes, a module from its gene tones, both by
#'   the ladder of \code{measurement} (a unit with fewer than three
#'   indicators is a single indicator at \code{single_rel}; a gene with one
#'   directed probe is such a unit); a probe is the observed CpG under the
#'   measurement rule. The system keeps its registered measurement: module
#'   tones built from probes, for the modules with \code{min_module_probes}
#'   or more. Its indicators are therefore not the module units, and the two
#'   counts can differ; both are printed and returned
#'   (\code{system_measured_from}). The result is returned in \code{$levels} (one entry per opened
#'   system: \code{table} with one row per unit and effect, the family
#'   sizes, the number of units that could not be fitted). Columns:
#'   \code{omega}, the reliability of a plain average of the unit's
#'   indicators, and \code{reliability}, the reliability of the score that
#'   the model uses (see the value);
#'   \code{p_unit}, the unit's own joint-significance p; \code{p_level},
#'   corrected within the level-local family (the units of the system at
#'   that level); \code{p_tree}, corrected over all units of all levels. The
#'   correction is the permutation maximum of Boca et al. (2014): the unit's
#'   statistic is the product of its two path correlations (each path's
#'   errors-in-variables statistic as a partial correlation), its weaker
#'   path is permuted and the stronger held at the observed value, and the
#'   reference is the maximum over the family; a dual-stage index combines
#'   its three products by Holm. That rule has no proof of error control:
#'   Sampson et al. (2018) measured .06 to .08 for a nominal .05 when many
#'   units carry one true path. The units share two permutation streams,
#'   so the system row's p in the table is on those streams, while every
#'   other element of the result is exactly what \code{levels = "system"}
#'   returns. \code{levels = "system"} skips the levels.
#' @param level_role Which role is opened: \code{"m"} (default), \code{"x"},
#'   \code{"w"} or \code{"y"}. A role that holds no system opens nothing.
#' @param units Optional character vector naming units to keep (gene symbols,
#'   module ids or names, probe ids); the families are then the units kept.
#' @param level_correction \code{"boca"} (default) is Algorithm 4 of Boca et
#'   al. (2014): the weaker path of each unit is permuted.
#'   \code{"boca_conservative"} is Algorithm S2 of that paper's supplement,
#'   which its authors give as the more conservative alternative when the
#'   two path statistics do not share a null distribution: per unit the
#'   larger of the two permuted products. Its p is never below the
#'   default's.
#' @param confirm Optional character vector naming units to confirm (gene
#'   symbols, module ids or names, probe ids), the step that follows a screen
#'   of the levels. Each named unit gets, with the unit standing where the
#'   system stood: a bootstrap interval for every path and index when
#'   \code{boot > 0} (the system's own procedure: rows resampled, every role
#'   measured again, \code{boot_rung} as given), and a row in every model of
#'   the battery when \code{sensitivities} is given (at \code{B_sens}).
#'   Returned in \code{$levels[[system]]$confirm} (\code{intervals},
#'   \code{sensitivities}). The intervals and the battery are not corrected
#'   for the number of units; naming a unit because it passed the screen
#'   makes its interval optimistic. Named units are kept when \code{units}
#'   filters the table. Nothing else in the result depends on
#'   \code{confirm}. With \code{outcome_type = "binary"} each named unit
#'   also gets the logistic step; see that section.
#' @param outcome_type \code{"gaussian"} (default) or \code{"binary"}, as in
#'   \code{\link{dmsa_mediate}}: a linear probability model whose paths into
#'   the outcome are risk differences. \code{y} must then be an observed
#'   column of \code{data} (a logical, a two-level factor or 0/1): not a
#'   system, and not a composite with a reliability. The pivot must be
#'   \code{"hc"}; the homoscedastic pivot stays available in
#'   \code{sensitivities}. With the moderator in the outcome equation
#'   (\code{w_on = "b"} or \code{"both"}, or \code{direct_moderation}) the
#'   moderation is a statement about risk differences, and the result says
#'   so. The levels, the battery and \code{confirm} run as they do for a
#'   continuous outcome.
#' @param chip_effect how the declared \code{chip} enters the model (0.99.39).
#'   \code{"fixed"} (default) centers every column within chip, which is the
#'   regression with one intercept per chip; \code{"random"} quasi-demeans
#'   each column with its own REML variance, the treatment up to 0.99.38,
#'   with the numbers it gave. When the tones of a system share chip
#'   variance, the measurement model reads it as common variance: under
#'   \code{"random"} the claimed reliability is then too high and the paths
#'   are too small, and centering removes this (gate of December 2026).
#'   Under \code{"fixed"} each standard error counts the chip means, and
#'   products are centered within chip after they are formed: with observed
#'   roles the model is the regression with chip dummies and \code{x * w}.
#'   A latent unit and a moderator SD are those within chips. Persons alone on a chip are
#'   left out and counted, a covariate that is constant within chips is
#'   dropped with a message, and a role that is constant within chips stops
#'   the call. Where no chip variance is shared, centering costs some power.
#' @param chip_check with a \code{chip}, also return \code{$chip$check} (per
#'   system: the chip share of a tone, the covariance its tones share
#'   between chips, and a one-sided test of that sharing against Wishart
#'   draws) and \code{$chip$beside} (every path and index under the other
#'   \code{chip_effect}). Computed last, so nothing else in the result
#'   depends on it.
#' @section The logistic step of a binary outcome:
#'   Since 0.99.41 a unit named in \code{confirm} gets, when
#'   \code{outcome_type = "binary"}, its mediated effect from a logistic
#'   model as well. The unit's score is replaced by its expected value given
#'   the score, the predictors and the covariates; the error that remains is
#'   integrated out of the logistic likelihood; and the effect is the change
#'   in risk, averaged over the sample, when the mediator moves as it does
#'   between two values of the predictor: half an SD below and above the mean,
#'   or the two values of a two-valued column. With a moderator the effect is
#'   given at 1 SD below the mean, at the mean and at 1 SD above it (or at its
#'   two values), with the difference between the outer two. With
#'   \code{boot > 0} the interval is the percentile interval of the resamples
#'   that \code{confirm} draws anyway.
#'
#'   The table is \code{$levels[[system]]$confirm$logistic}; its column
#'   \code{linear} holds the same quantity from the linear probability model.
#'   The permutation test of the levels stays the test: this step adds an
#'   estimate and an interval, no p value, and it is not corrected for the
#'   number of units named.
#'
#'   In the gate of December 2026 (eight simulated designs, 170 or 394 people,
#'   \code{inst/validation/gate_logistic}) the effect was at most 2.4\% low,
#'   the moderated difference 3.8\% low, and the 95\% intervals covered the
#'   true value in 94.2\% to 97.6\% of the samples. The reliability
#'   of the unit's score was about .79 there. \strong{With a low reliability the effects run
#'   low}: at .45 they were 6\% to 12\% low with 400 people and 18\% to 26\%
#'   low with 150. A named unit below .70 therefore draws a warning. A unit
#'   at the \code{"single"} rung carries the reliability that
#'   \code{single_rel} assumes, which the data do not check. The gate had
#'   one predictor, continuous, and the moderator, where there was one, on
#'   both stages; several predictors, two-valued columns, one moderated stage
#'   and a moderated direct effect follow from the same formula and were not
#'   simulated.
#'
#'   The step needs the unit in the role of the mediator, one mediator,
#'   observed predictors and an observed moderator, no squared terms and,
#'   with a chip, \code{chip_effect = "fixed"}. Otherwise it is not run, and
#'   \code{$confirm$skipped_logistic} says why.
#' @references Boca SM, Sinha R, Cross AJ, Moore SC, Sampson JN (2014).
#'   Testing multiple biological mediators simultaneously.
#'   \emph{Bioinformatics} 30, 214-220. \doi{10.1093/bioinformatics/btt633}
#'
#'   Sampson JN, Boca SM, Moore SC, Heller R (2018). FWER and FDR control
#'   when testing multiple mediators. \emph{Bioinformatics} 34, 2418-2424.
#'   \doi{10.1093/bioinformatics/bty064}
#' @return An object of class \code{dmsa_modmed}: the roles and their
#'   measurement, the paths (a-, b- and direct c-prime terms), the
#'   indices (\code{IE}, \code{IMM}, per X -> M pair when vectors), the
#'   conditional indirect effect over \code{conditional_at}, the
#'   collinearity diagnostics, the moment guard, the connected-measurement
#'   record, the sensitivity table, and (with \code{boot > 0}) percentile
#'   and basic bootstrap intervals.
#'
#'   A measured set has two reliabilities. \code{omega} is that of a plain
#'   average of its indicators. The model uses a score that weights each
#'   indicator by its loading over its error variance, and
#'   \code{reliability} is that score's: \eqn{1 / (1 + V)}, with \code{V} the
#'   error variance that the correction takes out. The two agree when the
#'   loadings are alike; when they are uneven the score is the more reliable
#'   one. The correction has always used \code{V}.
#' @examples
#' ## 120 synthetic rows on the probes of three systems of the bundled Alpha
#' ## map: HPA (X), kynurenine (M) and oxytocin (W); 60 families of two
#' set.seed(11)
#' mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv",
#'                                   package = "dmsa"))
#' pr <- unique(mp$probe[is.finite(mp$best_direction) &
#'                         mp$system_id %in% c(1, 2, 15)])
#' n <- 120
#' B <- matrix(plogis(rnorm(n * length(pr), sd = 1.2)), n, length(pr),
#'             dimnames = list(NULL, pr))
#' dat <- data.frame(EPDS = rnorm(n), age = rnorm(n),
#'                   chip = factor(rep(1:15, each = 8)),
#'                   fam = factor(rep(1:60, each = 2)))
#' ## B = 19 keeps the example quick; use 1999 or more in an analysis
#' fit <- dmsa_modmed(dat, methylation = B, map = "alpha", x = "hpa",
#'                    m = "kynurenine", w = "oxytocin", y = "EPDS",
#'                    covariates = "age", chip = "chip", block = "fam",
#'                    B = 19, seed = 1)
#' fit
#' @export
dmsa_modmed <- function(data, methylation = NULL, map = "auto",
                        x, m, w = NULL, y, roles = NULL, composite_rel = 0.70,
                        w_on = c("both", "a", "b"), direct_moderation = FALSE,
                        quadratic = FALSE, covariates = character(),
                        measurement = c("congeneric", "tau", "single"),
                        min_module_probes = 3L, single_rel = 0.70,
                        module_weights = c("equal", "sqrt_probes", "probes"),
                        measure_covariates = NULL, sex = NULL, global_mean = TRUE,
                        chip = NULL, block = NULL,
                        perm_blocks = c("none", "chip"),
                        map_level = c("full", "confidence"), tissue = "blood",
                        module_score = c("majority", "aligned"), anchor = NULL, pairs = c("cascade", "all"),
                        B = 1999L, boot = 0L, boot_rung = c("fixed", "ladder"),
                        alpha_ssc = 0, conditional_at = c(-1, 0, 1),
                        beta_input = TRUE, seed = NULL,
                        pivot = c("hc", "homoscedastic"), strata = NULL,
                        theta_mm = c("auto", "none"), sensitivities = NULL, B_sens = 1999L,
                        levels = c("system", "module", "gene", "probe"), level_role = c("m", "x", "w", "y"),
                        units = NULL, level_correction = c("boca", "boca_conservative"), confirm = NULL,
                        outcome_type = c("gaussian", "binary"),
                        chip_effect = c("fixed", "random"), chip_check = TRUE) {
  chip_effect <- match.arg(chip_effect)
  measurement <- match.arg(measurement); perm_blocks <- match.arg(perm_blocks); pivot <- match.arg(pivot)
  ## the outcome's type (0.99.38). "gaussian" is every call before 0.99.38 and returns what it returned
  .ot <- .bin_type(outcome_type); outcome_type <- .ot$type
  if (outcome_type == "binary" && pivot == "homoscedastic" && !.ot$internal)
    stop("outcome_type = \"binary\" runs with pivot = \"hc\": a 0/1 outcome is heteroscedastic by construction. ",
         "The homoscedastic pivot is available as a sensitivity (sensitivities = \"homoscedastic\").", call. = FALSE)
  levels <- match.arg(levels, c("system", "module", "gene", "probe"), several.ok = TRUE); level_role <- match.arg(level_role)
  level_correction <- match.arg(level_correction)
  map_level <- match.arg(map_level); module_weights <- match.arg(module_weights); module_score <- match.arg(module_score); pairs <- match.arg(pairs)
  w_on <- match.arg(w_on); boot_rung <- match.arg(boot_rung); theta_mm <- match.arg(theta_mm)
  .args <- mget(setdiff(names(formals(dmsa_modmed)), "sensitivities"))
  if (is.null(w)) { w_on <- "a"; direct_moderation <- FALSE }   # plain mediation
  if (!is.null(seed)) {
    ## restore the caller's RNG state on exit: a permutation seed is for
    ## reproducing THIS result, not for silently reseeding the user's session.
    ## withr sets the seed and, on exit, restores the caller's state - or
    ## removes it when there was none; the draws are those of set.seed().
    withr::local_seed(seed)
  }
  cl <- match.call()
  if (inherits(data, "dmsa_import")) { if (is.null(methylation)) methylation <- data$methylation; data <- data$data }
  data <- as.data.frame(data)
  if (inherits(map, "dmsa_sets")) map <- "alpha"
  if (!(is.data.frame(map) || (is.character(map) && length(map) == 1L && map %in% c("auto", "alpha", "cpgdirection"))))
    stop("`map` must be \"auto\", \"alpha\", \"cpgdirection\" or a direction-map data.frame", call. = FALSE)
  cas <- dmsa_sets("alpha")$cascade

  ## -- roles ----------------------------------------------------------------
  x <- as.character(x); m <- as.character(m); y <- as.character(y); if (!is.null(w)) w <- as.character(w)
  if (length(y) != 1L || (!is.null(w) && length(w) != 1L)) stop("y and w must be single names", call. = FALSE)
  letter <- c(stats::setNames(rep("x", length(x)), x), stats::setNames(rep("m", length(m)), m), if (!is.null(w)) stats::setNames("w", w), stats::setNames("y", y))
  vals <- names(letter)
  if (anyDuplicated(vals)) stop("x, m, w and y must be distinct", call. = FALSE)
  allsys <- unique(cas$system_short)
  spec <- lapply(vals, function(v) {
    r <- letter[[v]]; kind <- if (v %in% allsys) "system" else if (v %in% names(data)) "column" else
      stop("'", v, "' is neither a system short name nor a column of data", call. = FALSE)
    role <- if (!is.null(roles) && r %in% names(roles)) roles[[r]] else if (kind == "system") "latent" else "observed"
    if (!role %in% c("latent", "composite", "observed")) stop("roles must be 'latent', 'composite' or 'observed'", call. = FALSE)
    if (kind == "column" && role == "latent") stop("a data column cannot be 'latent'; use 'composite' with composite_rel", call. = FALSE)
    if (kind == "system" && role == "observed") stop("a system cannot be 'observed' (measured perfectly); use 'latent' or 'composite'", call. = FALSE)
    list(name = v, kind = kind, role = role)
  })
  names(spec) <- vals
  bin <- NULL
  if (outcome_type == "binary") {
    if (spec[[y]]$kind != "column" || spec[[y]]$role != "observed")
      stop("outcome_type = \"binary\" needs `y` to be an observed column of data: not a system, and not a composite with a reliability", call. = FALSE)
    bin <- .bin_code(data[[y]], y); data[[y]] <- bin$y
  } else if (!.ot$internal && spec[[y]]$kind == "column" && .bin_two_valued(data[[y]])) .bin_hint(y, "y")
  crel <- if (length(composite_rel) == 1L && is.null(names(composite_rel))) stats::setNames(rep(composite_rel, length(vals)), vals) else {
    cr <- stats::setNames(rep(NA_real_, length(vals)), vals)
    for (r in names(composite_rel)) cr[letter == r] <- composite_rel[[r]]
    cr }
  for (v in vals) if (spec[[v]]$role == "composite" && !is.finite(crel[[v]]))
    stop("composite_rel needed for role '", v, "'", call. = FALSE)
  systems <- vals[vapply(spec, function(s) s$kind == "system", logical(1))]
  columns <- vals[vapply(spec, function(s) s$kind == "column", logical(1))]
  if (!is.null(block) && perm_blocks == "chip") stop("`block` and perm_blocks = 'chip' cannot be combined", call. = FALSE)

  ## -- the frame: complete cases, map, rule v1.2, tones, chip transform ----
  st <- .paths_setup(data, methylation, map = map, systems = systems, columns = columns, covariates = covariates,
                     measure_covariates = measure_covariates, sex = sex, global_mean = global_mean, chip = chip, block = block,
                     strata = strata, beta_input = beta_input, tissue = tissue, map_level = map_level,
                     min_module_probes = min_module_probes, module_weights = module_weights, module_score = module_score,
                     anchor = anchor, pairs = pairs, chip_effect = chip_effect)
  if (!is.null(st$panel_note) && !.ot$internal) warning(st$panel_note, call. = FALSE)
  within <- st$within                                        # NULL unless chip_effect = "fixed" with a chip (0.99.39)
  obs_cols <- columns[vapply(columns, function(v) spec[[v]]$role == "observed", logical(1))]
  if (!is.null(within)) within$raw <- stats::setNames(lapply(obs_cols, function(v) as.numeric(st$data[[v]])), obs_cols)
  again <- function(ix) { if (is.null(within)) return(NULL); wb <- .chip_within(chipv[ix], id = ix); wb$raw <- lapply(within$raw, `[`, ix); wb }
  n <- st$n; tones <- st$tones; dat2 <- st$dat2; chipv <- st$chipv; blockv <- st$blocks; covM <- st$covM; covariates <- st$covariates
  blocks <- if (!is.null(blockv)) blockv else if (perm_blocks == "chip") {
    if (is.null(chipv)) stop("perm_blocks = 'chip' needs `chip`", call. = FALSE); chipv } else NULL
  bmode <- if (!is.null(blockv)) "exchange" else "within"
  stratav <- st$stratav
  covn <- sub("^\\.global_mean$", "global_mean", covariates); if (!is.null(covM)) colnames(covM) <- covn
  y01 <- NULL
  if (!is.null(bin)) {
    y01 <- as.numeric(st$data[[y]]); bin <- .bin_record(y01, y, bin)
    bin$notes <- c(.bin_small(bin), if (!is.null(w) && (w_on %in% c("b", "both") || direct_moderation)) .bin_stage2)
    if (!.ot$internal && !is.null(.bin_small(bin))) warning("binary outcome '", y, "': ", .bin_small(bin), call. = FALSE)
  }

  ## -- measurement and structural stage ---------------------------------
  meas <- lapply(vals, function(v) .mm_measure_role(v, spec[[v]], tones, dat2, measurement, single_rel, crel, n))
  names(meas) <- vals
  thm <- NULL
  latm <- m[vapply(m, function(v) spec[[v]]$kind == "system" && spec[[v]]$role == "latent", logical(1))]
  if (theta_mm == "auto" && length(latm) >= 2L) {
    thm <- list(); pr <- utils::combn(latm, 2, simplify = FALSE)
    for (p2 in pr) thm[[paste(p2, collapse = ",")]] <- .mm_theta_connected(tones[[p2[1]]], tones[[p2[2]]], meas[[p2[1]]], meas[[p2[2]]], p2)
  }
  core <- .mm_core_v(meas, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn,
                     B, blocks, bmode, conditional_at, alpha_ssc, pivot = pivot, strata = stratav, theta_mm = thm, within = within)
  if (!is.null(bin)) bin$outside01 <- .bin_outside(y01, meas[[y]]$f / (if (is.null(within)) 1 else within$h),
                                                   .bin_design(core$terms$Y_model, meas, covM, within))

  redo_cols <- function(ix, wb) { d <- dat2[ix, , drop = FALSE]; if (!is.null(wb)) for (v in columns) d[[v]] <- .chip_redo(as.numeric(d[[v]]), within, wb); d }

  ## -- full-pipeline bootstrap, rung fixed ---------------------------------
  ci <- NULL
  if (boot > 0L) {
    rungs <- lapply(vals, function(v) if (spec[[v]]$kind == "system" && spec[[v]]$role == "latent" && boot_rung == "fixed") meas[[v]]$model else NULL)
    names(rungs) <- vals
    est_of <- function(cc) c(vapply(cc$paths, function(p) p$b, numeric(1)), cc$estimates)
    obs <- est_of(core)
    BM <- matrix(NA_real_, boot, length(obs), dimnames = list(NULL, names(obs)))
    brows <- if (!is.null(blockv)) split(seq_len(n), blockv) else NULL
    stepped <- 0L; redrawn <- 0L
    for (bb in seq_len(boot)) {
      ix <- if (is.null(brows)) sample.int(n, n, replace = TRUE) else
        unlist(brows[sample.int(length(brows), length(brows), replace = TRUE)], use.names = FALSE)
      if (!is.null(bin)) { rd <- .bin_redraw(ix, y01, brows, n); ix <- rd$ix; redrawn <- redrawn + rd$n }
      cc <- tryCatch({
        wb <- again(ix)      # the chip step is part of the pipeline: repeated in the resample
        tb <- lapply(tones, function(TT) { mw <- attr(TT, "mod_w"); T2 <- .chip_redo(TT[ix, , drop = FALSE], within, wb); attr(T2, "mod_w") <- mw; T2 })
        mb <- lapply(vals, function(v) .mm_measure_role(v, spec[[v]], tb, redo_cols(ix, wb), measurement, single_rel, crel, length(ix), rung = rungs[[v]]))
        names(mb) <- vals
        stepped <- stepped + any(vapply(vals, function(v) !is.null(rungs[[v]]) && mb[[v]]$model != rungs[[v]], logical(1)))
        .mm_core_v(mb, x, m, w, y, w_on, direct_moderation, quadratic, if (is.null(covM)) NULL else .chip_redo(covM[ix, , drop = FALSE], within, wb), covn,
                   0L, NULL, "within", conditional_at, alpha_ssc, theta_mm = thm, within = wb)
      }, error = function(e) NULL)
      if (!is.null(cc)) { eb <- est_of(cc); BM[bb, names(eb)] <- eb }
    }
    ok <- stats::complete.cases(BM)
    lo <- apply(BM[ok, , drop = FALSE], 2, stats::quantile, 0.025); hi <- apply(BM[ok, , drop = FALSE], 2, stats::quantile, 0.975)
    ci <- list(percentile = cbind(lower = lo, upper = hi), basic = cbind(lower = 2 * obs - hi, upper = 2 * obs - lo),
               estimate = obs, n_ok = sum(ok), draws = boot, rung = boot_rung, stepped = stepped)
    if (!is.null(bin)) ci$redrawn <- redrawn
  }

  ## -- the sensitivity battery: the same call, one change each, at B_sens ---
  sens <- NULL
  if (length(sensitivities)) {
    sensitivities <- match.arg(sensitivities, c("homoscedastic", "unrestricted", "composite_rel", "quadratic", "global_mean_off"), several.ok = TRUE)
    base <- .args; base$boot <- 0L; base$B <- B_sens; base$levels <- "system"; base$confirm <- NULL; base$chip_check <- FALSE
    base$outcome_type <- .bin_internal(outcome_type)   # the messages and guards of the outcome's type were applied above
    ## units named in `confirm` go through the same battery: each re-run
    ## keeps the levels for those units alone (they run last inside the
    ## re-run, so the system rows of the battery are what they always were)
    if (length(confirm) && length(setdiff(levels, "system"))) { base$levels <- levels; base$units <- confirm }
    rows <- list(); urows <- list()
    for (sv in sensitivities) {
      a <- base
      if (sv == "homoscedastic") a$pivot <- "homoscedastic"
      if (sv == "unrestricted") { a$block <- NULL; a$perm_blocks <- "none" }
      if (sv == "composite_rel") { a$roles <- c(x = "composite", m = "composite", w = "composite", y = "composite")[unique(letter)]
        for (v in vals) if (spec[[v]]$kind == "column" && spec[[v]]$role == "observed") a$roles[letter[[v]]] <- "observed"; a$composite_rel <- composite_rel }
      if (sv == "quadratic") a$quadratic <- TRUE
      if (sv == "global_mean_off") a$global_mean <- FALSE
      f <- tryCatch(do.call(dmsa_modmed, a), error = function(e) NULL)
      if (is.null(f)) { rows[[sv]] <- data.frame(model = sv, term = NA_character_, estimate = NA_real_, p = NA_real_, stringsAsFactors = FALSE); next }
      rows[[sv]] <- rbind(data.frame(model = sv, term = names(f$paths), estimate = vapply(f$paths, function(p) p$b, numeric(1)), p = vapply(f$paths, function(p) p$p, numeric(1)), stringsAsFactors = FALSE),
                          data.frame(model = sv, term = names(f$indices), estimate = vapply(f$indices, function(i) i$est, numeric(1)), p = vapply(f$indices, function(i) i$p_js, numeric(1)), stringsAsFactors = FALSE))
      for (s in names(f$levels)) { tb <- f$levels[[s]]$table; tb <- tb[tb$level != "system", , drop = FALSE]
        if (nrow(tb)) urows[[paste(sv, s)]] <- data.frame(model = sv, system = s, tb[, c("level", "unit", "name", "rung", "effect", "a", "p_a", "b", "p_b", "estimate")], p = tb$p_unit, stringsAsFactors = FALSE) }
    }
    sens <- do.call(rbind, rows); rownames(sens) <- NULL; attr(sens, "B") <- B_sens
    sens_units <- if (length(urows)) { z <- do.call(rbind, urows); rownames(z) <- NULL; z } else NULL
  } else sens_units <- NULL

  ## -- the levels below the system (0.99.32) --------------------------------
  ## Runs LAST, after the bootstrap and the battery, so that every number
  ## above is drawn from the same random stream as before. One role is
  ## opened: each of its systems in turn, the other roles as they stand.
  lv <- NULL
  open_sys <- vals[letter == level_role & vapply(spec, function(sp) sp$kind == "system", logical(1))]
  if (length(setdiff(levels, "system")) && length(open_sys)) {
    lv <- lapply(stats::setNames(open_sys, open_sys), function(s) tryCatch(
      .lv_run(st, s, meas, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn, B, blocks, bmode, stratav,
              conditional_at, alpha_ssc, pivot, thm, levels, measurement,
              if (spec[[s]]$role == "composite") crel[[s]] else single_rel,
              composite = spec[[s]]$role == "composite", units = units,
              rule = if (level_correction == "boca") "weaker" else "both", confirm = confirm),
      error = function(e) { warning("levels of '", s, "' not computed: ", conditionMessage(e), call. = FALSE); NULL }))
    lv <- lv[!vapply(lv, is.null, logical(1))]
    if (!length(lv)) lv <- NULL else attr(lv, "role") <- level_role
  }

  ## -- confirmation of the units named in `confirm` -------------------------
  ## The unit stands where its system stood. Its bootstrap interval is the
  ## system's own procedure (rows resampled, every role measured again, the
  ## unit by .lv_remeasure(), no permutation), drawn AFTER everything above;
  ## its battery rows were collected with the system's battery.
  if (!is.null(lv) && length(confirm)) {
    lost <- setdiff(confirm, unlist(lapply(lv, function(z) z$confirm_found)))
    if (length(lost)) warning("confirm: no fitted unit of the opened system(s) is named ", paste(lost, collapse = ", "),
                              " (gene symbols, module ids or names, probe ids; the level must be among `levels`)", call. = FALSE)
  }
  ## with a binary outcome the named units also get the logistic step (0.99.41)
  lgt <- NULL; lskip <- NULL
  if (!is.null(lv) && length(confirm) && !is.null(bin)) {
    lskip <- .logit_plan(spec, x, m, w, level_role, quadratic, chip_effect, chipv)
    if (is.null(lskip)) {
      lX <- vapply(x, function(v) as.numeric(st$data[[v]]), numeric(n)); lw <- if (!is.null(w)) as.numeric(st$data[[w]])
      lgt <- list(X = lX, w = lw, none = rep(NA_real_, length(x) * if (is.null(w)) 1L else 4L), fit = function(ms, ix)
        .logit_rd(ms$f, ms$V, lX[ix, , drop = FALSE], if (!is.null(lw)) lw[ix], if (!is.null(covM)) covM[ix, , drop = FALSE], y01[ix],
                  if (!is.null(within)) droplevels(as.factor(within$chip)[ix]),
                  stage_a = !is.null(w) && w_on %in% c("a", "both"), stage_b = !is.null(w) && w_on %in% c("b", "both"), direct = !is.null(w) && direct_moderation))
    }
  }
  if (!is.null(lv) && length(confirm)) for (s in names(lv)) {
    cu <- lv[[s]]$confirm_units; lv[[s]]$confirm_units <- NULL
    if (!length(cu)) next
    cf <- list(units = vapply(cu, function(u) u$unit, character(1)), intervals = NULL, draws = 0L,
               sensitivities = if (is.null(sens_units)) NULL else sens_units[sens_units$system == s, setdiff(names(sens_units), "system"), drop = FALSE])
    if (!is.null(cf$sensitivities)) { rownames(cf$sensitivities) <- NULL; attr(cf$sensitivities, "B") <- B_sens }
    ldraws <- list()
    if (boot > 0L) {
      s_rel <- if (spec[[s]]$role == "composite") crel[[s]] else single_rel; s_comp <- spec[[s]]$role == "composite"
      redrawn_u <- 0L
      cf$intervals <- do.call(rbind, lapply(cu, function(u) {
        mu <- meas; mu[[s]] <- u$meas
        ob <- est_of(.mm_core_v(mu, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn, 0L, NULL, "within", conditional_at, alpha_ssc, within = within))
        LU <- NULL                                             # the logistic step, on the same resamples (0.99.41)
        BU <- matrix(NA_real_, boot, length(ob), dimnames = list(NULL, names(ob)))
        for (bb in seq_len(boot)) {
          ix <- if (is.null(brows)) sample.int(n, n, replace = TRUE) else
            unlist(brows[sample.int(length(brows), length(brows), replace = TRUE)], use.names = FALSE)
          if (!is.null(bin)) { rd <- .bin_redraw(ix, y01, brows, n); ix <- rd$ix; redrawn_u <<- redrawn_u + rd$n }
          cc <- tryCatch({
            wb <- again(ix)
            tb <- lapply(tones, function(TT) { mw <- attr(TT, "mod_w"); T2 <- .chip_redo(TT[ix, , drop = FALSE], within, wb); attr(T2, "mod_w") <- mw; T2 })
            mb <- lapply(vals, function(v) .mm_measure_role(v, spec[[v]], tb, redo_cols(ix, wb), measurement, single_rel, crel, length(ix), rung = rungs[[v]]))
            names(mb) <- vals
            mb[[s]] <- .lv_remeasure(u, ix, measurement, s_rel, composite = s_comp, rung = if (boot_rung == "fixed") u$meas$model else NULL, from = within, to = wb)
            if (!is.null(lgt)) LU <- rbind(LU, tryCatch(.logit_pick(lgt$fit(mb[[s]], ix)$effect, w), error = function(e) lgt$none))
            .mm_core_v(mb, x, m, w, y, w_on, direct_moderation, quadratic, if (is.null(covM)) NULL else .chip_redo(covM[ix, , drop = FALSE], within, wb), covn,
                       0L, NULL, "within", conditional_at, alpha_ssc, within = wb)
          }, error = function(e) NULL)
          if (!is.null(cc)) { eb <- est_of(cc); BU[bb, names(eb)] <- eb }
        }
        if (!is.null(lgt)) ldraws[[paste(u$level, u$unit)]] <<- LU
        okb <- stats::complete.cases(BU)
        lo <- apply(BU[okb, , drop = FALSE], 2, stats::quantile, 0.025); hi <- apply(BU[okb, , drop = FALSE], 2, stats::quantile, 0.975)
        data.frame(level = u$level, unit = u$unit, name = u$name, rung = u$meas$model, quantity = names(ob), estimate = unname(ob),
                   lower = unname(lo), upper = unname(hi), basic_lower = unname(2 * ob - hi), basic_upper = unname(2 * ob - lo),
                   n_ok = sum(okb), stringsAsFactors = FALSE)
      }))
      rownames(cf$intervals) <- NULL; cf$draws <- boot
      if (!is.null(bin)) cf$redrawn <- redrawn_u
    }
    ## a binary outcome: the logistic step for the same units (0.99.41)
    if (is.character(lskip)) cf$skipped_logistic <- lskip
    if (!is.null(lgt)) {
      cf$logistic <- do.call(rbind, lapply(cu, function(u) {
        mu <- meas; mu[[s]] <- u$meas
        pt <- .mm_core_v(mu, x, m, w, y, w_on, direct_moderation, quadratic, covM, covn, 0L, NULL, "within", conditional_at, alpha_ssc, within = within)$paths
        e <- tryCatch(lgt$fit(u$meas, seq_len(n)), error = function(e) list(effect = matrix(NA_real_, length(x), 4L), ok = FALSE))
        .logit_rows(u, e, .logit_linear(pt, lgt$X, lgt$w, m, w), ldraws[[paste(u$level, u$unit)]], lgt$X, lgt$w, boot)
      }))
      rownames(cf$logistic) <- NULL; cf$note_logistic <- .logit_note(cf$logistic)
      if (!is.null(cf$note_logistic)) warning("confirm: ", cf$note_logistic, call. = FALSE)
    }
    lv[[s]]$confirm <- cf
  }
  if (!is.null(lv)) for (s in names(lv)) { lv[[s]]$confirm_units <- NULL; lv[[s]]$confirm_found <- NULL }

  ## -- the chip: how it was treated, the check, the other treatment beside it.
  ## Last of all: every number above is drawn before this is.
  chipi <- NULL
  if (!is.null(chipv)) {
    chipi <- list(effect = chip_effect, chips = nlevels(droplevels(chipv)), dropped = st$dropped)
    chipi$note <- .chip_note(chipi, chip_effect)
    if (isTRUE(chip_check)) {
      if (length(st$raw_tones)) chipi$check <- .chip_check_seeded(st$raw_tones, chipv, seed)
      a <- .args; a$boot <- 0L; a$B <- B_sens; a$levels <- "system"; a$confirm <- NULL; a$chip_check <- FALSE
      a$chip_effect <- setdiff(c("fixed", "random"), chip_effect); a$outcome_type <- .bin_internal(outcome_type)
      f <- tryCatch(suppressMessages(do.call(dmsa_modmed, a)), error = function(e) conditionMessage(e))
      if (is.character(f)) chipi$beside_failed <- f else { chipi$beside <- .chip_beside(core, f, chip_effect); attr(chipi$beside, "B") <- B_sens; attr(chipi$beside, "n") <- f$n }
      if (chip_effect == "random") .chip_warn(chipi$check)
    }
  }

  out <- structure(list(
    call = cl, n = n, B = B, x = x, m = m, w = w, y = y, w_on = w_on,
    direct_moderation = direct_moderation, quadratic = quadratic,
    roles = stats::setNames(vapply(vals, function(v) meas[[v]]$role, character(1)), vals),
    measurement = stats::setNames(lapply(meas, function(ms) c(ms[intersect(c("kind", "role", "model", "p", "V", "omega", "determinacy", "lambda", "theta", "notes"), names(ms))], list(reliability = .score_rel(ms)))), vals),
    coverage = st$coverage, rule = st$rule, map_source = st$map_source, map_note = st$map_note, global_mean = st$global_mean,
    paths = core$paths, indices = core$indices, conditional = core$conditional,
    estimates = core$estimates, terms = core$terms, ci = ci,
    collinearity = core$collinearity, theta_mm = thm, theta_applied = core$theta_applied,
    sensitivities = sens, levels = lv,
    perm_blocks = if (!is.null(blockv)) "family-exchange" else perm_blocks,
    pivot = pivot, strata = strata,
    ## the corrected SD of every modeled column (sqrt of the diagonal of the
    ## corrected moment matrix; a latent role is 1 by construction). Kept so
    ## that a path can be reported on the standardized scale as well as on
    ## the raw metric of the observed variables - the registered runs and the
    ## methods paper print the standardized one (0.99.17).
    scales = sqrt(pmax(diag(core$moments$S), 0)),
    moments = list(shrink = core$moments$shrink, lambda_triggered = core$moments$lambda_triggered)),
    class = "dmsa_modmed")
  ## a binary outcome adds two elements; a continuous one returns the list as it always was
  if (!is.null(bin)) { out$outcome_type <- "binary"; out$binary <- bin }
  if (!is.null(chipi)) out$chip <- chipi                     # 0.99.39: only when a chip was declared
  if (!is.null(st$panel_note)) out$global_mean_note <- st$panel_note   # 0.99.40: only for a small panel
  out
}

#' @export
print.dmsa_modmed <- function(x, ...) {
  stage <- switch(x$w_on, a = "first stage (Hayes 7)", b = "second stage (Hayes 14)", both = "dual stage (Hayes 58)")
  if (is.null(x$w)) stage <- "plain mediation"
  cat("General O/L moderated mediation - ", stage, if (x$direct_moderation) " + direct-effect moderation" else "", if (x$quadratic) " + quadratic safeguard" else "", "\n", sep = "")
  cat(sprintf("  n = %d   B = %d permutations   blocks: %s   pivot: %s%s\n", x$n, x$B, x$perm_blocks, x$pivot, if (!is.null(x$strata)) paste0("   strata: ", x$strata) else ""))
  if (!is.null(x$rule)) cat("  rule: ", x$rule, "\n  map:  ", x$map_source, if (!is.null(x$map_note)) paste0(" (", x$map_note, ")") else "", "\n", sep = "")
  if (!is.null(x$global_mean_note)) cat("  note: ", x$global_mean_note, "\n", sep = "")
  .bin_print(x)
  .chip_print(x)
  cat("  roles:\n")
  for (v in names(x$roles)) {
    ms <- x$measurement[[v]]
    cat(sprintf("    %-14s %-22s%s\n", v, x$roles[[v]], if (ms$kind == "system") sprintf("  %d modules%s", ms$p, if (length(ms$notes)) "  [stepped]" else "") else ""))
  }
  if (x$moments$lambda_triggered)
    cat(sprintf("  NOTE: offset shrunk to %.2f of full correction to keep the moment matrix PD\n", x$moments$shrink))
  for (mdl in names(x$collinearity)) {
    v <- x$collinearity[[mdl]]$vif; if (is.null(v)) next
    flag <- if (max(v) > 10 || x$collinearity[[mdl]]$kappa > 30) "  <-- COLLINEARITY WARNING" else ""
    cat(sprintf("  collinearity %-8s max VIF %.1f (%s)  condition no. %.1f%s\n", mdl, max(v), names(v)[which.max(v)], x$collinearity[[mdl]]$kappa, flag))
  }
  cat("  structural paths (Freedman-Lane p):\n")
  for (nm in names(x$paths)) { p <- x$paths[[nm]]; cat(sprintf("    %-20s b = %+.3f (SE %.3f)  p = %.4f%s\n", nm, p$b, p$se, p$p,
                                                          if (!is.null(x$binary) && .bin_ypath(nm)) "   risk difference" else "")) }
  cat("  indices:\n")
  for (nm in names(x$indices)) { i <- x$indices[[nm]]
    cat(sprintf("    %-6s est = %+.4f  p = %.4f   %s\n", nm, i$est, i$p_js, i$kind))
    if (!is.null(i$products)) for (k in names(i$products))
      cat(sprintf("      %-5s %+.4f  p_js = %.4f  p_holm = %.4f\n", k, i$products[[k]], i$p_products[[k]], i$p_holm[[k]])) }
  if (!is.null(x$theta_mm)) for (k in names(x$theta_mm)) { th <- x$theta_mm[[k]]
    cat(sprintf("  connected measurement %s: theta %.3f (ratio %.2f, phi %.2f) - %s\n", k, th$theta, th$ratio, th$phi, th$note)) }
  if (!is.null(x$w)) { cat(if (is.null(x$binary)) "  conditional indirect effect:\n" else "  conditional indirect effect (risk difference):\n"); cd <- x$conditional; for (i in seq_len(nrow(cd)))
    cat(sprintf("    %sW = %+.1f SD   theta = %+.4f\n", if ("x" %in% names(cd)) sprintf("%s -> %s   ", cd$x[i], cd$m[i]) else "", cd$w_sd[i], cd$indirect[i])) }
  if (!is.null(x$sensitivities)) { cat(sprintf("  sensitivities (B = %d):\n", attr(x$sensitivities, "B"))); sn <- x$sensitivities
    for (md in unique(sn$model)) { k <- sn$model == md & !is.na(sn$term) & grepl("^(IE|IMM)", sn$term)
      cat(sprintf("    %-16s %s\n", md, if (any(k)) paste(sprintf("%s %+.3f (p %.3f)", sn$term[k], sn$estimate[k], sn$p[k]), collapse = "; ") else "failed")) } }
  .lv_print(x)
  if (!is.null(x$ci))
    cat(sprintf("  bootstrap: %d/%d full-pipeline resamples usable, rung %s%s%s (percentile and basic CIs stored)\n",
                x$ci$n_ok, x$ci$draws, x$ci$rung, if (x$ci$stepped) sprintf(", %d draws stepped down a rung", x$ci$stepped) else "",
                if (!is.null(x$ci$redrawn)) sprintf(", %d resample(s) without both outcome classes drawn again", x$ci$redrawn) else ""))
  invisible(x)
}
