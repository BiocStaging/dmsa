## ---------------------------------------------------------------------------
## The chip in the path models (0.99.39; Decision 82 of 22 December 2026).
##
## chip_effect = "fixed" (default): every column is centered within chip, which
## is the regression with one intercept per chip. chip_effect = "random": each
## column is quasi-demeaned with its own REML variance, the treatment up to
## 0.99.38, with the numbers it gave.
##
## Why: chip variance that the tones of a system share is read by the
## measurement model as common variance; the claimed reliability is then too
## high and the paths too small (gate of December 2026, inst/validation/
## gate_chip). Centering removes it. Three things follow from centering, and
## each is taken care of here:
##   1. the chip means use up C - 1 degrees of freedom that a permutation test
##      of centered columns does not see: t is rescaled by
##      sqrt((n - k - C + 1) / (n - k));
##   2. an SD taken over n - 1 is smaller than the SD within chips: every
##      column is multiplied by h = sqrt((n - 1) / (n - C)), so that a latent
##      unit, a moderator at +/- 1 SD and a standardized path all refer to the
##      SD within chips;
##   3. a product is centered within chip after it is formed (and divided by h,
##      so that its coefficient stays that of the product). An observed column
##      enters the product as it is, centered at one value for all chips, so
##      that with observed roles the model is the regression with chip dummies
##      and x * w. A measured score enters it centered within chip, because its
##      chip part is in part an artifact of the arrays. The measurement-error
##      variance of the product follows: .chip_products().
## The set tests of dmsa_frame() / dmsa_model() do not use this file.
## ---------------------------------------------------------------------------

## what centering within `chip` implies. `id` = the persons behind the rows (a
## bootstrap resample repeats them): a person drawn twice adds no information,
## and the two constants count distinct persons. Without repeats
##   df = n - C and kappa = sum((nc - 1)(nc - 2) / nc) / (n - C).
.chip_within <- function(chip, id = NULL) {
  chip <- droplevels(as.factor(chip)); n <- length(chip); C <- nlevels(chip)
  if (is.null(id)) {
    nc <- as.numeric(table(chip)); df <- n - C; num <- sum((nc - 1) * (nc - 2) / nc)
  } else {
    parts <- vapply(split(as.character(id), chip), function(v) {
      m <- as.numeric(table(v)); N <- length(v); w <- m / N; q <- sum(w^2)
      G <- outer(-w, w, "-") + q; diag(G) <- diag(G) + 1          # cov(a_i - abar, a_j - abar) of unit-variance persons
      c(sum(m * diag(G)), sum(m * diag(G)^2) - sum(outer(m, m) * G^2) / N) }, numeric(2))
    df <- sum(parts[1, ]); num <- sum(parts[2, ])
  }
  if (!is.finite(df) || df <= 0) stop("no chip holds two persons: centering within chip leaves nothing to analyze", call. = FALSE)
  list(chip = chip, chips = C, lost = C - 1L, df = df, h = sqrt((n - 1) / df), kappa = max(num / df, 0), id = id)
}

## the value at which an observed column is centered for its products: chips
## weighted by their degrees of freedom, so that the error of a measured
## partner does not correlate its product with its main effect
.chip_origin <- function(v, chip) { nc <- as.numeric(table(chip)); mu <- as.numeric(tapply(v, chip, mean)); sum((nc - 1) * mu) / sum(nc - 1) }

## the error variance (in units of the partner's V) of the product of a
## centered score with an observed column r that is not centered within chip:
## sum over chips of [sum_i G_ii r_i^2 - sum_ij r_i r_j G_ij / N] / (n - 1), G
## the covariance of the centered errors of the rows
.chip_product_error <- function(r, within) {
  n <- length(r); chip <- within$chip
  if (is.null(within$id)) { nc <- as.numeric(table(chip)); s2 <- as.numeric(rowsum(r^2, chip)); s1 <- as.numeric(rowsum(r, chip))
    return(sum((1 - 2 / nc) * s2 + s1^2 / nc^2) / (n - 1)) }
  id <- as.character(within$id)
  sum(vapply(split(seq_len(n), chip), function(k) { N <- length(k); rr <- r[k]; m <- as.numeric(table(id[k])[id[k]]); same <- outer(id[k], id[k], "==")
    G <- same - outer(m, m, "+") / N + sum(m) / N^2; sum(diag(G) * rr^2) - sum(outer(rr, rr) * G) / N }, 0)) / (n - 1)
}

## the product columns of a core under chip_effect = "fixed". `V` = error
## variances by role; `within$raw` = the observed columns as they are. Returns
## the columns and, where a product has an observed member, its own offset.
.chip_products <- function(D, prods, V, within) {
  offs <- list(); err <- function(v) if (v %in% names(V)) V[[v]] else 0
  raw <- function(v) if (err(v) > 0 || is.null(within$raw[[v]])) NULL else { r <- as.numeric(within$raw[[v]]); (r - .chip_origin(r, within$chip)) * within$h }
  for (pn in names(prods)) {
    a <- prods[[pn]][1]; b <- prods[[pn]][2]; ra <- raw(a); rb <- raw(b)
    P <- (if (is.null(ra)) D[, a] else ra) * (if (is.null(rb)) D[, b] else rb)
    D[, pn] <- .chip_center(P, within$chip) / within$h
    if (!is.null(ra) || !is.null(rb)) offs[[pn]] <- (if (!is.null(ra)) err(b) * .chip_product_error(ra, within) else 0) + (if (!is.null(rb)) err(a) * .chip_product_error(rb, within) else 0)
  }
  list(D = D, offsets = offs)
}

.chip_center <- function(v, chip) as.numeric(v) - stats::ave(as.numeric(v), chip)

## all columns of a matrix, on the scale of the SD within chips
.chip_columns <- function(M, chipv) {
  h <- .chip_within(chipv)$h; M <- as.matrix(M)
  for (j in seq_len(ncol(M))) M[, j] <- .chip_center(M[, j], chipv) * h
  M
}

## the label `chip_effect` travels on the chip factor itself, so that every
## helper that already receives `chipv` applies the same treatment
.chip_label <- function(chipv, chip_effect) { if (!is.null(chipv)) attr(chipv, "chip_effect") <- chip_effect; chipv }
.chip_is_fixed <- function(chipv) identical(attr(chipv, "chip_effect"), "fixed")

## columns that do not vary within chips cannot be analyzed there: a role
## stops the call, a covariate is constant once the chips are in the model
.chip_flat <- function(v, chip) {
  v <- as.numeric(v); tot <- sum((v - mean(v))^2)
  !is.finite(tot) || tot <= 0 || sum(.chip_center(v, chip)^2) / tot < 1e-10
}

## rows `ix` of columns that were centered under `from`, centered again inside
## a resample (`to`)
.chip_redo <- function(M, from, to) {
  if (is.null(to)) return(M)
  f <- to$h / from$h
  if (is.matrix(M)) { for (j in seq_len(ncol(M))) M[, j] <- .chip_center(M[, j], to$chip) * f; return(M) }
  .chip_center(M, to$chip) * f
}

## ---------------------------------------------------------------------------
## the check: do the tones of a system share chip variance?
##
## Between-chip and within-chip covariances of the k tones (after the
## technical terms, without a chip step); statistic = the sum of the
## off-diagonal elements of B - W, large when the tones move together from
## chip to chip. Reference: Wishart draws that keep the covariance within
## chips and each tone's own chip variance and share nothing between tones.
## One-sided by design; a negative shared part (tones that move apart) is not
## flagged. Gate of 22 December 2026: level .036 to .055, power .978 or more
## at the sizes read on Project Alpha.
## ---------------------------------------------------------------------------
.chip_ms <- function(Z, chip) {
  Z <- sweep(Z, 2, colMeans(Z)); nc <- as.numeric(table(chip)); C <- length(nc); N <- nrow(Z)
  SSB <- crossprod(rowsum(Z, chip) / sqrt(nc))
  list(B = SSB / (C - 1), W = (crossprod(Z) - SSB) / (N - C), dfB = C - 1, dfW = N - C, n0 = (N - sum(nc^2) / N) / (C - 1))
}
.chip_shared <- function(Z, chip, draws = 1999L) {
  chip <- droplevels(as.factor(chip)); k <- ncol(Z)
  Z <- scale(Z); m <- .chip_ms(Z, chip); D <- (m$B - m$W)
  own <- mean(pmax(diag(D), 0)) / m$n0
  out <- list(tones = k, own = own, shared = NA_real_, within = NA_real_, p = NA_real_)
  if (k < 2L) return(out)
  off <- function(A) sum(A) - sum(diag(A)); pairs <- k * (k - 1)
  out$shared <- off(D) / pairs / m$n0; out$within <- off(m$W) / pairs
  if (m$dfB < 2L || m$dfW < k) return(out)
  S0 <- m$W + diag(pmax(diag(D), 0), k)
  ## fewer chips than tones: rWishart needs df >= k, so the between part is drawn from its normal rows
  rB <- if (m$dfB >= k) function(b) stats::rWishart(b, m$dfB, S0) / m$dfB else { L <- chol(S0)
    function(b) vapply(seq_len(b), function(i) crossprod(matrix(stats::rnorm(m$dfB * k), m$dfB) %*% L) / m$dfB, matrix(0, k, k)) }
  A <- rB(draws) - stats::rWishart(draws, m$dfW, m$W) / m$dfW
  out$p <- (1 + sum(apply(A, 3, off) >= off(D))) / (draws + 1)
  out
}

## the check on a stream of its own: with a `seed` its p does not depend on
## what was drawn before it (levels, bootstrap)
.chip_check_seeded <- function(raw, chip, seed) if (is.null(seed)) .chip_check(raw, chip) else withr::with_seed(seed, .chip_check(raw, chip))

## one row per system. `raw`: tones after the technical terms, before any chip step
.chip_check <- function(raw, chip, draws = 1999L) {
  rows <- lapply(names(raw), function(s) { r <- .chip_shared(as.matrix(raw[[s]]), chip, draws)
    data.frame(system = s, tones = r$tones, chip_share = r$own, shared_between = r$shared, shared_within = r$within, p_shared = r$p, stringsAsFactors = FALSE) })
  do.call(rbind, rows)
}

## the other treatment of the chip beside the main one: paths and indices
.chip_beside <- function(main, other, main_effect) {
  one <- function(f, lab) rbind(
    data.frame(chip_effect = lab, term = names(f$paths), estimate = vapply(f$paths, function(p) p$b, numeric(1)), p = vapply(f$paths, function(p) p$p, numeric(1)), stringsAsFactors = FALSE),
    data.frame(chip_effect = lab, term = names(f$indices), estimate = vapply(f$indices, function(i) i$est, numeric(1)),
               p = vapply(f$indices, function(i) if (is.null(i$p_js)) NA_real_ else i$p_js, numeric(1)), stringsAsFactors = FALSE))
  oth <- setdiff(c("fixed", "random"), main_effect)
  A <- one(main, main_effect); B <- one(other, oth)
  z <- data.frame(term = A$term, a = A$estimate, pa = A$p, b = B$estimate[match(A$term, B$term)], pb = B$p[match(A$term, B$term)], stringsAsFactors = FALSE)
  names(z) <- c("term", paste0("estimate_", main_effect), paste0("p_", main_effect), paste0("estimate_", oth), paste0("p_", oth))
  z
}

## chip_effect = "random" and the tones share chip variance: say so
.chip_warn <- function(check) {
  if (is.null(check)) return(invisible(NULL))
  s <- check$system[is.finite(check$p_shared) & check$p_shared < .05]
  if (length(s)) warning("the tones of ", paste(s, collapse = ", "), " share chip variance: with chip_effect = \"random\" the claimed reliability is too high and the paths are too small; ",
                         "chip_effect = \"fixed\" removes it", call. = FALSE)
  invisible(NULL)
}

.chip_note <- function(info, chip_effect) if (is.null(info)) NULL else
  if (chip_effect == "fixed") sprintf("fixed: every column centered within chip (%d chips%s); t rescaled for the %d chip means", info$chips,
      if (info$dropped) sprintf("; %d person(s) alone on a chip left out", info$dropped) else "", info$chips - 1L) else
  sprintf("random: each column quasi-demeaned (REML, %d chips)", info$chips)

.chip_print <- function(x) {
  if (is.null(x$chip)) return(invisible(NULL))
  cat("  chip: ", x$chip$note, "\n", sep = "")
  ck <- x$chip$check
  if (!is.null(ck)) for (i in seq_len(nrow(ck))) if (is.finite(ck$p_shared[i]))
    cat(sprintf("    %-14s chip share of a tone %.3f; shared by its tones %+.3f (p = %.4f)\n", ck$system[i], ck$chip_share[i], ck$shared_between[i], ck$p_shared[i]))
  bs <- x$chip$beside
  if (!is.null(bs)) { k <- grepl("^(IE|IMM)", bs$term); oth <- sub("^estimate_", "", names(bs)[4])
    cat(sprintf("    with chip_effect = \"%s\" (B = %d): %s\n", oth, attr(bs, "B"),
                paste(sprintf("%s %+.4f (p %.4f)", bs$term[k], bs[k, 4], bs[k, 5]), collapse = "; "))) }
  invisible(NULL)
}
