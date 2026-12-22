## ---------------------------------------------------------------------------
## dmsa_power_*(): power and sample size for the path methods (POWER v2,
## 2026-09-05). Effect sizes are stated on the LATENT (true-score) scale and
## reliabilities per role, exactly as the engine treats them: a .70
## reliability attenuates the observed signal by sqrt(.70) per error-prone
## side; the corrected-moments estimator undoes the attenuation in the
## ESTIMATE but cannot recover the lost information, so power is that of
## the attenuated correlation. Two engines: closed forms (Fisher z on the
## attenuated partial correlation; instant) and simulation THROUGH the
## package's own estimator (.mm_core_v / .med_fl): mode "t" reads the
## engine's HC errors-in-variables t against a normal
## reference (seconds), mode "perm" runs the shipped Freedman-Lane test
## (minutes). In simulation the two agree at the level and within a few
## points of power.
## ---------------------------------------------------------------------------

#' Power and sample size for a single (partial) slope between error-prone scores
#'
#' Two-sided test of a latent (true-score) correlation \code{r} between two
#' scores of reliabilities \code{rel_x}, \code{rel_y}, with \code{k} other
#' predictors in the equation (they cost degrees of freedom); Fisher-z
#' approximation on the attenuated correlation \code{r * sqrt(rel_x * rel_y)}.
#'
#' @param r latent correlation (or semi-partial correlation) to detect.
#' @param n sample size.
#' @param rel_x,rel_y reliabilities (1 = observed without error).
#' @param k number of other predictors in the equation.
#' @param alpha two-sided level.
#' @param power target power for \code{dmsa_n_slope}.
#' @return power (a probability), or the n reaching \code{power}.
#' @examples
#' ## a latent slope of 0.2, n = 300, the tone at reliability 0.7
#' dmsa_power_slope(r = 0.2, n = 300, rel_x = 0.7)
#' ## the n reaching 80% power for the same slope
#' dmsa_n_slope(r = 0.2, power = 0.80, rel_x = 0.7)
#' @export
dmsa_power_slope <- function(r, n, rel_x = 1, rel_y = 1, k = 0, alpha = 0.05) {
  r_obs <- r * sqrt(rel_x * rel_y)
  z <- atanh(r_obs) * sqrt(pmax(n - k - 3, 1))
  stats::pnorm(z - stats::qnorm(1 - alpha / 2)) + stats::pnorm(-z - stats::qnorm(1 - alpha / 2))
}
#' @rdname dmsa_power_slope
#' @export
dmsa_n_slope <- function(r, power = 0.80, rel_x = 1, rel_y = 1, k = 0, alpha = 0.05) {
  r_obs <- r * sqrt(rel_x * rel_y)
  ceiling(((stats::qnorm(1 - alpha / 2) + stats::qnorm(power)) / atanh(r_obs))^2 + k + 3)
}

## one simulated cell of the moderated-mediation model through the package core
.power_modmed_cell <- function(n, a1, a3, b1, b3, a2, c1, c2, rxw, rel, w_on, quadratic, k_cov, families,
                               mode, B, alpha, moderator = TRUE, outcome_type = "gaussian", prevalence = NULL) {
  ## family blocks: INDEPENDENT family components in X, M and Y (within-family
  ## correlation of every variable, ICC ~ .36 / .16 / .16, no confounding of
  ## the paths - the blocks change the exchangeable unit, not the estimand)
  if (families) { nf <- ceiling(n / 2); fu <- function() rep(stats::rnorm(nf), each = 2)[seq_len(n)]; ux <- fu(); um <- fu(); uy <- fu() } else { ux <- 0; um <- 0; uy <- 0 }
  X <- if (families) .6 * ux + .8 * stats::rnorm(n) else stats::rnorm(n); X <- X / stats::sd(X)
  W <- rxw * X + sqrt(1 - rxw^2) * stats::rnorm(n)
  M <- a1 * X + a2 * W + a3 * X * W; M <- M + stats::rnorm(n) * sqrt(max(1 - stats::var(M), .2)) + .4 * um
  Y <- b1 * M + c1 * X + c2 * W + b3 * M * W
  if (outcome_type == "binary") {
    ## the logistic world of the binary gate (inst/validation/gate_binary): the paths into Y are log-odds, the
    ## intercept is solved for the prevalence, and the 0/1 outcome is observed without error
    lp <- Y + .5 * uy
    a0 <- stats::uniroot(function(a) mean(stats::plogis(a + lp)) - prevalence, c(-20, 20))$root
    Y <- stats::rbinom(n, 1, stats::plogis(a0 + lp))
    if (stats::var(Y) == 0) stop("no variation in the outcome")
  } else Y <- Y + stats::rnorm(n) * sqrt(max(1 - stats::var(Y), .2)) + .4 * uy
  mk <- function(v, rho) {                     # the engine's composite role: f / sqrt(rel * var), V = (1 - rel) / rel
    if (rho >= 1) return(list(f = v - mean(v), V = 0))
    z <- v + stats::rnorm(n, 0, sqrt(stats::var(v) * (1 - rho) / rho)); f <- z - mean(z)
    list(f = f / sqrt(rho * stats::var(f)), V = (1 - rho) / rho) }
  meas <- list(X = mk(X, rel[["X"]]), M = mk(M, rel[["M"]]), W = mk(W, rel[["W"]]), Y = mk(Y, rel[["Y"]]))
  covM <- if (k_cov > 0) matrix(stats::rnorm(n * k_cov), n, k_cov, dimnames = list(NULL, paste0("c", seq_len(k_cov)))) else NULL
  fam <- if (families) factor(rep(seq_len(ceiling(n / 2)), each = 2)[seq_len(n)]) else NULL
  core <- .mm_core_v(meas, "X", "M", if (moderator) "W" else NULL, "Y", if (moderator) w_on else "a", FALSE, quadratic, covM, colnames(covM),
                     if (mode == "perm") B else 0L, fam, if (families) "exchange" else "within", c(-1, 0, 1), 0, pivot = "hc")
  pv <- function(k) { p <- core$paths[[k]]; if (is.null(p)) return(NA_real_); if (mode == "perm") p$p else 2 * stats::pnorm(-abs(p$t)) }
  p <- c(a1 = pv("a[X]"), a3 = pv("a[X:W]"), b1 = pv("b[M]"), b3 = pv("b[M:W]"))
  pu <- if (!moderator) NA_real_ else if (w_on == "both") min(stats::p.adjust(c(max(p["a3"], p["b1"]), max(p["b3"], p["a1"]), max(p["a3"], p["b3"])), "holm")) else
    if (w_on == "a") max(p["a3"], p["b1"]) else max(p["b3"], p["a1"])
  est <- core$estimates
  c(a1 = p[["a1"]] <= alpha, a3 = p[["a3"]] <= alpha, b1 = p[["b1"]] <= alpha, b3 = p[["b3"]] <= alpha,
    IE = max(p["a1"], p["b1"]) <= alpha, IMM = pu <= alpha,
    est_a1 = est[["a1"]], est_a3 = est[["a3"]], est_b1 = est[["b1"]], est_b3 = est[["b3"]], shrink = core$moments$shrink)
}

#' Power for moderated mediation (and plain mediation) through the package estimator
#'
#' Simulates the structural model \code{M = a1 X + a2 W + a3 XW + e},
#' \code{Y = b1 M + c1 X + c2 W + b3 MW + e} with unit-variance latents,
#' adds measurement error to every role by its reliability, and runs the
#' package's corrected-moments estimator (the core of
#' \code{\link{dmsa_modmed}}) on every replicate. Power per path, for the
#' indirect effect \code{IE} (joint significance of a1 and b1) and for the
#' index of moderated mediation \code{IMM} (\code{w_on = "a"}: a3 with b1;
#' \code{"b"}: a1 with b3; \code{"both"}: the Holm union over the three
#' products - the registered test). \code{mode = "t"} reads the engine's HC
#' errors-in-variables t against a normal reference (seconds per cell);
#' \code{mode = "perm"} runs the Freedman-Lane permutation test itself with
#' \code{B} permutations (minutes). Plain mediation: \code{a3 = b3 = 0},
#' \code{w_on = "a"} and read \code{IE}. Also returns the mean estimate of
#' every path (the corrected estimator is unbiased in the mean; the
#' bootstrap CI note of the gate reports applies) and the rate at which
#' the conditioning guard shrank the offsets.
#'
#' @param n sample size (rows).
#' @param a1,a3,b1,b3 latent-scale paths: X -> M, XW -> M, M -> Y, MW -> Y.
#' @param a2,c1,c2 nuisance paths W -> M, X -> Y, W -> Y.
#' @param rxw correlation of X and W.
#' @param rel named reliabilities of \code{X, M, W, Y} (1 = observed).
#' @param w_on where the moderator acts (\code{"a"}, \code{"b"}, \code{"both"}).
#' @param moderator \code{FALSE} drops W from the model (plain mediation:
#'   \code{M ~ X}, \code{Y ~ M + X}, read \code{IE}).
#' @param quadratic run the estimator with the quadratic safeguard (its power price).
#' @param k_cov number of nuisance covariates in both equations.
#' @param families rows come in exchangeable pairs (family blocks; the
#'   permutation exchanges blocks, as in the registered runs).
#' @param reps replicates.
#' @param mode,B the test engine: \code{"t"} reads the HC errors-in-variables t
#'   against a normal reference; \code{"perm"} runs the Freedman-Lane
#'   permutation test with \code{B} permutations.
#' @param alpha two-sided level.
#' @param seed Optional integer. An integer makes the draws reproducible
#'   and leaves the session's random-number state unchanged; \code{NULL}
#'   draws from the session's stream and advances it, as \code{sample()}
#'   does.
#' @param outcome_type \code{"gaussian"} (default) or \code{"binary"}. With
#'   \code{"binary"} the outcome is drawn in the logistic world of the
#'   package's binary gate, \code{logit P(Y = 1) = a0 + b1 M + c1 X + c2 W +
#'   b3 MW}, with \code{a0} solved for \code{prevalence}, and is analyzed as
#'   \code{dmsa_modmed(outcome_type = "binary")} analyzes it. \code{b1},
#'   \code{b3}, \code{c1} and \code{c2} are then log-odds per unit; the
#'   estimates of \code{b1} and \code{b3} are risk differences, so their
#'   truth row is \code{NA}; and \code{rel["Y"]} must be 1.
#' @param prevalence the share of events, for \code{outcome_type = "binary"}.
#' @return a \code{dmsa_power} object: \code{$power} (a1, a3, b1, b3, IE, IMM),
#'   \code{$estimates} (mean corrected estimates against the truth),
#'   \code{$design}.
#' @examples
#' ## moderated mediation through the package estimator, 20 replicates
#' ## (use 500 or more in a power analysis)
#' dmsa_power_modmed(n = 200, a1 = 0.3, a3 = 0.2, b1 = 0.3, reps = 20)
#' @export
dmsa_power_modmed <- function(n, a1, a3 = 0, b1, b3 = 0, a2 = 0.2, c1 = 0.2, c2 = 0.1, rxw = 0.3,
                              rel = c(X = 0.7, M = 0.7, W = 1, Y = 1), w_on = c("both", "a", "b"),
                              quadratic = FALSE, k_cov = 0L, families = FALSE, reps = 500L,
                              mode = c("t", "perm"), B = 199L, alpha = 0.05, seed = 1L, moderator = TRUE,
                              outcome_type = c("gaussian", "binary"), prevalence = NULL) {
  w_on <- match.arg(w_on); mode <- match.arg(mode); outcome_type <- match.arg(outcome_type)
  if (!moderator) { a3 <- 0; b3 <- 0; a2 <- 0; c2 <- 0; w_on <- "a" }   # no W in the world or the model
  rel0 <- c(X = 0.7, M = 0.7, W = 1, Y = 1); rel0[names(rel)] <- rel; rel <- rel0
  if (outcome_type == "binary") {
    if (is.null(prevalence) || length(prevalence) != 1L || !is.finite(prevalence) || prevalence <= 0 || prevalence >= 1)
      stop("outcome_type = \"binary\" needs `prevalence`, the share of events, between 0 and 1", call. = FALSE)
    if (rel[["Y"]] != 1) stop("a binary outcome is observed without error: rel[\"Y\"] must be 1", call. = FALSE)
  } else if (!is.null(prevalence)) stop("`prevalence` is for outcome_type = \"binary\"", call. = FALSE)
  if (!is.null(seed)) withr::local_seed(seed)   # same draws; the caller's RNG state restored on exit
  R <- t(vapply(seq_len(reps), function(r) tryCatch(
    .power_modmed_cell(n, a1, a3, b1, b3, a2, c1, c2, rxw, rel, w_on, quadratic, k_cov, families, mode, B, alpha, moderator,
                       outcome_type, prevalence),
    error = function(e) rep(NA_real_, 11)), numeric(11)))
  colnames(R) <- c("a1", "a3", "b1", "b3", "IE", "IMM", "est_a1", "est_a3", "est_b1", "est_b3", "shrink")
  ok <- !is.na(R[, "IE"]) & (!moderator | !is.na(R[, "IMM"]))
  pw <- colMeans(R[ok, seq_len(6), drop = FALSE], na.rm = TRUE)
  if (w_on == "b") pw[["a3"]] <- NA_real_; if (w_on == "a") pw[["b3"]] <- NA_real_
  if (!moderator) pw[c("a3", "b3", "IMM")] <- NA_real_
  est <- rbind(truth = c(a1 = a1, a3 = a3, b1 = b1, b3 = b3), mean_estimate = colMeans(R[ok, 7:10, drop = FALSE]))
  colnames(est) <- c("a1", "a3", "b1", "b3")
  ## binary: b1 and b3 go in as log-odds and come out as risk differences, so the two rows are not on one scale
  if (outcome_type == "binary") est["truth", c("b1", "b3")] <- NA_real_
  out <- structure(list(method = if (!moderator) "mediation" else "moderated mediation", power = pw, estimates = est,
                 guard_rate = mean(R[ok, "shrink"] < 1), reps_ok = sum(ok),
                 design = list(n = n, a1 = a1, a3 = a3, b1 = b1, b3 = b3, a2 = a2, c1 = c1, c2 = c2, rxw = rxw, rel = rel, w_on = w_on,
                               quadratic = quadratic, k_cov = k_cov, families = families, reps = reps, mode = mode, B = if (mode == "perm") B else NA, alpha = alpha, moderator = moderator)),
            class = "dmsa_power")
  ## a binary outcome adds to the design; a continuous one returns the object as it always was
  if (outcome_type == "binary") { out$design$outcome_type <- "binary"; out$design$prevalence <- prevalence
    out$design$b_logit <- c(b1 = b1, b3 = b3, c1 = c1, c2 = c2) }
  out
}

#' Sample size for a target power of the moderated-mediation index (or any estimand)
#'
#' Bisection on \code{n} over \code{\link{dmsa_power_modmed}} in the fast mode.
#' @inheritParams dmsa_power_modmed
#' @param target which estimand: \code{"IMM"}, \code{"IE"}, \code{"a1"}, \code{"a3"}, \code{"b1"}, \code{"b3"}.
#' @param power target power.
#' @param n_range the search bracket for \code{n}.
#' @param reps replicates per evaluation.
#' @param ... further arguments to \code{\link{dmsa_power_modmed}} (paths,
#'   reliabilities, \code{w_on}, \code{outcome_type} with \code{prevalence}, ...).
#' @return the smallest n on a grid of 10 reaching \code{power} (with the power found).
#' @examples
#' ## the smallest n (grid of 10) for 80% power of the indirect effect
#' dmsa_n_modmed(target = "IE", power = 0.80, n_range = c(100, 800),
#'               reps = 30, a1 = 0.3, b1 = 0.3)
#' @export
dmsa_n_modmed <- function(target = "IMM", power = 0.80, n_range = c(60, 2000), reps = 300L, ...) {
  f <- function(n) dmsa_power_modmed(n = n, reps = reps, mode = "t", ...)$power[[target]]
  lo <- n_range[1]; hi <- n_range[2]
  if (f(hi) < power) return(c(n = NA_real_, power = f(hi)))
  while (hi - lo > 10) { mid <- round((lo + hi) / 2 / 10) * 10; if (f(mid) >= power) hi <- mid else lo <- mid }
  c(n = hi, power = f(hi))
}

#' Power for the parent-to-child paired slope at one level of the hierarchy
#'
#' Closed form for \code{child_u ~ mother_u + father_u + k covariates} with
#' latent slopes \code{beta_mother}, \code{beta_father}, parents correlated
#' \code{r_mf}, every score at reliability \code{rel} (1 at the probe
#' level). With \code{units > 1} the level-local maxT family is bounded by
#' Bonferroni (\code{alpha / units}, the conservative side of maxT), giving
#' the power to NAME the unit within its level.
#' @param n triads.
#' @param beta_mother,beta_father latent slopes.
#' @param r_mf parents' correlation.
#' @param rel reliability of the scores.
#' @param units the family size at the level.
#' @param k number of covariates.
#' @param alpha two-sided level.
#' @return a data.frame: one row per parent with the raw and the level-named power.
#' @examples
#' ## 150 triads, maternal slope 0.25, scores at reliability 0.7
#' dmsa_power_transmit(n = 150, beta_mother = 0.25, rel = 0.7)
#' ## the same, naming one of 5 modules (Bonferroni bound of the level's maxT)
#' dmsa_power_transmit(n = 150, beta_mother = 0.25, rel = 0.7, units = 5)
#' @export
dmsa_power_transmit <- function(n, beta_mother, beta_father = 0, r_mf = 0.2, rel = 0.7, units = 1L, k = 4L, alpha = 0.05) {
  vy <- beta_mother^2 + beta_father^2 + 2 * beta_mother * beta_father * r_mf
  vy <- vy + (1 - min(.95, vy))
  sp <- c(mother = beta_mother, father = beta_father) * sqrt(1 - r_mf^2) / sqrt(vy)
  data.frame(parent = names(sp), semi_partial_r = as.numeric(sp),
             power_raw = dmsa_power_slope(as.numeric(sp), n, rel, rel, k + 1, alpha),
             power_named = dmsa_power_slope(as.numeric(sp), n, rel, rel, k + 1, alpha / max(units, 1)),
             units = units, stringsAsFactors = FALSE)
}

#' Power for dyadic concordance at one level, its outcome surface and its exposure form
#'
#' \code{dmsa_power_concordance}: within-couple correlation \code{r_couple}
#' of scores at reliability \code{rel} against the re-pairing null, per
#' unit, and the power to name a unit within a level of \code{units}
#' (Bonferroni bound of maxT). \code{dmsa_power_exposure}: the slope change
#' gamma3 read as the difference of two within-couple correlations
#' (\code{r0} unexposed, \code{r1} exposed, proportion \code{p1}), Fisher z.
#' \code{dmsa_power_surface}: simulation of the corrected dyadic surface
#' (curvature \code{a4} along the incongruence line, partner scores at
#' reliability \code{rel}, couple correlation \code{r_couple}) through the
#' MATH 1.6 offsets with the conditioning guard, the HC contrast statistic
#' against a normal reference; also the guard rate and the median ratio of
#' the corrected curvature to the truth.
#' @param n_couples couples.
#' @param r_couple latent within-couple correlation.
#' @param rel reliability of the scores.
#' @param units family size at the level.
#' @param alpha two-sided level.
#' @return \code{dmsa_power_concordance} / \code{dmsa_power_exposure}: named numeric (power, and the n for .80);
#'   \code{dmsa_power_surface}: named numeric (power, guard_rate, median_a4_ratio).
#' @examples
#' ## within-couple correlation 0.2, 150 couples, reliability 0.7
#' dmsa_power_concordance(n_couples = 150, r_couple = 0.2)
#' ## an exposure moving it from 0.1 to 0.3, half the couples exposed
#' dmsa_power_exposure(n_couples = 150, r0 = 0.1, r1 = 0.3)
#' ## the corrected dyadic surface by simulation (20 replicates: quick)
#' dmsa_power_surface(n = 150, a4 = 0.3, reps = 20, mode = "t")
#' @export
dmsa_power_concordance <- function(n_couples, r_couple, rel = 0.7, units = 1L, alpha = 0.05) {
  c(power_raw = dmsa_power_slope(r_couple, n_couples, rel, rel, 0, alpha),
    power_named = dmsa_power_slope(r_couple, n_couples, rel, rel, 0, alpha / max(units, 1)),
    n_for_80 = dmsa_n_slope(r_couple, 0.80, rel, rel, 0, alpha))
}
#' @rdname dmsa_power_concordance
#' @param r0,r1 within-couple correlations without / with the exposure.
#' @param p1 proportion exposed.
#' @export
dmsa_power_exposure <- function(n_couples, r0, r1, p1 = 0.5, rel = 0.7, alpha = 0.05) {
  pw <- function(nc) { z0 <- atanh(r0 * rel); z1 <- atanh(r1 * rel); n0 <- nc * (1 - p1); n1 <- nc * p1
    se <- sqrt(1 / (n0 - 3) + 1 / (n1 - 3)); z <- (z1 - z0) / se
    stats::pnorm(z - stats::qnorm(1 - alpha / 2)) + stats::pnorm(-z - stats::qnorm(1 - alpha / 2)) }
  nn <- 20; while (pw(nn) < 0.80 && nn < 1e5) nn <- nn + 2
  c(power = pw(n_couples), n_for_80 = nn)
}
#' @rdname dmsa_power_concordance
#' @param n actor rows of the surface.
#' @param a4 latent curvature along the incongruence line.
#' @param b1,b2 actor and partner linear effects.
#' @param reps replicates.
#' @param seed Optional integer. An integer makes the draws reproducible
#'   and leaves the session's random-number state unchanged; \code{NULL}
#'   draws from the session's stream and advances it, as \code{sample()}
#'   does.
#' @param mode,B \code{"perm"} (default) runs the Freedman-Lane contrast test
#'   with \code{B} permutations; the HC contrast statistic against a normal
#'   reference (\code{"t"}) is conservative for the corrected surface.
#' @export
dmsa_power_surface <- function(n, a4, r_couple = 0.1, rel = 0.7, b1 = 0.2, b2 = 0.1, reps = 500L, alpha = 0.05, seed = 2L,
                               mode = c("perm", "t"), B = 199L) {
  mode <- match.arg(mode)
  if (!is.null(seed)) withr::local_seed(seed); b3 <- a4 / 4; b5 <- a4 / 4; b4 <- -a4 / 2      # a4 = b3 - b4 + b5
  rej <- rep(NA, reps); ratio <- rep(NA_real_, reps); guard <- rep(NA, reps)
  xn <- c("act", "par", "act2", "actpar", "par2"); cv <- stats::setNames(c(0, 0, 1, -1, 1), xn)
  for (r in seq_len(reps)) {
    ea <- stats::rnorm(n); eb <- r_couple * ea + sqrt(1 - r_couple^2) * stats::rnorm(n)
    mu <- b1 * ea + b2 * eb + b3 * ea^2 + b4 * ea * eb + b5 * eb^2
    y <- mu + stats::rnorm(n) * sqrt(max(1 - stats::var(mu), .3))
    V <- (1 - rel) / rel; fa <- ea + stats::rnorm(n, 0, sqrt(V)); fb <- eb + stats::rnorm(n, 0, sqrt(V))
    D <- scale(cbind(act = fa, par = fb, act2 = fa^2, actpar = fa * fb, par2 = fb^2, y = y), scale = FALSE)
    mm <- tryCatch(.mm_moments_sq(D, voffset = c(act = V, par = V), products = list(act2 = c("act", "act"), actpar = c("act", "par"), par2 = c("par", "par")), n = n), error = function(e) NULL)
    if (is.null(mm)) next
    perms <- if (mode == "perm") .hier_perms(NULL, n, B) else list()
    fl <- tryCatch(.hier_fl(D, mm$S, mm$Sobs, xn, "y", NULL, n, perms, contrast = cv), error = function(e) NULL)
    if (is.null(fl)) next
    rej[r] <- if (mode == "perm") (1 + sum(abs(fl$tn) >= abs(fl$t))) / (B + 1) <= alpha else abs(fl$t) > stats::qnorm(1 - alpha / 2)
    ratio[r] <- fl$b / a4; guard[r] <- mm$shrink < 1
  }
  c(power = mean(rej, na.rm = TRUE), guard_rate = mean(guard, na.rm = TRUE), median_a4_ratio = stats::median(ratio, na.rm = TRUE), reps_ok = sum(!is.na(rej)))
}

#' @export
print.dmsa_power <- function(x, ...) {
  d <- x$design
  cat(sprintf("Power for %s through the package estimator (%s mode%s; %d reps, n = %d, alpha %.2f)\n", x$method, d$mode,
              if (d$mode == "perm") sprintf(", B = %d", d$B) else "", x$reps_ok, d$n, d$alpha))
  cat(sprintf("  paths (latent scale): a1 %.2f  a3 %.2f  b1 %.2f  b3 %.2f   w_on %s%s   rel X %.2f M %.2f W %.2f Y %.2f%s%s\n",
              d$a1, d$a3, d$b1, d$b3, d$w_on, if (d$quadratic) " + quadratic safeguard" else "", d$rel[["X"]], d$rel[["M"]], d$rel[["W"]], d$rel[["Y"]],
              if (d$k_cov > 0) sprintf("   %d covariates", d$k_cov) else "", if (d$families) "   family blocks" else ""))
  if (identical(d$outcome_type, "binary"))
    cat(sprintf("  outcome: binary, prevalence %.2f, logistic world: b1, b3, c1 and c2 are log-odds per unit; the estimates of b1 and b3 are risk differences\n", d$prevalence))
  cat("  power: ", paste(sprintf("%s %.2f", names(x$power), x$power), collapse = "   "), "\n", sep = "")
  cat("  mean estimate / truth: ", paste(sprintf("%s %.3f/%.2f", colnames(x$estimates), x$estimates["mean_estimate", ], x$estimates["truth", ]), collapse = "   "),
      sprintf("   guard fired in %.0f%% of reps\n", 100 * x$guard_rate), sep = "")
  invisible(x)
}
