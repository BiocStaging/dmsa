## ---------------------------------------------------------------------------
## Binary outcomes in the path methods (0.99.38; Decisions 70 to 72 of 19 and
## 20 December 2026). The screen is a linear probability model. An observed
## column enters the structural core centered and unscaled, so a 0/1 outcome
## already gives paths on the risk scale; the gate of December 2026 ran on
## exactly that (inst/validation/gate_binary). Nothing in this file touches
## the estimator or its tests. These helpers declare the outcome's type, code
## it, guard the call, count events, and label the output.
## ---------------------------------------------------------------------------

## fewer events or non-events than this draws a warning (the gate: about 15
## events gave a 5.3% overestimate of the indirect effect)
.bin_min_class <- 25L

## the declaration, read once at the top of a call: list(type, internal).
## `internal` marks a call that the package makes itself (the levels of
## dmsa_mediate(), the sensitivity battery of dmsa_modmed()): its caller has
## already printed the messages and applied the guards.
.bin_type <- function(outcome_type) {
  internal <- isTRUE(attr(outcome_type, "internal"))
  if (identical(as.character(outcome_type), "logistic"))
    stop("outcome_type = \"logistic\" is an outcome type of dmsa_frame(). Here a two-valued outcome is ",
         "outcome_type = \"binary\": a linear probability model, whose paths are risk differences.", call. = FALSE)
  list(type = match.arg(as.character(outcome_type), c("gaussian", "binary")),
       internal = internal)
}
.bin_internal <- function(type) structure(type, internal = TRUE)

## exactly two distinct values among the non-missing entries
.bin_two_valued <- function(v) length(unique(v[!is.na(v)])) == 2L

## the message for a two-valued outcome that was not declared: nothing switches
.bin_hint <- function(name, arg)
  message("'", name, "' takes two values and is analyzed as a continuous outcome. ",
          "Declare outcome_type = \"binary\" for risk-difference labels, the event ",
          "counts and the checks of a binary outcome (", arg, " coded as a logical, ",
          "a two-level factor or 0/1).")

## code a declared binary outcome as 0/1; the event is the value coded 1
.bin_code <- function(v, name) {
  bad <- function(why)
    stop("outcome_type = \"binary\": '", name, "' ", why, ". A binary outcome is a ",
         "logical column, a factor with two levels (the second level is the ",
         "event) or a numeric column of 0 and 1 (1 is the event).", call. = FALSE)
  if (is.logical(v))
    return(list(y = as.numeric(v), event = "TRUE", reference = "FALSE"))
  if (is.factor(v)) {
    if (nlevels(v) != 2L) bad(sprintf("is a factor with %d levels", nlevels(v)))
    return(list(y = as.numeric(v) - 1, event = levels(v)[2L], reference = levels(v)[1L]))
  }
  if (is.numeric(v)) {
    if (!all(unique(v[!is.na(v)]) %in% c(0, 1))) bad("holds values other than 0 and 1")
    return(list(y = as.numeric(v), event = "1", reference = "0"))
  }
  bad(sprintf("is of class %s", class(v)[1L]))
}

## the record of a binary outcome on the analyzed rows; refuses one class
.bin_record <- function(y01, name, code) {
  ev <- sum(y01 == 1); ne <- sum(y01 == 0)
  if (ev == 0L || ne == 0L)
    stop("outcome_type = \"binary\": on the ", length(y01), " complete rows '", name,
         "' has ", ev, " event(s) and ", ne, " non-event(s); both are needed.", call. = FALSE)
  list(outcome = name, event = code$event, reference = code$reference,
       n = length(y01), events = ev, nonevents = ne, prevalence = ev / length(y01),
       scale = "risk difference", outside01 = NA_real_, notes = character())
}

## the note and the warning for a small class
.bin_small <- function(b) {
  if (min(b$events, b$nonevents) >= .bin_min_class) return(NULL)
  sprintf("%d event(s) and %d non-event(s): with fewer than %d of either, the indirect effect was overestimated in simulation (5%% at about 15 events) and its test is less reliable",
          b$events, b$nonevents, .bin_min_class)
}

## moderation in the outcome equation is a claim on the risk scale
.bin_stage2 <- "moderation in the outcome equation (second stage or direct effect) is a statement about risk differences; an interaction on the risk scale need not be one on the odds scale, and the reverse"

## The share of fitted risks outside 0 to 1, from the ordinary least-squares
## linear probability fit of the outcome on the measured columns of the
## outcome equation (the scores as measured: a check of the linear form, not
## the corrected estimate). Under a chip transform the fit is on the
## transformed columns, and the fitted risk is the outcome minus the residual.
.bin_outside <- function(y01, y_analyzed, Z) {
  if (is.null(Z)) return(NA_real_)
  r <- tryCatch(stats::lm.fit(cbind(1, as.matrix(Z)), as.numeric(y_analyzed))$residuals,
                error = function(e) NULL)
  if (is.null(r) || anyNA(r)) return(NA_real_)
  fv <- y01 - r
  mean(fv < 0 | fv > 1)
}

## the measured columns of the outcome equation of dmsa_modmed(), rebuilt
## from the engine's term names (a role, a product "u:v", a square "u^2", a
## covariate)
.bin_design <- function(terms, meas, covM, within = NULL) {
  prod2 <- function(a, b) { if (is.null(within)) return(cen(a) * cen(b))              # products under chip_effect = "fixed"
    D <- cbind(cen(a), cen(b), 0); colnames(D) <- c(a, if (b == a) ".b" else b, "p"); V <- stats::setNames(c(meas[[a]]$V, meas[[b]]$V), c(a, b))
    .chip_products(D, list(p = c(a, b)), V, within)$D[, "p"] }
  cen <- function(v) meas[[v]]$f - mean(meas[[v]]$f)
  cols <- lapply(terms, function(tm) {
    if (tm %in% names(meas)) return(cen(tm))
    if (!is.null(covM) && tm %in% colnames(covM)) return(as.numeric(covM[, tm]))
    if (grepl("\\^2$", tm) && sub("\\^2$", "", tm) %in% names(meas))
      return(prod2(sub("\\^2$", "", tm), sub("\\^2$", "", tm)))
    pr <- strsplit(tm, ":", fixed = TRUE)[[1L]]
    if (length(pr) == 2L && all(pr %in% names(meas))) return(prod2(pr[1L], pr[2L]))
    NULL
  })
  if (!length(cols) || any(vapply(cols, is.null, logical(1)))) return(NULL)
  do.call(cbind, cols)
}

## a bootstrap resample without events or without non-events is drawn again
## (rows, or whole blocks when `brows` is given) and counted
.bin_redraw <- function(ix, y01, brows, n, max_tries = 100L) {
  k <- 0L
  while (length(unique(y01[ix])) < 2L && k < max_tries) {
    ix <- if (is.null(brows)) sample.int(n, n, replace = TRUE) else
      unlist(brows[sample.int(length(brows), length(brows), replace = TRUE)], use.names = FALSE)
    k <- k + 1L
  }
  list(ix = ix, n = k)
}

## the paths of the outcome equation, by the engine's path names
.bin_ypath <- function(nm) grepl("^(b|c'?)\\[", nm)

## console lines shared by print.dmsa_modmed() and print.dmsa_mediate()
.bin_print <- function(x) {
  b <- x$binary
  if (is.null(b)) return(invisible(NULL))
  cat(sprintf("  outcome: %s, binary (event = %s): %d events, %d non-events, prevalence %.3f\n",
              b$outcome, b$event, b$events, b$nonevents, b$prevalence))
  cat("  scale:   paths into the outcome and every indirect effect are risk differences\n",
      "           (per SD of a latent or composite predictor, per unit of an observed one)\n", sep = "")
  if (is.finite(b$outside01))
    cat(sprintf("  fitted risks outside 0 to 1: %.1f%% of rows (least-squares linear probability fit)\n",
                100 * b$outside01))
  for (nt in b$notes) cat("  NOTE: ", nt, "\n", sep = "")
  invisible(NULL)
}

## one-row table for dmsa_report()
.bin_table <- function(x) {
  b <- x$binary
  if (is.null(b)) return(NULL)
  data.frame(outcome = b$outcome, event = b$event, reference = b$reference, n = b$n,
             events = b$events, nonevents = b$nonevents, prevalence = b$prevalence,
             scale = b$scale, fitted_outside_0_1 = b$outside01,
             bootstrap_redrawn = if (is.null(x$ci$redrawn)) NA_integer_ else x$ci$redrawn,
             stringsAsFactors = FALSE)
}
