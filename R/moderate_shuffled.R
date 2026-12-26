# ============================================================================
# moderate_shuffled.R - p against shuffled moderators, beside the p values of
# the moderated test.
#
# The permutation p of the moderated test shuffles the residuals of the reduced
# model and keeps the moderator where it is. It asks whether the interaction is
# larger than chance. A few people with an extreme score and an unusual outcome
# can make that answer "yes" for almost any moderator. This companion asks the
# other question: is the interaction larger than the one that the same unit
# gives when the moderator is dealt out again among the participants? The
# moderator keeps its own distribution, blocks move whole, and with two
# moderators each person's pair stays together.
#
# It names nothing and changes nothing: it has its own random stream, and
# every other column of the moderation table is what it was without it.
# ============================================================================

.MOD_SHUFFLE_BREAK <- 199L   # the breakpoint form searches 15 places per shuffle

.ms_arg <- function(x) {
  if (is.null(x) || isFALSE(x)) return(0L)
  if (isTRUE(x)) return(999L)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
      x != round(x))
    stop("`mod_shuffles` must be a whole number of shuffled moderators ",
         "(default 999), or FALSE / 0 to turn the comparison off", call. = FALSE)
  if (x > 0 && x < 99)
    stop("`mod_shuffles` below 99 cannot give a p value under .01; use at ",
         "least 99, or FALSE / 0 to turn the comparison off", call. = FALSE)
  as.integer(x)
}

## t of the tested column, and 1/se, for every column of X at once, under one
## arrangement `W` of the moderators. The same numbers as row 1 of .mod_reg().
.ms_reg <- function(X, D, W, C, yt, tr) {
  k <- ncol(W); curved <- !is.null(D); p <- ncol(X); n <- nrow(X)
  q <- qr(tr(cbind(W, C))); Qz <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  y <- yt - as.numeric(Qz %*% crossprod(Qz, yt))
  parts <- if (curved)
    c(lapply(seq_len(k), function(j) X * W[, j]),
      lapply(seq_len(k), function(j) D * W[, j])) else
    lapply(seq_len(k), function(j) X * W[, j])
  A <- do.call(cbind, parts); A <- tr(A)
  A <- A - Qz %*% crossprod(Qz, A); m <- length(parts)
  yA <- as.numeric(crossprod(A, y)); yy <- sum(y^2); df <- n - q$rank - m
  r <- vapply(seq_len(p), function(j) {
    i <- j + p * (seq_len(m) - 1L); G <- crossprod(A[, i, drop = FALSE])
    s <- sqrt(diag(G)); if (any(!is.finite(s)) || any(s <= 0)) return(c(NA, NA))
    R <- tryCatch(chol(G / outer(s, s)), error = function(e) NULL)
    if (is.null(R) || R[m, m] < 1e-5) return(c(NA_real_, NA_real_))
    ## the last pivot is the tested column given all the others
    z <- backsolve(R, yA[i] / s, transpose = TRUE)
    sg <- sqrt(max(yy - sum(z^2), 1e-300) / df)
    c(z[m] / sg, s[m] * R[m, m] / sg)
  }, numeric(2))
  list(t = r[1L, ], i = r[2L, ])
}

## p_shuffled for every unit and form of one outcome
.mod_shuffled <- function(frame, oc, ul, S) {
  cx <- .mod_context(frame, oc, draws = FALSE); n <- length(cx$y_raw)
  withr::local_seed((frame$seed %||% 1L) + 7919L)
  k <- ncol(cx$W); C <- cx$Z[, -seq_len(k), drop = FALSE]
  yt <- as.numeric(cx$tr(cbind(cx$y_raw)))
  wt <- frame$weighting %||% "combined"; wf <- frame$w_floor %||% 1.5
  rws <- split(seq_len(n), cx$block); strata <- split(seq_along(rws), lengths(rws))
  draw <- function() { ix <- integer(n)
    for (st in strata) ix[unlist(rws[st], use.names = FALSE)] <-
      unlist(rws[st[sample.int(length(st))]], use.names = FALSE)
    ix }
  IX <- c(list(seq_len(n)), lapply(seq_len(S), function(b) draw()))
  J <- list()
  for (lv in names(ul)) for (fam in names(ul[[lv]])) for (u in names(ul[[lv]][[fam]]))
    J[[length(J) + 1L]] <- list(lv = lv, fam = fam, unit = u,
      columns = ul[[lv]][[fam]][[u]]$columns,
      alignment = ul[[lv]][[fam]][[u]]$alignment)
  cols <- unique(unlist(lapply(J, `[[`, "columns")))
  Y <- .mod_probes(frame$M[, cols, drop = FALSE])[cx$keep, , drop = FALSE]
  okc <- apply(Y, 2, function(z) all(is.finite(z))); Y[, !okc] <- 0
  sc <- list()
  J <- lapply(J, function(j) {
    j$m <- .mod_mult(j$alignment); j$m[!okc[j$columns]] <- 0
    j$use <- which(j$m != 0)
    one <- rep(1, length(j$m))
    r <- if (wt == "flat") one else dmsa_relweights(Y[, j$columns, drop = FALSE],
      rep(1L, length(j$m)), j$m, w_floor = wf)
    j$eng <- switch(wt, flat = list(flat = one), reliability = list(reliability = r),
                    combined = list(flat = one, reliability = r))
    j$key <- paste(j$columns, sign(j$m))
    j })
  for (i in seq_along(J)) if (length(J[[i]]$use) > 1L) for (e in names(J[[i]]$eng)) {
    w <- J[[i]]$m * J[[i]]$eng[[e]]
    sc[[paste("score", i, e)]] <- as.numeric(
      scale(Y[, J[[i]]$columns, drop = FALSE] %*% w / sum(abs(w)))) }
  keys <- unique(unlist(lapply(J, function(j) j$key[j$use])))
  if (!length(keys)) return(NULL)
  X <- Y[, sub(" -?1$", "", keys), drop = FALSE] *
    rep(as.numeric(sub("^.* ", "", keys)), each = n)
  colnames(X) <- keys
  if (length(sc)) X <- cbind(X, do.call(cbind, sc))
  forms <- .mod_forms(frame$type)
  do.call(rbind, lapply(forms, function(form) {
    nd <- if (form == "breakpoint") min(S, .MOD_SHUFFLE_BREAK) else S
    cuts <- if (form == "breakpoint") .MOD_CUTS else NA_real_
    Ds <- lapply(cuts, function(q) if (form == "linear") NULL else
      apply(X, 2, function(x) .mod_dep(x, form, if (is.na(q)) NULL else
        unname(stats::quantile(x, q)))))
    ST <- lapply(J, function(j) lapply(j$eng, function(e)
      matrix(-Inf, nd + 1L, 3L)))
    for (b in seq_len(nd + 1L)) {
      W <- cx$W[IX[[b]], , drop = FALSE]
      for (q in seq_along(cuts)) {
        r <- .ms_reg(X, Ds[[q]], W, C, yt, cx$tr)
        names(r$t) <- names(r$i) <- colnames(X)
        for (i in seq_along(J)) { j <- J[[i]]
          t0 <- r$t[j$key[j$use]]; i0 <- r$i[j$key[j$use]]; ok <- is.finite(t0)
          if (!any(ok)) next
          for (e in names(j$eng)) {
            w <- (abs(j$m) * j$eng[[e]])[j$use][ok]; if (!sum(w)) next
            tv <- t0[ok]; iv <- i0[ok]
            A <- abs(sum(tv * iv * w)) / sqrt(sum(iv^2 * w^2))
            B <- if (length(j$use) > 1L) abs(r$t[[paste("score", i, e)]]) else
              abs(tv[1L])
            v <- c(A, B, sum(tv^2 * w) / sum(w))
            ST[[i]][[e]][b, ] <- pmax(ST[[i]][[e]][b, ], v, na.rm = TRUE)
          }
        }
      }
    }
    do.call(rbind, lapply(seq_along(J), function(i) {
      j <- J[[i]]
      s <- lapply(ST[[i]], function(m) { m[!is.finite(m)] <- NA_real_
        list(A = m[, 1L, drop = FALSE], B = m[, 2L, drop = FALSE],
             C = m[, 3L, drop = FALSE]) })
      p <- if (all(vapply(s, function(z) is.finite(z$A[1L]), NA)))
        .mod_family_table(s, "maxT")$p_unit else NA_real_
      data.frame(outcome = oc, level = j$lv, family = j$fam, unit = j$unit,
                 form = form, p_shuffled = p, n_shuffles = nd,
                 stringsAsFactors = FALSE)
    }))
  }))
}

## the column joined to the moderation table; NA where it was not asked for
.mod_add_shuffled <- function(table, frame, oc, ul) {
  table$p_shuffled <- NA_real_; table$n_shuffles <- 0L
  S <- frame$mod_shuffles %||% 0L
  if (S < 1L || identical(frame$frame_role, "outcome")) return(table)
  p <- .rp_try("moderation: comparison with shuffled moderators",
               .mod_shuffled(frame, oc, ul, S), outcome = oc,
               fallback = "p_shuffled left empty")
  if (is.null(p)) return(table)
  ky <- function(d) paste(d$level, d$family, d$unit, d$form, sep = "\r")
  i <- match(ky(table), ky(p))
  table$p_shuffled <- p$p_shuffled[i]; table$n_shuffles <- p$n_shuffles[i]
  table
}

## (a table made before 0.99.45 has no such column)
.ms_words <- function(h) {
  p <- h$p_shuffled %||% rep(NA_real_, nrow(h))
  ifelse(is.finite(p), sprintf("; against shuffled moderators p = %.3f", p), "")
}

## the explanation in summary.md
.ms_md <- function(frame, MOD) {
  if (!any(is.finite(MOD$p_shuffled))) return(character(0))
  a <- frame$alpha %||% .05
  h <- MOD[MOD$selected & MOD$distinct & is.finite(MOD$p_shuffled), , drop = FALSE]
  two <- nzchar(frame$mod2)
  out <- c("", "**Beside the naming rule: p against shuffled moderators.**",
    paste0("`p_shuffled` asks a second question. The p values above ask whether ",
      "the interaction is larger than chance. `p_shuffled` asks whether it is ",
      "larger than the interaction that the same unit gives when ",
      if (two) paste0("the values of the two moderators (", .lab(frame, frame$mod),
                      " and ", .lab(frame, frame$mod2),
                      ", each person's pair kept together)")
      else paste0("the values of ", .lab(frame, frame$mod)),
      " are dealt out again among the participants",
      if (length(frame$block_cols)) ", with blocks moved whole" else "", " (",
      format(max(MOD$n_shuffles), big.mark = ","), " times). A low value says that the ",
      "result belongs to this moderator; a high one says that another variable ",
      "with the same distribution would often do as well, as happens when a few ",
      "people with extreme scores carry the interaction. It is an addition: ",
      "it is not corrected for the number of units, it names nothing, and a ",
      "named unit stays named whatever its value."))
  if (nrow(h)) { ab <- h$p_shuffled < a
    lst <- function(z) paste(sprintf("%s (%s, %.3f)", .rp_unit_label(frame, z$unit,
      z$level), z$level, z$p_shuffled), collapse = "; ")
    h <- h[order(h$p_shuffled), , drop = FALSE]; ab <- h$p_shuffled < a
    out <- c(out, "", sprintf("Of the %d named unit%s, %d %s below %s against shuffled moderators%s",
      nrow(h), if (nrow(h) == 1L) "" else "s", sum(ab), if (sum(ab) == 1L) "is" else "are",
      format(a), if (any(ab)) paste0(": ", lst(h[ab, ]), ".") else "."),
      if (any(!ab)) c("", paste0("Not below: ", lst(h[!ab, ]),
        ". Read these with the figure in hand, and see how far they rest on a few people.")))
  }
  out
}
