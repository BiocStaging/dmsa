## Table of the tone-level gate: one row per cell. Used by the pilot and by the verdict script.
read_cells <- function(dir) { fs <- list.files(file.path(dir, "cells"), pattern = "\\.rds$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) { z <- readRDS(f); R <- z$R; c0 <- z$cell; eff <- c0$effect == 1
    rb <- function(x, o) if (eff) mean(R[, x]) / mean(R[, o]) - 1 else NA_real_
    rp <- function(x, y, ox, oy) if (eff) mean(R[, x] * R[, y]) / mean(R[, ox] * R[, oy]) - 1 else NA_real_
    se <- function(x, y, ox, oy) if (eff) { u <- R[, x] * R[, y]; v <- R[, ox] * R[, oy]; q <- mean(u) / mean(v); stats::sd(u - q * v) / sqrt(nrow(R)) / mean(v) } else NA_real_
    lv <- function(p) if (eff) NA_real_ else mean(R[, p] <= .05)
    data.frame(id = c0$id, like = c0$like, reps = nrow(R), failed = z$failed, shared = c0$shared, test = mean(R[, "p_test"] < .05),
      claimed = mean(R[, "claimed"]), true = mean(R[, "true"]), claimed_c = mean(R[, "claimed_c"]), true_c = mean(R[, "true_c"]), single = mean(R[, "single"]), single_c = mean(R[, "single_c"]),
      pres_a = rb("a", "oa"), pres_b = rb("b", "ob"), pres_ab = rp("a", "b", "oa", "ob"), cen_a = rb("ca", "coa"), cen_b = rb("cb", "cob"), cen_ab = rp("ca", "cb", "coa", "cob"), se_cen_ab = se("ca", "cb", "coa", "cob"),
      lev_pa = lv("pa"), lev_pb = lv("pb"), lev_ca = lv("cpa"), lev_cb = lv("cpb"), lev_ca2 = lv("cpa2"), lev_cb2 = lv("cpb2"), stringsAsFactors = FALSE) })) }
show_cells <- function(S) { P <- S; n <- vapply(P, is.numeric, NA); P[n] <- lapply(P[n], round, 3); options(width = 200)
  print(P[, 1:12], row.names = FALSE); cat("\nbias of a, b and the indirect effect against the oracle: present and centered\n"); print(P[P$pres_ab == P$pres_ab & !is.na(P$pres_ab), c(1:2, 13:19)], row.names = FALSE)
  cat("\nrejection at .05 where no path exists: present (pa, pb), centered as it is (ca, cb), centered with t rescaled (ca2, cb2)\n"); print(P[!is.na(P$lev_pa), c(1:2, 20:25)], row.names = FALSE) }
if (sys.nframe() == 0L) { a <- commandArgs(TRUE); S <- read_cells(a[1]); show_cells(S); utils::write.csv(S, paste0(a[1], ".csv"), row.names = FALSE) }
