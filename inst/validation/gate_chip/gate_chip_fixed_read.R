## Tables of the third gate; used by the pilot and by the verdict script.
rd <- function(dir) { fs <- list.files(file.path(dir, "cells"), "\\.rds$", full.names = TRUE); z <- lapply(fs, readRDS); names(z) <- vapply(z, `[[`, "", "id"); z }
std_tab <- function(Z) do.call(rbind, lapply(Z[!substr(names(Z), 1, 1) %in% c("C", "E")], function(z) { R <- z$R; g <- function(v, q) { k <- paste0(v, ".", q); if (k %in% colnames(R)) R[, k] else NA }
  qs <- c(a = "a[X]", b = "b[M]", a3 = "a[X:W]", b3 = "b[M:W]", ie = "ie"); al <- c(a = z$cell$a, b = z$cell$b, a3 = z$cell$a3, b3 = z$cell$b3, ie = z$cell$a * z$cell$b)
  row <- data.frame(id = z$id, like = z$cell$like, reps = nrow(R), failed = z$failed, stringsAsFactors = FALSE)
  for (v in c("r", "f")) for (q in names(qs)) row[[paste0("bias_", v, "_", q)]] <- if (al[[q]] != 0) mean(g(v, qs[[q]])) / mean(g("o", qs[[q]])) - 1 else NA
  for (q in names(qs)) row[[paste0("se_", q)]] <- if (al[[q]] != 0) { u <- g("f", qs[[q]]); w <- g("o", qs[[q]]); r <- mean(u) / mean(w); stats::sd(u - r * w) / sqrt(nrow(R)) / abs(mean(w)) } else NA
  for (v in c("r", "f")) for (q in names(qs)[1:4]) row[[paste0("rej_", v, "_", q)]] <- mean(g(v, paste0("p.", qs[[q]])) <= .05)
  row }))
show <- function(T, cols, lab) { P <- T[, c("id", "like", "reps", cols)]; for (k in cols) P[[k]] <- ifelse(is.na(P[[k]]), "", sprintf("%.3f", P[[k]])); P <- P[apply(P[, cols] != "", 1, any), ]; names(P) <- c("id", "like", "reps", sub("^(bias|rej)_", "", cols)); cat("\n", lab, "\n", sep = ""); print(P, row.names = FALSE) }
lev_tab <- function(Z) do.call(rbind, lapply(Z[substr(names(Z), 1, 1) == "E"], function(z) { R <- z$R; do.call(rbind, lapply(c("r", "f"), function(v) { p <- function(k) mean(R[, paste0(v, ".", k)] <= .05)
  data.frame(id = z$id, chip = c(r = "random", f = "fixed")[[v]], reps = nrow(R), failed = z$failed, module = p("fw_mod"), gene = p("fw_gene"), probe = p("fw_probe"), tree = p("tree"), hit_level = p("hit_level"), hit_tree = p("hit_tree"), hit_est = mean(R[, paste0(v, ".hit_est")]), truth = mean(R[, "truth"])) })) }))
cov_tab <- function(Z) do.call(rbind, lapply(Z[substr(names(Z), 1, 1) == "C"], function(z) { R <- z$R; data.frame(id = z$id, like = z$cell$like, reps = nrow(R), failed = z$failed, truth = z$truth[[if (z$cell$w == "none") "ie" else "th"]], mean_est = mean(R[, "est"]), coverage = mean(R[, "in_"]), sd_est = stats::sd(R[, "est"]), sd_boot = mean(R[, "sdb"]), lost = mean(R[, "lost"])) }))
if (sys.nframe() == 0L) { options(width = 210); Z <- rd(commandArgs(TRUE)[1]); T <- std_tab(Z)
  if (!is.null(T)) { show(T, paste0("bias_", rep(c("r", "f"), each = 5), "_", c("a", "b", "a3", "b3", "ie")), "relative bias against the true score (r = random, f = fixed)"); show(T, paste0("se_", c("a", "b", "a3", "b3", "ie")), "Monte Carlo SE of the fixed bias"); show(T, paste0("rej_", rep(c("r", "f"), each = 4), "_", c("a", "b", "a3", "b3")), "rejection at .05") }
  L <- lev_tab(Z); if (!is.null(L)) { cat("\nlevels\n"); print(format(L, digits = 3), row.names = FALSE) }; K <- cov_tab(Z); if (!is.null(K)) { cat("\ncoverage\n"); print(format(K, digits = 3), row.names = FALSE) } }
