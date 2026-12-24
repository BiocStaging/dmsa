#!/usr/bin/env Rscript
## Reads the finished cells and holds them against the lines written in the outline before the run.
OUT <- Sys.getenv("GATE_OUT", "gate_logit_out"); f <- list.files(OUT, "^L[0-7]\\.csv$", full.names = TRUE); d <- do.call(rbind, lapply(f, utils::read.csv)); rownames(d) <- d$cell
if (nrow(d) != 8L) stop("cells finished: ", nrow(d), " of 8", call. = FALSE)
s <- d; for (k in names(s)) if (is.numeric(s[[k]])) s[[k]] <- signif(s[[k]], 3); options(width = 200)
print(s[, c("cell", "n", "prevalence", "b", "moderated", "nie_true", "nie_oracle", "nie_est", "dif_true", "dif_oracle", "dif_est", "b_oracle", "b_est")], row.names = FALSE); cat("\n")
print(s[, c("cell", "cover_nie", "excl0_nie", "cover_dif", "excl0_dif", "sd_ratio", "failed", "boot_lost", "reps", "reps_cover", "minutes")], row.names = FALSE)
v <- function(txt, x, ok) cat(sprintf("%-94s %s\n", paste0(txt, ": ", x), if (isTRUE(ok)) "pass" else "FAIL")); p <- function(x, k = 3) paste(sprintf(paste0("%.", k, "f"), x), collapse = " "); cat("\n---- the lines ----\n"); e <- d$cell != "L3"
r <- d$nie_est[e] / d$nie_oracle[e] - 1; v("line 1  mediated effect against the true-score analysis, all cells but L3 (within .05)", p(r), all(abs(r) <= .05))
v("line 2  no effect of the mediator, L3 (within .002 of 0)", p(d["L3", "nie_est"], 4), abs(d["L3", "nie_est"]) <= .002)
r5 <- d["L5", "dif_est"] / d["L5", "dif_oracle"] - 1; r6 <- d["L6", "dif_est"] - d["L6", "dif_oracle"]; v("line 3  moderated difference, L5 (within .05) and L6 (within .005)", paste(p(r5), p(r6, 4)), abs(r5) <= .05 && abs(r6) <= .005)
cv <- c(d$cover_nie, d$cover_dif[d$moderated]); v("line 4  coverage of the 95% interval, eight effects and two differences (.92 to .98)", p(cv), all(cv >= .92 & cv <= .98))
v("line 5  interval excludes 0 with no effect, L3 (at most .075)", p(d["L3", "excl0_nie"]), d["L3", "excl0_nie"] <= .075)
v("line 6  failed fits (at most .01) and bootstrap draws lost (at most .02)", paste(p(max(d$failed)), p(max(d$boot_lost))), max(d$failed) <= .01 && max(d$boot_lost) <= .02)
