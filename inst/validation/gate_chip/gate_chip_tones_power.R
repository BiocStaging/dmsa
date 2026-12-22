## Power and precision in the second gate, from the saved replicates (no line was set for these)
fs <- list.files("gate_chip_tones_out/cells", full.names = TRUE)
S <- do.call(rbind, lapply(fs, function(f) { z <- readRDS(f); R <- as.data.frame(z$R); c0 <- z$cell
  j <- function(x, y) mean(pmax(R[[x]], R[[y]]) <= .05); ab <- R$a * R$b; cab <- R$ca * R$cb; o <- mean(R$oa * R$ob); co <- mean(R$coa * R$cob)
  data.frame(id = c0$id, like = c0$like, eff = c0$effect, n = nrow(R), pa = mean(R$pa <= .05), pb = mean(R$pb <= .05), pab = j("pa", "pb"),
    ca = mean(R$cpa2 <= .05), cb = mean(R$cpb2 <= .05), cab = j("cpa2", "cpb2"), oracle = o, oracle_c = co, oa = mean(R$oa), est = mean(ab), sd = sd(ab), est_c = mean(cab), sd_c = sd(cab),
    rmse = sqrt(mean((ab - o)^2)), rmse_c = sqrt(mean((cab - co)^2))) }))
n <- vapply(S, is.numeric, NA); P <- S; P[n] <- lapply(P[n], round, 3); options(width = 220); print(P, row.names = FALSE); write.csv(S, "gate_chip_tones_power.csv", row.names = FALSE)
