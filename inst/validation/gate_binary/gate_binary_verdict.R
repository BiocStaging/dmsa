## Verdicts of the binary-outcome gate against the criteria fixed in the plan (19 Dec 2026).
## Criterion 1: joint tests <= .055 at null corners. Criterion 2: each path test at its own true null
## <= .064 (fast reading, 1,000 replicates) or <= .075 (permutation, 300 replicates).
## Criterion 3: corrected b and a*b within 5% of the oracle at reliability .70 and .85. Criterion 4: failed fits < 1%.
mode <- if (identical(Sys.getenv("GATE_MODE"), "perm")) "perm" else "t"
S <- read.csv(paste0("gate_binary_summary_", mode, ".csv"), stringsAsFactors = FALSE)
path_max <- if (mode == "perm") .075 else .064
for (k in c("rej_a3", "rej_b3", "rej_IMM", "b1_oracle", "bias_b1", "bias_ab", "naive_ab")) S[[k]] <- suppressWarnings(as.numeric(S[[k]]))
nulls <- list("both paths null" = c("rej_a1", "rej_b1"), "b null" = "rej_b1", "a null" = "rej_a1",
              "b null, a3 true" = "rej_b1", "b null, a3 true, XW acts on Y" = "rej_b1",
              "a3 = b3 = 0" = c("rej_a3", "rej_b3"), "a3 only" = c("rej_b1", "rej_b3"), "b3 only" = c("rej_a1", "rej_a3"))
S$joint <- ifelse(!S$moderator, S$rej_IE, ifelse(S$w_on == "both", S$rej_IMM, pmax(S$rej_IMM, S$rej_IE)))
S$path_worst <- vapply(seq_len(nrow(S)), function(i) { k <- nulls[[S$corner[i]]]; if (is.null(k)) NA_real_ else max(unlist(S[i, k])) }, 0)
S$crit1 <- S$joint <= .055; S$crit2 <- S$path_worst <= path_max
S$crit3 <- abs(S$bias_b1) <= .05 & abs(S$bias_ab) <= .05
S$verdict <- "reported"
lv <- S$judge == "level"; S$verdict[lv] <- ifelse(S$crit1[lv] & S$crit2[lv], "pass", "fail")
bs <- S$judge == "bias" & S$relM >= .70; S$verdict[bs] <- ifelse(S$crit3[bs], "pass", "fail")
write.csv(S, paste0("gate_binary_verdicts_", mode, ".csv"), row.names = FALSE)
cat("mode", mode, "| cells", nrow(S), "| failed fits, max share", max(S$failed), "\n"); print(table(group = S$group, S$verdict))
cat("level cells:", sum(lv), "| fail criterion 1 (joint):", sum(lv & !S$crit1), "| fail criterion 2 (path):", sum(lv & !S$crit2), "| fail either:", sum(lv & S$verdict == "fail"), "\n")
cat("level cells failing criterion 1 only where the joint test equals a path test (one path true):", sum(lv & !S$crit1 & S$crit2), "\n")
cat("bias cells judged:", sum(bs), "| fail:", sum(bs & S$verdict == "fail"), "\n")
print(S[bs & S$verdict == "fail", c("id", "n", "prev", "relM", "events", "bias_b1", "bias_ab")], digits = 3, row.names = FALSE)
g <- S[lv, ]; cat("by group: joint max / path worst max / n fail\n")
print(data.frame(joint_max = round(tapply(g$joint, g$group, max), 3), path_max = round(tapply(g$path_worst, g$group, max), 3), fail = tapply(g$verdict == "fail", g$group, sum), cells = tapply(g$verdict, g$group, length)))
if (mode == "t") { C <- S[S$group == "C" & lv, ]; cat("group C: a3 at its null", range(C$rej_a3[C$corner != "a3 only"]), "| b3 at its null", range(C$rej_b3[C$corner != "b3 only"]), "| union", range(C$rej_IMM), "\n") }
