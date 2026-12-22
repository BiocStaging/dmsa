## Extended permutation reading of the binary-outcome gate (108 level cells, 1,000 replicates, 499 permutations).
## Lines written in the outline doc before the run: each path test at its own true null <= .064;
## joint tests (indirect effect, union) <= .064; failed fits < 1%.
S <- read.csv("gate_binary_summary_perm_full.csv", stringsAsFactors = FALSE)
for (k in c("rej_a3", "rej_b3", "rej_IMM")) S[[k]] <- suppressWarnings(as.numeric(S[[k]]))
nulls <- list("both paths null" = c("rej_a1", "rej_b1"), "b null" = "rej_b1", "a null" = "rej_a1",
              "b null, a3 true" = "rej_b1", "b null, a3 true, XW acts on Y" = "rej_b1",
              "a3 = b3 = 0" = c("rej_a3", "rej_b3"), "a3 only" = c("rej_b1", "rej_b3"), "b3 only" = c("rej_a1", "rej_a3"))
S$joint <- ifelse(!S$moderator, S$rej_IE, ifelse(S$w_on == "both", S$rej_IMM, pmax(S$rej_IMM, S$rej_IE)))
S$path_worst <- vapply(seq_len(nrow(S)), function(i) max(unlist(S[i, nulls[[S$corner[i]]]])), 0)
S$verdict <- ifelse(S$joint <= .064 & S$path_worst <= .064 & S$failed < .01, "pass", "fail")
write.csv(S, "gate_binary_verdicts_perm_full.csv", row.names = FALSE)
q <- function(x) sprintf("%.3f to %.3f, median %.3f, mean %.3f, %d of %d above .064", min(x), max(x), median(x), mean(x), sum(x > .064), length(x))
cat("cells", nrow(S), "| reps", unique(S$reps_ok), "| failed fits max", max(S$failed), "| pass", sum(S$verdict == "pass"), "| fail", sum(S$verdict == "fail"), "\n")
print(table(group = S$group, S$verdict))
A <- S[S$group == "A", ]
cat("A, b path at its true null (0/1 outcome):", q(A$rej_b1[A$corner %in% c("b null", "both paths null")]), "\n")
cat("A, a path at its true null:", q(A$rej_a1[A$corner %in% c("a null", "both paths null")]), "\n")
cat("A, indirect-effect test at null corners:", q(A$rej_IE), "\n")
z <- A[A$corner %in% c("b null", "both paths null"), ]; cat("A, b path at null, max by prevalence x n\n"); print(round(tapply(z$rej_b1, list(prev = z$prev, n = z$n), max), 3))
cat("A, b path at null, mean by prevalence x n\n"); print(round(tapply(z$rej_b1, list(prev = z$prev, n = z$n), mean), 3))
C <- S[S$group == "C", ]
cat("C, a3 at its null:", q(C$rej_a3[C$corner != "a3 only"]), "\n"); cat("C, b3 at its null:", q(C$rej_b3[C$corner != "b3 only"]), "\n")
cat("C, b1 at its null (a3 only):", q(C$rej_b1[C$corner == "a3 only"]), "\n"); cat("C, a1 at its null (b3 only):", q(C$rej_a1[C$corner == "b3 only"]), "\n"); cat("C, union test:", q(C$rej_IMM), "\n")
cat("\nB, E, F\n"); print(S[S$group %in% c("B", "E", "F"), c("id", "corner", "prev", "relM", "relX", "direct_mod", "rej_b1", "rej_IE", "rej_IMM", "verdict")], digits = 3, row.names = FALSE)
cat("\nFails\n"); print(S[S$verdict == "fail", c("id", "group", "corner", "n", "prev", "relM", "rej_a1", "rej_a3", "rej_b1", "rej_b3", "rej_IE", "rej_IMM")], digits = 3, row.names = FALSE)
