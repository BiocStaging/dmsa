# Gate for a binary outcome in mediation and moderated mediation

December 2026, dmsa 0.99.36. Decisions 70 to 72 of 19 and 20 December 2026.

`dmsa_mediate()` and `dmsa_modmed()` take `outcome_type = "binary"` from
0.99.38. The model is a linear probability model on the package's corrected
moments: a 0/1 outcome enters as an observed column, so the estimator and
its permutation tests are the ones a continuous outcome uses. This folder
holds the simulations that were run before the argument was added, with the
lines that were written before each run, and their results. The scripts are
unchanged from the runs.

## What was simulated

Families of two exchanged as blocks, four nuisance covariates, a mediator
score at a reliability of .45, .70 or .85, the heteroscedasticity-consistent
pivot. The outcome is drawn in a logistic world (groups A, B, D, E, F) or an
identity-link world (group C), at a prevalence of .10, .30 or .50 and n of
150, 250 or 400. 149 cells in six groups: A mediation; B first-stage
moderation with no effect of the mediator; C dual-stage corners; D scale
dependence of a second-stage interaction; E a reliability assumed .70 when
it is .55 or .85; F a latent predictor as well.

## Results

**Level of the permutation test** (`results/gate_binary_summary_perm_full.csv`:
108 level cells, 1,000 replicates, 499 permutations). Line: every path test
at its own true null, and every joint test, at .064 or less (.05 plus two
Monte Carlo standard errors for one test).

| Quantity | Result |
|---|---|
| b path at its true null, 0/1 outcome (54 tests) | .034 to .064, mean .052 |
| a path at its true null | .028 to .076 |
| Indirect-effect test at the null corners | .058 or less |
| Dual stage: a3, b3, the union test | .041 to .062, .027 to .068, .009 to .043 |
| All 81 tests of a path into the outcome | mean .0505 |
| Cells passing | 106 of 108 |
| Failed fits | none |

The two misses are an a path at .076 (its response is the continuous
mediator) and a second-stage interaction at .068. Among the 153 path tests
judged, a method at exactly .05 crosses .064 about 3.2 times.

**Size of the effect** (`results/gate_binary_summary_t.csv`; the oracle is
the same model on the true mediator). At a reliability of .85 the corrected
indirect effect lay within -0.4% to +1.5% of the oracle's; at .70 within
+0.6% to +5.3%, and within 5% in every cell with 25 or more events; at .45
up to +7.3%. The uncorrected indirect effect was 31% to 34% too small at
.70.

**Reported without a line.** Power of the indirect-effect test at n of 250,
a of .30 and a mediator slope of .5 on the logit scale: .42, .74 and .80 at
a prevalence of .10, .30 and .50. Fitted risks outside 0 to 1: 4% to 12% of
rows at a prevalence of .10. With no interaction on the logit scale, a
second-stage interaction on the risk scale was declared in 19%, 15% and 5%
of replicates at the three prevalences: a second-stage moderation here is a
claim about risk differences. With an exposure-by-moderator effect on the
outcome left out of the model the b path rejected at .097 and .096; with
`direct_moderation = TRUE`, at .058 and .068. A reliability of .55 or .85
assumed to be .70 moved the indirect effect by -24% and +27%.

**Chips** (`results/gate_binary_chip_summary.csv`: 27 cells with chips of 8
and the package's chip transform). Of 30 path tests at a true null, none
lay above .064 (range .033 to .064, mean .048); the largest joint test was
.054. The bias line failed as written: b -4.5% to -3.9%, the indirect effect
-8.1% to -7.4%. The cause was the simulation's reliability, not the 0/1
outcome: the chip shift on the score left the transformed score at a
reliability of .65, and the estimator was given .70. With the reliability
the transformed score has (`results/gate_binary_chip_bias_summary.csv`,
4,000 replicates), the bias was +1.0% to +1.6% for b and +1.2% to +2.3% for
the indirect effect at the three prevalences; with .70 given, -3.6% to
-4.1% and -6.8% to -7.7%, and -3.0% and -6.3% with a continuous outcome.
A score kept at a fixed reliability can be less reliable after a chip
adjustment than the fixed value assumes, for any outcome.

## What the gate does not cover

Interval coverage, and a logistic model for the confirmation of named units
(planned as a later version, with its own gate).

## Files

| File | What it is |
|---|---|
| `gate_binary_v1.R` | Generator, the 149 cells, both readings (`GATE_MODE` t or perm) |
| `gate_binary_verdict.R`, `gate_binary_verdict_full.R` | Scoring against the lines of the first run and of the extended permutation reading |
| `gate_binary_chip_v1.R` | The chip addendum |
| `gate_binary_chip_bias_v2.R` | The bias rerun of the chip addendum |
| `results/` | The summaries of the runs |

Each script runs on the installed package, or on a source tree named in
`DMSA_SRC`; its header lists the environment variables. The full permutation
reading takes about 50 minutes on two cores.
