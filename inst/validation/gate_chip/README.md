# Gates for the chip in the path models

December 2026. Decisions 78 to 82 of 21 and 22 December 2026.

`dmsa_mediate()` and `dmsa_modmed()` center every column within chip from
0.99.39 (`chip_effect = "fixed"`); up to 0.99.38 each column was
quasi-demeaned with its own REML variance (`chip_effect = "random"`). This
folder holds the two simulations behind the change, each with lines written
before the run, and their results. The scripts are unchanged from the runs.

## Second gate: what the random treatment does (dmsa 0.99.36)

`gate_chip_tones_v3.R`, 20 cells, 2,000 replicates, 199 permutations. Tones
are drawn directly, in the layout of a couples cohort of 394 persons on 61
chips, with own and shared chip variance per system.

| Line | Result |
|---|---|
| Test of shared chip variance, none shared (at most .065) | .036 to .055 |
| The same test, shared (at least .90) | .978 or more |
| Centered indirect effect against the same system without a chip part (within .05) | within .013 |
| Centered test, t rescaled, null cells (.035 to .065) | .037 to .057 |
| Failed fits (at most 1%) | none |

The random treatment held its level (.043 to .055) and reported the indirect
effect 17 to 51% too small where the tones share chip variance. Where they
do not, centering costs 3 to 8 points of power in plain mediation.

## Third gate: the code of 0.99.39

`gate_chip_fixed_v1.R`, 19 cells, 2,000 replicates (600 for coverage, 1,000
for the levels), on the functions of the package.

| Line | Result |
|---|---|
| Indirect effect, 11 cells (within .05) | largest bias -.036, a predictor 90% between chips |
| Moderation, 4 cells (within .05) | largest bias +.018 |
| Null paths, 14 tests (.030 to .070) | .043 to .059 |
| Coverage of the 95% bootstrap interval (at least .92) | .935, .975 |
| Levels, no effect: a unit named (at most .070) | .011 within a level, .012 over the tree |
| Failed fits (at most 1%) | none |

Power, random and fixed: a moderation of `a` .912, .911; of `b` .911, .856;
of `b` by a second system .790, .698. With a predictor 90% between chips the
random treatment overstated `a` by 63%.

## Read with care

* In cell E2 the methylation matrix holds the nine probes of one system
  only, so the global-mean term removes most of the signal, and the gene's
  indirect effect (`hit_est`) is far below `truth` under both treatments.
  Without that term it is .096 (SE .005) against .098 (40 replicates). The
  cell compares the two treatments, not the estimate with the truth.
* Not covered: `dmsa_transmit()` and `dmsa_concordance()`, which keep the
  random treatment.
* With tones that barely cohere, the congeneric model claims too much
  reliability without any chip variance; centering does not change that.
