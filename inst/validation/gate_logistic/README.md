# Gate for the logistic step of a binary outcome

December 2026. Decisions 71 and 85 of 19 and 23 December 2026.

From 0.99.41, `dmsa_modmed()` with `outcome_type = "binary"` gives a unit named
in `confirm` its mediated effect from a logistic model, as a risk difference
with a bootstrap interval. This folder holds the simulation behind it, with
lines written before the run, and its result. The scripts are unchanged from
the run; `logit_estimator.R` is the estimator as it was tested, and the package
version (`R/logistic_confirm.R`) returns the same numbers for the same score
(largest difference 2e-16; `tests/testthat/test-logistic-confirm.R`).

`gate_logit_v1.R`, eight cells, 1,000 replicates for bias, 500 for coverage,
199 family-bootstrap draws; 394 people (170 in L7) on chips of six or seven;
nine module tones with alike loadings and a reliability of about .79, for a
plain average (omega) and for the score alike.

| Line | Result |
|---|---|
| Mediated effect against the true-score analysis (within .05) | .004 to .024 low |
| No effect of the mediator (within .002 of 0) | .0003 |
| Moderated difference (within .05), and with no moderation (within .005) | .038 low, and .0004 |
| Coverage of the 95% interval, ten effects (.92 to .98) | .942 to .976 |
| Interval excludes 0 with no effect (at most .075) | .052 |
| Failed fits (at most .01), draws lost (at most .02) | none, none |

What the gate does not cover: a low reliability (a pilot at .45: effects 6 to
12% low with 400 people, 18 to 26% with 150; the package warns below .70),
several predictors in one model, a two-valued predictor or moderator, a
moderator on one stage only, and a moderated direct effect.
