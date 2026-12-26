# dmsa 0.99.45

* **An addition to the moderated report: p against shuffled moderators.** The
  p values that name a unit ask whether its interaction is larger than chance.
  `p_shuffled` asks whether it is larger than the interaction that the same
  unit gives when the moderator is dealt out again among the participants, with
  its own distribution kept, blocks moved whole and, with two moderators, each
  person's pair kept together. A low value says that the result belongs to this
  moderator. A high one says that another variable with the same distribution
  would often do as well, as when a few people with extreme scores carry the
  interaction.
* It names nothing, is not corrected for the number of units, and moves no
  other number: it has its own random stream. `summary.md` explains it in words
  and lists the named units on each side of alpha; `tables/moderation.csv` has
  the columns `p_shuffled` and `n_shuffles`.
* `dmsa_frame(mod_shuffles = 999)` sets the number of shuffles; `0` turns it
  off. It is computed when methylation is the predictor. The breakpoint form,
  which searches 15 places in every shuffle, uses at most 199.

# dmsa 0.99.44

* **Fixed: the p axis of the overview and module figures.** Both figures of
  `dmsa_report()` drew their panel from 0.002, whatever the run held. A unit
  at the permutation floor, 0.0005 at the default `B = 1999`, fell left of
  the panel and its points were not drawn, so the strongest units were the
  ones missing. The left limit now follows the smallest value plotted, with
  ticks added below 0.005 as needed. A panel with nothing below 0.002 is
  drawn as before. No number changes.
* The README states what an installation needs (R 4.6.0 or later and
  Bioconductor 3.24 or later, the three packages in order), opens with a
  five-minute example, names the methylation argument of `dmsa_frame()`
  correctly (`methylation =`), and cites the concept DOI; `CITATION.cff` is
  at this version. The vignette gives the size of the cpgdirection resource
  as 3.3 million pairs.

# dmsa 0.99.43

The moderated part of `dmsa_report()`.

* **All three lenses.** Moderation was tested under the composite lens alone, at
  a family-adjusted p < .05. It now has the coherence, composite and diffuse
  lenses and the naming rule of the main report: `q_unit_dep <= fdr` (.10)
  within the level-local family. With methylation as the predictor, each probe
  is turned to its predicted consequence for expression, the form is taken on
  that scale, and the interaction is tested in the probe's own model; with
  methylation as the outcome, `dmsa_triangulate()` tests the product itself.
* **The form is the one you predict.** `type` takes "quadratic", "exponential"
  and "breakpoint" beside "linear", and only that form is tested. "non-linear"
  tests all four and warns; there is no correction across forms. Up to 0.99.42,
  "exponential" tested the squared score.
* **New: the breakpoint form**, a change of slope at an estimated place. The
  search over 15 candidates is repeated in every permutation. A named unit gets
  a 95% interval for the place.
* **The U-shape tests carry over** to the moderated quadratic: Sasabuchi, its
  central 90%, and Fieller's interval, at each level of the moderator
  (`$moderation_ushape`, `tables/moderation_ushape.csv`).
* **Fixed: a random chip in the moderated models.** With `chip_effect =
  "random"`, the default, the chip was left out of them without a message.
* `$moderation` now has one row per unit and form (column `form`), with the
  columns of `tables/units.csv`; `p_curv` and its companions are gone. A curved
  three-way moderation is drawn as a curve.
* The set tests, the shape scan and the path models are not touched.

# dmsa 0.99.42

* **The reliability of the score, beside omega** (Decision 87 of 24 December
  2026). `omega` is the reliability of a plain average of a set's
  indicators. The path models use a weighted score, whose reliability is
  1 / (1 + V), with V the error variance that the correction takes out. With
  uneven loadings the two differ: a gene printed at .55 had a score at .78.
  `dmsa_mediate()`, `dmsa_modmed()`, `dmsa_transmit()`, `dmsa_concordance()`
  and `dmsa_report()` now give both, as `omega` and `reliability`, and print
  the second wherever it differs from the first.
* **Fixed: the low-reliability warning of the logistic step** (0.99.41) read
  `omega`, so it could warn about a unit whose score is reliable. It now
  reads the reliability of the score, as does the column `reliability` of
  its table.
* No estimate, interval or p value changes: the correction has always used
  the error variance of the score.

# dmsa 0.99.41

* **New: the logistic step of a binary outcome** (Decisions 71 and 85 of 19
  and 23 December 2026). In `dmsa_modmed()` with `outcome_type = "binary"`,
  a unit named in `confirm` now also gets its mediated effect from a logistic
  model, as a risk difference between two values of the predictor, with the
  percentile interval of the bootstrap when `boot > 0`, and at low, mean and
  high values of a moderator. The error left in the unit's score is
  integrated out of the likelihood. The table is
  `$levels[[system]]$confirm$logistic`, printed and written by
  `dmsa_report()`, with the linear estimate of the same quantity beside it.
  The permutation test of the levels stays the test.
* A named unit with a reliability below .70 draws a **warning: its effects run
  low**. The gate (`inst/validation/gate_logistic`) ran at about .79: effects
  at most 2.4% low, coverage .942 to .976. At .45 they were 6% to 12% low with
  400 people and 18% to 26% low with 150.
* Where the step does not apply (a system as predictor or moderator, so every
  call of `dmsa_mediate()`; several mediators; squared terms;
  `chip_effect = "random"` with a chip), the result says why.
* No number of an earlier version changes: the step uses the resamples that
  `confirm` draws anyway.

# dmsa 0.99.40

* **New warning: a small panel behind the global mean** (Decision 84 of
  22 December 2026). The measurement rule of the path models takes the
  array's global mean out of every tone. When the probes of the analyzed
  systems are 5% or more of the columns that mean is taken over, it carries
  their own signal, and the rule removes part of it. `dmsa_mediate()`,
  `dmsa_modmed()`, `dmsa_transmit()` and `dmsa_concordance()` now say so; the
  first two also keep the text as `$global_mean_note` and print it, and the
  report's `summary.md` carries it. In simulation (nine
  probes of one direction) the indirect effect was 3% smaller than without
  the term at a share of 5%, 15% at 10%, 45% at 25%, 74% at 50%, and gone
  when the matrix held the analyzed probes only; at 1 to 2% it was the same.
  No number changes.
* Two bundled tables, `alpha_cascade_2026c` and `coverage_v6_cpgdirection`,
  are stored as `.csv.xz` instead of `.csv.gz`. Their content is the same,
  byte for byte, and the package is about 340 KB smaller. `dmsa_sets()` reads
  a cascade from a `.csv.xz` file as well.

# dmsa 0.99.39

The chip in the path models (Decision 82 of 22 December 2026). The set tests
of `dmsa_frame()` and `dmsa_model()`, `dmsa_transmit()` and
`dmsa_concordance()` are not changed.

* **Changed default: `chip_effect = "fixed"`** in `dmsa_modmed()` and
  `dmsa_mediate()`. Every column is centered within chip, which is the
  regression with one intercept per chip. Up to 0.99.38 each column was
  quasi-demeaned with its own REML variance; `chip_effect = "random"` gives
  that treatment, with the numbers it gave. A call without `chip` returns
  what it returned.
* **Why.** Tones of one system can share chip variance. The measurement model
  reads it as common variance, claims too much reliability, and the paths
  come out too small. At the sizes read on Project Alpha the indirect effect
  was 17 to 51% too small with the random treatment; centering removed the
  part that comes from the chip. The level of the test was sound under both.
  Where no chip variance is shared, centering costs 3 to 8 points of power in
  plain mediation.
* **What centering brings with it.** The standard error counts the chip
  means. A product is centered within chip after it is formed: an observed
  variable enters it as it is, a measured score enters it centered, and the
  correction for its measurement error is computed to match. With observed
  roles the model is the regression with chip dummies and `x * w`. Centering
  the two variables only, without the product, left a moderation 11 to 31%
  too small in simulation. A latent
  unit and a moderator at plus or minus 1 SD refer to the SD within chips.
  The bootstrap repeats the chip step in every resample. Persons alone on a
  chip are left out and counted, a covariate constant within chips is dropped
  with a message, and a role constant within chips stops the call.
* **`chip_check = TRUE`** adds `$chip`: per system, the chip share of a tone,
  the covariance its tones share between chips and a test of that sharing
  (Wishart reference, one-sided), and every path and index under the other
  treatment. `chip_effect = "random"` warns when the test finds sharing.
  `dmsa_report()` writes both tables.

# dmsa 0.99.38

Binary outcomes in mediation and moderated mediation (Decisions 70 to 72 of
19 and 20 December 2026). The estimator and its tests are not changed, and a
call with a continuous outcome returns what it returned: eleven blocks of
seeded reference calls (results, printed output, report files, power) are
identical under 0.99.36 and with this change.

* **`outcome_type = "binary"`** in `dmsa_mediate()` and `dmsa_modmed()`; the
  default is `"gaussian"`. The model is a linear probability model on the
  corrected moments: an observed 0/1 column enters the core centered and
  unscaled, as every observed column does, so every path into the outcome,
  every indirect effect and every conditional indirect effect is a risk
  difference, per SD of a latent predictor and per unit of an observed one.
  A two-valued outcome that is not declared is analyzed as before, with one
  message naming the argument; nothing switches by itself.
* **Coding.** A logical column, a factor with two levels (the second level
  is the event) or a numeric column of 0 and 1. The event is recorded and
  printed. Anything else is refused.
* **Guards.** A binary outcome is an observed column: not a system, and not
  a composite with a reliability. The pivot is the
  heteroscedasticity-consistent one; the homoscedastic pivot stays available
  in `sensitivities`. `outcome_type = "logistic"` is refused with the reason
  (it is an outcome type of `dmsa_frame()`).
* **Output.** The result gains `$outcome_type` and `$binary`: the event, the
  counts of events and non-events, the prevalence, the scale and notes. The
  printed paths into the outcome are marked as risk differences.
* **Diagnostics.** The share of fitted risks outside 0 to 1, from the
  least-squares linear probability fit of the outcome on the measured
  columns. A warning under 25 events or 25 non-events. A note when the
  moderator is in the outcome equation: that moderation is a statement about
  risk differences.
* **Bootstrap.** A resample without events or without non-events is drawn
  again and counted (`$ci$redrawn`; for confirmed units,
  `$levels[[system]]$confirm$redrawn`).
* **Power.** `dmsa_power_modmed()` and `dmsa_n_modmed()` take
  `outcome_type = "binary"` with `prevalence`: the outcome is drawn in the
  logistic world of the gate, the paths into it are log-odds, and the
  estimates are risk differences.
* **Report.** `dmsa_report()` writes the table `outcome`, a `scale` column
  in `paths` (no standardized coefficient for a path into a binary outcome),
  and the scale, counts and notes in `summary.md`.
* **The four levels, the battery and `confirm`** run as they do for a
  continuous outcome.
* **Checked in simulation** before the argument was added
  (`inst/validation/gate_binary`, with the lines written before each run): in
  a logistic world at a prevalence of .10 to .50, n of 150 to 400 and a
  mediator reliability of .45 to .85, the 81 permutation tests of a path into
  the outcome at a true null ran at .027 to .068 (mean .0505; 106 of 108
  cells passed their lines); at a reliability of .70 with 25 or more events
  the corrected indirect effect lay within 5% of its error-free estimate.
  With BeadChips of 8 and the chip transform, none of 30 path tests at a true
  null lay above .064.
* **Known limits.** A reliability fixed at .70 for a single score can be too
  high after a chip adjustment (in simulation the indirect effect was then
  7% too small, for a continuous outcome as well). Interval coverage was not
  simulated. A logistic model for the confirmation of named units is planned
  as 0.99.39, with its own gate.
* Tests: `test-binary-outcome.R` (100 expectations). One existing test is
  repaired: the source scan of `test-chip-propagation.R` stopped at character
  1,000,000 (the default of `substring()`), and the package sources are now
  longer than that, which hid a call site from it.

# dmsa 0.99.36

Two-time change inside `dmsa_frame()` and `dmsa_report()` (rulings 49 to 53 of
6 December 2026, 54 to 59 of 7 December, 61 and 62 of 9 and 10 December). A
frame built without `change =` is unchanged: the 21 blocks of the reference
run give identical results under 0.99.35 and 0.99.36.

* **Checked on Project Alpha (part 5).** A plasmode null on the real T1 to T4
  arrays, chips, covariates and couples (77 couples, 78 chips; time labels
  swapped per couple, partners' roles swapped within couples, a simulated
  exposure and a simulated outcome; 60 runs per design, B = 199, both
  engines, the HPA and oxytocin systems). With the joint flip, families named
  anything in 3 to 8% of null runs for whole-sample change, 3 to 10% for the
  partners' difference and 9 to 13% for change given baseline (stated rate
  10%); single units fell below p = .05 in 2 to 6% of runs. The exchange
  designs (exposure 5 to 17%, outcome 7 to 15%, within Monte Carlo error) are
  untouched by the joint flip and gave identical numbers in both runs. The
  combined and the flat engine are calibrated alike, so change frames keep
  both, with the combined engine naming (Decision 62). In Alpha no chip holds
  both times, so a whole-sample change cannot be told apart from a T1 to T4
  run effect; the partners' difference is not affected, and the report says
  so.

* **`dmsa_frame(id =, time =, change =, exposure_timing =)`.** Long data, one
  row per person and time, becomes one row per person (or per couple) and the
  ordinary frame runs on it. `change` has no default. This part runs
  `change = "change"`: per CpG, after minus before, on an exposure or on its
  own. Both times are put on one stacked scale per CpG first, so a shift
  common to everyone stays a shift; a covariate that differs between the two
  times enters as its change, one that does not enters as it is.
* **The null matches the design.** With no exposure, the sign of each
  person's change is flipped, a whole couple's together when `blocks` names
  couples. With a between-person exposure, whole couples are exchanged. With
  a two-level exposure that every couple of two holds one of each (a fixed
  role, such as mother and father), the test is the mean of each couple's
  focal-minus-reference change with one sign per couple, and couples with one
  partner are left out of it and counted. The frame records the question, the
  sentence it stands for, the null and the counts in `frame$change`.
* **`change = "change_given_baseline"`** (Decisions 55 and 56): among people
  with the same first-time methylation, does the second time differ by the
  exposure? Each CpG is adjusted for its own first-time value (ANCOVA per
  CpG, which equals the change score adjusted for baseline); with a fixed role
  the couple's difference is adjusted for the couple's first-time difference.
  With `exposure_timing = "randomized"` this is constrained longitudinal
  analysis (cLDA) on the complete pairs: with two times the two give the same
  estimate, and the frame counts people with only the second time, whom cLDA
  would add. With `"before_first_time"` a warning says that the baseline may
  already carry part of the exposure's effect.
* **`change = "change_predicts"`** (Decision 57): does the change predict a
  later outcome (`outcomes =`, read from the second time's row)? Whole couples
  are exchanged. `baseline_adjust = TRUE` adjusts each CpG's change for its own
  first-time value, with a warning on what that asks.
* **`batch =`, the chip as a random intercept** (Decision 58). Each chip,
  a nominal category, gets its own random shift; a person's change carries
  the shift of the second-time chip minus that of the first-time chip.
  Fitted as generalized least squares with V = I + gamma AA' (A the
  row-by-chip incidence), which reproduces lme4 on the stacked times with the
  person fixed and the chip random; gamma by REML once per tested family,
  pooled over its CpGs, each with its own residual variance (Decision 59:
  estimated on the aligned score alone it left the diffuse lens over-rejecting
  under strong chip effects), then the transform before any draw. For a couple's difference the
  incidence is the focal partner's minus the reference partner's.
  `dmsa_triangulate(ri_incidence =)` carries it.
* **Run-effect check and chip balance** (Decision 53). For every named unit,
  the second-minus-first contrast of its aligned score inside chips that hold
  both times is set against the overall change (`tables/run_effect`; a flag,
  not a correction). A two-level exposure or role gets `tables/chip_balance`:
  the chips each group sits on at each time and the chips they share.
  `dmsa_report()` returns both in `$change`.
* A whole-sample or role change frame with no covariates runs (the design
  check built an empty formula), and a role frame, whose rows are couples, no
  longer prints the "no exchangeability blocks declared" note.
* **The report says what was asked.** For a change frame, `summary.md` opens
  with a section of its own: the question in one sentence, how it differs
  from the other two questions (with Lord's paradox where "change" and
  "change given baseline" can disagree), which null was used and why, who
  entered (people with both times, couples, people left out), whether the
  change is composition-adjusted or change in bulk tissue, the chip model
  with the number of chips and arrays that hold both times, the run-effect
  check and the chip balance in words, and the warnings. Every row of
  `tables/units` and `tables/hits`, and of `tables/run_effect`, carries a
  `question` column. The direction sentence follows the question ("From 1 to
  4, the methylation of FKBP5 changed toward a HIGHER expression tone"), the
  term is labelled "change from 1 to 4" (or "difference in change ..., 2
  minus 1" for a role), the Methods paragraph gains the change design and its
  null, and the locus panel says what its bars are. Figure files no longer
  carry the internal name (`locus_FKBP5_change.png`, not `locus_FKBP5_.change.png`).
  The test-drive notes drop the `frame_role` and fixed-chip lines that do not
  apply to a change frame and state the chip model instead.
* **`dmsa_triangulate(nuisance =)`**: a nuisance regressor of each column's
  own. Each column's model is the shared design plus its own column, the
  composite lens adds the unit's aligned score of the nuisance, and the null
  keeps each column's own reduced model under one shared rearrangement
  (Freedman-Lane with test-specific regressors; Winkler et al. 2014). The
  comparison against random gene sets fits the background the same way.
* **`dmsa_triangulate(null = "signflip")`** tests a mean: the responses stay
  uncentred, each block gets one sign per draw, and the standard errors are
  HC3. With the sign go the block's responses, the design columns named in
  `flip =` and the `nuisance` values, and the whole model is refit in every
  draw (Decision 61): this is what a swap of each block's two times does to
  the data, so the null is exact under that swap. The change frame names in
  `flip` the covariates entered as their change (and, for a role, every
  couple difference); they are left uncentred, so the mean tested is the
  change at no change in them, as the report says. On the Alpha T1 to T4
  plasmode the earlier residual flip, with these covariates centred and held
  fixed, named units in most null runs, because the control-probe and
  composition changes carry the T1-versus-T4 run shift. The composite lens
  tests the mean of the unit's aligned score. `rel_data =` measures the reliability weights on other
  rows of the same probes (the two times stacked, centred within time).
  `null = "exchange"`, the default, is byte-identical to 0.99.35.
* **Fixes that change no result.** The report hands `dmsa_align()` each map's
  evidence tier, so a gene whose cpgdirection calls all point one way (AVP,
  SLC8A2 in blood) gets the curation note instead of the warning meant for a
  hand-built map. A locus panel whose CpGs the cascade does not all hold takes
  hg38 positions from cpgdirection's `cpgd_cpg_annotation()` (cpgdirection
  1.1.0), and hg19 positions are never drawn beside the hg38 gene model; the
  fallback also keeps the chromosome. Named `covariate_labels` keep their
  names.
* Tests: `test-change-frame.R`.

# dmsa 0.99.35

The four levels in mediation and moderated mediation, completed (rulings of 6
December 2026). The system results of `dmsa_mediate()` and `dmsa_modmed()` are
unchanged.

* **`dmsa_mediate()` tests all four levels by default.** It returns exactly
  what it returned and adds `$levels`: the system, every module, every gene
  and every probe of the opened role. The levels are computed by the level
  functions of `dmsa_modmed()` under `dmsa_mediate()`'s own module tones, so
  the system row carries its system estimates. `levels = "system"` skips
  them. Asking for levels no longer hands the call over.
* **A gene with one directed probe is a gene unit**, a single indicator at
  `single_rel` (.70), as a unit with too few indicators was ruled to be. The
  gene level now holds every gene with a directed probe; before, such a gene
  was tested as a probe only. Module and probe rows are unchanged.
* **`confirm =` names units to confirm** (`dmsa_modmed()`,
  `dmsa_mediate()`): the step after a screen of the levels. With the unit
  standing where the system stood, each named unit gets a bootstrap interval
  for every path and index when `boot > 0`, and a row in every model of the
  battery when `sensitivities` is given. Returned in
  `$levels[[system]]$confirm`, printed, and written by `dmsa_report()` as
  `tables/confirm_<system>_intervals` and `confirm_<system>_battery`. They
  are not corrected for the number of units, and a unit named because it
  passed the screen has an optimistic interval; the help says so.
* **The system keeps its registered measurement**, module tones built from
  probes, while module units are measured from gene tones. The two counts
  can differ; both are now printed, returned (`system_measured_from`) and
  written in the report notes.
* Tests: `test-levels-mediation.R` (166 expectations).

# dmsa 0.99.34

The comparison against random gene sets now asks both questions the report
asks. No result that 0.99.33 returned changes except the `confidence` grade,
which now reads the joint comparison (PI rulings 2026-12-06).

* **Why.** `p_random` (0.99.33) compares a unit's direction-aligned score
  with random gene sets. The report itself also has a non-directional lens
  (diffuse): a unit's probes can be associated with the outcome without a
  common direction. Age in saliva is the case that showed it: the report
  names the ageing system, engines without direction rank it first, and the
  direction-aligned comparison alone does not.
* **New columns in `results`, `tables/units.csv` and `tables/hits.csv`:**
  `p_random_diffuse`, the unit against the same random gene sets on the
  non-directional score of the diffuse lens (the mean of the probes' squared
  slopes, weighted by the confidence of each direction call; upper tail), and
  `p_random_any`, one comparison over both scores: each score is put on the
  scale of its own random sets, the more extreme of the two is taken, and the
  unit is compared with the same quantity of every random set. Asking two
  questions therefore does not double the chance of a low value.
* **`confidence` reads `p_random_any`.** A named system or module is graded
  `high` when `p_random_any` is below `alpha`, `moderate-to-low` otherwise.
  A unit that stood out on direction alone can lose the grade, and a unit
  that stands out without a common direction can gain it.
* **Unchanged.** `p_random` and `z_random` are the values of 0.99.33, draw
  for draw: both scores are read on the same random sets and the new score
  needs no draw of its own. A system is compared on its genes with a polarity
  sign, a module on every member gene, as in the report's own tests. Every
  permutation p value, the naming rule and `random_sets = FALSE` are as
  before.
* `tables/random_sets.csv` and `report$random_sets` gain `q_set`,
  `random_center_diffuse`, `random_spread_diffuse`, `z_random_diffuse`,
  `p_random_diffuse` and `p_random_any`. The summary section and the help of
  `dmsa_frame(random_sets =)` say that these values are a relative comparison
  among the reference genes, not a calibrated significance test.
* Tests in `test-random-sets.R`.

# dmsa 0.99.33

`dmsa_report()` compares every system and module with random gene sets of the
same size, by default. No result that 0.99.32 returned changes: the
comparison adds three columns and reads nothing else.

* **Why.** The permutation p values of the report ask whether a unit is
  associated with the outcome at all. When an outcome moves much of the
  reference (age does), nearly every system and module passes that question.
  `p_random` asks the second one: is the unit associated more than a random
  set of reference genes of its size?
* **New columns in `results`, `tables/units.csv` and `tables/hits.csv`:**
  `p_random`, `z_random` and `confidence`. A named system or module with
  `p_random` below `alpha` is graded `"high"` confidence; the other named
  units are graded `"moderate-to-low"`. The grade is advisory. No unit is
  removed, and a unit graded `"moderate-to-low"` remains a plausible finding;
  which units to carry forward is the analyst's decision. Gene and probe rows,
  and units that were not named, carry no grade.
* **New argument `dmsa_frame(random_sets = 2000)`**, the number of random gene
  sets per unit. `random_sets = FALSE` (or `0`) turns the comparison off; the
  three columns are then absent and the output is that of 0.99.32.
* **How it is computed.** The score of a set is the expected-sign z of
  `dmsa_test()`, from each CpG's least-squares slope under the frame's fixed
  terms (a chip fitted as a random intercept enters these fits as a fixed
  factor). A system uses its genes with a polarity sign in the reference; a
  module is scored on its direction calls alone, as the module level is. Each
  random set has the same number of genes, drawn without replacement from
  every gene of the reference that carries a weighted direction call on a
  measured CpG, also when `systems =` selects only some systems. `p_random`
  is two-sided around the median score of the random sets.
* **Where it is reported.** A section of `summary.md`, "Named units against
  random gene sets"; one console line; the new table
  `tables/random_sets.csv` (score, center and spread of the random sets,
  number of genes used); a row of the column glossary; and the element
  `random_sets` of the returned object.
* **Limits, stated in the summary.** The random sets are drawn from the
  reference, not from the genome, and they treat genes as independent.
  `p_random` is not adjusted for the number of units. A reference with fewer
  than 50 usable genes, or an outcome that is not one numeric term of the
  model, gets no comparison, and the summary says so.
* With a seed on the frame the draws are reproducible, a unit's result does
  not depend on which other systems the frame holds, and the session's random
  stream is left where it was. With `seed = NULL` the draws advance the
  session's stream, as everywhere else in the package. The added table
  `tables/random_sets` is written without moving the session's stream (gt
  draws a random id for every HTML table it writes).
* New file `R/random_sets.R`; new tests `test-random-sets.R`.

# dmsa 0.99.32

Mediation and moderated mediation at four levels. Nothing a call returned in
0.99.31 changes: the levels are added to the result in `$levels`.

* **`dmsa_modmed(levels =, level_role =, units =)`.** One role that is a
  biological system (default the mediator) is opened into system > module >
  gene > probe: the same model is fitted once per unit, the unit standing
  where the system stood. `levels` defaults to all four; `levels = "system"`
  skips them. `units` keeps named units only.
* **Each unit is measured from its lower level.** A gene is a latent
  measured from its direction-signed probes, a module from its gene tones,
  both by the ladder of `measurement` (fewer than three indicators: a single
  indicator at `single_rel`); a probe is the observed CpG under the
  measurement rule; the system is measured as before.
* **Three p-values per unit.** `p_unit` is the unit's own joint-significance
  p; `p_level` corrects within the level-local family (the units of the
  system at that level); `p_tree` corrects over all units of all levels.
* **The correction is the permutation maximum of Boca et al. (2014,
  Bioinformatics 30:214).** The unit's statistic is the product of its two
  path correlations; its weaker path is permuted and the stronger held at
  the observed value; the reference is the maximum over the family. dmsa's
  paths are errors-in-variables statistics, each expressed as a partial
  correlation. A dual-stage index combines its three products by Holm. The
  rule has no proof of error control (Sampson et al. 2018 measured .06 to
  .08 at a nominal .05). In simulation of this implementation (n = 400,
  units correlated .3 within kind, B = 199; families of 15, 74 and 400
  units), the rate of naming any unit that is not a mediator was .005 to
  .013 with every path null and .035 to .075 when many units carry one true
  path, against a nominal .05. A second simulation added measurement error
  through the package's own code (a third of the units observed probes, a
  third two-indicator genes at the fixed `single_rel` whatever their true
  reliability, a third five-indicator modules on the ladder; true
  reliabilities from very low to high; n = 150 and 400): .005 to .025 with
  every path null and .030 to .065 with one true path in many units, in the
  level-local families and over the whole tree. In it the two path tests
  of a unit rejected a true zero at .043 to .059.
* **`level_correction = "boca_conservative"`** is Algorithm S2 of that
  paper's supplement, the authors' alternative when the two path statistics
  do not share a null distribution: per unit the larger of the two permuted
  products. Its p is never below the default's. In both simulations the
  two rules differed by at most .003 in error rate and .005 in power.
* **`dmsa_mediate(levels =)`** defaults to `"system"` and is then exactly
  as it was; asking for lower levels hands the call to `dmsa_modmed()`.
* **`dmsa_report()` and `print()`** show the levels: one table per opened
  system (`tables/levels_<system>`), and a line per level on the console.
* **Engine untouched.** `.mm_core_v()` takes an optional hook so that a path
  test can run on a permutation stream shared by the units; with no hook it
  is the code of 0.99.31. The stream statistic is tested identical to the
  engine's on the same permutations; its permuted values are computed in
  matrix form, all permutations of a slice at once, and tested against a
  one-at-a-time loop. In the levels only the paths that enter a product
  are permuted. New tests: `test-levels-mediation.R`.

# dmsa 0.99.31

A moderated report no longer stops on a unit without directional weight. No
result that 0.99.30 returned changes.

* **`dmsa_report()` on a frame with `moderation = TRUE`** leaves out a unit in
  which no direction call carries weight, as the main report already does.
  Such a unit (every call at an expected accuracy of .50, so every multiplier
  is zero) has no aligned score; before, the first one met stopped the whole
  report with "every multiplier is zero". The units left out are named once
  on the console, listed in the new element `moderation_left_out` of the
  returned object (`level`, `family`, `unit`), in a section of `summary.md`
  and in `tables/moderation_left_out.csv`. When every unit carries weight
  the element is `NULL` and nothing is written or said.
* The family of a moderated test counts the units tested, so a unit left out
  does not enter the family correction.
* The shape scan and the main report are untouched.
* New tests: `test-moderation-left-out.R`.

# dmsa 0.99.30

The cpgdirection dependency is declared
(Bioconductor/BiocContributions#166). No statistical result changes: with
cpgdirection installed, every call returns what it returned in 0.99.29.

* **cpgdirection is in `Imports`.** `cpg_gene_pairs()`,
  `cpgd_cpg_positions()` and `cpg_brain_bridge()` are imported with
  `importFrom()` and called directly. The run-time lookup of the package,
  its "not installed" branches and the install hints are removed.
* **`direction_source = "auto"` in `dmsa_frame()` and `map = "auto"` in
  `dmsa_mediate()`, `dmsa_modmed()`, `dmsa_transmit()` and
  `dmsa_concordance()` now always mean cpgdirection pairs.** Before, they
  fell back to a bundled snapshot when cpgdirection was not installed.
  `direction_source = "bundled"` and `map = "alpha"` still select the bundled
  Alpha snapshot.
* **`dmsa_probe_coords(probes)`**, called with probe ids alone, always reads
  the positions from cpgdirection.
* The bundled cascade snapshot `coverage_v6_cpgdirection.csv.gz` is no longer
  read at run time. It stays in `inst/extdata` as the frozen record of the
  pair path for the Alpha cascade.
* Tests call cpgdirection directly. The skips for an absent cpgdirection are
  gone, and the test of the "not installed" error is removed with the error.
  The live test of the probe-QC note now analyses the oxytocin system
  (cg25140571, OXTR), which carries a direction under every cpgdirection
  build; its former HPA probe has none with the cpgdirectionData 0.99.7
  lookups.

# dmsa 0.99.29

Changes for the second round of the Bioconductor review
(Bioconductor/BiocContributions#166). No statistical result changes: every
seeded call returns what it returned in 0.99.28.

* **`dmsa_frame(beep =)` now defaults to `FALSE`.** Ask for the completion
  sound with `beep = TRUE`.
* **One rule for random numbers.** In every function with a `seed`
  argument, an integer seed makes the draws reproducible and leaves the
  session's random-number state unchanged; `seed = NULL` draws from the
  session's stream and advances it, as `sample()` does. Before,
  `dmsa_omnibus()`, `dmsa_change()` and `dmsa_power_surface()` restored the
  session's state under `seed = NULL` and the other functions did not.
* **`dmsa_probe_coords(url =)` caches the download with BiocFileCache** in
  `tools::R_user_dir("dmsa", "cache")` when BiocFileCache is installed (new
  in Suggests), and in that folder as a plain file otherwise. A directory
  given as `cache =` is used as a plain folder.
* **`dmsa_reference_csv()` reports its summary as a message**, so
  `quiet = TRUE` or `suppressMessages()` silences it.
* **Runnable examples** for `dmsa_coverage()`, `dmsa_plot_locus_gviz()`
  (when Gviz is installed) and `dmsa_polarity_fetch()` (the selection step;
  the fetch itself needs the network and stays in `\donttest{}`).
* Code: no `<<-`; `seq_len()` for fixed ranges; condition messages built
  without `paste()`; internal process references removed from code
  comments.
* NEWS condensed: the pre-release series is summarized below.

# dmsa 0.99.0 to 0.99.28 (pre-release series, August to November 2026)

* **Directions.** `dmsa_align()` aligns probe effects to the direction of
  their effect on gene expression. Directions come from
  `cpgdirection::cpg_gene_pairs()` when cpgdirection is installed, and
  otherwise from bundled genome-wide maps for blood and nasal epithelium
  (`dmsa_directions()`), rebuilt from the cpgdirectionData lookups in 0.99.23
  and 0.99.27. When the direction table carries cpgdirection's validated
  accuracy (`best_accuracy`), P(d = +1) is taken from it (0.99.21). A CpG
  keeps every gene it pairs with (0.99.16).
* **The two-call interface.** `dmsa_frame()` declares the analysis (data,
  biological selection, outcomes or predictors, covariates, exchangeability
  blocks with no default, outcome family per outcome, methylation scale and
  missing-data policy); `dmsa_report()` runs it and writes `tables/`,
  `figures/` and `summary.md`, with a QC ledger of every component that
  failed or fell back, locus panels for named genes, and one overview panel
  per system. Moderation runs in addition to the main analysis.
* **Naming rule.** A unit is named by its dependence-calibrated
  Benjamini-Hochberg q within its level-local family (0.99.19); the union and
  omnibus tiers confirm, and the any-lens rule is reported beside it.
* **Path methods.** `dmsa_mediate()`, `dmsa_modmed()` (general moderated
  mediation over observed and latent roles, 0.99.12), `dmsa_transmit()` and
  `dmsa_concordance()` (0.99.14), with a heteroscedasticity-consistent
  errors-in-variables permutation pivot and permutation strata (0.99.13), and
  reported through `dmsa_report()` (0.99.17).
* **Planning.** `dmsa_power_modmed()`, `dmsa_n_modmed()`,
  `dmsa_power_slope()`, `dmsa_n_slope()`, `dmsa_power_transmit()`,
  `dmsa_power_concordance()`, `dmsa_power_exposure()` and
  `dmsa_power_surface()` (0.99.15).
* **Longitudinal change.** `dmsa_change()` (inference hardened in 0.99.18).
* **Inputs.** `dmsa_import()` reads the output of common preprocessing
  pipelines (0.99.7; vignette "One door in").
* **The p-dance test.** `dmsa_pdance()` (0.99.1).
* **Bundled Project Alpha reference.** Gene-system map, polarity table with
  a source and review flag on every row, and the system > module > gene >
  probe selection cascade; the Alpha cascade direction snapshot was rebuilt
  from cpgdirection 1.1.0 in 0.99.28.
* **Bioconductor checks.** Runnable examples, no `T`/`F`, and
  `withr::local_seed()` in place of `set.seed()` (0.99.24 and 0.99.25,
  `withr (>= 3.0.3)`).

Versions numbered 1.x were development builds before the Bioconductor
submission and are not listed.
