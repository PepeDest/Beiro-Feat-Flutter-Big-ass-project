# F1 of the roadmap: the bias of CLD against the number of filled cells

Written 2026-12-14, before the run. Step F1 of `docs/ROADMAP_NEXT.md` (phase 5). The name F1bias keeps it apart from
the rules F1a to F1c of `docs/F.md`.

## Why

In niche F, the only 4 choices of CLD that "pass" use χ₁ at τ*, 80 × 80 cells, 20 000 walkers and no bias correction.
Paper F explains this with a reading that it does not test (`paper_f/main.tex`, "Why the bias helps the
oscillators"): with about 3 walkers per cell, the plug-in divergence is positive even for equal laws, the bias grows
with the number of cells that the law fills, and at τ* an oscillator fills a ring of cells while a rock fills two
small regions. F1bias tests the parts of this reading.

## Method

Code: `experiments/e65_f1bias.py`. For each of the 840 units of niche F (`cluster/data/f_units.json`):
- Simulate the scrambled group again as in `e28.run_task` (20 000 walkers, dt = 0.01, burn-in 50, the mirror, the
  scrambled bit), up to τ*. New seeds [seed, i, 65], so the walkers are new samples of the same law. The grid range
  comes from this group (e28 used both groups, a difference of a few per cent in the range).
- Count the filled cells K of the 80 × 80 and 40 × 40 histograms at τ*, and compute again the JS of the group.
- The stored bias: the JS of the scrambled group of the run of niche F (`cluster_out/f`, 80 × 80, 20 000 walkers,
  at τ*).
- 2 workers.

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| F1b-s | Are the new walkers a good copy? | Spearman ρ between the stored bias and the new JS of the scrambled group (80 × 80), over the 840 units. "pass" if ρ ≥ 0.9 |
| F1b-1 | Does the bias grow with the filled cells? | In each draw, Spearman ρ between K (80 × 80) and the stored bias. The mean over the 7 draws, with a 95 % CI from 2000 bootstrap resamples of the draws (seed 20261214). "grows" if the CI is above 0, "falls" if below, "no relation" otherwise |
| F1b-2 | Do the oscillators fill more cells at τ*? | The stratified AUC of C2 for K (P(K_rock > K_osc) in tertiles of log V, mean over the draws, 10 000 bootstrap resamples of the draws). "oscillators higher" if the CI is below 0.5, "rocks higher" if above, "no difference" otherwise |
| F1b-3 | Is the bias larger for the oscillators? | The same AUC for the stored bias. The same verdicts |

If F1b-s fails, F1b-1 to F1b-3 are "invalid". The reading of paper F needs "grows", "oscillators higher" and
"oscillators higher".

A test before this text ran one unit into a scratch folder, for the time only (13 s). No value was looked at.

## Expectation (before the run)

The plug-in bias of JS for two samples of n walkers is about (K − 1)/(4 n ln 2) for K filled cells. So F1b-1
"grows". F1b-2 and F1b-3 "oscillators higher", as paper F says.

## Results

Run of 2026-12-14, 16:09 to 16:56, 2 workers, 840 units. Output `cluster_out_k/f1bias/` (not in git), verdicts
`results/e65_f1bias.json`, log `results/e65_f1bias_run.log`.

| # | Result | Verdict |
|---|---|---|
| F1b-s | Spearman ρ between the stored bias and the new JS of the scrambled group: **0.50** (the rule asks for 0.9) | **fail** |
| F1b-1 | mean ρ(K, stored bias) over the draws: 0.70 [0.66, 0.72] | invalid ("grows" without the failed check) |
| F1b-2 | AUC of K: 0.029 [0.022, 0.036]. Median K: 2611 cells (rocks), 3025 cells (oscillators) | invalid ("oscillators higher" without the failed check) |
| F1b-3 | AUC of the stored bias: 0.097 [0.082, 0.113]. Median bias: 0.0158 bits (rocks), 0.0180 bits (oscillators) | invalid ("oscillators higher" without the failed check) |

**F1b-s fails, so F1b-1 to F1b-3 are "invalid".**

**Post hoc (not a verdict):**
- The medians of the stored and the new bias agree (0.0158 and 0.0179 bits for the rocks), but the order of the units
  does not agree well. A likely cause: the run of niche F took the range of the grid from both groups (160 000
  walkers), and F1bias from the scrambled group only (20 000 walkers). The cells then have other sizes, and K and the
  bias change with them. We did not test this cause.
- Inside the new data alone (the same walkers for K and for the bias): mean ρ(K, new bias) = 0.81 over the draws, and
  the AUC of the new bias is 0.25 (oscillators higher).
- So all the numbers go in the direction of the reading of paper F: the bias grows with the filled cells, the
  oscillators fill more cells at τ*, and their bias is larger. But the check that we fixed before the run failed, so
  the reading stays "not tested" in paper F.

### What F1bias shows

The direction of every number agrees with paper F. A clean test needs the same grid as the run of niche F, so the
next step is to simulate both groups (160 000 walkers) for each unit. This needs about 8 times more computation.

## Second run, F1bias-g, with the grid of niche F (written 2026-12-14, before the run)

The user asked for the test again with the same grid as the run of niche F. The first run stays as it is, with its
verdicts "invalid".

**Method.** Code: `experiments/e75_f1bias_grid.py`. For each of the 840 units, replay `e28.run_task` exactly: the
seeds [seed, i, 41], all 160 000 walkers, the burn-in, the mirror, the range of the grid from both groups, the scrambled
bit, and the same steps up to τ*. Then compute K (the filled cells of the 80 × 80 histogram of the first 20 000
walkers of the scrambled group, the group of the stored bias), the JS of this group, and the same for 40 × 40 and for
the known group. 4 workers (the user asked for 4 cores). The run of J8 stops during this run and starts again after it.

A test before this text ran one unit (the longest τ*) into a scratch folder, for the time and for the replay: 244 s,
and the JS of both groups matched the stored values to the 7 digits that are stored. No other value was looked at.

**Rules (fixed before the run).** Same as F1b-1 to F1b-3 above, with the same bootstrap and seeds, and with K and the
stored bias on the grid of niche F:

| # | Question | Rule |
|---|---|---|
| F1g-s | Is the replay the same run? | "pass" if the Spearman ρ between the new and the stored JS of the scrambled group (80 × 80) is 0.99 or more, and the median relative difference is 1 % or less. We also report the share of units that match to 10⁻⁶ |
| F1g-1 | Does the bias grow with the filled cells? | As F1b-1 |
| F1g-2 | Do the oscillators fill more cells at τ*? | As F1b-2 |
| F1g-3 | Is the bias larger for the oscillators? | As F1b-3 |

If F1g-s fails, F1g-1 to F1g-3 are "invalid". The reading of paper F needs "grows", "oscillators higher" and
"oscillators higher".

**Expectation.** The same as for the first run. F1g-3 uses the same stored bias as F1b-3, so only its CI can change
(none: the data are the same). F1g-3 repeats F1b-3 and is kept for a full set of verdicts.

### Results of F1bias-g (run 2026-12-14 to 2026-12-16)

`results/e75_f1bias_grid.json`. The run stopped and started again three times, to change the number of cores (4, 3,
4, 3, 4). The runner skips the finished units, and a unit that stopped half way runs again from its start, so the
data do not change. All 840 units are in.

| Rule | Result | Verdict |
|---|---|---|
| F1g-s | Spearman ρ = 1.0000 (0.99999993). Median relative difference 1.5 × 10⁻⁶, largest 3.4 × 10⁻⁶ (the stored values have 7 digits). All 840 units match to 10⁻⁶ | **pass** |
| F1g-1 | Mean ρ(K, stored bias) over the 7 draws = 0.88 [0.87, 0.89] | **grows** |
| F1g-2 | AUC P(K_rock > K_osc) = 0.0005 [0, 0.0012] | **oscillators higher** |
| F1g-3 | AUC for the stored bias = 0.097 [0.082, 0.113] | **oscillators higher** |

Medians at τ*: filled cells of the scrambled group 2337 (rocks) against 2827 (oscillators). Stored bias 0.0158
against 0.0180 bits.

The replay is exact, so the failure of F1b-s in the first run came from the grid, as we thought. With the grid of the
run of niche F, the reading of paper F passes all three tests: the bias grows with the filled cells, the oscillators
fill more cells at τ* in almost every pair of the same viability tertile, and their bias is larger. This is the
first-run verdict "invalid" made good by a second set of rules, not a change of the first verdicts.

**Against the expectation.** None. F1g-2 is stronger than we expected (AUC near 0).
