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

(After the run.)
