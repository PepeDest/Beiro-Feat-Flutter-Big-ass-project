# D3 of the roadmap: the time step of the foraging agent (v = 30, Δt = 0.005)

Written 2026-12-14, before the run. Step D3 of `docs/ROADMAP_NEXT.md` (phase 5). The name D3dt keeps it apart from
the controls D3a to D3c of `docs/D.md`.

## Why

In niche D (`docs/D.md`), the threshold η̂_c of the foraging agent of Sowinski23 falls with the speed: 0.090 at v = 5
and 0.066 [0.0654, 0.0669] at v = 30 (rule D1c, "disagrees"). Eq. (4) of the paper says 0.0804 at all speeds. One
possible cause is the time step Δt = 0.02 of Table II: at v = 30 the agent moves 0.6 length units in one step, and the
harvest radius is r = 1. D3dt runs the same model at v = 30 with Δt = 0.005 (0.15 length units in one step).

## Method

Code: `experiments/e63_d3dt.py`. The model is `vlife.rochester.forager_run` without a change, with dt = 0.005 (the
decay probability and the influx of each step follow dt, as in the code of D1). R = 4, the fuel cap S = 1, the
maximum time 10^4.

- η: the 100 values of the paper grid in [0, 0.15) (the threshold fit of D1 uses only these).
- 2000 runs for each η (D1 used 10 000 at v = 30), seeds `seeds_for((27, 4, k), 2000)`.
- Threshold: the two-segment fit of D1 (`e27.two_segment`), with the CI from 1000 bootstrap resamples of the runs
  at each η (the method of D1).
- 2 workers.

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| D3dt-s | Does the new batch give D1 again at Δt = 0.02? | 30 runs at v = 20, η = 0.05: the times of life equal those of `forager_batch` exactly. A test before this text gave "pass" |
| D3dt-1 | Does a smaller time step move the threshold at v = 30? | η̂_c at Δt = 0.005 with its 95 % CI, against the D1 value at Δt = 0.02 (0.0663, CI [0.0654, 0.0669]). "dt is a cause" if the new CI is above the old CI, "lower" if it is below, "dt is not the cause" if they overlap. Descriptive: is 0.0804 in the new CI, and how close is the new value to v = 5 (0.090) |

If D3dt-s fails, D3dt-1 is "invalid".

## Expectation (before the run)

With a step of 0.6 against r = 1, the agent passes the resources only near their edge, but it does not jump over
them. So we expect a small effect: "dt is not the cause", or a small rise. A rise to 0.08 or more would mean that
the fall of η̂_c with the speed in D1 comes mostly from the time step.

## Results

Run of 2026-12-14, 14:25 to 16:08, 2 workers. Output `cluster_out_k/d3dt/` (not in git), verdicts
`results/e63_d3dt.json`, log `results/e63_d3dt_run.log`. No run reached the time limit.

| # | Result | Verdict |
|---|---|---|
| D3dt-s | 30 of 30 times of life equal | pass |
| D3dt-1 | η̂_c = **0.0637 [0.0621, 0.0654]** at Δt = 0.005, against 0.0663 [0.0654, 0.0669] at Δt = 0.02. The two CIs touch at one point of the fit grid (0.0654). 0.0804 is not in the new CI. v = 5 gave 0.090 | **dt is not the cause** |

**Descriptive (not a rule):** the viability at η = 0 falls from 49.0 (Δt = 0.02) to 38.2 (Δt = 0.005). The time step
changes the length of life by 22 %, but not the threshold.

### What D3dt shows

1. A time step 4 times smaller does not move the threshold up at v = 30. The new value is a little lower. So the fall
   of η̂_c with the speed (D1c) does not come from the coarse step.
2. The other possible causes stay open: the open choices of the model (the walls, the fuel cap) and the speed itself
   (a fast agent reaches more resources after a wrong turn).
3. The viability depends on the time step (22 % at η = 0). We did not test why. So the discrete model of Sowinski23
   at Δt = 0.02 is not close to a continuous model, and the published viabilities depend on Δt.
