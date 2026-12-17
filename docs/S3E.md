# S3E (step S3 of phase 7): E. coli kinase steps with the full adaptation

Written 2026-12-17, before the analysis. Step S3 of phase 7 of `docs/ROADMAP_NEXT.md`.

## Why

Paper E says that *E. coli* uses every bit that it senses. For a step input, Theorem 4 then predicts "calm A": the
step response R̂(λ) has one sign for all λ > 0. K2 tested this on 6835 cells, but only 4 s after each step, so the
slow adaptation (minutes) was not in the window. Here the window after the step is 15 min, and the adaptation is
complete or almost complete. A "calm B" (R̂ changes sign) means an overshoot past the baseline during adaptation.
Then the kinase response wastes bits of some calm signals, and the prediction of paper E fails.

## Data

Keegstra JM, Kamino K, Anquez F, Lazova MD, Emonet T, Shimizu TS (2017), "Phenotypic diversity and temporal
variability in a bacterial signaling network revealed by single-cell FRET", eLife 6:e27455. Source data of figures
1 to 5 (eLife CDN, licence CC BY 4.0, as the article), 5 zip files, 21.4 MB. The SHA-256 sums are in
`data_s3/SHA256SUMS.txt` (the folder `data_s3/` is not in git).

- `FIG1.mat` (main set): 54 wild-type cells (CheRB+, VS115) in one experiment. FRET every 2.0 s for 2056 s.
  500 µM MeAsp is added and later removed. Also the analysis of the authors per cell: `a0` (steady-state activity),
  `tau_recovery`, `precision` (adaptation precision, 1 = perfect).
- `FIG4.mat` (noise and control): wild-type cells without a stimulus, 2 experiments (17 and 16 cells), FRET every
  5.0 s for 4750 s and 5175 s.

**What we looked at before this text (structure only).** The keys and shapes of the 5 files. The time of the
largest drop and of the largest rise of the mean FRET of FIG1 (5-frame moving average): t = 625 s and t = 1562 s.
These are the addition and the removal. The first 5 values of `a0`, `tau_recovery` and `precision` (one cell has
precision 1.21). We computed no R̂ and no label.

## Method (`experiments/e79_s3_ecoli.py`)

1. **Step times.** t_add is the time of the frame before the largest one-frame drop of the mean FRET (no
   smoothing). t_rem is the time of the frame before the largest one-frame rise. Both must be within 10 s of 625 s
   and 1562 s, else the script stops.
2. **Addition response.** For each cell, b is the mean FRET over the 300 s before t_add. r(t) = FRET − b for the
   frames after t_add up to t_rem − 10 s (T ≈ 927 s, t measured from t_add).
3. **Removal response.** b is the mean over the 120 s before t_rem. r(t) for the frames after t_rem to the end
   (T ≈ 494 s).
4. **R̂ and grid.** R̂(λ) = ∫₀^T e^{−λt} r(t) dt (trapezoid rule). λ = 10^x per second, x from log10(3/T) to −1, in 61
   steps. The sign of K̂(λ) = λ R̂(λ) is the sign of R̂.
5. **Cell label.** 200 bootstrap copies per cell. The pre-step values are resampled in blocks of 15 frames (the
   baseline b*). A noise series of blocks of 15 consecutive pre-step deviations (drawn with replacement) is added to
   r(t). "calm A" if R̂ has one sign at all grid points in ≥ 95 % of the copies, "calm B" if it changes sign in
   ≥ 95 %, else "unresolved". Grid points with |R̂| ≤ 10⁻⁸ max |R̂| do not count.
6. **Condition label.** The mean r(t) of all cells, 200 bootstrap copies over cells, the same thresholds.

Random seed 20261217. 1 core.

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| S3-s | Does the method find the right label? | Synthetic cells. The noise is real: each FIG4 trace, with t = 0 at 300 s (300 s before, 925 s after). A known response is added for t ≥ 0, with c = 5 times the pre-step SD of the trace. Kernel A: r = −c (0.3 + 0.7 e^{−t/150 s}) (one sign). Kernel B: r = −c e^{−t/60 s} + 0.6 c g(t), with g a gamma bump (shape 2, scale 150 s) with peak 1 (an overshoot). The exact R̂ of B changes sign near λ = 1/95 s⁻¹, inside the grid. The true label is the sign structure of the exact R̂ on the grid. **Condition part**: the condition label is right for both kernels in both experiments. **Cell part**: the cell label is right or "unresolved" in ≥ 95 % of the cells, and "wrong" in ≤ 2 %. "pass" if both parts pass. We report the two parts apart |
| S3-n | Does the method make a sign change from no stimulus? | FIG4, both experiments, two fake steps: t = 0 at 300 s and at 2000 s, with the window of step 2 (300 s before, 925 s after). "pass" if no condition label is "calm B" and the fraction of "calm B" cells is ≤ 5 % in each of the 4 sets |
| S3-1 (main) | Is the kinase response to the addition "calm A"? | FIG1, addition. The condition label and the cell counts. A **claim against paper E** needs: the condition label "calm B", the condition part of S3-s "pass", and S3-n "pass". A **claim at the level of cells** (for example "x % of the cells are calm B") needs S3-s "pass" (both parts) and S3-n "pass". Else the cell counts are descriptive |
| S3-2 | The removal step | FIG1, removal. The same as S3-1, descriptive |
| S3-3 | Do the "calm B" cells overshoot? | Among the cells with a resolved label for the addition: the `precision` of the authors in "calm A" and "calm B" cells, the medians and a Mann–Whitney test. Descriptive. If fewer than 5 cells are "calm B", "not testable" |

**Expectations (written before the analysis).** S3-s and S3-n pass. S3-1: the condition label is "calm A" (the mean
precision of the population is below 1 in the paper). Cells: most "calm A", a few "calm B" (the cells with precision
above 1), many "unresolved". S3-2: "calm A". S3-3: "calm B" cells have a higher precision. Medium confidence.

## Limits (known before the analysis)

- One experiment, 54 cells. One step size.
- The FRET signal is a proxy of the kinase activity. The motor and the swimming are not measured.
- The theorem is linear. A saturating step (500 µM MeAsp drives the activity near 0) is not in the linear range.
- The pre-step noise has slow parts (minutes) in wild-type cells. Blocks of 30 s do not capture all of it. S3-n
  tests the effect of this with real slow noise.

## Results (2026-12-17)

Run on 1 core in 31 s. Log: `results/e79_s3_run.log`. Results: `results/e79_s3_ecoli.json`. Step times found:
t_add = 627.3 s, t_rem = 1563.8 s (inside the 10 s limits).

| Rule | Result | Verdict |
|---|---|---|
| S3-s | Condition labels right for both kernels in both experiments (4 of 4). Cells: kernel A 33 of 33 right, kernel B 32 of 33 right and 1 "unresolved", 0 wrong | **pass** (both parts) |
| S3-n | All 4 condition labels "unresolved". "calm B" cells: 0 of 17, 1 of 17 (5.9 %), 0 of 16, 1 of 16 (6.3 %) | **fail** (two sets above 5 %, by one cell each) |
| S3-1 | Addition: condition label "calm A" (0 % of the copies "calm B"). R̂ of the mean is negative on the whole grid. Cells: 49 "calm A", 0 "calm B", 5 "unresolved" | "calm A", as paper E predicts. No claim against paper E |
| S3-2 | Removal: condition label "calm A". Cells: 51 "calm A", 0 "calm B", 3 "unresolved" | descriptive |
| S3-3 | 0 cells "calm B" | not testable |

**Claims.** The claim against paper E needs a "calm B" condition label. It is "calm A", so there is no claim. The
claim at the level of cells needs S3-n "pass", and S3-n fails. So the cell counts are descriptive.

**Against the expectations.** S3-s pass, as expected. S3-n: expected pass, it fails. S3-1 and S3-2: "calm A", as
expected. Cells: we expected a few "calm B" cells. There are none.

### Post hoc checks (not rules)

1. **What the S3-n failure means here.** S3-n counts false "calm B" cells. The main run has 0 "calm B" cells, so a
   false "calm B" rate cannot have made the result. The 49 "calm A" cells rest on S3-s, which passes with 0 wrong
   labels.
2. **Overshoot is not a sign change.** 8 of the 54 cells have an adaptation precision above 1 in the analysis of
   the authors (1.05 to 1.87), so their activity returns past the baseline. 6 of them are "calm A" and 2
   "unresolved". The negative area of the first minutes is larger than the overshoot at every λ of the grid, so R̂
   keeps one sign.

### What S3E shows

- With the full adaptation in the window (15 min after the step), the kinase response of wild-type *E. coli* is
  "calm A" for the mean and for 49 of 54 cells, and "calm B" for none. This is the prediction of paper E, now with
  the slow adaptation that K2 could not see.
- It is a confirmation, not a new fact. It holds for one experiment, one strain and one step size.
