# K4d. NF-κB in macrophages after five different ligands (rules written 2026-12-13, before the analysis)

## Why

K4c looked at one ligand (TNF) in one cell type. K4d asks the question of the roadmap: in the same pathway (NF-κB,
RelA) and the same cells, do different signals give a different label? The label is the sign structure of the step
response R̂(λ): "calm A" if it has one sign on the grid, "calm B" if it changes sign (then a filter of the signal can
keep more viability in some calm world). There is no survival in these data. K4d is a comparison of signals only.

## Data (checked 2026-12-13)

- Dryad doi:10.5061/dryad.8cz8w9h3d, version of 2025-05-23, CC0 (Guo et al., Nat. Commun. 2025,
  doi:10.1038/s41467-025-60901-3). The experiments are from Adelaja et al. (Immunity 2021).
- We use one file, `Exp_data_Ade.mat` (34 598 012 bytes). The user downloaded it, because Dryad gives files only after
  a login. Its SHA-256 is the same as the Dryad value (69bf49aa…287c75d). It is in `data_open/k4d/raw`, not in git.
- The file holds one MATLAB `table`. `experiments/e52_k4d_load.py` reads it without MATLAB (the scipy MAT 5 reader on
  the "function workspace" of the file) and writes `data_open/k4d/k4d_table.npz`.
- 9180 cells (mouse bone-marrow macrophages, a RelA reporter). `time_series`: 139 frames, one every 5 min (0 to
  690 min). The ligands: TNF (3 doses), LPS (5), Pam3CSK4 (3), CpG (5), poly(I:C) (3), and unstimulated controls.

**Structural checks before these rules (no stimulated cell was labelled).**
- Each ligand-dose group is its own experiment (its own `ExptID`). The controls come from two other experiments (757
  and 783, 641 cells together). So there is no control in the same dish as a stimulated group.
- The series start at the stimulus frame. There are no frames before the stimulus. The values are already shifted by
  the authors' baseline (2 % of the values are negative).
- 377 cells have no value in the first frame. 401 cells have 1 to 3 missing frames inside the series.
- The median control cell drifts: the median of y(t) − y(0) goes from 0 to −0.26 at 280 min and back to −0.13 at 11.5 h.
  Thus the baseline choice matters, and the method removes this drift.

## Method

**Cells.** A value in the first frame and in the last frame of the window, and at most 3 missing frames inside the
window (filled by linear interpolation).

**Response.** r(t) = y(t) − y(0) − d(t). y(0) is the first frame (0 to 5 min after the stimulus, before NF-κB moves
into the nucleus). d(t) is the drift: the median of y(t) − y(0) over the control cells that enter. The input is a
step at t = 0, so the sign of K̂(λ) is the sign of R̂(λ) = ∫₀^T e^{−λt} r(t) dt (trapezoid rule on the frames).

**Grids.**
- Main grid (T = 480 min, the window of the paper): λ = 10^x per minute, x from log10(3/480) to −1 in 101 steps.
  The lower end makes e^{−λT} = e^{−3}.
- Wide grid (T = 690 min, all frames): x from log10(3/690) to −1 in 101 steps.

**The label of a group (the main result).** The mean of r(t) over the cells of the group. 200 bootstrap copies
resample the cells. "calm B" if R̂ of the mean changes sign on the grid in ≥ 95 % of the copies, "calm A" if it has
one sign in ≥ 95 %, else "unresolved". Grid points with |R̂| ≤ 10⁻⁸ max |R̂| do not count.

**The label of a cell (descriptive only).** 200 copies. Each copy adds to r(t) the residual y − y(0) − d of one random
control cell (not the cell itself). This adds the slow wander and the frame noise of a real unstimulated cell, so the
intervals are conservative. The same 95 % thresholds.

**Smoke tests before these rules (synthetic cells only).** The synthetic cells are the 621 control cells that enter
the main grid, plus a known response. A: a gamma bump (shape 2, scale 30 min, peak 1.0). B: the same bump minus a
gamma bump with scale 90 min and 2 times its area. Then R̂ changes sign at λ = 1/115 per minute, inside the main grid.
- First noise model (white noise of the frame size): kernel B gave 156 of 621 cells "calm A" (25 %, wrong). The white
  noise misses the slow wander of each cell.
- Second noise model (the control residuals, above): kernel A 86 right, 535 unresolved, 0 wrong. Kernel B 0 right,
  593 unresolved, 28 wrong (4.5 %). The mean label is right for both kernels.
So a cell label cannot see a response of this size, and the rules use the group means. The cell labels stay in the
report as numbers, with no verdict.

Seed: 20261213 for all bootstrap draws. Code: `experiments/e52_k4d.py`.

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| K4d-s | Does the method find the right group label? | The synthetic cells of the smoke test (main grid). "pass" if the mean label is right for kernel A ("calm A") and for kernel B ("calm B"). The cell counts are descriptive |
| K4d-0 | Does an unstimulated group look like "calm B"? | The control cells of experiment 757 with the drift and the noise library from experiment 783, and the reverse. "pass" if neither mean label is "calm B" |
| K4d-1 | The main result | For each of the 19 ligand-dose groups, on both grids: the mean label, the mean response at each hour, and the cell counts (calm A, calm B, unresolved). Descriptive |
| K4d-2 | Do the ligands differ? | The mean labels at the top dose of each ligand (TNF 10 ng/ml, LPS 100 ng/ml, Pam3CSK4 1000 ng/ml, CpG 1000 nM, poly(I:C) 100 µg/ml), main grid. "ligands differ" if at least one is "calm A" and at least one is "calm B". "same label" if all five are "calm A", or all five are "calm B". Else "unclear" |
| K4d-3 | Does the label change with the dose? | The mean label by dose for each ligand, on both grids. Descriptive |

**Sensitivity (descriptive).** The top-dose groups again on the main grid: (a) with no drift correction, and (b) with
the baseline as the mean of the first two frames.

**Expectations.** K4d-s and K4d-0 "pass". K4d-2: "ligands differ". Our guess: TNF gives a fast, transient response
that falls back below the start, so its mean is "calm B". LPS, Pam3CSK4 and CpG give a longer response, so their mean
is "calm A". poly(I:C) gives a slow, late response: "calm A". Most single cells are "unresolved".

**Where it runs.** This PC, one process. The smoke test took less than a minute.

## Results (run of 2026-12-13 on this PC)

`python experiments/e52_k4d.py`. Output: `results/e52_k4d.json`.

| Rule | Verdict | Numbers |
|---|---|---|
| K4d-s | pass | The mean label is right for kernel A ("calm A") and kernel B ("calm B"). Cells: A 86 right, 535 unresolved, 0 wrong. B 0 right, 593 unresolved, 28 wrong (the same as the smoke test) |
| K4d-0 | pass | Both cross-fits give a mean label "calm A", not "calm B" (757: 76 cells, 783: 545 cells). No control cell is "calm B" |
| K4d-2 | **unclear** | Top doses: TNF, LPS, Pam3CSK4 and CpG "calm A". poly(I:C) "unresolved" (the mean changes sign in 53 % of the copies) |

**K4d-1, the mean label of each group (main grid; the wide grid gives the same labels).**

| Ligand | Doses, low to high | Mean labels | Peak of the mean response |
|---|---|---|---|
| TNF | 0.1, 1, 10 ng/ml | A, A, A | 1.0 at 65 min (0.1 ng/ml), 2.7 to 2.8 at 20 min. At 8 h still 1.2 (1 and 10 ng/ml) |
| LPS | 1, 3.3, 10, 33, 100 ng/ml | A, A, A, A, A | 2.4 to 4.5, at 25 to 105 min |
| Pam3CSK4 | 10, 100, 1000 ng/ml | **B**, A, A | 0.85 at 180 min (10 ng/ml), 3.0 to 3.4 at 20 to 65 min |
| CpG | 10, 33, 100, 333, 1000 nM | unresolved, A, A, A, A | no response at 10 nM (all values within ± 0.2), 2.1 to 4.1 at 55 to 105 min |
| poly(I:C) | 10, 33, 100 µg/ml | unresolved, unresolved, unresolved | 1.6 to 2.3 at 95 to 110 min, a second rise after 6 h at 33 and 100 µg/ml |

The cell labels: in each group 0 to 5 cells are "calm B". The fraction of "unresolved" cells goes from 9 %
(LPS 100 ng/ml) to 98 % (Pam3CSK4 10 ng/ml).

**K4d-3 (descriptive).** The label does not change with the dose for TNF and LPS. For Pam3CSK4 the lowest dose is
"calm B" and the two higher doses are "calm A". For CpG the lowest dose has no response.

**Sensitivity (descriptive).** With no drift correction, and with the baseline as the mean of the first two frames,
the top-dose labels are the same: TNF, LPS, Pam3CSK4 and CpG "calm A", poly(I:C) "unresolved".

**Against the expectations.** K4d-s and K4d-0 pass, as expected. K4d-2 is "unclear", not "ligands differ". We
expected TNF to fall below the start and be "calm B". It does not: in these macrophages, TNF at 1 and 10 ng/ml gives
a response that stays at about 1.2 for 8 h, and at 0.1 ng/ml the response falls back to about 0, not below it.

### Post-hoc check (2026-12-13, NOT a pre-registered rule)

Code: `experiments/posthoc_k4d.py`. Output: `results/e52_k4d_posthoc.json`.

The only "calm B" mean (Pam3CSK4 10 ng/ml) and the "unresolved" poly(I:C) means start with a small dip below the first
frame, then rise late. The raw mean of y(t) − y(0) for Pam3CSK4 10 ng/ml is −0.08 to −0.10 from 10 to 25 min. The
controls also dip, but less: −0.02 to −0.04 in the same minutes. The label of Pam3CSK4 10 ng/ml stays "calm B" with no
drift correction and with the two-frame baseline. So the sign change is in the raw data. It comes from an early dip
before a slow, weak rise, not from a fall below the start after the peak.

### What K4d says

1. **In macrophages, the NF-κB step responses are "calm A"** for 14 of the 19 ligand-dose groups. The mean response
   rises and stays above the start, or falls back to it. No group falls below the start after its peak.
2. **The one "calm B" group is a weak, slow response** (Pam3CSK4 at the lowest dose): a small early dip, then a late
   rise. poly(I:C), the slowest ligand (it signals through TRIF from the endosome), has the same shape, and its labels
   are "unresolved".
3. **So the ligands do not differ in the way we guessed.** The fast ligands (TNF, LPS, high-dose Pam3CSK4 and CpG)
   are "calm A". The difference is between fast and slow responses, and it hangs on a dip of 0.1 or less.
4. As in K4c and K8, one cell alone is too noisy for a label. The group means give the result.

### Limits

- There are no frames before the stimulus. The baseline is the first frame, so the early dip can also be a change in
  the dish at the time of the stimulus. The controls show a smaller dip of the same kind.
- Each group is its own experiment, and the controls come from two other experiments. The drift of a group can be
  different from the drift of the controls.
- The values are the authors' processed series (`time_series`), not the raw images.
- No survival. K4d compares signals only.
