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
