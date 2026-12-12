# K4c. NF-κB after one TNF step, by cell-cycle phase (rules written 2026-12-12, before the analysis)

## Why, and what changed from the plan

The plan of `docs/ROADMAP_NEXT.md` used the cycle length of each cell as its "survival". The data do not allow
this. The cycle lengths after TNF are only in the Origin project `Origin cc.opj` (sheet Book1), without a cell
number, so they cannot be joined to the NF-κB trace of the same cell. A search on 2026-12-12 found no other open copy
(Dryad and eLife hold the same files). So K4c is reduced:
1. The label of Theorem 4 (calm A or calm B) for the NF-κB response of each cell to one TNF step.
2. Whether this label depends on the cell-cycle phase at the time of TNF.
3. A comparison by group only (not by cell) with the cycle lengths of Book1. Descriptive.

**What K4c does NOT test.** As in K4a and K4b, the viability is the covariance of the output with the input. The
input here is one step, the same for all cells, so K4c tests the sign structure of the step response, not a
survival. With one input level per cell, K4c cannot test whether the response is linear.

## Data (checked 2026-12-12)

Dryad doi:10.5061/dryad.th18q (Ankers et al., eLife 2016, CC0), uploaded by the user as the Dryad zip
(sha256 8bd5c92b2b444a298c7447d7957992dd871d3b8fb9cf9dd7dca84d79785258fe, 18 721 200 bytes). The 9 files and their
sizes agree with the Dryad page. The checksums of the files are in `data_open/k4c/SHA256SUMS.txt`. The Origin project
was read with liborigin 3.0.4 (md5 of the source tarball 6ad4b55c45e3763600517c8da4e24da8, as on SourceForge) and
`experiments/k4c_tools/opjdump.cpp`. The data stay in `data_open/`, which is not in git.

Traces: the six phase sheets of `BAC BAC Stable cell phase Meta data_Dryad.xls` (HeLa C1-1 cells with RelA-DsRedxp
and E2F-1-Venus BAC, 10 ng/ml TNF at t = 0). Per cell: time from TNF, p65 nuclear:total (N:T), nuclear E2F. The value
42 marks a missing point. Reader: `experiments/e48_k4c_load.py`. It finds 146 distinct traces (G1 46, G1/S 51,
S 33, G2 16). The phase is the phase of the sheet. A cell with a note in the rows above it (for example "g1s?",
"S?") has an "uncertain phase".

## Method

**Cells.** At least 5 points and 60 min before TNF, at least 120 min after TNF, and no gap above 50 min between
−60 min and the end of the window. Gaps are filled by linear interpolation. This structural count was made before
these rules: 57 cells pass with 240 min and gaps up to 30 min, and most others fail only on the window length.

**Response.** r(t) = y(t) − b, with y the N:T ratio and b the mean of y over the 60 min before TNF. The input is a
step at t = 0, so the kernel is k = dr/dt and K̂(λ) = λ R̂(λ), with R̂(λ) = ∫₀^T e^{−λt} r(t) dt (trapezoid rule on
the measured points, T the end of the window). For λ > 0 the sign of K̂ is the sign of R̂.

**Grids.**
- Main grid (all cells, T = 120 min): λ = 10^x per minute, x from log10(1/40) to −1 in 61 steps. The lower end
  makes e^{−λT} ≤ e^{−3}.
- Wide grid (cells with at least 360 min after TNF, T = 360 min): x from log10(1/120) to −1 in 101 steps.

**Uncertainty.** 200 bootstrap copies per cell. In each copy, the 60 min before TNF are resampled in blocks of 3
points (the baseline b*), and a noise series is added to r(t): blocks of 3 consecutive deviations of the pre-TNF
points from their mean, drawn with replacement. This adds noise of the measured size, so the intervals are
conservative.

**Labels.** As K4a: "calm A" if R̂ has one sign on the whole grid in ≥ 95 % of the copies, "calm B" if R̂ changes
sign on the grid in ≥ 95 % of the copies, else "unresolved". Grid points with |R̂| ≤ 10⁻⁸ max |R̂| do not count.
The mean response of a phase is the mean of r(t) over its cells, interpolated on a 1 min grid. Its bootstrap
resamples the cells (200 times).

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| K4c-s | Does the method find the right label? | Synthetic cells: the real times, baselines and pre-TNF noise of the 120-min cells, with a known response. A: a gamma bump (shape 2, scale 10 min, peak 0.2 above the baseline). B: the same bump minus a slower bump (shape 2, scale 25 min) with 2 times its area. Then R̂ changes sign at λ = 1/26 min⁻¹, inside both grids. The true label is the sign structure of the exact R̂ on the grid. "pass" if the label of the mean response is right for both, and the cell label is right or "unresolved" in ≥ 95 % of the cells, with "wrong" in ≤ 2 % |
| K4c-1 | The main question | Per phase and for all cells, on the main grid: the label of the mean response, and the fractions of cells with "calm A", "calm B" and "unresolved". The same on the wide grid. Descriptive |
| K4c-2 | Does the label depend on the phase? | Cells with a certain phase and a resolved label on the main grid (calm A or calm B). Fisher–Freeman–Halton exact test (by Monte Carlo, 10⁵ tables, seed 0) on the table phase × label. "depends" if p < 0.05, else "no evidence". If fewer than 10 cells are calm B in total, the verdict is "not testable" |
| K4c-3 | Group comparison with the cycle length | Book1 of the Origin project: median cycle length with a 95 % bootstrap interval for "non treated", "treated late G1" and "treated early S". Shown next to the K4c-1 labels of the phases G1/S and S. Descriptive only, because the cells of Book1 are not the cells of the traces and may come from another experiment |

**Expectations.** K4c-s "pass". The first NF-κB peak in HeLa cells with 10 ng/ml TNF is large, and later peaks are
smaller. Our guess: the mean response is "calm A" in all phases. 5 % to 30 % of the cells are "calm B" or
"unresolved", more in S phase, where the paper reports a smaller response. K4c-2: "no evidence" or "not testable".

Script: `experiments/e48_k4c.py`. Result: `results/e48_k4c.json`.
