# S2Y (step S2 of phase 7): which yeast signalling pathway changes sign?

Written 2026-12-17, before the analysis. Step S2 of phase 7 of `docs/ROADMAP_NEXT.md`.

## Why

Theorem 4 labels a linear response by the sign structure of its Laplace transform. If the step response R̂(λ)
changes sign for λ > 0 ("calm B"), a causal garbling raises the viability for some calm signals, so the pathway
wastes bits. If R̂ has one sign ("calm A"), every bit counts for all calm signals. The data tests of K (K2, K4a to
K4d, K8) found almost only "calm A", often with short windows. Here 10 transcription factors (TFs) of yeast meet 3
stresses, with 120 min after the step, 2 biological replicates, 4 stress levels and a no-stress control. A "calm B"
that holds in both replicates is a measured sign change in a real pathway.

## Data

Granados AA, Pietsch JMJ, Cepeda-Humerez SA, Farquhar IL, Tkačik G, Swain PS (2018), "Distributed and dynamic
intracellular organization of extracellular information in yeast", PNAS 115:6088. Data: Edinburgh DataShare, DOI
10.7488/ds/2214, licence CC BY 4.0. 10 files, 117 MB, MD5 sums as on the DataShare page, all checked
(`data_s2/MD5SUMS.txt`, the folder `data_s2/` is not in git).

- `fig2_stress_type_expts.json` (main set, replicate 1): 10 TFs × 3 stresses (0.1 % glucose, 0.4 M NaCl, 0.5 mM
  H₂O₂), 132 to 270 cells each, `nucLoc` (nuclear localisation), times from −120 to +120 min in steps of 2.5 min.
- `fig2_stress_type_replicates.json` (replication): the same 30 conditions, replicates 1 and 2, `nucLocNorm` and
  `origin` only (no times). We put t = 2.5 min × (j − (origin − 1)) for column j (0-based). In the main set,
  `origin` = 49 and column 48 has t = 0, so this is the same convention.
- `fig3_stress_level_expts.json` (levels): 4 levels each for 5 TFs per stress (60 conditions). Some sets end at
  63 min.
- `figS7_rich_to_rich_expts.json` (control): the 10 TFs, a switch from rich medium to rich medium.

**What we looked at before this text (structure only).** The keys, shapes and times of all files. The mean `nucLoc`
of Msn2 in glucose stress, replicate 1, every 15 min: a pulse (1.55 to 3.0 at 15 min) and a return to about 1.6.
We computed no R̂ and no label.

## Method (`experiments/e78_s2_yeast.py`)

1. **Response.** For each cell, y(t) is `nucLoc` (or `nucLocNorm`). b is the mean of y over the 60 min before the
   step (t in [−60, 0)). r(t) = y(t) − b for t ≥ 0. Cells with a missing value in [−60, T] do not enter.
2. **R̂.** The input is a step at t = 0, so the kernel is k = dr/dt and K̂(λ) = λ R̂(λ), with R̂(λ) = ∫₀^T e^{−λt}
   r(t) dt (trapezoid rule on the measured points). T = min(120 min, the last time of the set). The sign of K̂ is the
   sign of R̂ for λ > 0.
3. **Grid.** λ = 10^x per minute, x from log10(3/T) to −0.5, in 61 steps. For T = 120 the lower end is 1/40 min⁻¹,
   so e^{−λT} ≤ e^{−3}. The upper end is limited by the step of 2.5 min.
4. **Cell label.** 200 bootstrap copies per cell, as in K4c: the 24 points before the step are resampled in blocks
   of 3 (the baseline b*), and a noise series of blocks of 3 consecutive pre-step deviations (drawn with
   replacement) is added to r(t). "calm A" if R̂ has one sign at all grid points in ≥ 95 % of the copies. "calm B"
   if R̂ changes sign on the grid in ≥ 95 % of the copies. Else "unresolved". Grid points with |R̂| ≤ 10⁻⁸ max |R̂|
   do not count.
5. **Condition label.** The mean response r̄(t) of the cells of one condition. 200 bootstrap copies resample the
   cells. The same three labels from the same 95 % thresholds.

Random seed 20261217. All conditions run on 1 core.

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| S2-s | Does the method find the right label? | Synthetic cells. The noise is real: each trace of the control set (rich to rich, all 10 TFs) is used as it is, and a known response is added for t ≥ 0. Kernel A: a gamma bump (shape 2, scale 5 min) with a peak of 3 times the pre-step SD of the cell. Kernel B: the same bump minus a slower bump (shape 2, scale 20 min) with 3 times its area. Then the exact R̂ changes sign at λ ≈ 1/15.5 min⁻¹, inside the grid. The true label is the sign structure of the exact R̂ on [0, T] on the grid. "pass" if the condition label is right for both kernels in all 10 TFs, and the cell label is right or "unresolved" in ≥ 95 % of the cells, with "wrong" in ≤ 2 % |
| S2-n | Does the method make a sign change from no stress? | The control set (rich to rich), per TF. "pass" if no TF has the condition label "calm B" and the fraction of "calm B" cells is ≤ 5 % in every TF |
| S2-1 (main) | Which pathways change sign? | The main set: for the 30 conditions, the condition label and the cell fractions. Descriptive. A **discovery claim** for one condition needs: the condition label "calm B" in the main set, and "calm B" for replicate 1 and replicate 2 of the replication file, and S2-s and S2-n "pass" |
| S2-2 | Do the labels replicate? | The replication file: the condition label of replicate 1 and of replicate 2 for each of the 30 conditions. The number of conditions where both are resolved and agree, and where both are resolved and disagree. Descriptive |
| S2-3 | Does the label depend on the stress level? | The levels file: for each TF and stress (15 groups of 4 levels), whether the resolved condition labels are all the same. Descriptive. A label that changes with the level shows that the response is not linear in the stress |

**Expectations (written before the analysis).** S2-s and S2-n pass. S2-1: most conditions are "calm A" (a pulse
that returns to the baseline or stays above it). Between 0 and 5 of the 30 conditions are "calm B", in TFs that
overshoot below the baseline after a pulse. We do not know which ones. S2-2: most labels agree. S2-3: some groups
change label (the paper reports that the dynamics change with the level). Low confidence for S2-1.

## Limits (known before the analysis)

- The theorem is linear. A TF response to a stress step is not linear in general. S2-3 checks this in part.
- One step per cell. The test says nothing about signals that are not calm.
- The viability is the covariance of the output with the input, as in K4. It is not a measured fitness.
- The nuclear localisation is a proxy of TF activity.
- The authors of the data used other measures. We do not repeat their analysis of information.

## Run log (2026-12-17)

**S2-s: fail.** The condition label is right for both kernels in all 10 TFs (20 of 20). The cell labels fail the
limit of 2 % "wrong": kernel A 0 % to 3.7 % wrong (by TF), kernel B 1.2 % to 9.9 % wrong (most often B read as A).
Right cells: kernel A 41 to 105 per TF, kernel B 8 to 66, the rest "unresolved". `results/e78_s2_synthetic.json`.
So the discovery claim of S2-1, as written, cannot be made, whatever the main analysis gives.

## S2-1r: a second claim at the level of conditions (fixed 2026-12-17, after S2-s, before the main analysis)

We chose this after S2-s. We fixed it before we computed any R̂ or label of a stress condition. It does not replace
S2-1. We report both.

- The discovery gate of S2-1 uses only condition labels. The part of S2-s that tests condition labels passed (20
  of 20). So S2-1r asks for: the condition label "calm B" in the main set and in both replicates of the
  replication file, S2-n "pass", and the condition part of S2-s "pass".
- The cell counts stay descriptive. With 2 % to 10 % of kernel B cells read as A, the fraction of "calm B" cells is
  a lower bound.

## Results (main analysis, 2026-12-17)

Run on 1 core in about 12 min. Log: `results/e78_s2_run.log`. Results: `results/e78_s2_yeast.json`.

| Rule | Result | Verdict |
|---|---|---|
| S2-s | see the run log above | fail (the condition part passes, 20 of 20) |
| S2-n | Control (rich to rich): the condition label of Hog1 is "calm B" (98.9 % of the copies, sign change at λ ≈ 1/7.1 min⁻¹). "calm B" cells: 0 % to 2.5 % per TF | **fail** |
| S2-1 | 30 conditions: 13 "calm A", 5 "calm B" (Msn2 H₂O₂, Sfp1 H₂O₂, Mig1 NaCl, Mig2 H₂O₂, Yap1 NaCl), 12 "unresolved" | descriptive. No discovery claim (S2-s and S2-n fail) |
| S2-1r | Sfp1 H₂O₂ and Mig1 NaCl are "calm B" in the main set and in both replicates | no claim, because S2-n fails |
| S2-2 | Both replicates resolved in 18 conditions: 16 agree (13 "calm A", 3 "calm B": Sfp1 H₂O₂, Maf1 H₂O₂, Mig1 NaCl), 1 disagrees (Yap1 NaCl: B and A) | descriptive |
| S2-3 | 15 groups: in all 15 the resolved labels agree across levels (0 groups change). Many levels are "unresolved". Msn2 H₂O₂: "calm B" at 0.22 and 0.50 mM | descriptive |

**Against the expectations.** S2-s and S2-n: expected pass, both fail. S2-1: 5 of 30 "calm B", at the top of the
expected 0 to 5. S2-2: most labels agree, as expected. S2-3: we expected some groups to change label. None does.

### Post hoc checks (not rules)

Script `experiments/e78_s2_posthoc.py`, output `results/e78_s2_posthoc.json`.

1. **The medium switch has its own response.** In the control set, the mean nuclear localisation of 9 of 10 TFs
   falls in the first 10 min after the switch (z from −2.4 to −9.2 at the 4th frame). Hog1 first rises a little
   (z = 2.6), then falls. This is why S2-n fails. A response to the switch can add a small part of the other sign
   to a stress response.
2. **Replicate 1 is the main set.** The README of the data says that the main set is replicate 1 with more
   measures. So the main set and replicate 1 of S2-2 are one experiment, not two. The independent experiments are
   replicate 1, replicate 2 and the 0.5 mM level of the levels file (for the TFs in it).
3. **Sfp1 in H₂O₂ (0.5 mM).** The mean response goes up for the first 8 min (+0.12 at 2.5 min) and then far down
   (Sfp1 leaves the nucleus). The control Sfp1 does not go up (+0.005, then −0.015). "calm B" stays after we
   subtract the control mean (100 % of the copies) and after we drop the first 5 min (99.5 %). It holds in
   replicate 2. It does **not** hold in the 0.5 mM set of the levels file ("unresolved", 9 % of the copies "calm B",
   no early rise). So: 2 of 3 independent experiments.
4. **Mig1 in NaCl.** The mean falls at 5 to 10 min (−0.21 at 7.9 min) and then rises far above the baseline. The
   control Mig1 also falls a little (−0.04). After we subtract the control mean the label is "unresolved" (85.5 %).
   After we drop the first 5 min it stays "calm B". The levels file has no Mig1 in NaCl.
5. **The other "calm B" conditions** (Msn2 H₂O₂, Mig2 H₂O₂, Yap1 NaCl) do not hold in replicate 2, or they
   become "unresolved" after we subtract the control.

### What S2Y shows

- Most yeast TF responses to a stress step have one sign ("calm A") or cannot be resolved. A sign change appears
  in 5 of 30 conditions, but the control switch alone also gives one (Hog1). So the rules allow no discovery claim.
- One candidate stays after the post hoc checks: Sfp1 under 0.5 mM H₂O₂ enters the nucleus for about 8 min before
  it leaves. If this is real, Theorem 4 says that the linear part of this response wastes bits of some calm H₂O₂
  signals. It holds in 2 of 3 independent experiments. A test needs new data, with a control switch made in the
  same experiment.
