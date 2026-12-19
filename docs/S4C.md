# S4C (step S4 of phase 7): where in the mouse visual system do cells waste bits?

Written 2026-12-19, before the run. Step S4 of phase 7 of `docs/ROADMAP_NEXT.md`. The name S4C ("cervello") keeps
this file apart from `docs/S4.md` (growth-rate viability, a different step).

## Why

S1R (`docs/S1R.md`) tested the linear part of retinal ganglion cells. The transient cells wasted bits of a natural
movie and the sustained cells did not. S4C asks the same question one and two stages later: in the thalamus (LGd),
in the primary visual cortex (VISp) and in the higher visual areas (HVA). Does the fraction of cells that waste bits
change along this path?

## Data

Allen Institute OpenScope "Barcoding" (contact person P. Reinagel), DANDI 000563, version 0.250311.2145, licence
CC BY 4.0. 14 mice, Neuropixels probes. Each session has one `_ogen.nwb` file with the sorted units, the spike times
and the stimulus tables (39.7 GiB for the 14 files). The `_probe-N_ecephys.nwb` files hold only the LFP. We did not
download them. The SHA-256 sums of the 14 files match the DANDI metadata (`data_s4/SHA256SUMS.txt`, the folder
`data_s4/` is not in git). Script: `experiments/e82_s4_download.py`, log `results/e82_s4_download.log`.

**What we looked at before this text (structure only).** We read the stimulus tables of the 14 files, the unit
quality column and the electrode locations. We computed no kernel, no spike-triggered average and no label.

- The stimulus is a full-field flicker. The value of each frame is in the column `color` of the tables
  `UniqueFFF_presentations` and `RepeatFFF_presentations`. One frame lasts 16.68 ms (60 Hz). Some frames last
  longer (up to 65 ms), from dropped display frames.
- **The stimulus is not white noise.** `docs/ROADMAP_NEXT.md` says "white noise". This is wrong. Half of the frames
  are at −1 or +1, the other half take values between them (1786 different values). The lag-1 autocorrelation is
  0.49, the autocorrelation at lags 2 to 12 is below 0.05 in size. The power is almost flat up to 20 Hz and falls by
  a factor of about 40 between 20 Hz and 30 Hz.
- All 14 mice see the same sequences. `UniqueFFF` is one sequence of 7200 frames (120 s), shown twice (in one mouse
  with a gap that splits the second copy into 233 and 6967 frames). `RepeatFFF` is one sequence of 480 frames (8 s),
  shown 90 times in one run. The 480 frames of `RepeatFFF` are the first 480 frames of `UniqueFFF`.
- Units with quality "good", by area group (before the filters of step 1): LGd in 10 mice (26 to 209 per mouse),
  VISp in 10 mice (85 to 250), HVA in 12 mice (124 to 831), LP in 10 mice, SC in 9 mice.

Because the stimulus is not white, the kernel comes from a linear regression, not from a spike-triggered average.

## The test

The same discrete Theorem 4d as in `docs/S1R.md` ("The test in discrete time"). Δ = 1/60 s, one frame.

- k_u (u = 0 … N_k − 1, N_k = 30, so 0.5 s): the temporal kernel of the cell.
- **The signal.** The stimulus has no natural movie, so we fix a calm "natural" signal before the run. S1R found that
  natural movies act as calm signals (post hoc check 7 of S1R). C₁(m) = Σ_j c_j r_j^{|m|}, with r_j = exp(−Δ/τ_j),
  τ_j = 0.03, 0.1, 0.3, 1 and 3 s, and c_j = 1/5 (equal variance in each term, a spectrum near 1/f). A second signal
  for a check of sensitivity: C₂, the same with c_j ∝ τ_j (more power at low frequencies, nearer 1/f²).
- For a calm signal Corollary 4.1d gives Φ_d in closed form: Φ_d(θ) = Σ_j c_j K̃(r_j) P_{r_j}(θ), with K̃(r) = Σ_u k_u r^u
  and the Poisson kernel P_r(θ) = (1 − r²)/(1 − 2r cos θ + r²). V(1) = w_0 = Σ_j c_j K̃(r_j). The sign of k is chosen
  so that w_0 > 0.
- What a label means. "Wasted": some causal garbling raises V for the signal C₁. "Every bit counts": none does. For
  one calm term alone, Φ_d has one sign, so a cell can waste bits only if K̃(r_j) changes sign between the terms.

## Method (`experiments/e82_s4_brain.py`)

1. **Units.** Quality "good", and the default filters of the Allen ecephys tools: `isi_violations` < 0.5,
   `amplitude_cutoff` < 0.1, `presence_ratio` > 0.9. The area is the `location` of the peak channel.
   Groups: LGd (location starts with `LGd`), VISp (`VISp` followed by a layer or nothing), HVA (any other location
   that starts with `VIS`, for example VISl, VISal, VISrl, VISpm, VISam). LP and SC are reported but are not in the
   rules. All other areas are not used.
2. **Frames and spike counts.** The frames of `UniqueFFF` and `RepeatFFF`, in time order. A frame bin goes from its
   `start_time` to its `stop_time`. y_n = the number of spikes in bin n. A segment is a run of frames with no gap
   above 50 ms between one stop and the next start.
3. **Chunks.** Each segment is cut into chunks of 480 frames (the last chunk of a segment can be shorter). This gives
   about 120 chunks per mouse. The chunks are the units of the bootstrap.
4. **Regression.** For each frame n with lags −10 … N_k − 1 inside its segment: y_n = a + Σ_{u=−10}^{N_k−1} β_u s_{n−u}
   + noise, ordinary least squares. The sums XᵀX and Xᵀy are kept for each chunk, so a bootstrap copy is a weighted
   sum of chunk sums. k_u = β_u for u ≥ 0. The coefficients at u = −10 … −1 (the stimulus after the spike count) give
   the noise: σ = their standard deviation.
5. **Inclusion.** A unit enters if max_u |k_u| ≥ 8 σ (as step 4 of S1R).
6. **Natural label (main).** 200 bootstrap copies (chunks drawn with replacement). For each copy: Φ_d on 2001 points of
   [0, π] with the signal C₁ and the closed form above, and m_Φ = min Φ_d / w_0. The sign of k is fixed from the
   point estimate. "Wasted" if m_Φ < 0 in ≥ 95 % of the copies, "every bit counts" if m_Φ > 0 in ≥ 95 %, else
   "unresolved". "Unusable" if w_0 ≤ 0 in more than 5 % of the copies. The same with C₂ (check of sensitivity).
7. **Kernel label.** The rule S1R-r of `docs/S1R.md` (grid of r, 3 bootstrap SD, calm A needs all points of
   [e⁻¹, 0.999]), with the same 200 copies.
8. **Witness.** For each "wasted" unit, with the point estimate: w_v = Σ_j c_j r_j^v K̃(r_j) for v = 0 … 3000 (r_j^3000
   < 10⁻⁷ for the slowest term), then the discrete all-pass witness of S1R step 9 at the θ₀ of min Φ_d, with the ε grid
   from 10⁻⁷ to 0.5 (S1R-t showed that 10⁻⁴ is too coarse). We record the largest relative gain.

## Rules

| Rule | Question | Verdict |
|---|---|---|
| S4C-0 | Is the code right? | (a) On the real stimulus of one mouse, y = a + k * s with no noise, for 20 random kernels: the regression gives k with a largest error below 10⁻⁸ of max |k|. (b) For 200 random kernels and the signal C₁, the closed form of Φ_d equals the series form of `docs/S1R.md` (w_v up to v = 3000) within 10⁻⁶ w_0. "pass" if (a) and (b) hold |
| S4C-s | Does the pipeline find the right labels? | Synthetic units on the real stimulus and the real frame times of one mouse (sub-681446): an LN model (kernel, exponential nonlinearity, Poisson counts), with the mean rate of 40 real units of that mouse that enter step 5 (20 LGd, 20 VISp or HVA). Kernel A: the monophasic kernel of S1R (version 2). Kernel B: the kernel of S1R-s2 (large first lobe, sum = −0.25 times the first lobe). Both with Δ = 1/60 s. The right natural labels are the labels of the true kernels with C₁. "pass" if ≥ 90 % of the resolved synthetic units get the right natural label, and at most 5 % the wrong one. Computed before the run from the true kernels (no data used): kernel A gives "every bit counts" (m_Φ = 0.024 with C₁), kernel B gives "wasted" (m_Φ = −671 with C₁, −0.017 with C₂). For kernel B with C₁, w_0 is small (0.24 against Σ_j c_j |K̃(r_j)| = 1.48), so some B units can be "unusable". An "unusable" unit is not resolved |
| S4C-1 (main) | Does the fraction "wasted" change from LGd to VISp to HVA? | p_g = "wasted" / (resolved) in group g, resolved = "wasted" + "every bit counts". Two differences: D₁ = p_VISp − p_LGd and D₂ = p_HVA − p_VISp. 95 % CI from a two-level bootstrap (2000 copies: mice with replacement, then units with replacement within each mouse and group). "rises" if both CIs are above 0, "falls" if both are below 0, "no trend" in all other cases. A **discovery claim** needs: S4C-0 and S4C-s pass, at least 50 resolved units in each of the three groups, "rises" or "falls", the same verdict with C₂, and a witness gain above 0 in at least 95 % of the "wasted" units |
| S4C-2 | Kernel labels by group | The counts of "calm A", "calm B" and "unresolved" in LGd, VISp, HVA, LP and SC. Descriptive |
| S4C-3 | Natural labels by group and layer | The counts of the four natural labels in all groups, and in VISp and HVA by layer (2/3, 4, 5, 6). Descriptive |

**Expectations (written before the run).** S4C-0 passes. S4C-s passes (the stimulus is 16 min long, more than the
S1 white noise in most recordings, but cortical units fire less). S4C-1: "falls", low confidence. Our reason:
response timescales grow along the mouse visual hierarchy (Siegle et al. 2021, Nature), so more kernels are
sustained in HVA and fewer drop the mean of the signal. Many units will be "unresolved".

**What is not a discovery.** "No trend" is a null result. A trend that is present with C₁ and absent with C₂ depends
on the chosen signal and is not a discovery. A trend that comes only from the count of "unresolved" units (for
example, fewer resolved units in HVA) is reported as such.

**Three details fixed with the code, before any code ran (2026-12-19).**
- S4C-0 (b) uses w_v up to v = 6000, not 3000. With 3000 terms the cut tail of the slowest term is about 2 × 10⁻⁶
  w_0, above the tolerance of the rule. With 6000 terms it is below 10⁻¹².
- S4C-s: each of the 40 real rates gets both kernels, so there are 80 synthetic units. The linear drive is scaled to
  a standard deviation of 0.5 before the exponential, as in S1R-s. The 40 units are drawn at random (seed 20261220)
  from the units that enter step 5. To pick them, the code computes only step 5 for the real units of sub-681446,
  not their labels.
- The rule S4C-s is judged with C₁. The result with C₂ is also reported.

## Limits (known before the run)

- The theorem is linear. A neuron has a threshold. S4C tests the best linear filter from the flicker to the spike
  count. The stimulus is clipped at −1 and +1, so it is not Gaussian, and the linear filter can differ from the
  first-order kernel of a Gaussian stimulus.
- The kernel comes from a full-field flicker at high contrast. With natural input the kernel can adapt.
- The signal C₁ is our choice, not a measured movie seen by the mouse. C₂ checks one other choice.
- The viability (follow the full-field luminance) is our choice, as in S1R. It is not a measured fitness.
- The retina is not in this data set. S1R gives the retinal stage with a different stimulus and a different frame
  rate. A comparison with S1R is descriptive only.
- Areas come from the location of the peak channel, as given in the files. We do not check them.
