# S1R (step S1 of phase 7): do retinal ganglion cells waste bits with natural movies?

Written 2026-12-17, before the run. Step S1 of phase 7 of `docs/ROADMAP_NEXT.md`.

## Why

Theorem 4 (`docs/K.md`, paper KP) gives a yes-or-no test for each cell, but only if we know the kernel of the cell at
all rates and the statistics of the signal that the cell sees. The data tests of K (K2, K4, K7, K8) were weak because
they had neither. White noise gives the kernel at all rates. A natural movie, projected on the receptive field of the
same cell, gives the signal. This data set has both, for many cells.

## Data

Karamanlis D, Khani MH, Schreyer HM, Zapp SJ, Mietsch M, Gollisch T, "Natural stimuli drive concerted nonlinear
responses in populations of retinal ganglion cells". Data: G-Node, DOI 10.12751/g-node.ejk8kx, licence CC BY-SA 4.0.
18 recordings (12 mouse, 6 marmoset), 7.77 GB of .rar files. The SHA-256 sums go to `data_s1/SHA256SUMS.txt` (the
folder `data_s1/` is not in git). The white noise is recreated with the ran1 generator of
https://github.com/gollischlab/RecreateWhiteNoiseStimuliWithMatlab (MIT licence), ported to Python in
`experiments/s1_whitenoise.py`. The authors ask to be told if the data go into a publication.

**What we looked at before this text (code checks only).** One recording (20220329_60MEA_marmoset_right_i1, which has
no natural movie). With the recreated stream, the spike-weighted stimulus at lags 2 to 6 frames shows a peak with
|z| > 8 in 52 of 194 cells (first 5 trials) and 47 (last 5 trials). A wrong seed gives 0. So the running stream is one
continuous ran1 sequence from `stimPara.seed`. We computed no temporal kernel, no signal statistic and no label.

## The test in discrete time

The stimulus updates every Δ = Nblinks / fps seconds. All quantities are sampled at Δ.

- k_u (u = 0 … N_k − 1): the temporal kernel of the cell. C(m): the autocovariance of the signal s(t) that the cell
  sees in the natural movie. The output is y = k * s.
- Viability (as in paper E and K1): V(H) = Cov((h * k * s)(t), s(t)) for a causal garbling h with |H(e^{iω})| ≤ 1.
  Then V(H) = Σ_{v≥0} h_v w_v with w_v = Σ_u k_u C(u + v).
- **Theorem 4d (the discrete form).** Put Φ_d(θ) = w_0 + 2 Σ_{v≥1} w_v cos(vθ), θ ∈ [0, π]. Then 1 − H(z) has the
  Herglotz form ∫ (z + e^{iθ})/(z − e^{iθ}) μ(dθ) with μ ≥ 0, so V(1) − V(H) = ∫ Φ_d dμ. If Φ_d ≥ 0, no causal
  garbling raises V ("every bit counts"). If Φ_d(θ₀) < 0, the all-pass filter H_ε(z) = (1 − ε g₀)/(1 + ε g₀), with
  g₀ the Herglotz kernel at ±θ₀, raises V for a small ε ("wasted bits"). This is the proof of Theorem 4 with the disc
  in place of the half plane. Check S1R-t below tests it numerically. The sign of k is chosen so that V(1) = w_0 > 0.
- **Calm signals (Corollary 4.1d).** For C(m) = Σ_j c_j r_j^{|m|} with c_j > 0 and r_j ∈ (0, 1), Φ_d(θ) =
  Σ_j c_j K̃(r_j) P_{r_j}(θ), with K̃(r) = Σ_u k_u r^u and P_r the Poisson kernel (positive). So the kernel uses every
  bit of every calm signal if and only if K̃(r) has one sign on (0, 1).

## Method (`experiments/e77_s1_retina.py`)

1. **Cells.** All sorted units of the 18 recordings. Running white-noise trials only (the frozen repeats are not used).
2. **Receptive field location.** For each cell, the spike-weighted sum of the stimulus over lags 1 to round(0.15 s/Δ)
   frames. The peak stixel is the stixel with the largest |value|.
3. **Spatio-temporal STA in a window.** The window is the square of stixels within 200 µm of the peak (stixel size =
   `stixelwidth` × `projector.pixelsize`). STA at lags −10 … N_k − 1, with N_k = round(0.6 s/Δ). The lags −10 … −1
   (stimulus after the spike) give the noise: σ = the standard deviation of the STA values at these lags.
4. **Inclusion.** A cell enters if the peak |STA| at lags ≥ 0 is at least 8 σ.
5. **Kernel and spatial weights.** The rank-1 SVD of the window STA (lags 0 … N_k − 1 × stixels): STA ≈ k ⊗ w, with
   the sign fixed so that Σ w > 0. We record the fraction of variance of the first component.
6. **Kernel label (calm A / calm B).** K̃(r) = Σ_u k_u r^u on 400 points r = 1 − 10^{−x}, x from 0.01 to 3 (so r from
   0.023 to 0.999), plus r = 10^{−x}, x from 2 down to 0.01. 200 bootstrap copies: the running trials are drawn with
   replacement and steps 3 and 5 are repeated (the window and the peak stay fixed). A grid point counts if |K̃| is
   above 3 times its bootstrap standard deviation. "calm B" if the counted points change sign in ≥ 95 % of the
   copies, "calm A" if they have one sign in ≥ 95 %, else "unresolved".
7. **The natural signal.** Only recordings with `fixationmovie_data.mat`. The running movie frames are rebuilt as in
   `returnFixMovie.m` (screen pixel (X, Y) shows image pixel (trX − 400 + X, trY − 300 + Y), 0 outside the image). The
   signal of a cell is s(t) = Σ_p w_p ⟨frame⟩_p, where ⟨frame⟩_p is the mean of the screen pixels of stixel p (stixel
   centres from `spaceVecX`, `spaceVecY` of the white noise file). If Nblinks > 1, s is averaged over blocks of
   Nblinks frames. C(m) is the autocovariance of s within each running trial (the mean of all running frames is
   removed), averaged over trials, for m = 0 … N_k + N_w, with N_w = round(1.0 s/Δ).
8. **Natural label.** w_v for v = 0 … N_w, Φ_d(θ) on 2001 points of [0, π]. m_Φ = min Φ_d / w_0. 200 bootstrap copies
   (white-noise trials and movie trials drawn with replacement, independently). "wasted" if m_Φ < 0 in ≥ 95 % of the
   copies, "every bit counts" if m_Φ > 0 in ≥ 95 %, else "unresolved". "unusable" if w_0 ≤ 0 in more than 5 % of the
   copies (the sign of V(1) is not clear).
9. **Witness.** For each "wasted" cell, with the point estimates: the discrete all-pass witness at the θ₀ of min Φ_d,
   scaled by (1 − η), on a grid of ε and η. We record the largest relative gain (V(H) − V(1))/V(1).

## Rules

| Rule | Question | Verdict |
|---|---|---|
| S1R-t | Is Theorem 4d right in numbers? | 2000 random pairs (k of length 30, C a positive mixture of 1 to 4 AR(1) terms and 0 to 2 damped cosines): (a) if min Φ_d < −10⁻⁹ w_0, the witness raises V for some ε in a grid. (b) if min Φ_d > 10⁻⁹ w_0, 200 random causal filters with |H| ≤ 1 (random Blaschke products times random Schur polynomials) never raise V by more than 10⁻⁹ w_0. "pass" if (a) and (b) hold in all cases |
| S1R-s | Does the pipeline find the right labels? | Synthetic cells on the white noise of one recording (20220329_60MEA_marmoset_right_i1): an LN model (the real spatial window of 20 real cells, a kernel, an exponential nonlinearity, Poisson spikes with the mean rate of the real cell). Kernel A: a monophasic kernel (K̃ has one sign). Kernel B: a biphasic kernel with a real zero of K̃ at r = 0.8. "pass" if ≥ 90 % of the resolved synthetic cells get the right kernel label, and at most 5 % the wrong one |
| S1R-c | Is the RF placed right in the movie? | For each recording with a movie and for each included cell: the correlation between the LN prediction (k * s, through a rectifier fitted on the running movie trials) and the mean response to the frozen movie, for the mapping of step 7 and for the mapping with Y flipped. "pass" if the median correlation of step 7 is higher. If it fails, the flipped mapping is used and S1R-c says so |
| S1R-1 (main) | How many cells waste bits with a natural movie? | The counts of "wasted", "every bit counts", "unresolved" and "unusable", by species and by cell type (`typelabels`). Descriptive. A **discovery claim** needs: S1R-t, S1R-s and S1R-c pass, at least 100 resolved cells, and "wasted" in at least 20 % of the resolved cells with the witness check of step 9 giving a gain above 0 |
| S1R-2 | How many kernels are calm B? | The kernel labels, by species and type. Descriptive |
| S1R-3 | Does the kernel label predict the natural label? | Among the resolved cells with both labels: the fraction "wasted" in calm B against calm A, difference with a 95 % bootstrap CI over cells. "higher" if the CI is above 0, "no difference" if it contains 0, "lower" if below |

**Expectations (written before the run).** S1R-t, S1R-s and S1R-c pass. S1R-2: most kernels are biphasic, so calm B in
more than half of the cells, more in "transient" types. S1R-1: "wasted" in 10 % to 40 % of the resolved cells. Natural
movies with saccades have long, positive correlations, and Φ_d is dominated by small θ, where K̃ near r = 1 (the sum of
the kernel) matters. S1R-3 "higher". Low confidence for S1R-1.

## Limits (known before the run)

- The theorem is linear. A ganglion cell has a threshold. S1 tests the linear part of an LN model.
- The kernel comes from white noise. Under natural movies the kernel can adapt.
- The viability (follow the signal of the own receptive field) is our choice, as in K1. It is not a measured fitness.
- The signal s is the movie seen through the spatial weights w. A space-time inseparable cell is not rank 1 (step 5
  records how much of the STA the rank-1 part keeps).

## Run log (2026-12-17)

**Code fixes before the main run (no real result seen).**
- The movie code first assumed stixels of 5 pixels. Four recordings use 4, 6 or 12 pixels. The code now uses
  `spaceVecX`, `spaceVecY` and `stixelwidth` of each recording. A test against a direct build of the screen gives a
  largest difference of 3 × 10⁻⁸.
- One recording (20220208_60MEA_marmoset_right_i1) has Nblinks = 4, so Δ = 47 ms and N_k = 13 there.
- 11 of the 18 recordings have a natural movie.

**S1R-t: fail.** 2000 pairs: 604 with min Φ_d < 0, 1396 with min Φ_d > 0. In 1 of the 604, no point of the witness
grid raises V. No case of (b) fails. Post hoc (not a rule): in that pair min Φ_d = −2.2 × 10⁻⁴ w_0, and the witness
with ε = 10⁻⁵, 10⁻⁶ or 10⁻⁷ raises V (by 3.4 × 10⁻⁹, 4.3 × 10⁻¹⁰ and 4.4 × 10⁻¹¹ of V(1)). The grid of ε starts at
10⁻⁴, which is too coarse when |min Φ_d| is small. The theorem holds in this case. `results/e77_s1r_theorem.json`.

**S1R-s: fail.** 40 synthetic cells (20 windows × 2 kernels). 28 resolved: 17 right, 11 wrong. All 17 kernel A cells
that enter are "calm A" (3 do not enter). No kernel B cell is "calm B": 11 are "calm A" and 9 do not enter.
`results/e77_s1r_synthetic.json`. Post hoc (not a rule): the kernel B of the rule has a very small first lobe. K̃
goes from +0.24 to −14.3, so the positive part is lost in the noise. Real ganglion cells have a large first lobe. A
second synthetic kernel with a large first lobe (the sum of the kernel is −0.25 times the sum of the first lobe, K̃
from −2.6 to +2.6, real zero at r = 0.98) is under test as a check after the data.

**Post hoc synthetic runs (not rules), all on the same 20 windows.**

| Run | Kernel B | Label rule | Resolved | Right | Wrong |
|---|---|---|---|---|---|
| S1R-s (the rule) | of the rule | step 6 | 28 | 17 | 11 (all B → A) |
| check 1 | large first lobe | step 6 | 34 | 27 | 7 (all B → A) |
| check 2 | of the rule | S1R-r | 9 | 9 | 0 (11 B and 8 A unresolved) |
| check 3 | large first lobe | S1R-r | 20 | 20 | 0 (9 of 16 B right, 7 unresolved) |

Files: `results/e77_s1r_synthetic_v2_rule1.json`, `..._v1_rule2.json`, `..._v2_rule2.json`.

**Why step 6 fails.** Step 6 says "calm A" if the counted points (|K̃| above 3 bootstrap SD) have one sign. A sign
change near r = 1, where the noise of K̃ is largest (K̃(1) is the sum of all lags), falls among the points that are
not counted. Then a kernel with a real zero gets "calm A". The same rule was used in K2, K4c, K4d and K8. Their
"calm A" labels can hide a sign change near λ = 0 in the same way. This is a check after the data for those steps.

## S1R-r: the kernel label for the main run (fixed 2026-12-17, before any real-cell result)

We chose this rule after the synthetic runs above. We fixed it before we computed any label, kernel or signal of a
real cell. It replaces step 6 for S1R-2 and S1R-3. The file also keeps the label of step 6 (`kernel_label_rule1`).

- "calm B": as in step 6.
- "calm A": as in step 6, and every grid point with r in [e⁻¹, 0.999] is counted. r < e⁻¹ is a correlation time
  shorter than one frame, which the sampling cannot resolve.
- Else "unresolved".

**Status of the rules before the main run.** S1R-t fails (a grid that is too coarse, see above). S1R-s fails. So the
discovery claim of S1R-1, as written, cannot be made, whatever the main run gives. We report S1R-1 as descriptive, and
we say which parts the post hoc checks support. The natural label (steps 7 and 8) does not use step 6.

## Results (main run, 2026-12-17)

The main run used 2 workers and took 3 h 05 min (10:47 to 13:52). All 18 recordings ran without an error. Log:
`results/e77_s1r_run.log`. Per-recording files: `cluster_out_s1/` (not in git). Summary: `results/e77_s1_retina.json`.

- 3700 sorted cells. 2178 enter (step 4). 1352 of them are in the 11 recordings with a natural movie.
- Median rank-1 fraction of the window STA: 0.59. Median correlation with the frozen movie response: 0.59.

| Rule | Result | Verdict |
|---|---|---|
| S1R-t | see the run log above | fail |
| S1R-s | see the run log above | fail |
| S1R-c | In all 11 recordings, the flipped mapping gives a higher median correlation: 0.49 to 0.72, against 0.07 to 0.31 for step 7 | fail. The flipped mapping is used, as the rule says |
| S1R-1 | 56 "wasted", 134 "every bit counts", 1100 "unresolved", 62 "unusable". 190 resolved, 29.5 % "wasted". The witness gives a gain above 0 in 56 of 56 | descriptive. The size part of the discovery gate is met (≥ 100 resolved, ≥ 20 % "wasted"). The gate also needs S1R-t, S1R-s and S1R-c to pass, and they fail. So **no discovery claim** |
| S1R-2 | S1R-r: 884 "calm A", 52 "calm B", 1242 "unresolved" of 2178. Step 6: 2091, 52, 35 | descriptive |
| S1R-3 | 83 cells with both labels resolved. "calm A": 0 of 70 "wasted". "calm B": 13 of 13. Difference 1.0, CI [1.0, 1.0] | higher |

**S1R-1 by species and type (resolved cells only).**

| Species, type | wasted | every bit counts | unresolved | unusable |
|---|---|---|---|---|
| mouse, Transient ON alpha | 6 | 0 | 50 | 0 |
| mouse, Transient OFF alpha | 6 | 0 | 83 | 7 |
| mouse, Sustained ON alpha | 0 | 5 | 189 | 5 |
| mouse, Sustained OFF alpha | 1 | 9 | 103 | 5 |
| mouse, unclassified | 16 | 50 | 524 | 32 |
| marmoset, ON parasol | 5 | 1 | 5 | 2 |
| marmoset, OFF parasol | 7 | 0 | 19 | 3 |
| marmoset, ON midget | 7 | 35 | 20 | 0 |
| marmoset, OFF midget | 0 | 26 | 57 | 0 |
| marmoset, unclassified | 8 | 8 | 50 | 8 |

**Against the expectations.** S1R-t, S1R-s and S1R-c: expected pass, all fail. S1R-1: 29.5 % is inside the expected
10 % to 40 %. S1R-2: wrong. We expected "calm B" in more than half of the cells. It is 2 % (most labels are
"unresolved"). S1R-3: "higher", as expected.

### Post hoc checks (not rules)

Script `experiments/e77_s1r_posthoc.py`, output `results/e77_s1r_posthoc.txt`.

1. **The gain is small.** The witness gain (V(H) − V(1))/V(1) of the 56 "wasted" cells has a median of 0.15 %
   (quartiles 0.06 % and 0.49 %, largest 12.5 %).
2. **Where Φ_d is negative.** θ at min Φ_d has a median of 0.31 rad, about 4 Hz. So the bits are lost in the slow
   part of the signal.
3. **The sum of the kernel decides.** Take the ratio Σk / |sum of the main lobe|. "Every bit counts" cells: median
   0.40, and Σk > 0 in 134 of 134. "Wasted" cells: median −0.03, and Σk < 0 in 33 of 56. A kernel that removes
   the mean of the signal loses the slow part of a natural movie, and natural movies have most power there.
4. **Types, within recordings.** Mouse transient alpha cells: 13 "wasted", 0 "every bit counts", in 4 recordings.
   Mouse sustained alpha cells: 1 and 15. Marmoset parasol cells: 12 and 1. These agree with the median kernel
   ratio by type (transient and parasol −0.03 to 0.10, sustained and midget 0.27 to 0.67).
5. **Marmoset midget cells depend on the recording.** In 20220208_60MEA_marmoset_right_i1 (Nblinks = 4, Δ = 47 ms)
   60 of 60 resolved midget cells are "every bit counts". In the two other marmoset recordings with a movie, 7 of 8
   are "wasted". We cannot separate the effect of the cell, the retina and the time step here.
6. **Cells with a good movie prediction.** With correlation above 0.5: 39 "wasted" of 108 resolved (36 %). Above
   0.7: 15 of 42 (36 %).
7. **S1R-3 is close to a consequence of the theorem.** If the movie signal is calm (a positive mixture of decays),
   Corollary 4.1d forces "calm A" to give "every bit counts". The 0 of 70 says that the movie signals act as calm
   signals. It is not an independent fact about the cells.

### What S1R shows

- With the viability "follow the signal of the own receptive field", the linear part of transient and parasol
  cells wastes bits of a natural movie, and the linear part of sustained cells does not. This holds in mouse and
  in marmoset.
- The best garbling gains little (median 0.15 %), and the cause is a known property: transient cells are band-pass
  filters and drop the mean of the signal. The test puts this known fact in a new form. It does not find a new
  property of the retina.
- The rules of the discovery claim fail (S1R-t, S1R-s, S1R-c). The post hoc checks of S1R-t and S1R-s (run log
  above) show that the theorem holds and that rule S1R-r gives right labels on synthetic cells. These checks are
  after the rules, so they do not change the verdicts.
- Next, if wanted: a viability that a band-pass cell can have (for example, follow the change of the signal), so
  that the test can say something that is not known.
