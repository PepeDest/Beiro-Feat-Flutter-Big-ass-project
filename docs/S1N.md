# S1N (step S1, second test): does each retinal cell type pass the test for its own target?

Written 2026-12-17, before the run. A second test on the data of S1R (`docs/S1R.md`).

## Why

S1R used one viability: "follow the signal of the own receptive field". With it, transient and parasol cells waste
bits, and sustained cells do not. The cause is known: transient cells are band-pass filters and drop the mean of
the signal. This test asks a question that S1R cannot answer. A band-pass cell is made to report change. If the
viability is "follow the change of the signal", does the result turn over? If transient cells then use every bit
and sustained cells waste bits, each type passes Theorem 4 for one target and fails it for the other (a double
dissociation). Then the test of Theorem 4 can tell, from data alone, which target a cell type is made for.

## What we know before this run

The S1R run is done, so we know its labels for the target "follow the signal" (α = 0 below). We have not computed
any label for α > 0.

## The viability with a target filter

The cell output is y = k * s. A causal garbling h gives o = h * y. The target is d_α(t) = s(t) − α s(t − L), with
L = max(1, round(0.05 s / Δ)) frames (a change over about 50 ms). α = 0 is the target of S1R. α = 1 is "follow the
change".

V(H) = Cov(o(t), d_α(t)) = Σ_v h_v w_v, with w_v = Σ_u k_u [C(u + v) − α C(|u + v − L|)].

Theorem 4d uses only the numbers w_v (the proof does not use the form of C). So the test is the same: Φ_d(θ) =
w_0 + 2 Σ_{v≥1} w_v cos(vθ). "every bit counts" if Φ_d ≥ 0. "wasted" if Φ_d < 0 somewhere, and then the all-pass
witness at the θ of min Φ_d raises V. The sign of k is chosen so that V(1) = w_0 > 0. The calm corollary does not
apply for α > 0.

## Method (`experiments/e80_s1n_retina.py`)

The steps 1 to 8 of S1R, with these changes:
- Only the 11 recordings with a natural movie. The movie mapping is the flipped one (S1R-c chose it in all 11).
- The random numbers are drawn in the same order as in S1R, so the bootstrap copies of k and C are the same.
- For each included cell and for α in {0, 0.25, 0.5, 0.75, 1}: w, m_Φ = min Φ_d / w_0 for the point estimate and for
  the 200 copies, and the label ("wasted", "every bit counts", "unresolved", "unusable") with the thresholds of S1R
  step 8.
- The witness for each "wasted" cell uses ε on 60 points from 10⁻⁸ to 0.5 (S1R-t showed that 10⁻⁴ is too coarse).

**Type groups.** "Transient group": mouse Transient ON alpha, Transient OFF alpha, marmoset ON parasol, OFF parasol.
"Sustained group": mouse Sustained ON alpha, Sustained OFF alpha, marmoset ON midget, OFF midget. Unclassified
cells are in the counts but not in S1N-2.

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| S1N-s | Does the method find the right natural label at α = 1? | The 40 synthetic cells of S1R-s check 1 (recording 20220329_60MEA_marmoset_right_i1, 20 real windows, kernel A and the kernel B with a large first lobe, LN model, Poisson spikes), through steps 3 to 5 and the kernel bootstrap. C is fixed: the mean of C/C(0) over the included cells of 20220301_60MEA_marmoset_left_s1 (the same Δ), from the S1R output. The true label comes from the true kernel and this C. The label of a synthetic cell uses its 200 kernel copies and the fixed C. "pass" if ≥ 90 % of the resolved cells get the true label and ≤ 5 % the other one. We report if all true labels are the same |
| S1N-1 | How many cells waste bits of the change? | The labels at α = 1 by species and type. Descriptive |
| S1N-2 (main) | Does the transient group use every bit of the change more often than the sustained group? | Resolved cells at α = 1 ("wasted" or "every bit counts") of the two groups. The fraction "every bit counts" in the transient group minus the fraction in the sustained group, with a 95 % bootstrap CI over cells (2000 copies). "higher" if the CI is above 0, "no difference" if it contains 0, "lower" if below. If a group has fewer than 10 resolved cells, "not testable" |
| S1N-3 | Which target fits each type? | For each cell, the set of α with "every bit counts". The median of the mean α of this set, by type. Descriptive |

**The claim.** A **double dissociation** claim needs: S1N-s "pass", S1N-2 "higher", and at α = 0 in this run the same
comparison "lower" (the S1R pattern, which we already know, so this part is not a prediction). It also needs the
witness gain above 0 in every "wasted" cell at α = 1.

**Expectations (written before the run).** S1N-s pass (low confidence, S1R-s failed for the kernel labels). S1N-1:
most sustained cells "wasted" at α = 1. S1N-2 "higher". S1N-3: the transient group near α = 1, the sustained group
near α = 0.

## Limits

- All the limits of S1R (a linear model, kernels from white noise, one movie).
- The target d_α is our choice. L = 50 ms is our choice, fixed before the run.
- The data were analysed before for α = 0. The α = 0 part of the claim is not a new test.
- 20220208_60MEA_marmoset_right_i1 has Δ = 47 ms, so L = 1 frame there.

## Run log (2026-12-17)

**S1N-s: pass, with a limit.** 40 synthetic cells: 34 enter, 22 resolved, 22 right, 0 wrong. But the true label
at α = 1 is "wasted" for both kernels, so the check covers only one class. It does not test whether the method
finds "every bit counts". 12 of the 20 kernel B cells are "unusable" (w_0 changes sign in more than 5 % of the
copies). `results/e80_s1n_synthetic.json`.

The main run started at 16:16 on 2 workers.
