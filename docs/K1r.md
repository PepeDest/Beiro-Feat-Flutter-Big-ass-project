# K1-r: the failed checks of K1 again, as rules written before the run

K1 (docs/K.md) had three failed checks: K1b (the Jacobian against roadrunner), K1c (the identity V(H) = Re[K̂(z)Ĥ(z)])
and K1d (the theorem on the data). The post-hoc checks of K1 explained the failures with better methods, but they were
written after the data. K1-r writes these methods as rules first, on new random points, and runs them once.

This rule is not blind: we know the K1 failures and the post-hoc results. We write the rules, the code and the
expectations before the run of K1-r, and we do not change them after the run.

## What changes from K1

| K1 | K1-r |
|---|---|
| K1b: our J (central differences) against `getFullJacobian()` of roadrunner. roadrunner stopped with an error in 29 models | K1r-b: our J against an **exact J**: the complex-step derivative of an independent evaluator of the SBML rate laws |
| K1c: `quad` on a linear scale of ω, on points from all pathways | K1r-c: the integral on a log scale of ω, split at the eigenvalues of A, on points from coupled pathways only. Points at the precision limit of double arithmetic are counted apart, with a limit written here |
| K1d: a coarse witness grid (6 values of ε) | K1r-d: the fine witness grid of the post-hoc check (4001 values of ε for each first-order form, the second-order all-pass of Theorem 4 (b), η down to 10⁻¹⁴) |
| the points of seed [4201, model index] | new points, seed [4202, model index] |

## The exact Jacobian

`experiments/sbml_eval.py` reads the kinetic laws, the assignment rules and the function definitions of the SBML file
with libsbml 5.22.0, and evaluates them with its own code (not the roadrunner code). The parameter values and the
compartment sizes come from roadrunner at the steady state. The evaluator works with complex numbers, so

  ∂v/∂x_j = Im v(x + i h e_j) / h,  h = 10⁻³⁰ max(|x_j|, 10⁻⁹),

has no difference of two close numbers. It is exact to the rounding of one evaluation. Then J_ref = N_c ∂v/∂x, with
the stoichiometry N_c of K1 in concentration units. The input columns of family I are computed in the same way.

**Coverage.** A model is "covered" if the evaluator gives the roadrunner reaction rates (`getReactionRates()`) and
the concentration rates (`getFloatingSpeciesConcentrationRates()`, compared with N_c v) within 10⁻⁹ (relative to the
largest rate, and to Σ |N_c| |v| for the concentration rates). The check uses the steady state and 3 states with each
concentration changed by a random factor in [0.99, 1.01] (seed 0). The evaluator refuses models with rate rules,
algebraic rules, unknown symbols or unsupported math.

## Rules

| Rule | Question | Verdict |
|---|---|---|
| K1r-a | Does the code reproduce K1? | For each model with family I inputs: the coupled pathways and the calm labels, again with the code of K1 (here with numpy 2.5.4, K1 ran with 2.5.3). "pass" if the coupled sets and all labels are the same |
| K1r-b | Is the Jacobian of K1 right? | On the covered models: max |J − J_ref| ≤ 10⁻⁴ × max |J_ref|. "pass" if this holds in ≥ 95 % of the covered models. "not testable" if fewer than 80 % of the models are covered |
| K1r-c | Is the identity right? | 4 random points for each model and family, each on a coupled pathway (up to 100 draws to find one). For H = 1 and one random all-pass (as K1): the error of the log-scale integral relative to max(|V(H)|, 10⁻³ |V(1)|). A point is "precision-limited" if its noise ratio Σ |c_i x_i| / |Re K(z)| is above 10⁴, or its cancellation ratio ∫ |g| / |V| is above 10⁶. "pass" if every other point has an error ≤ max(10⁻⁶, 10 × spread), with spread the relative difference of Re K(z) between the plain and the balanced A, and if ≤ 25 % of the points are precision-limited |
| K1r-d | Does the theorem hold on the data? | The same points. Label A: 1000 random causal filters (as K1) never give V(H) > V(1)(1 + 10⁻⁹). Label B: the fine witness search finds a feasible witness (V > V(1) with |H| < 1). "pass" if this holds in all points |

**What we report (descriptive).** The coverage, with the reasons for the models that are not covered. The distribution
of max |J − J_ref| / max |J_ref|. The family I calm labels with the exact J (A_ref = Qᵀ J_ref Q and the exact input
columns), against the labels of K1, in the covered models where A_ref is stable.

**Expectations.** K1r-a "pass". K1r-b "pass": the post-hoc check found J stable under the step in 32 of 53 flagged
models, and the other 231 models were within 10⁻⁴ of roadrunner. K1r-c "pass", with about 10 % to 20 % of the points
precision-limited (the post-hoc check found 112 of 1320 points with a noise ratio above 10⁴). K1r-d "pass". The exact
labels agree with the K1 labels in ≥ 99 % of the family I pathways.

**Smoke test (2026-12-13, not a rule).** The full code ran on 3 models (17 to 39 s each). Then the coverage check
alone (no Jacobian comparison, no labels) ran on all 284 models: 278 are covered. Not covered: BIOMD0000000288,
394, 396, 416 and 626 (the evaluator rates differ from roadrunner by 1.6 × 10⁻⁵ to 0.17) and BIOMD0000000775 (it uses
`rateOf`, which the evaluator does not support). We did not change the evaluator after this check.

**Where it runs.** This PC, 3 processes. Code: `experiments/e53_k1r.py` and `experiments/sbml_eval.py`.
`load_model` in `experiments/e42_k1_biomodels.py` now also returns the roadrunner object, the state indices, N_c and
the boundary indices. No K1 result changes.

## Results (run of 2026-12-13 on this PC)

`python experiments/e53_k1r.py --run cluster_out_k/k1r --procs 3`, then `--analyze`. Output: `results/e53_k1r.json`.
All 284 models ran (2.0 core-hours).

| Rule | Verdict | Numbers |
|---|---|---|
| K1r-a | pass | 93 models with family I inputs: the same coupled sets, and 4778 of 4778 labels the same as K1 |
| K1r-b | **fail** | 278 models covered (the 6 of the smoke test are not). 254 of 278 (91.4 %, the limit is 95 %) are within 10⁻⁴. The median difference is 8 × 10⁻¹¹, the 90th percentile 3 × 10⁻⁶. 24 models are above 10⁻⁴, two of them at 100 % |
| K1r-c | **fail** | 1484 points. 215 are precision-limited (14.5 %, the limit is 25 %): 196 by the noise ratio, 49 by the cancellation ratio. Of the other 1269 points, 1248 have an error ≤ 10⁻⁶, 5 pass by the spread clause, and 16 fail. The largest failed error is 2.1 (BIOMD0000001022) |
| K1r-d | pass | 1484 points: 822 with label A, 662 with label B. All pass |

**Descriptive.** The family I labels with the exact Jacobian agree with the K1 labels in 4767 of 4778 pathways
(99.8 %, all 93 models stable). "calm B" goes from 1290 to 1293.

**Against the expectations.** K1r-a and K1r-d pass, as expected. K1r-b and K1r-c fail. The pre-registered verdicts
stay as they are.

### Post-hoc checks (2026-12-13, NOT pre-registered rules)

Code: `experiments/posthoc_k1r.py` and `experiments/posthoc_k1r_dense.py`. Output: `results/e53_k1r_posthoc.json`.

1. **K1r-b: the 24 models above 10⁻⁴.** In all 24, the largest difference is in the column of a species with a
   steady-state concentration of almost zero (|x| ≤ 6 × 10⁻¹³, in most models 10⁻¹⁶ to 10⁻³⁶). The central
   difference of K1 uses the step h = 10⁻⁶ × max(|x|, 10⁻⁹) = 10⁻¹⁵ there. With this step, the rounding of the rates
   is larger than the change. In 15 of the 24 models, a central difference of our own evaluator (real arithmetic,
   the same step) gives the roadrunner J within 10⁻⁸. So the evaluator and roadrunner agree, and the error is in
   the central difference, not in the evaluator. In most of these models, the J of K1 also changes by 10⁻³ to 0.9
   with the step 10⁻⁷. The complex-step J has no such error. The effect on the labels is small (the descriptive
   line above).
2. **K1r-c: the 16 failed points.**
   - 3 points are in BIOMD0000001022 (Creemers 2021, 4 species). Its reduced A has two eigenvalues at −4 × 10⁻¹⁶
     and −6 × 10⁻¹³, so it is stable only by the tolerance of rule 4 of K1 (the geometric mean r is 7 × 10⁻⁸).
     K then has poles almost on the imaginary axis, and the frequency integral cannot see them. A plain
     linear-scale `quad` gives the same errors (2.09, 2.01 and 1.4 × 10⁻³). So this model, not the identity, makes
     these failures.
   - The other 13 points have errors from 1.6 × 10⁻⁶ to 9.5 × 10⁻³ (12 of them below 10⁻⁴). A denser log-scale
     integral (20 sub-intervals for each decade) gave the same errors, to 3 digits, for the 3 points it reached
     (BIOMD0000000080 and 162). The dense run then stopped at its 50-minute limit. So for these 3 points the grid is
     not the cause. The cause must be the arithmetic of K at these points (their noise ratios are 1.9 to 840, below
     the limit of the rule).
   - 5 more points pass only by the spread clause. One of them has an error of 44 with a spread of more than 4.

### What K1-r says

1. **The Jacobian of K1 is wrong in a known place.** Where a species has a steady-state concentration of almost
   zero, the step 10⁻¹⁵ of the central difference is too small. The complex-step J fixes this. It changes 11 of the
   4778 family I labels, and "calm B" goes from 1290 to 1293. So the K1 result (about one pathway in four is "calm
   B") does not depend on this error.
2. **The theorem holds on all 1484 new points** (K1r-d), with the fine witness grid. The 5 failures of K1d came from
   the coarse grid, as the post-hoc check of K1 said.
3. **The identity fails only where the arithmetic or the model is at its limit.** 1248 of the 1269 points that are
   not precision-limited are within 10⁻⁶. The worst failures come from one model with eigenvalues of almost zero.
4. Two rule texts were too strict for these models: the step rule of K1b (no lower bound for the step) and the
   stability tolerance of K1 (eigenvalues of −10⁻¹⁶ count as stable). A next version of K1 must fix both before
   its run.

### Limits

- The evaluator covers 278 of 284 models. The coverage check perturbs each concentration by up to 1 %. This
  does not move a species at zero, so the check does not test the rates near zero.
- The exact J is exact for the evaluator. It is the J of roadrunner only where the evaluator and roadrunner agree,
  and the check shows this at 4 states only.
