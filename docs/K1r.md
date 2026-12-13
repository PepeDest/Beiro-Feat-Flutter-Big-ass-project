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
