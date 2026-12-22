# PEm: a Markov chain for the 10 PEtab models with too few samples

Written 2026-12-21, before the run on the 10 models. The user asked for this step on 2026-12-21, after the results of
`docs/PEz.md`.

## Why

PE and PEz ask if a pathway keeps its label "calm B" for all the parameters that the measured data permit. They draw
parameters from a Gaussian and then keep the draws with a good likelihood. In 10 models this gave fewer than 50 valid
samples, so the question has no answer there. A Markov chain (MCMC) needs no Gaussian shape. It starts at the nominal
point and moves in small steps.

## Data

The same as PE: the PEtab benchmark collection at commit `49900951a5594a757ad5e651684c7f0a59272881`.

The 10 models:

- from PE: `Fiedler_BMCSystBiol2016`, `Fujita_SciSignal2010`, `Weber_BMC2015`, `Zheng_PNAS2012`;
- from PEz: `Alkan_SciSignal2018`, `Isensee_JCB2018`, `Lucarelli_CellSystems2018`, `Raimundez_PCB2020`,
  `Schwen_PONE2014`, `Smith_BMCSystBiol2013`.

PE-t(a) is "not checked" for Fujita and Zheng and "pass" for the other 8.

## Method

The simulator, the nominal point, the reference condition, the sampled parameters, the bounds and the prior are those
of PE. The linear system and the labels are those of PEz (the centre is removed, integrator pathways do not count).
Only the sampler is new. Code: `experiments/e87_pem.py`.

1. **The target.** The likelihood times the prior of PE: a Gaussian around the nominal point with standard deviation
   (upper − lower) / 4 in the scaled parameters, cut at the bounds. The noise parameters stay at their nominal values.
2. **The chain.** Random-walk Metropolis, one chain for each model, start at the nominal point, seed
   [8701, the index in the list of PE]. Three kinds of proposal:
   - 40 %: all directions of the adapted covariance;
   - 40 %: 1 to 5 random eigenvectors of the adapted covariance;
   - 20 %: 1 to 5 random eigenvectors of the first covariance (F + prior)⁻¹, with F the Fisher information of PE.
3. **The bounds.** A proposal outside the bounds is rejected without a simulation. It counts as one iteration.
4. **The end.** The chain stops at 20 000 simulations, 200 000 iterations or 3 hours, whichever comes first.
5. **The burn-in.** The first 40 % of the limit that comes first (simulations, iterations or time). The covariance and
   the step sizes adapt only there. After it they stay fixed.
6. **The samples.** 200 iterations at equal distances after the burn-in. There is no likelihood filter, because the
   chain already weighs the states with the likelihood. The code computes the labels in a random order. If none of the
   first 50 is valid, it stops.
7. **The class of a pathway.** As in PE: f_B = the fraction with "calm B" among the valid samples where the pathway
   counts. "robust B" if f_B ≥ 0.95, "robust A" if f_B ≤ 0.05, "depends" in between, "too few" if fewer than 50 samples.
8. **The convergence rule.** A chain is "converged" if, after the burn-in:
   - the effective sample size (ESS) of the negative log-likelihood is at least 50;
   - the median ESS of the parameters is at least 50;
   - the split R-hat of the negative log-likelihood is at most 1.2;
   - at least 90 % of the parameters have a split R-hat of at most 1.2.

## Rules

| Rule | Question | Test |
|---|---|---|
| PEm-t (numbers) | Is the sampler right? | (a) A target with 12 parameters and a known answer: 8 correlated Gaussian ones (standard deviations 10⁻³ to 1), a bent pair, a cut Gaussian, a flat one. "pass" if every mean is within 4 standard errors, every standard deviation within 25 %, and the chain is "converged". (b) Three models that PE sampled well: Boehm and Armistead (20 000 simulations), and Blasi (7000), which has 46 "robust and clear B" pathways in PE. "pass" if each chain is "converged", at least 50 samples are valid, and no pathway goes from "robust B" in PE to "robust A" here or back |
| PEm-1 (main) | Do the measured data force wasted bits in these 10 models? | A model counts if PE-t(a) is "pass", the chain is "converged" and at least 50 samples are valid. Verdict "yes" if a model that counts has at least one "robust B" pathway with q ≥ 10⁻³ at the nominal point ("robust and clear B"). Verdict "no" if at least one model counts and none has such a pathway. Else "no model counts" |
| PEm-2 | How much does the label depend on the parameters? | The cross table of PE-2 for the 10 models, with a mark for the models that do not count. Descriptive |
| PEm-3 | Does the chain work? | For each model: simulations, iterations, acceptance rates, ESS, R-hat, and the lowest negative log-likelihood minus the nominal one. Descriptive |
| PEm-s | Does the likelihood region matter? | The classes again, only with the samples inside the 95 % region (½ χ²₀.₉₅(k)) around the best state of the chain. The number of pathways that change class. Descriptive |

**Expectations (written before the run).**

- Fiedler, Fujita, Weber, Zheng and Schwen are fast and have 19 to 45 sampled parameters. Most of them converge.
- Lucarelli (84 parameters) and Raimundez (136) are uncertain. A good chain gives an ESS of about 0.3 × 12 000 / k, so
  about 40 and 25. They probably fail the ESS rule.
- Isensee does not converge: about 20 seconds for each simulation give about 500 simulations in 3 hours.
- Smith: its nominal point is far from the best fit for our simulator. The chain probably moves away and does not
  converge, or it finds states with no steady state.
- PEm-1: "yes" is a little more probable than "no", because half of the "calm B" pathways of PE were "robust B".

**What would count as a finding.** The same as in PE. A "yes" adds models to the 3 models of PE.

## Limits

- One chain from one start point does not find a second, separate region of good parameters.
- "converged" permits up to 10 % of the parameters with a poor R-hat. A label that depends on such a parameter can be
  wrong.
- The time limit makes the length of the slow chains depend on the PC. A second run gives other samples for them.
- The other limits of PE and PEz stay (the prior from the bounds, one condition, fixed noise parameters, flux inputs).

## Code check (2026-12-21, before this file was committed)

Script `experiments/e87_pem.py --test`, output `results/e87_pem_test.json`. Both parts "pass".

- (a) The largest error of a mean is 2.9 standard errors. The standard deviations are 0.84 to 1.01 times the right
  value. The bent pair moves slowly (ESS 8).
- (b) All three chains are "converged". No pathway goes from "robust B" to "robust A" or back. Changed classes: Boehm
  0, Armistead 1 ("too few" in PE, "robust A" here), Blasi 0. Blasi keeps 46 "robust and clear B" pathways (PE: 46),
  with an ESS of 149 (likelihood) and 104 (parameters).

Two versions failed before this one:

- The first sampler mixed the adapted covariance with the first covariance. In test (a) the chain was too slow (median
  ESS 10). Now the adapted covariance comes from the chain alone, and the first covariance has its own kind of proposal.
- The first Blasi chain had 3000 simulations. All classes were the same as in PE (46 of 46 "robust and clear B"
  pathways), but the ESS was 42 and 44, below 50. The rule stayed the same and the chain got 7000 simulations.

## Stop and restart (2026-12-22)

The run started on 2026-12-21 at 22:43 on 3 cores. The PC stopped at about 23:36. No model was finished, and nobody
looked at a label. The run starts again from zero on 2 cores (the user asked for 2 cores), with the same seeds and the
same rules. Three changes in the code, none in the method:

- a checkpoint every 5 minutes. A chain that stops continues with the same random numbers. A test with two stops gives
  the same chain as a run without a stop, and test (a) gives the same numbers as before;
- the fast models run first;
- the 3 hours of a chain are processor time, not clock time. A sleep of the PC and the load from other programs do not
  shorten a chain. This change came 5 minutes after the restart, before any model was finished. The run then started
  again from zero.

On 2026-12-22 at 12:20 the user asked for 4 cores. Five models were finished then (Fiedler, Fujita, Zheng, Weber,
Schwen). The chains of Smith and Isensee continue from their last checkpoints. The rules stay the same, and nobody looked
at a label.

## Results (2026-12-22)

The run ended on 2026-12-22 at 15:31. Output: `results/e87_pem_results.json`, `results/e87_pem_results.log`. Run log:
`results/e87_pem_run.log`.

### PEm-3: does the chain work? (descriptive)

| Model | Parameters | Simulations | ESS (likelihood) | ESS (median) | R-hat (likelihood) | Parameters with a good R-hat | Converged | Counts |
|---|---|---|---|---|---|---|---|---|
| Fiedler | 20 | 20 000 | 54 | 28 | 1.01 | 85 % | no | no |
| Fujita (not checked) | 19 | 20 000 | 176 | 78 | 1.00 | 100 % | yes | no |
| Zheng (not checked) | 45 | 20 000 | 66 | 22 | 1.05 | 87 % | no | no |
| Weber | 31 | 20 000 | 40 | 9 | 1.00 | 58 % | no | no |
| Schwen | 28 | 20 000 | 72 | 70 | 1.00 | 96 % | yes | yes |
| Smith | 25 | 320 | 3 | 4 | 2.60 | 12 % | no | no |
| Isensee | 46 | 562 | 7 | 4 | 1.09 | 24 % | no | no |
| Raimundez | 136 | 12 520 | 10 | 7 | 1.02 | 53 % | no | no |
| Alkan | 44 | 20 000 | 15 | 28 | 1.30 | 84 % | no | no |
| Lucarelli | 84 | 20 000 | 20 | 14 | 1.11 | 81 % | no | no |

- Smith, Isensee and Raimundez stopped at the 3 hours of processor time. The other 7 stopped at 20 000 simulations.
- The number of failed simulations is 0 in each model. The run log has solver errors, because the simulator of PE
  starts a failed simulation again with looser tolerances. The acceptance rates are 0.09 to 0.45.
- In 8 models no state of the chain has a better likelihood than the nominal point. Isensee finds one that is 0.6 lower.
- In Smith the negative log-likelihood falls by 606 664, so the chain leaves the nominal point and does not settle. The
  first 50 states have no steady state, so the labels stop.
- The other 9 models have 200 valid samples each.

### PEm-1 (main)

**PEm-1 verdict: no.** Only Schwen counts. It has 72 pathways, all "calm A" at the nominal point and all "robust A".
The "no" is weak: one model gives it, and that model has no "calm B" pathway at the nominal point.

### PEm-2: the cross table (descriptive)

| Model | Pathways | B at θ̂ | robust B | robust A | depends | too few | A at θ̂ | robust B | robust A | depends | too few | Robust and clear B |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Schwen (counts)** | 72 | 0 | 0 | 0 | 0 | 0 | 72 | 0 | 72 | 0 | 0 | 0 |
| Fiedler | 12 | 0 | 0 | 0 | 0 | 0 | 12 | 0 | 12 | 0 | 0 | 0 |
| Fujita | 27 | 7 | 0 | 0 | 7 | 0 | 20 | 0 | 9 | 11 | 0 | 0 |
| Zheng | 894 | 60 | 18 | 0 | 42 | 0 | 834 | 2 | 668 | 164 | 0 | 4 |
| Weber | 147 | 0 | 0 | 0 | 0 | 0 | 147 | 0 | 131 | 16 | 0 | 0 |
| Smith | 64 | 24 | 0 | 0 | 0 | 24 | 40 | 0 | 0 | 0 | 40 | 0 |
| Isensee | 240 | 26 | 17 | 0 | 9 | 0 | 214 | 0 | 178 | 34 | 2 | 0 |
| Raimundez | 417 | 6 | 3 | 0 | 3 | 0 | 411 | 0 | 392 | 19 | 0 | 0 |
| Alkan | 598 | 67 | 59 | 0 | 0 | 8 | 531 | 0 | 529 | 2 | 0 | 52 |
| Lucarelli | 364 | 29 | 22 | 0 | 3 | 4 | 335 | 0 | 329 | 6 | 0 | 21 |

Only the row of Schwen comes from a chain that counts. The other rows are not evidence: a chain that does not converge
can miss a part of the permitted parameters, and then a label looks more stable than it is.

Alkan (52) and Lucarelli (21) have "robust and clear B" pathways in the part that their chains visit. Alkan has them at 8
outputs (the numbers of cells in different states). Lucarelli has them at 15 outputs (SMAD complexes and genes).

### PEm-s (descriptive)

No pathway changes class in any model when only the samples in the 95 % region count.

### Post hoc check (not in the rules)

For the 52 pathways of Alkan and the 21 of Lucarelli, f_B in each half of the samples is at least 0.97 and 1.0. In
Lucarelli one half has as few as 8 samples for some pathways. The two halves come from the same chain, so this does not
replace the convergence rule. The verdict stays the same.

### Comparison with the expectations

| Expectation | Result |
|---|---|
| Most of Fiedler, Fujita, Weber, Zheng and Schwen converge | Wrong. 2 of 5 converge (Fujita, Schwen) |
| Lucarelli and Raimundez probably fail the ESS rule | Right (median ESS 14 and 7, expected about 40 and 25) |
| Isensee does not converge | Right (562 simulations) |
| Smith does not converge or has no steady state | Right, both |
| PEm-1 "yes" is a little more probable than "no" | Wrong. The verdict is "no" |

### What the result says

PEm adds one model that counts, and it has no "calm B" pathway. So the 3 models of PE stay the only ones where the
measured data force wasted bits. The main limit is still the sampling: 20 000 simulations of one chain are too few for
most of these models.

Alkan and Lucarelli are the two models where a longer run can change the answer. Their PE-t(a) is "pass", they are fast
(0.41 and 0.24 seconds for each simulation), and their chains are a factor of about 3 to 4 below the ESS rule. We chose
these two after we saw their labels, so a new run needs its own rules before it starts, and it must say so.
