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
