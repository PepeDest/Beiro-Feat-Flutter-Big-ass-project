# PE: does "calm B" stay "calm B" for all the parameters that the data permit?

Written 2026-12-21, before the run of PE-1, PE-2 and PE-3. Code: `experiments/e85_pe_sim.py` (a PEtab simulator on
libroadrunner), `experiments/e85_pe_petab.py` (the run), `experiments/e85_pe_analyze.py` (the verdicts).

## Why

SG (`docs/SG.md`) showed that the wiring diagram alone decides few pathways. For most pathways, the sign of K depends on
the rate constants. K1 used the rate constants of the BioModels files, one value for each constant. But a fit to data
gives a range of values, not one value. If the label "calm B" changes inside that range, the label of K1 is a property
of one parameter set, not of the measured system.

The PEtab benchmark collection gives models with their measured data, the best-fit parameters and the noise model. So
we can ask the question in measured systems: does a pathway keep its label for all the parameter sets that the data
permit?

## Data

PEtab benchmark collection, GitHub `PEtab-dev/petab-benchmark-problems`, commit
`49900951a5594a757ad5e651684c7f0a59272881` (main on 2026-12-21), licence BSD-3-Clause. The zip from
`codeload.github.com` has 5 390 797 bytes and SHA-256
`ed41c4d001e3dad3e97cb6e59c4d2dd8751a7d53116865eade4131f50612ddff`. GitHub gives no checksum for this zip, so this
value is our own. The test of 7-Zip passes (446 files). The files are in `data_open/petab/` (not in git).

**The models.** The collection has 35 problems. We leave out 10:

- `Froehlich_CellSystems2018`: 4375 parameters and 9570 conditions, too large for this PC.
- 9 models of epidemics or cell populations, from the description in the README of the collection:
  `Bertozzi_PNAS2020`, `Crauste_CellSystems2017`, `Giordano_Nature2020`, `Liu_IFACPapersOnLine2025`,
  `Okuonghae_ChaosSolitonsFractals2020`, `Oliveira_NatCommun2021`, `Perelson_Science1996`, `Rahman_MBS2016`,
  `Zhao_QuantBiol2020`.

The other 25 models enter (list `MODELS` of `e85_pe_petab.py`). Two of them oscillate (`Elowitz_Nature2000`,
`Borghans_BiophysChem1997`). They stay in the list, and the stability rule of K1 removes them if the steady state is
not stable.

## Method

1. **The simulator.** For each problem: the SBML model on libroadrunner, the conditions, the pre-equilibration, the
   observable and noise formulas with their overrides for each row, and the negative log-likelihood of PEtab v1
   (normal or Laplace noise, on lin, log or log10 scale). Tolerances: relative 10⁻⁸, absolute 10⁻¹². If a condition
   fails, the code tries it again with 10⁻⁶ and 10⁻¹⁰.
2. **The nominal point.** The parameters at the nominal values of the parameter table (the best fit of the authors).
   An estimated log-scale parameter with nominal value 0 (three in `Lang_PLOSComputBiol2024`) gets its lower bound.
3. **The reference condition.** The pre-equilibration condition that the most measurement rows use. If the problem has
   no pre-equilibration, the simulation condition with the most rows (ties: the first id in alphabetic order).
4. **The linear system.** At the reference condition: a simulation to time 10⁷, then the steady-state solver. The rules
   of K1 (`experiments/e42_k1_biomodels.py`): the relative residual at most 10⁻⁹, no negative value below −10⁻⁹, the
   reduced Jacobian A = QᵀJQ (Q from the stoichiometry), all eigenvalues with real part below −10⁻⁹ r.
5. **The pathways.** Family II of K1: input = the flux of one reaction (column of Qᵀ N_c), output = one **measured
   species**. A species is measured if an observable formula uses it, directly or through assignment rules. A pathway
   counts if it is "coupled" (the K1 rule).
6. **The label.** The K1 calm label: "calm B" if K(λ) on the real grid λ = r · 10^x, x in [−4, 4] (2001 points)
   changes sign, with both values above 10⁻⁸ of max |K|. Also the size q of the smaller sign part:
   q = min(max K⁺, max K⁻) / max |K|.
7. **The parameters that the data permit.** The estimated parameters that act on the model or on the observables are
   sampled. Parameters that only set the noise stay at their nominal values. In the scaled parameters (log10, log or
   lin, as in the table):
   - the Fisher information F = SᵀS, where S holds the forward differences (step 10⁻³) of the simulated observables
     on the scale of the noise model, divided by the noise of each row;
   - a broad prior from the bounds: standard deviation (upper − lower) / 4 for each parameter. A log-scale lower bound
     of 0 counts as 10⁻⁵ times the nominal value;
   - samples from the Gaussian with mean = the nominal point and covariance (F + prior)⁻¹. A sample outside the bounds
     is rejected;
   - the filter: a sample is accepted if its true negative log-likelihood is at most ½ χ²₀.₉₅(k) above the value at
     the nominal point (k = number of sampled parameters). This is the usual 95 % likelihood region.
   - The sampling stops at 200 accepted samples, 1000 simulations, 20 000 draws or 2 hours, whichever comes first.
     The seed of a model is [8501, its index in `MODELS`].
8. **The class of a pathway.** For each pathway coupled at the nominal point: f_B = the fraction of valid samples with
   "calm B", among the valid samples where the pathway is coupled. A sample is valid if its linear system passes the
   rules of step 4. "robust B" if f_B ≥ 0.95, "robust A" if f_B ≤ 0.05, "depends" in between, "too few" if fewer
   than 50 valid samples.

## Rules

| Rule | Question | Test |
|---|---|---|
| PE-t (numbers) | Is the simulator right? | (a) At the nominal point, the simulated observables against the file `simulations.tsv` of the problem, matched on observable, conditions and time. "pass" if the largest relative error is at most 10⁻² on at least half of the rows. A model with "fail" is left out. A model whose file has no usable rows (other ids, or a copy of the measurements) is "not checked". (b) The calm label code is the code of K1, checked in K1a |
| PE-1 (main) | Do the measured data force wasted bits? | In the models with PE-t(a) "pass" and at least 50 valid samples: the pathways "robust B" with q ≥ 10⁻³ at the nominal point ("robust and clear B"). Verdict "yes" if there is at least one, else "no". Each such pathway is reported |
| PE-2 | How much does the label depend on the parameters? | The cross table of the label at the nominal point (B or A) and the class (robust B, robust A, depends, too few), for each model and in total. Descriptive |
| PE-3 | How wide are the samples? | For each model: the number of sampled parameters, the accepted samples, the rate of acceptance, the median standard deviation of the samples in scaled units. Descriptive |

The models with PE-t(a) "not checked" get the same tables, apart from the verdict.

**Expectations (written before the run).** PE-t(a): "pass" for most models. Among the pathways "calm B" at the nominal
point: about 30 % to 70 % "robust B", the rest mostly "depends", because many parameters of these models are not
identifiable. PE-1: "yes".

**What would count as a finding.** A "robust and clear B" pathway is a sign change of K that every parameter set in
the 95 % likelihood region keeps. Then the measured data, not one parameter set, say that this network wastes bits of a
calm signal on this pathway. A "no" is also a result: then the labels of K1 are properties of the parameter files, not
of the measured systems.

## Limits

- The samples come from a Gaussian and a filter. They do not cover the whole likelihood region in a strongly
  non-linear model. "robust" means "in 95 % of the samples we drew", not "for every parameter set".
- The prior from the bounds sets the spread of the parameters that the data do not fix. Another prior would give
  other samples.
- The noise parameters stay at their nominal values.
- The step looks at the steady state of one condition (step 3). In other conditions the label can change.
- The inputs are reaction fluxes (family II of K1), not the stimuli of the experiments.

## Results of PE-t(a), from the code check (2026-12-21, before this file was committed)

PE-t(a) ran while the simulator was written, because the code check needs it. It checks the simulator only, not the
labels. Script `experiments/e85_pe_petab.py --check`, output `results/e85_pe_check.json`.

The tolerance of 10⁻² was set after a first check with 10⁻³: `Chen_MSB2009` gives 2.8 × 10⁻³ with every
integrator tolerance (10⁻⁶ to 10⁻¹²), so the difference comes from the file, not from our integrator. All other
models with a usable file agree to 4 × 10⁻⁵ or better, or differ by more than 0.5.

**PE-t(a) result:** 21 models "pass", 3 "not checked", 1 "fail".

- "not checked": `Fujita_SciSignal2010` and `Raia_CancerResearch2011` (the file uses other condition or observable
  ids), `Zheng_PNAS2012` (the file holds the measurements, not simulations).
- "fail": `Sneyd_PNAS2002`. Only condition `Ca_dose_response__5` differs (relative error 0.53). Our values do not
  change with the integrator tolerance (10⁻⁶ to 10⁻¹²). The model is left out, as the rule says.
- Slowest simulation of all rows: `Isensee_JCB2018`, 44 s. All others take 9 s or less.

Bugs found and fixed in this check: roadrunner does not compute the initial assignments of parameters again after a
plain reset (fixed with a reset of the global parameters, `reinit`), and one model (`Laske_PLOSComputBiol2019`)
showed it.
